#!/home/ali/miniconda3/envs/sim/bin/python3
"""
Smart uchime_denovo parameter optimizer.

Uses a two-phase approach:
  Phase 1: Coarse grid scan to identify parameter sensitivity and promising regions.
  Phase 2: Bayesian optimization (Optuna) to fine-tune parameters in the best region.

Ground truth is parsed from FASTA headers (status=chimeric|nonchimeric).
Sequences with status=cont, lowq, offtarget are excluded from scoring.
Borderline vsearch output is treated as nonchimeric.

Each dataset (MOCK_1, MOCK_2) is optimized independently.
"""

import argparse
import csv
import json
import logging
import os
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass, field, asdict
from pathlib import Path
from typing import Optional

# Ensure the conda env's vsearch is on PATH
_CONDA_BIN = "/home/ali/miniconda3/envs/sim/bin"
if _CONDA_BIN not in os.environ.get("PATH", ""):
    os.environ["PATH"] = _CONDA_BIN + ":" + os.environ.get("PATH", "")

import optuna
from optuna.samplers import TPESampler

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
DEFAULTS = dict(dn=1.4, mindiffs=3, minh=0.28, abskew=2.0, xn=8.0, mindiv=0.8)

PARAM_RANGES = {
    "abskew":   {"low": 1.0,  "high": 16.0,  "type": float},
    "dn":       {"low": 0.1,  "high": 5.0,   "type": float},
    "minh":     {"low": 0.01, "high": 1.5,    "type": float},
    "mindiffs": {"low": 1,    "high": 10,     "type": int},
    "mindiv":   {"low": 0.1,  "high": 3.0,    "type": float},
    "xn":       {"low": 1.0,  "high": 32.0,   "type": float},
}

COARSE_GRID = {
    "abskew":   [1.0, 1.5, 2.0, 4.0, 8.0, 16.0],
    "dn":       [0.5, 1.0, 1.4, 2.0, 3.0],
    "minh":     [0.05, 0.1, 0.2, 0.28, 0.4, 0.8, 1.2],
    "mindiffs": [1, 2, 3, 4, 5, 7],
    "mindiv":   [0.1, 0.4, 0.8, 1.2, 2.0],
    "xn":       [1.0, 2.0, 4.0, 8.0, 16.0, 32.0],
}

VALID_STATUSES = {"chimeric", "nonchimeric"}
POSITIVE_STATUS = "chimeric"
NEGATIVE_STATUS = "nonchimeric"

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%H:%M:%S",
)
log = logging.getLogger("uchime_opt")


# ---------------------------------------------------------------------------
# Data structures
# ---------------------------------------------------------------------------
@dataclass
class Metrics:
    tp: int = 0
    fp: int = 0
    fn: int = 0
    tn: int = 0

    @property
    def precision(self) -> float:
        return self.tp / (self.tp + self.fp) if (self.tp + self.fp) > 0 else 0.0

    @property
    def recall(self) -> float:
        return self.tp / (self.tp + self.fn) if (self.tp + self.fn) > 0 else 0.0

    @property
    def f1(self) -> float:
        p, r = self.precision, self.recall
        return 2 * p * r / (p + r) if (p + r) > 0 else 0.0

    @property
    def specificity(self) -> float:
        return self.tn / (self.tn + self.fp) if (self.tn + self.fp) > 0 else 0.0

    @property
    def accuracy(self) -> float:
        total = self.tp + self.tn + self.fp + self.fn
        return (self.tp + self.tn) / total if total > 0 else 0.0

    def to_dict(self) -> dict:
        return {
            "tp": self.tp, "fp": self.fp, "fn": self.fn, "tn": self.tn,
            "precision": round(self.precision, 6),
            "recall": round(self.recall, 6),
            "f1": round(self.f1, 6),
            "specificity": round(self.specificity, 6),
            "accuracy": round(self.accuracy, 6),
        }


@dataclass
class TrialResult:
    params: dict
    metrics: Metrics
    f1: float
    runtime_sec: float
    error: Optional[str] = None


# ---------------------------------------------------------------------------
# Ground truth parsing
# ---------------------------------------------------------------------------
def parse_ground_truth(fasta_path: str) -> dict[str, str]:
    """Parse FASTA headers to extract sequence ID -> ground truth status.

    Only keeps chimeric and nonchimeric; skips cont, lowq, offtarget.
    """
    truth = {}
    with open(fasta_path) as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            header = line[1:].strip()
            parts = header.split(";")
            seq_id = parts[0]
            status = None
            for p in parts:
                if p.startswith("status="):
                    status = p.split("=", 1)[1]
                    break
            if status in VALID_STATUSES:
                truth[seq_id] = status
    return truth


# ---------------------------------------------------------------------------
# Run vsearch uchime_denovo
# ---------------------------------------------------------------------------
def run_uchime_denovo(
    fasta_path: str,
    params: dict,
    tmpdir: str,
) -> tuple[set, set, set, float]:
    """Run vsearch uchime_denovo with given parameters.

    Returns (chimera_ids, nonchimera_ids, borderline_ids, runtime_seconds).
    """
    chimeras_file = os.path.join(tmpdir, "chimeras.fasta")
    nonchimeras_file = os.path.join(tmpdir, "nonchimeras.fasta")
    borderline_file = os.path.join(tmpdir, "borderline.fasta")
    uchimeout_file = os.path.join(tmpdir, "uchimeout.tsv")

    cmd = [
        "vsearch",
        "--uchime_denovo", fasta_path,
        "--dn", str(params["dn"]),
        "--mindiffs", str(int(params["mindiffs"])),
        "--minh", str(params["minh"]),
        "--abskew", str(params["abskew"]),
        "--xn", str(params["xn"]),
        "--mindiv", str(params["mindiv"]),
        "--chimeras", chimeras_file,
        "--nonchimeras", nonchimeras_file,
        "--borderline", borderline_file,
        "--uchimeout", uchimeout_file,
        "--sizein",
        "--fasta_width", "0",
    ]

    start = time.time()
    result = subprocess.run(cmd, capture_output=True, text=True)
    elapsed = time.time() - start

    if result.returncode != 0:
        raise RuntimeError(f"vsearch failed: {result.stderr}")

    def extract_ids(filepath: str) -> set:
        ids = set()
        if not os.path.exists(filepath):
            return ids
        with open(filepath) as fh:
            for line in fh:
                if line.startswith(">"):
                    seq_id = line[1:].strip().split(";")[0]
                    ids.add(seq_id)
        return ids

    chimera_ids = extract_ids(chimeras_file)
    nonchimera_ids = extract_ids(nonchimeras_file)
    borderline_ids = extract_ids(borderline_file)

    return chimera_ids, nonchimera_ids, borderline_ids, elapsed


# ---------------------------------------------------------------------------
# Evaluation
# ---------------------------------------------------------------------------
def evaluate(
    truth: dict[str, str],
    chimera_ids: set,
    nonchimera_ids: set,
    borderline_ids: set,
) -> Metrics:
    """Compute metrics. Borderline is treated as nonchimeric prediction."""
    m = Metrics()
    predicted_chimera = chimera_ids
    predicted_nonchimera = nonchimera_ids | borderline_ids

    for seq_id, true_status in truth.items():
        is_true_chimera = (true_status == POSITIVE_STATUS)
        is_pred_chimera = (seq_id in predicted_chimera)

        if is_true_chimera and is_pred_chimera:
            m.tp += 1
        elif is_true_chimera and not is_pred_chimera:
            m.fn += 1
        elif not is_true_chimera and is_pred_chimera:
            m.fp += 1
        else:
            m.tn += 1

    return m


# ---------------------------------------------------------------------------
# Single trial worker (used by ProcessPoolExecutor)
# ---------------------------------------------------------------------------
def _run_single_trial(args: tuple) -> TrialResult:
    """Worker function for parallel execution."""
    fasta_path, truth, params, trial_id = args
    try:
        with tempfile.TemporaryDirectory(prefix=f"uchime_t{trial_id}_") as tmpdir:
            chimera_ids, nonchimera_ids, borderline_ids, elapsed = run_uchime_denovo(
                fasta_path, params, tmpdir
            )
            metrics = evaluate(truth, chimera_ids, nonchimera_ids, borderline_ids)
            return TrialResult(
                params=dict(params),
                metrics=metrics,
                f1=metrics.f1,
                runtime_sec=elapsed,
            )
    except Exception as e:
        return TrialResult(
            params=dict(params),
            metrics=Metrics(),
            f1=0.0,
            runtime_sec=0.0,
            error=str(e),
        )


# ---------------------------------------------------------------------------
# Phase 1: Coarse one-at-a-time sensitivity scan
# ---------------------------------------------------------------------------
def phase1_sensitivity_scan(
    fasta_path: str,
    truth: dict[str, str],
    max_workers: int,
) -> dict:
    """Sweep each parameter independently while holding others at defaults.

    Returns dict mapping param_name -> list of (value, f1) and sensitivity score.
    """
    log.info("=" * 70)
    log.info("PHASE 1: One-at-a-time parameter sensitivity scan")
    log.info("=" * 70)

    # First, run the default to get baseline
    default_result = _run_single_trial((fasta_path, truth, DEFAULTS, 0))
    baseline_f1 = default_result.f1
    log.info(f"Baseline (defaults): F1={baseline_f1:.4f}  "
             f"P={default_result.metrics.precision:.4f}  "
             f"R={default_result.metrics.recall:.4f}")

    results = {}
    all_tasks = []

    for param_name, values in COARSE_GRID.items():
        for val in values:
            params = dict(DEFAULTS)
            params[param_name] = val
            all_tasks.append((param_name, val, params))

    # Run all tasks in parallel
    task_args = [
        (fasta_path, truth, task[2], i)
        for i, task in enumerate(all_tasks)
    ]

    log.info(f"Running {len(task_args)} parameter combinations with {max_workers} workers...")
    trial_results = {}

    with ProcessPoolExecutor(max_workers=max_workers) as executor:
        future_to_idx = {
            executor.submit(_run_single_trial, arg): i
            for i, arg in enumerate(task_args)
        }
        done_count = 0
        for future in as_completed(future_to_idx):
            idx = future_to_idx[future]
            tr = future.result()
            trial_results[idx] = tr
            done_count += 1
            if done_count % 5 == 0 or done_count == len(task_args):
                log.info(f"  Phase 1 progress: {done_count}/{len(task_args)} complete")

    # Organize results by parameter
    sensitivity = {}
    idx = 0
    for param_name, values in COARSE_GRID.items():
        param_results = []
        for val in values:
            tr = trial_results[idx]
            param_results.append((val, tr.f1, tr.metrics.to_dict()))
            idx += 1

        f1_values = [r[1] for r in param_results]
        f1_range = max(f1_values) - min(f1_values)
        best_val, best_f1 = max(param_results, key=lambda x: x[1])[:2]

        sensitivity[param_name] = {
            "results": param_results,
            "f1_range": f1_range,
            "best_value": best_val,
            "best_f1": best_f1,
        }

        log.info(f"  {param_name:>10s}: F1 range={f1_range:.4f}  "
                 f"best={best_val} -> F1={best_f1:.4f}")

    # Rank by sensitivity
    ranked = sorted(sensitivity.items(), key=lambda x: x[1]["f1_range"], reverse=True)
    log.info("\nParameter sensitivity ranking (most to least sensitive):")
    for rank, (name, info) in enumerate(ranked, 1):
        log.info(f"  {rank}. {name}: F1 range = {info['f1_range']:.4f}")

    return {
        "baseline_f1": baseline_f1,
        "baseline_params": dict(DEFAULTS),
        "baseline_metrics": default_result.metrics.to_dict(),
        "sensitivity": sensitivity,
        "ranking": [(name, info["f1_range"]) for name, info in ranked],
    }


# ---------------------------------------------------------------------------
# Phase 2: Bayesian optimization with Optuna
# ---------------------------------------------------------------------------
def phase2_bayesian_optimization(
    fasta_path: str,
    truth: dict[str, str],
    phase1_results: dict,
    n_trials: int,
    max_workers: int,
) -> dict:
    """Use Optuna TPE sampler to find optimal parameters.

    Starts by seeding with phase 1 best values.
    """
    log.info("=" * 70)
    log.info("PHASE 2: Bayesian optimization (Optuna TPE)")
    log.info(f"  n_trials={n_trials}, max_workers={max_workers}")
    log.info("=" * 70)

    # Keep a shared list of all trial results for reporting
    all_trial_results = []

    def objective(trial: optuna.Trial) -> float:
        params = {}
        for pname, prange in PARAM_RANGES.items():
            if prange["type"] is int:
                params[pname] = trial.suggest_int(pname, prange["low"], prange["high"])
            else:
                params[pname] = trial.suggest_float(pname, prange["low"], prange["high"], log=False)

        result = _run_single_trial((fasta_path, truth, params, trial.number))

        # Store for later analysis
        trial.set_user_attr("metrics", result.metrics.to_dict())
        trial.set_user_attr("runtime_sec", result.runtime_sec)

        if result.error:
            log.warning(f"  Trial {trial.number} error: {result.error}")
            return 0.0

        if trial.number % 10 == 0:
            log.info(f"  Trial {trial.number}: F1={result.f1:.4f}  "
                     f"P={result.metrics.precision:.4f}  R={result.metrics.recall:.4f}  "
                     f"params={_fmt_params(params)}")

        return result.f1

    # Create study with TPE sampler
    sampler = TPESampler(
        seed=42,
        n_startup_trials=max(20, n_trials // 5),
        multivariate=True,
    )

    study = optuna.create_study(
        direction="maximize",
        sampler=sampler,
        study_name="uchime_denovo_optimization",
    )

    # Seed with defaults and phase1 best values
    seed_params = [dict(DEFAULTS)]
    # Also seed with the single-best of each param from phase1
    for pname, info in phase1_results["sensitivity"].items():
        seeded = dict(DEFAULTS)
        seeded[pname] = info["best_value"]
        seed_params.append(seeded)

    for sp in seed_params:
        study.enqueue_trial(sp)

    # Suppress Optuna logging clutter
    optuna.logging.set_verbosity(optuna.logging.WARNING)

    # Run optimization
    study.optimize(
        objective,
        n_trials=n_trials,
        n_jobs=max_workers,
        show_progress_bar=False,
    )

    # Extract results
    best_trial = study.best_trial
    best_params = best_trial.params
    best_f1 = best_trial.value
    best_metrics = best_trial.user_attrs.get("metrics", {})

    log.info(f"\nBest trial #{best_trial.number}:")
    log.info(f"  F1     = {best_f1:.6f}")
    log.info(f"  Params = {_fmt_params(best_params)}")
    log.info(f"  Metrics: {best_metrics}")

    # Parameter importance (from Optuna)
    try:
        importances = optuna.importance.get_param_importances(study)
        log.info("\nParameter importance (Optuna fANOVA):")
        for pname, imp in importances.items():
            log.info(f"  {pname:>10s}: {imp:.4f}")
    except Exception:
        importances = {}

    # Collect top 10 trials
    top_trials = sorted(study.trials, key=lambda t: t.value if t.value else 0, reverse=True)[:10]
    top_results = []
    for t in top_trials:
        top_results.append({
            "trial": t.number,
            "f1": round(t.value, 6) if t.value else 0,
            "params": t.params,
            "metrics": t.user_attrs.get("metrics", {}),
        })

    return {
        "best_params": best_params,
        "best_f1": best_f1,
        "best_metrics": best_metrics,
        "n_trials": n_trials,
        "importance": importances,
        "top_10": top_results,
    }


# ---------------------------------------------------------------------------
# Phase 3: Local refinement around the best solution
# ---------------------------------------------------------------------------
def phase3_local_refinement(
    fasta_path: str,
    truth: dict[str, str],
    best_params: dict,
    max_workers: int,
    n_trials: int = 60,
) -> dict:
    """Fine-grained search in a narrow region around the Phase 2 best."""
    log.info("=" * 70)
    log.info("PHASE 3: Local refinement around best solution")
    log.info("=" * 70)

    def objective(trial: optuna.Trial) -> float:
        params = {}
        for pname, prange in PARAM_RANGES.items():
            center = best_params[pname]
            if prange["type"] is int:
                lo = max(prange["low"], int(center) - 2)
                hi = min(prange["high"], int(center) + 2)
                params[pname] = trial.suggest_int(pname, lo, hi)
            else:
                span = (prange["high"] - prange["low"]) * 0.1
                lo = max(prange["low"], center - span)
                hi = min(prange["high"], center + span)
                params[pname] = trial.suggest_float(pname, lo, hi)

        result = _run_single_trial((fasta_path, truth, params, trial.number))
        trial.set_user_attr("metrics", result.metrics.to_dict())
        trial.set_user_attr("runtime_sec", result.runtime_sec)

        if result.error:
            return 0.0
        return result.f1

    sampler = TPESampler(seed=123, n_startup_trials=max(10, n_trials // 4), multivariate=True)
    study = optuna.create_study(direction="maximize", sampler=sampler)

    # Seed with the best from phase 2
    study.enqueue_trial(best_params)

    optuna.logging.set_verbosity(optuna.logging.WARNING)
    study.optimize(objective, n_trials=n_trials, n_jobs=max_workers, show_progress_bar=False)

    best_trial = study.best_trial
    best_f1 = best_trial.value
    refined_params = best_trial.params
    best_metrics = best_trial.user_attrs.get("metrics", {})

    log.info(f"\nRefined best: F1={best_f1:.6f}")
    log.info(f"  Params = {_fmt_params(refined_params)}")
    log.info(f"  Metrics: {best_metrics}")

    return {
        "best_params": refined_params,
        "best_f1": best_f1,
        "best_metrics": best_metrics,
    }


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
def _fmt_params(params: dict) -> str:
    parts = []
    for k in sorted(params):
        v = params[k]
        if isinstance(v, float):
            parts.append(f"{k}={v:.4f}")
        else:
            parts.append(f"{k}={v}")
    return " ".join(parts)


def generate_report(
    dataset_name: str,
    fasta_path: str,
    truth: dict[str, str],
    phase1: dict,
    phase2: dict,
    phase3: dict,
    output_dir: str,
):
    """Generate comprehensive report files."""
    os.makedirs(output_dir, exist_ok=True)

    n_chimeric = sum(1 for v in truth.values() if v == POSITIVE_STATUS)
    n_nonchimeric = sum(1 for v in truth.values() if v == NEGATIVE_STATUS)

    # --- JSON report ---
    report = {
        "dataset": dataset_name,
        "fasta_path": fasta_path,
        "ground_truth_counts": {
            "chimeric": n_chimeric,
            "nonchimeric": n_nonchimeric,
            "total_scored": len(truth),
        },
        "default_params": dict(DEFAULTS),
        "default_f1": phase1["baseline_f1"],
        "default_metrics": phase1["baseline_metrics"],
        "phase1_sensitivity": {
            k: {"f1_range": v["f1_range"], "best_value": v["best_value"], "best_f1": v["best_f1"]}
            for k, v in phase1["sensitivity"].items()
        },
        "phase1_ranking": phase1["ranking"],
        "phase2_best_params": phase2["best_params"],
        "phase2_best_f1": phase2["best_f1"],
        "phase2_best_metrics": phase2["best_metrics"],
        "phase2_top_10": phase2["top_10"],
        "phase2_importance": phase2.get("importance", {}),
        "final_best_params": phase3["best_params"],
        "final_best_f1": phase3["best_f1"],
        "final_best_metrics": phase3["best_metrics"],
        "improvement_over_default": round(phase3["best_f1"] - phase1["baseline_f1"], 6),
    }

    json_path = os.path.join(output_dir, f"{dataset_name}_optimization_report.json")
    with open(json_path, "w") as f:
        json.dump(report, f, indent=2, default=str)
    log.info(f"JSON report saved: {json_path}")

    # --- Text summary ---
    txt_path = os.path.join(output_dir, f"{dataset_name}_summary.txt")
    with open(txt_path, "w") as f:
        f.write(f"{'='*70}\n")
        f.write(f"  UCHIME_DENOVO PARAMETER OPTIMIZATION REPORT - {dataset_name}\n")
        f.write(f"{'='*70}\n\n")

        f.write(f"Dataset: {fasta_path}\n")
        f.write(f"Ground truth: {n_chimeric} chimeric, {n_nonchimeric} nonchimeric "
                f"({len(truth)} total scored)\n\n")

        f.write(f"--- DEFAULT PARAMETERS ---\n")
        f.write(f"  Parameters: {_fmt_params(DEFAULTS)}\n")
        f.write(f"  F1        = {phase1['baseline_f1']:.6f}\n")
        m = phase1['baseline_metrics']
        f.write(f"  Precision = {m['precision']:.6f}\n")
        f.write(f"  Recall    = {m['recall']:.6f}\n")
        f.write(f"  TP={m['tp']}  FP={m['fp']}  FN={m['fn']}  TN={m['tn']}\n\n")

        f.write(f"--- PHASE 1: SENSITIVITY ANALYSIS ---\n")
        for name, rng in phase1["ranking"]:
            f.write(f"  {name:>10s}: F1 range = {rng:.4f}\n")
        f.write("\n")

        # Detailed phase 1 results per parameter
        f.write(f"  Detailed sweep results:\n")
        for pname, info in phase1["sensitivity"].items():
            f.write(f"\n  {pname}:\n")
            for val, f1_val, _ in info["results"]:
                marker = " <-- best" if val == info["best_value"] else ""
                f.write(f"    {val:>8} -> F1={f1_val:.4f}{marker}\n")

        f.write(f"\n--- PHASE 2: BAYESIAN OPTIMIZATION (Optuna) ---\n")
        f.write(f"  Best F1   = {phase2['best_f1']:.6f}\n")
        f.write(f"  Params    = {_fmt_params(phase2['best_params'])}\n")
        m2 = phase2['best_metrics']
        f.write(f"  Precision = {m2.get('precision', 0):.6f}\n")
        f.write(f"  Recall    = {m2.get('recall', 0):.6f}\n")
        f.write(f"  TP={m2.get('tp',0)}  FP={m2.get('fp',0)}  "
                f"FN={m2.get('fn',0)}  TN={m2.get('tn',0)}\n\n")

        if phase2.get("importance"):
            f.write(f"  Parameter importance (fANOVA):\n")
            for pname, imp in phase2["importance"].items():
                bar = "#" * int(imp * 40)
                f.write(f"    {pname:>10s}: {imp:.4f} {bar}\n")
            f.write("\n")

        f.write(f"  Top 10 parameter combinations:\n")
        for i, t in enumerate(phase2["top_10"], 1):
            f.write(f"    {i:>2d}. F1={t['f1']:.6f}  {_fmt_params(t['params'])}\n")

        f.write(f"\n--- PHASE 3: LOCAL REFINEMENT ---\n")
        f.write(f"  Best F1   = {phase3['best_f1']:.6f}\n")
        f.write(f"  Params    = {_fmt_params(phase3['best_params'])}\n")
        m3 = phase3['best_metrics']
        f.write(f"  Precision = {m3.get('precision', 0):.6f}\n")
        f.write(f"  Recall    = {m3.get('recall', 0):.6f}\n")
        f.write(f"  TP={m3.get('tp',0)}  FP={m3.get('fp',0)}  "
                f"FN={m3.get('fn',0)}  TN={m3.get('tn',0)}\n\n")

        f.write(f"{'='*70}\n")
        f.write(f"  FINAL RESULT\n")
        f.write(f"{'='*70}\n")
        delta = phase3["best_f1"] - phase1["baseline_f1"]
        sign = "+" if delta >= 0 else ""
        f.write(f"  F1 improvement: {phase1['baseline_f1']:.6f} -> {phase3['best_f1']:.6f} "
                f"({sign}{delta:.6f})\n")
        f.write(f"  Optimal params: {_fmt_params(phase3['best_params'])}\n")

        # vsearch command for easy copy-paste
        f.write(f"\n  vsearch command:\n")
        bp = phase3["best_params"]
        f.write(f"    vsearch --uchime_denovo INPUT.fasta \\\n")
        f.write(f"      --dn {bp['dn']:.4f} \\\n")
        f.write(f"      --mindiffs {int(bp['mindiffs'])} \\\n")
        f.write(f"      --minh {bp['minh']:.4f} \\\n")
        f.write(f"      --abskew {bp['abskew']:.4f} \\\n")
        f.write(f"      --xn {bp['xn']:.4f} \\\n")
        f.write(f"      --mindiv {bp['mindiv']:.4f} \\\n")
        f.write(f"      --chimeras chimeras.fasta \\\n")
        f.write(f"      --nonchimeras nonchimeras.fasta \\\n")
        f.write(f"      --borderline borderline.fasta \\\n")
        f.write(f"      --uchimeout uchimeout.tsv \\\n")
        f.write(f"      --sizein --fasta_width 0\n")
        f.write(f"{'='*70}\n")

    log.info(f"Text summary saved: {txt_path}")

    # --- Phase 1 sweep CSV ---
    csv_path = os.path.join(output_dir, f"{dataset_name}_phase1_sweep.csv")
    with open(csv_path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["parameter", "value", "f1", "precision", "recall", "tp", "fp", "fn", "tn"])
        for pname, info in phase1["sensitivity"].items():
            for val, f1_val, mdict in info["results"]:
                writer.writerow([
                    pname, val, round(f1_val, 6),
                    mdict.get("precision", 0), mdict.get("recall", 0),
                    mdict.get("tp", 0), mdict.get("fp", 0),
                    mdict.get("fn", 0), mdict.get("tn", 0),
                ])
    log.info(f"Phase 1 CSV saved: {csv_path}")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def optimize_dataset(
    fasta_path: str,
    dataset_name: str,
    output_dir: str,
    max_workers: int,
    n_trials_phase2: int,
    n_trials_phase3: int,
):
    """Run the full 3-phase optimization for one dataset."""
    log.info(f"\n{'#'*70}")
    log.info(f"# Optimizing: {dataset_name} ({fasta_path})")
    log.info(f"{'#'*70}\n")

    # Parse ground truth
    truth = parse_ground_truth(fasta_path)
    n_chim = sum(1 for v in truth.values() if v == POSITIVE_STATUS)
    n_nonchim = sum(1 for v in truth.values() if v == NEGATIVE_STATUS)
    log.info(f"Ground truth: {n_chim} chimeric, {n_nonchim} nonchimeric ({len(truth)} total)")

    # Phase 1
    t0 = time.time()
    phase1 = phase1_sensitivity_scan(fasta_path, truth, max_workers)
    log.info(f"Phase 1 completed in {time.time()-t0:.0f}s")

    # Phase 2
    t0 = time.time()
    phase2 = phase2_bayesian_optimization(
        fasta_path, truth, phase1, n_trials_phase2, max_workers
    )
    log.info(f"Phase 2 completed in {time.time()-t0:.0f}s")

    # Phase 3
    t0 = time.time()
    phase3 = phase3_local_refinement(
        fasta_path, truth, phase2["best_params"], max_workers, n_trials_phase3
    )
    log.info(f"Phase 3 completed in {time.time()-t0:.0f}s")

    # Generate reports
    ds_output = os.path.join(output_dir, dataset_name)
    generate_report(dataset_name, fasta_path, truth, phase1, phase2, phase3, ds_output)

    return {
        "dataset": dataset_name,
        "default_f1": phase1["baseline_f1"],
        "optimized_f1": phase3["best_f1"],
        "best_params": phase3["best_params"],
        "best_metrics": phase3["best_metrics"],
    }


def main():
    parser = argparse.ArgumentParser(
        description="Smart uchime_denovo parameter optimizer",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--input-dir", default="/media/ali/HDD1/Leho_chimera/seq",
        help="Directory containing MOCK_*.fasta files",
    )
    parser.add_argument(
        "--output-dir", default="/media/ali/HDD1/Leho_chimera/seq/optimization_results",
        help="Output directory for results",
    )
    parser.add_argument(
        "--workers", type=int, default=6,
        help="Number of parallel vsearch workers (default: 6)",
    )
    parser.add_argument(
        "--trials-phase2", type=int, default=150,
        help="Number of Bayesian optimization trials in Phase 2 (default: 150)",
    )
    parser.add_argument(
        "--trials-phase3", type=int, default=60,
        help="Number of local refinement trials in Phase 3 (default: 60)",
    )
    parser.add_argument(
        "--datasets", nargs="*",
        help="Specific dataset names (e.g., MOCK_1 MOCK_2). Default: all MOCK_*.fasta found.",
    )
    args = parser.parse_args()

    input_dir = Path(args.input_dir)
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    # Discover datasets
    if args.datasets:
        fasta_files = [(name, str(input_dir / f"{name}.fasta")) for name in args.datasets]
    else:
        fasta_files = sorted([
            (p.stem, str(p))
            for p in input_dir.glob("MOCK_*.fasta")
        ])

    if not fasta_files:
        log.error(f"No MOCK_*.fasta files found in {input_dir}")
        sys.exit(1)

    log.info(f"Datasets found: {[name for name, _ in fasta_files]}")
    log.info(f"Workers: {args.workers}")
    log.info(f"Trials Phase 2: {args.trials_phase2}, Phase 3: {args.trials_phase3}")
    log.info(f"Output: {output_dir}")

    # Optimize each dataset independently, sequentially (they share CPU)
    all_results = []
    total_start = time.time()

    for name, fasta_path in fasta_files:
        result = optimize_dataset(
            fasta_path=fasta_path,
            dataset_name=name,
            output_dir=str(output_dir),
            max_workers=args.workers,
            n_trials_phase2=args.trials_phase2,
            n_trials_phase3=args.trials_phase3,
        )
        all_results.append(result)

    total_elapsed = time.time() - total_start

    # Print final summary
    log.info(f"\n{'='*70}")
    log.info(f"  FINAL SUMMARY  (total time: {total_elapsed/60:.1f} min)")
    log.info(f"{'='*70}")
    for r in all_results:
        delta = r["optimized_f1"] - r["default_f1"]
        sign = "+" if delta >= 0 else ""
        log.info(f"\n  {r['dataset']}:")
        log.info(f"    Default F1:   {r['default_f1']:.6f}")
        log.info(f"    Optimized F1: {r['optimized_f1']:.6f}  ({sign}{delta:.6f})")
        log.info(f"    Best params:  {_fmt_params(r['best_params'])}")
        m = r["best_metrics"]
        log.info(f"    TP={m.get('tp',0)}  FP={m.get('fp',0)}  "
                 f"FN={m.get('fn',0)}  TN={m.get('tn',0)}")

    # Save combined summary
    summary_path = output_dir / "combined_summary.json"
    with open(summary_path, "w") as f:
        json.dump({
            "total_runtime_seconds": round(total_elapsed, 1),
            "datasets": all_results,
        }, f, indent=2, default=str)
    log.info(f"\nCombined summary: {summary_path}")


if __name__ == "__main__":
    main()
