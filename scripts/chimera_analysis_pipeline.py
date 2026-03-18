#!/usr/bin/env python3
import csv
import json
import math
import re
import subprocess
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from statistics import mean, median

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib_venn import venn3
from scipy.stats import kruskal, mannwhitneyu


ROOT = Path(__file__).resolve().parent
OUT = ROOT / "chimera_analysis_output"
LOG_PATH = OUT / "pipeline.log"
MOCKS = ["MOCK_1", "MOCK_2"]
ALGORITHMS = ["dada2", "uchime", "chimeras_denovo"]
DB_FASTA = Path("/media/ali/HDD1/Leho_chimera/EUK.fasta")
DB_PREFIX = Path("/media/ali/HDD1/Leho_chimera/EUK")
BLAST_HEADER = [
	"qseqid",
	"stitle",
	"qlen",
	"slen",
	"qstart",
	"qend",
	"sstart",
	"send",
	"evalue",
	"length",
	"nident",
	"mismatch",
	"gapopen",
	"gaps",
	"sstrand",
	"qcovs",
	"pident",
]


@dataclass
class SeqMeta:
	dataset: str
	seq_id: str
	header: str
	sequence: str
	status: str
	abundance: float | None

	@property
	def global_id(self) -> str:
		return f"{self.dataset}::{self.seq_id}"

	@property
	def length(self) -> int:
		return len(self.sequence)


def log(msg: str) -> None:
	OUT.mkdir(parents=True, exist_ok=True)
	with LOG_PATH.open("a", encoding="utf-8") as f:
		f.write(msg.rstrip() + "\n")


def halt(msg: str, code: int = 1) -> None:
	log(f"HALT: {msg}")
	print(f"ERROR: {msg}")
	sys.exit(code)


def run_cmd(cmd: list[str], cwd: Path | None = None) -> subprocess.CompletedProcess:
	proc = subprocess.run(
		cmd,
		cwd=str(cwd) if cwd else None,
		capture_output=True,
		text=True,
	)
	if proc.returncode != 0:
		log(f"Command failed: {' '.join(cmd)}")
		if proc.stdout:
			log("STDOUT:\n" + proc.stdout)
		if proc.stderr:
			log("STDERR:\n" + proc.stderr)
		halt(f"Command failed: {' '.join(cmd)}")
	return proc


def parse_header_meta(header: str) -> tuple[str, str, float | None]:
	head = header[1:] if header.startswith(">") else header
	parts = head.split(";")
	seq_id = parts[0].strip()
	status = "unknown"
	abundance: float | None = None
	for p in parts[1:]:
		p = p.strip()
		if p.startswith("status="):
			status = p.split("=", 1)[1]
		elif p.startswith("size="):
			v = p.split("=", 1)[1]
			try:
				abundance = float(v)
			except ValueError:
				abundance = None
	return seq_id, status, abundance


def read_fasta(path: Path) -> list[tuple[str, str]]:
	if not path.exists():
		halt(f"FASTA not found: {path}")
	records: list[tuple[str, str]] = []
	header = None
	seq_chunks: list[str] = []
	with path.open("r", encoding="utf-8", errors="replace") as f:
		for raw in f:
			line = raw.strip()
			if not line:
				continue
			if line.startswith(">"):
				if header is not None:
					records.append((header, "".join(seq_chunks)))
				header = line
				seq_chunks = []
			else:
				seq_chunks.append(line)
	if header is not None:
		records.append((header, "".join(seq_chunks)))
	return records


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
	path.parent.mkdir(parents=True, exist_ok=True)
	with path.open("w", encoding="utf-8") as f:
		for h, s in records:
			f.write(h + "\n")
			for i in range(0, len(s), 80):
				f.write(s[i : i + 80] + "\n")


def load_truth() -> dict[str, SeqMeta]:
	truth: dict[str, SeqMeta] = {}
	for ds in MOCKS:
		fasta = ROOT / f"{ds}.fasta"
		for h, s in read_fasta(fasta):
			seq_id, status, abundance = parse_header_meta(h)
			m = SeqMeta(
				dataset=ds,
				seq_id=seq_id,
				header=h,
				sequence=s,
				status=status,
				abundance=abundance,
			)
			truth[m.global_id] = m
	return truth


def read_best_params(report_path: Path) -> dict:
	if not report_path.exists():
		halt(f"Optimization report missing: {report_path}")
	with report_path.open("r", encoding="utf-8") as f:
		data = json.load(f)
	if "final_best_params" not in data:
		halt(f"Missing final_best_params in report: {report_path}")
	return data["final_best_params"]


def ensure_predictions() -> dict[str, dict[str, Path]]:
	pred: dict[str, dict[str, Path]] = {a: {} for a in ALGORITHMS}
	pred_dir = OUT / "intermediate_predictions"
	pred_dir.mkdir(parents=True, exist_ok=True)

	# DADA2 predictions already available.
	for ds in MOCKS:
		p = ROOT / "optimization_results_dada2" / ds / f"{ds}_chimeras.fasta"
		if not p.exists():
			halt(f"Missing DADA2 chimeras file: {p}")
		pred["dada2"][ds] = p

	# Rebuild uchime predictions using final best parameters.
	for ds in MOCKS:
		params = read_best_params(
			ROOT / "optimization_results_uchime" / ds / f"{ds}_optimization_report.json"
		)
		ds_out = pred_dir / "uchime" / ds
		ds_out.mkdir(parents=True, exist_ok=True)
		chim = ds_out / f"{ds}_uchime_chimeras.fasta"
		nonchim = ds_out / f"{ds}_uchime_nonchimeras.fasta"
		cmd = [
			"vsearch",
			"--uchime_denovo",
			str(ROOT / f"{ds}.fasta"),
			"--dn",
			str(params["dn"]),
			"--mindiffs",
			str(int(params["mindiffs"])),
			"--minh",
			str(params["minh"]),
			"--abskew",
			str(params["abskew"]),
			"--xn",
			str(params["xn"]),
			"--mindiv",
			str(params["mindiv"]),
			"--chimeras",
			str(chim),
			"--nonchimeras",
			str(nonchim),
		]
		run_cmd(cmd)
		if not chim.exists() or chim.stat().st_size == 0:
			halt(f"Empty uchime chimeras output for {ds}: {chim}")
		pred["uchime"][ds] = chim

	# Rebuild chimeras_denovo predictions using final best parameters.
	for ds in MOCKS:
		params = read_best_params(
			ROOT
			/ "optimization_results_chimeras_denovo"
			/ ds
			/ f"{ds}_optimization_report.json"
		)
		ds_out = pred_dir / "chimeras_denovo" / ds
		ds_out.mkdir(parents=True, exist_ok=True)
		chim = ds_out / f"{ds}_chimeras_denovo_chimeras.fasta"
		nonchim = ds_out / f"{ds}_chimeras_denovo_nonchimeras.fasta"
		cmd = [
			"vsearch",
			"--chimeras_denovo",
			str(ROOT / f"{ds}.fasta"),
			"--chimeras_diff_pct",
			str(params["chimeras_diff_pct"]),
			"--chimeras_length_min",
			str(int(params["chimeras_length_min"])),
			"--chimeras_parts",
			str(int(params["chimeras_parts"])),
			"--abskew",
			str(params["abskew"]),
			"--chimeras_parents_max",
			str(int(params["chimeras_parents_max"])),
			"--chimeras",
			str(chim),
			"--nonchimeras",
			str(nonchim),
		]
		run_cmd(cmd)
		if not chim.exists() or chim.stat().st_size == 0:
			halt(f"Empty chimeras_denovo output for {ds}: {chim}")
		pred["chimeras_denovo"][ds] = chim

	return pred


def predicted_chimeric_ids(chim_fasta: Path, dataset: str) -> set[str]:
	ids: set[str] = set()
	for h, _ in read_fasta(chim_fasta):
		seq_id, _, _ = parse_header_meta(h)
		ids.add(f"{dataset}::{seq_id}")
	return ids


def compute_fn_fp(
	truth: dict[str, SeqMeta],
	predictions: dict[str, dict[str, Path]],
) -> tuple[dict[str, set[str]], dict[str, set[str]], Path]:
	fn_sets: dict[str, set[str]] = {a: set() for a in ALGORITHMS}
	fp_sets: dict[str, set[str]] = {a: set() for a in ALGORITHMS}

	truth_by_ds: dict[str, dict[str, str]] = defaultdict(dict)
	for gid, m in truth.items():
		truth_by_ds[m.dataset][gid] = m.status

	discovery = OUT / "input_discovery"
	discovery.mkdir(parents=True, exist_ok=True)
	discovery_path = discovery / "fn_fp_input_files.txt"
	with discovery_path.open("w", encoding="utf-8") as out:
		out.write("Discovered / generated prediction files used for FN/FP derivation\n")
		out.write("\n")
		for alg in ALGORITHMS:
			out.write(f"[{alg}]\n")
			for ds in MOCKS:
				chim = predictions[alg][ds]
				out.write(f"  {ds}: {chim}\n")
			out.write("\n")

	for alg in ALGORITHMS:
		for ds in MOCKS:
			pred_ids = predicted_chimeric_ids(predictions[alg][ds], ds)
			true_chim = {
				gid for gid, status in truth_by_ds[ds].items() if status == "chimeric"
			}
			true_nonchim = {
				gid for gid, status in truth_by_ds[ds].items() if status == "nonchimeric"
			}

			fn_sets[alg].update(true_chim - pred_ids)
			fp_sets[alg].update(pred_ids & true_nonchim)

	return fn_sets, fp_sets, discovery_path


def overlap_summary(sets_by_alg: dict[str, set[str]]) -> dict[str, set[str]]:
	a, b, c = ALGORITHMS
	s1, s2, s3 = sets_by_alg[a], sets_by_alg[b], sets_by_alg[c]
	return {
		"all_three": s1 & s2 & s3,
		f"{a}_{b}": s1 & s2,
		f"{a}_{c}": s1 & s3,
		f"{b}_{c}": s2 & s3,
		f"specific_{a}": s1 - s2 - s3,
		f"specific_{b}": s2 - s1 - s3,
		f"specific_{c}": s3 - s1 - s2,
	}


def save_venn(sets_by_alg: dict[str, set[str]], title: str, out_png: Path) -> None:
	out_png.parent.mkdir(parents=True, exist_ok=True)
	plt.figure(figsize=(8, 6))
	venn3(
		subsets=(sets_by_alg[ALGORITHMS[0]], sets_by_alg[ALGORITHMS[1]], sets_by_alg[ALGORITHMS[2]]),
		set_labels=ALGORITHMS,
	)
	plt.title(title)
	plt.tight_layout()
	plt.savefig(out_png, dpi=200)
	plt.close()


def describe(vals: list[float]) -> dict[str, float | int | None]:
	if not vals:
		return {
			"n": 0,
			"mean": None,
			"median": None,
			"min": None,
			"max": None,
		}
	return {
		"n": len(vals),
		"mean": float(mean(vals)),
		"median": float(median(vals)),
		"min": float(min(vals)),
		"max": float(max(vals)),
	}


def holm_adjust(pvals: list[float]) -> list[float]:
	n = len(pvals)
	idx = sorted(range(n), key=lambda i: pvals[i])
	adj = [0.0] * n
	running = 0.0
	for rank, i in enumerate(idx):
		val = (n - rank) * pvals[i]
		running = max(running, val)
		adj[i] = min(running, 1.0)
	return adj


def group_values(group_ids: set[str], truth: dict[str, SeqMeta]) -> tuple[list[float], list[float]]:
	abund: list[float] = []
	lengths: list[float] = []
	for gid in group_ids:
		m = truth.get(gid)
		if m is None:
			continue
		lengths.append(float(m.length))
		if m.abundance is not None:
			abund.append(float(m.abundance))
	return abund, lengths


def make_boxplot(
	out_path: Path,
	group_to_vals: dict[str, list[float]],
	ylabel: str,
	title: str,
) -> None:
	labels = [k for k, v in group_to_vals.items() if v]
	values = [group_to_vals[k] for k in labels]
	if not values:
		halt(f"No numeric values available for boxplot: {title}")
	out_path.parent.mkdir(parents=True, exist_ok=True)
	plt.figure(figsize=(10, 6))
	plt.boxplot(values, labels=labels, showfliers=False)
	plt.ylabel(ylabel)
	plt.title(title)
	plt.xticks(rotation=20, ha="right")
	plt.tight_layout()
	plt.savefig(out_path, dpi=200)
	plt.close()


def analyze_error_type(
	label: str,
	sets_by_alg: dict[str, set[str]],
	truth: dict[str, SeqMeta],
	out_dir: Path,
	common_fasta_name: str,
) -> Path:
	out_dir.mkdir(parents=True, exist_ok=True)
	overlap = overlap_summary(sets_by_alg)

	common = overlap["all_three"]
	if not common:
		halt(f"No common {label} sequences across all three algorithms")

	# Save common FASTA.
	common_fasta = out_dir / common_fasta_name
	common_records = []
	for gid in sorted(common):
		m = truth.get(gid)
		if m:
			h = f">{gid}|origin={label}|status={m.status}|size={m.abundance if m.abundance is not None else 'NA'}"
			common_records.append((h, m.sequence))
	if not common_records:
		halt(f"Common {label} IDs found but no matching sequences for FASTA export")
	write_fasta(common_fasta, common_records)

	# Save overlap counts and details.
	overlap_csv = out_dir / f"{label}_overlap_counts.csv"
	with overlap_csv.open("w", newline="", encoding="utf-8") as f:
		w = csv.writer(f)
		w.writerow(["group", "count"])
		for k, v in overlap.items():
			w.writerow([k, len(v)])

	detail_txt = out_dir / f"{label}_overlap_details.txt"
	with detail_txt.open("w", encoding="utf-8") as f:
		for k, v in overlap.items():
			f.write(f"[{k}] n={len(v)}\n")
			for gid in sorted(v):
				f.write(gid + "\n")
			f.write("\n")

	save_venn(
		sets_by_alg,
		title=f"{label}: overlaps across algorithms",
		out_png=out_dir / f"{label}_venn.png",
	)

	groups = {
		"common": overlap["all_three"],
		f"specific_{ALGORITHMS[0]}": overlap[f"specific_{ALGORITHMS[0]}"],
		f"specific_{ALGORITHMS[1]}": overlap[f"specific_{ALGORITHMS[1]}"],
		f"specific_{ALGORITHMS[2]}": overlap[f"specific_{ALGORITHMS[2]}"],
	}
	pooled_specific = set().union(*[v for k, v in groups.items() if k != "common"])

	summary_rows = []
	abund_by_group: dict[str, list[float]] = {}
	len_by_group: dict[str, list[float]] = {}
	for gname, gids in groups.items():
		abund, lens = group_values(gids, truth)
		abund_by_group[gname] = abund
		len_by_group[gname] = lens
		a = describe(abund)
		l = describe(lens)
		summary_rows.append(
			{
				"group": gname,
				"n_sequences": len(gids),
				"abundance_n": a["n"],
				"abundance_mean": a["mean"],
				"abundance_median": a["median"],
				"abundance_min": a["min"],
				"abundance_max": a["max"],
				"length_n": l["n"],
				"length_mean": l["mean"],
				"length_median": l["median"],
				"length_min": l["min"],
				"length_max": l["max"],
			}
		)

	summary_csv = out_dir / f"{label}_summary_stats.csv"
	with summary_csv.open("w", newline="", encoding="utf-8") as f:
		w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()))
		w.writeheader()
		w.writerows(summary_rows)

	make_boxplot(
		out_dir / f"{label}_abundance_boxplot.png",
		abund_by_group,
		ylabel="Abundance (size)",
		title=f"{label} abundance by group",
	)
	make_boxplot(
		out_dir / f"{label}_length_boxplot.png",
		len_by_group,
		ylabel="Sequence length",
		title=f"{label} length by group",
	)

	# Stats tests.
	tests_path = out_dir / f"{label}_tests.txt"
	with tests_path.open("w", encoding="utf-8") as f:
		f.write(f"Statistical tests for {label}\n")
		f.write("================================\n\n")

		for metric_name, data_by_group in [
			("abundance", abund_by_group),
			("length", len_by_group),
		]:
			valid = {k: v for k, v in data_by_group.items() if len(v) > 0}
			f.write(f"Metric: {metric_name}\n")
			if len(valid) < 2:
				f.write("  Not enough non-empty groups for Kruskal-Wallis.\n\n")
				continue

			vals = [v for _, v in valid.items()]
			stat, p = kruskal(*vals)
			f.write(f"  Kruskal-Wallis H={stat:.6f}, p={p:.6g}\n")

			# Post-hoc: common vs each specific group.
			pvals = []
			names = []
			for g in [
				f"specific_{ALGORITHMS[0]}",
				f"specific_{ALGORITHMS[1]}",
				f"specific_{ALGORITHMS[2]}",
			]:
				if len(valid.get("common", [])) > 0 and len(valid.get(g, [])) > 0:
					u, pu = mannwhitneyu(valid["common"], valid[g], alternative="two-sided")
					pvals.append(pu)
					names.append((g, u, pu))
			if not names:
				f.write("  No valid common-vs-specific comparisons for Mann-Whitney U.\n\n")
				continue

			adj = holm_adjust([x[2] for x in names])
			f.write("  Post-hoc Mann-Whitney U (Holm-adjusted p):\n")
			for (g, u, pu), pa in zip(names, adj):
				f.write(f"    common vs {g}: U={u:.6f}, p={pu:.6g}, p_holm={pa:.6g}\n")

			# Additional pooled common vs all algorithm-specific.
			pooled_vals = [
				float(truth[gid].abundance if metric_name == "abundance" else truth[gid].length)
				for gid in sorted(pooled_specific)
				if gid in truth and (metric_name != "abundance" or truth[gid].abundance is not None)
			]
			common_vals = valid.get("common", [])
			if common_vals and pooled_vals:
				u, pu = mannwhitneyu(common_vals, pooled_vals, alternative="two-sided")
				f.write(
					f"  Pooled specific comparison (common vs all_specific): "
					f"U={u:.6f}, p={pu:.6g}\n"
				)
			f.write("\n")

	return common_fasta


def make_blast_db_if_needed() -> None:
	needed = [DB_PREFIX.with_suffix(ext) for ext in [".nhr", ".nin", ".nsq"]]
	if all(p.exists() for p in needed):
		return
	if not DB_FASTA.exists():
		halt(f"BLAST database FASTA not found: {DB_FASTA}")
	run_cmd(["makeblastdb", "-in", str(DB_FASTA), "-dbtype", "nucl", "-out", str(DB_PREFIX)])


def parse_origin_from_header(h: str) -> tuple[str, str]:
	head = h[1:] if h.startswith(">") else h
	parts = head.split("|")
	gid = parts[0]
	origin = "NA"
	for p in parts[1:]:
		if p.startswith("origin="):
			origin = p.split("=", 1)[1]
	return gid, origin


def blast_region(region: str, in_fasta: Path, out_dir: Path) -> tuple[Path, Path]:
	out_dir.mkdir(parents=True, exist_ok=True)
	result_path = out_dir / f"{region}_blast_results.txt"
	best_path = out_dir / f"{region}_best_hit.txt"
	if not in_fasta.exists() or in_fasta.stat().st_size == 0:
		halt(f"ITSx output missing/empty for {region}: {in_fasta}")

	tmp_out = out_dir / f".{region}.blast.tmp"
	run_cmd(
		[
			"blastn",
			"-query",
			str(in_fasta),
			"-db",
			str(DB_PREFIX),
			"-word_size",
			"7",
			"-task",
			"blastn",
			"-num_threads",
			"8",
			"-outfmt",
			"6 delim=+ " + " ".join(BLAST_HEADER),
			"-evalue",
			"0.001",
			"-strand",
			"both",
			"-max_target_seqs",
			"10",
			"-max_hsps",
			"1",
			"-out",
			str(tmp_out),
		]
	)

	with result_path.open("w", encoding="utf-8") as f:
		f.write("+".join(BLAST_HEADER) + "\n")
		if tmp_out.exists():
			f.write(tmp_out.read_text(encoding="utf-8", errors="replace"))

	# First occurrence per qseqid in blast output order.
	seen = set()
	best_lines = ["+".join(BLAST_HEADER)]
	line_count = 0
	if tmp_out.exists():
		with tmp_out.open("r", encoding="utf-8", errors="replace") as f:
			for line in f:
				line = line.rstrip("\n")
				if not line:
					continue
				line_count += 1
				qid = line.split("+", 1)[0]
				if qid not in seen:
					seen.add(qid)
					best_lines.append(line)
		tmp_out.unlink(missing_ok=True)

	if line_count == 0:
		halt(f"BLAST returned no hits for {region}")

	with best_path.open("w", encoding="utf-8") as f:
		f.write("\n".join(best_lines) + "\n")

	return result_path, best_path


def classify_identity(p: float | None) -> str:
	if p is None:
		return "no_hit"
	if p >= 97.0:
		return "same_species_or_very_close"
	if p >= 90.0:
		return "closely_related_species"
	return "distant_or_potentially_novel"


def first_two_words(s: str) -> str:
	toks = re.findall(r"[A-Za-z][A-Za-z0-9_.-]*", s)
	if len(toks) >= 2:
		return f"{toks[0].lower()} {toks[1].lower()}"
	if toks:
		return toks[0].lower()
	return ""


def parse_best_hits(path: Path) -> dict[str, dict[str, str]]:
	hits = {}
	if not path.exists():
		return hits

	def normalize_qseqid(qid: str) -> str:
		if "|origin=" in qid:
			return qid.split("|origin=", 1)[0]
		return qid

	with path.open("r", encoding="utf-8", errors="replace") as f:
		header = f.readline().strip().split("+")
		idx = {name: i for i, name in enumerate(header)}
		for line in f:
			line = line.strip()
			if not line:
				continue
			parts = line.split("+")
			qid = normalize_qseqid(parts[idx["qseqid"]])
			hits[qid] = {
				"stitle": parts[idx["stitle"]],
				"pident": parts[idx["pident"]],
			}
	return hits


def run_task3(common_fn: Path, common_fp: Path) -> None:
	itsx_dir = OUT / "itsx"
	blast_dir = OUT / "blast"
	itsx_dir.mkdir(parents=True, exist_ok=True)
	blast_dir.mkdir(parents=True, exist_ok=True)

	rec_fn = read_fasta(common_fn)
	rec_fp = read_fasta(common_fp)
	if not rec_fn and not rec_fp:
		halt("Both common_FN.fasta and common_FP.fasta are empty")

	combined = itsx_dir / "common_FN_FP_combined.fasta"
	write_fasta(combined, rec_fn + rec_fp)
	if combined.stat().st_size == 0:
		halt("Combined FN/FP FASTA is empty")

	run_cmd(
		[
			"ITSx",
			"-i",
			str(combined),
			"-o",
			str(itsx_dir / "itsx_out"),
			"-t",
			"all",
			"--partial",
			"50",
			"--save_regions",
			"ITS1,ITS2",
			"--cpu",
			"8",
			"-E",
			"1e-5",
		]
	)

	its1 = itsx_dir / "itsx_out.ITS1.fasta"
	its2 = itsx_dir / "itsx_out.ITS2.fasta"
	if not its1.exists() or its1.stat().st_size == 0:
		halt("ITSx produced no ITS1 sequences")
	if not its2.exists() or its2.stat().st_size == 0:
		halt("ITSx produced no ITS2 sequences")

	make_blast_db_if_needed()
	_, best1 = blast_region("ITS1", its1, blast_dir)
	_, best2 = blast_region("ITS2", its2, blast_dir)

	# map origin from combined fasta headers
	origin_map = {}
	for h, _ in read_fasta(combined):
		gid, origin = parse_origin_from_header(h)
		origin_map[gid] = origin

	hits1 = parse_best_hits(best1)
	hits2 = parse_best_hits(best2)

	all_ids = sorted(set(origin_map) | set(hits1) | set(hits2))
	if not all_ids:
		halt("No sequence IDs available to build BLAST summary")

	out_csv = blast_dir / "blast_summary.csv"
	with out_csv.open("w", newline="", encoding="utf-8") as f:
		w = csv.writer(f)
		w.writerow(
			[
				"seq_id",
				"origin",
				"ITS1_top_hit",
				"ITS1_pident",
				"ITS2_top_hit",
				"ITS2_pident",
				"classification",
				"conflict_flag",
			]
		)
		for sid in all_ids:
			h1 = hits1.get(sid, {})
			h2 = hits2.get(sid, {})
			p1 = float(h1["pident"]) if "pident" in h1 and h1["pident"] else None
			p2 = float(h2["pident"]) if "pident" in h2 and h2["pident"] else None
			p_for_class = None
			if p1 is not None and p2 is not None:
				p_for_class = min(p1, p2)
			elif p1 is not None:
				p_for_class = p1
			elif p2 is not None:
				p_for_class = p2

			cls = classify_identity(p_for_class)
			conflict = "no"
			if h1.get("stitle") and h2.get("stitle"):
				n1 = first_two_words(h1["stitle"])
				n2 = first_two_words(h2["stitle"])
				if n1 and n2 and n1 != n2:
					conflict = "yes"

			w.writerow(
				[
					sid,
					origin_map.get(sid, "NA"),
					h1.get("stitle", ""),
					"" if p1 is None else f"{p1:.3f}",
					h2.get("stitle", ""),
					"" if p2 is None else f"{p2:.3f}",
					cls,
					conflict,
				]
			)


def main() -> None:
	OUT.mkdir(parents=True, exist_ok=True)
	LOG_PATH.write_text("", encoding="utf-8")
	log("Starting chimera analysis pipeline")

	# Task 0: input discovery and FN/FP derivation
	truth = load_truth()
	preds = ensure_predictions()
	fn_sets, fp_sets, discovery_path = compute_fn_fp(truth, preds)
	print(f"Input discovery complete: {discovery_path}")

	# Task 1: FN
	fn_dir = OUT / "FN"
	common_fn = analyze_error_type(
		"FN",
		fn_sets,
		truth,
		fn_dir,
		common_fasta_name="common_FN.fasta",
	)
	print(f"Task 1 complete: FN outputs written to {fn_dir}")

	# Task 2: FP
	fp_dir = OUT / "FP"
	common_fp = analyze_error_type(
		"FP",
		fp_sets,
		truth,
		fp_dir,
		common_fasta_name="common_FP.fasta",
	)
	print(f"Task 2 complete: FP outputs written to {fp_dir}")

	# Task 3: ITSx + BLAST
	run_task3(common_fn, common_fp)
	print(f"Task 3 complete: ITSx/BLAST outputs written to {OUT / 'itsx'} and {OUT / 'blast'}")
	log("Pipeline completed successfully")


if __name__ == "__main__":
	try:
		main()
	except Exception as exc:  # defensive fallback
		log(f"Unhandled exception: {exc}")
		print(f"ERROR: {exc}")
		sys.exit(1)
