# Script Documentation

## Core scripts

- `scripts/chimera_analysis_pipeline.R`: R pipeline for FN/FP analyses, ITSx+BLAST integration, and structured outputs.
- `scripts/generate_variant_comparison_upset.R`: builds default and optimized method comparisons and exports UpSet plots at 600 dpi.

## Optimization scripts

- `scripts/optimize_dada2.R`: parameter optimization workflow for removeBimeraDenovo.
- `scripts/optimize_uchime.py`: parameter optimization workflow for uchime_denovo.
- `scripts/optimize_chimeras_denovo.py`: parameter optimization workflow for chimeras_denovo.

## Utility / legacy support

- `scripts/chimera_analysis_pipeline.py`: Python pipeline variant (legacy/alternate path).
- `scripts/generate_seq_fasta.py`: sequence FASTA preparation utility.
- `scripts/run.sh`: shell entrypoint helper.
