#!/usr/bin/env bash

# Run script for SEQ Mock Uchime Analysis
# This script runs the Nextflow pipeline with default uchime_denovo parameters
# on the MOCK_1 and MOCK_2 FASTA files in the seq folder

set -e

SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
cd "$SCRIPT_DIR"

# Colors for output
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
NC='\033[0m' # No Color

# Configuration
PROFILE="${1:-standard}"
THREADS="${2:-0}"

echo -e "${GREEN}════════════════════════════════════════════════════${NC}"
echo -e "${GREEN}  SEQ Mock Analysis - Nextflow Pipeline${NC}"
echo -e "${GREEN}════════════════════════════════════════════════════${NC}"
echo ""
echo "Profile: $PROFILE"
echo "Threads: $THREADS (0 = auto)"
echo "Working directory: $SCRIPT_DIR"
echo ""
echo -e "${YELLOW}Default Parameters:${NC}"
echo "  dn=1.4, mindiffs=3, minh=0.28, abskew=2.0, xn=2.0, mindiv=0.8"
echo ""

# Verify input files exist
if [ ! -f "MOCK_1.fasta" ] || [ ! -f "MOCK_2.fasta" ]; then
    echo -e "${RED}Error: MOCK_1.fasta or MOCK_2.fasta not found!${NC}"
    exit 1
fi

echo -e "${YELLOW}Input files:${NC}"
ls -lh MOCK_{"1","2"}.fasta
echo ""

# Check vsearch availability
if ! command -v vsearch &> /dev/null; then
    echo -e "${RED}Error: vsearch not found in PATH${NC}"
    echo "Please install vsearch or specify path with --vsearch parameter"
    exit 1
fi

echo -e "${GREEN}vsearch found:${NC} $(which vsearch)"
echo ""

# Run Nextflow
echo -e "${YELLOW}Starting Nextflow pipeline...${NC}"
echo ""

nextflow run analysis.nf \
    -profile "$PROFILE" \
    --threads "$THREADS" \
    -with-timeline results/timeline-$(date +%Y%m%d_%H%M%S).html \
    -with-report results/report-$(date +%Y%m%d_%H%M%S).html \
    -with-trace results/trace-$(date +%Y%m%d_%H%M%S).txt \
    -with-dag results/dag-$(date +%Y%m%d_%H%M%S).html

echo ""
echo -e "${GREEN}✓ Pipeline completed successfully!${NC}"
echo ""
echo -e "${YELLOW}Results location:${NC}"
echo "  "./uchime_analysis/
echo "    ├── MOCK_1/"
echo "    │   ├── chimeras.fasta"
echo "    │   ├── nonchimeras.fasta"
echo "    │   ├── borderline.fasta"
echo "    │   ├── uchimeout.tsv"
echo "    │   ├── vsearch.log"
echo "    │   └── metadata.json"
echo "    ├── MOCK_2/"
echo "    │   ├── chimeras.fasta"
echo "    │   ├── nonchimeras.fasta"
echo "    │   ├── borderline.fasta"
echo "    │   ├── uchimeout.tsv"
echo "    │   ├── vsearch.log"
echo "    │   └── metadata.json"
echo "    └── analysis_summary.txt"
echo ""
echo -e "${YELLOW}Next steps:${NC}"
echo "  1. Review results in uchime_analysis/"
echo "  2. Compare with best.json from uchime_denovo_eval/"
echo "  3. If results are satisfactory, archive or proceed with alternative parameters"
echo "  4. To run with different parameters, edit analysis_parameterized.nf"
echo ""
