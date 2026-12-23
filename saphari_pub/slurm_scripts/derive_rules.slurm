#!/bin/bash
#SBATCH --job-name=derive_rules
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --output=slurm_scripts/slurm_logs/%x.%j.out
#SBATCH --error=slurm_scripts/slurm_logs/%x.%j.err

# Derives candidate family rules from the annotated reference set.
#   cd saphari_pub && sbatch slurm_scripts/derive_rules.slurm

set -euo pipefail

PROJ="${PROJ:-${SLURM_SUBMIT_DIR:-$PWD}}"
SCRIPT="${PROJ}/reproduce_scripts/extract_clusters.py"
ANNOTATED_ROOT="${PROJ}/annotated"
OUT_DIR="${PROJ}/output/rule_derivation"
# Candidate rules, not the finished set: curated afterwards into src/saphari/data/Families.json.
JSON_NAME="Families_beam.json"

mkdir -p "${OUT_DIR}"
mkdir -p "${PROJ}/slurm_scripts/slurm_logs"

# Marker selection is sorted, so the seed is belt-and-braces against any
# dict-order dependence creeping back in.
export PYTHONHASHSEED=0

[[ -f "${SCRIPT}" ]] || { echo "ERROR: not found: ${SCRIPT}"; exit 1; }
[[ -d "${ANNOTATED_ROOT}" ]] || { echo "ERROR: not found: ${ANNOTATED_ROOT}"; exit 1; }

python3 "${SCRIPT}" \
  --annotated-root "${ANNOTATED_ROOT}" \
  --out-dir "${OUT_DIR}" \
  --emit-families-json "${JSON_NAME}"
