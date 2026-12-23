#!/bin/bash
#SBATCH --job-name=compile_flags
# Compiles one reanalyze.slurm run into the flag tables and reference scores.
#   RUN_NAME=<name> sbatch slurm_scripts/compile_flags.slurm
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=slurm_scripts/slurm_logs/%x.%j.out
#SBATCH --error=slurm_scripts/slurm_logs/%x.%j.err

# Submit from the saphari_pub directory; log paths above are relative to it.

set -euo pipefail

PROJ="${PROJ:-${SLURM_SUBMIT_DIR:-$PWD}}"
RUN_NAME="${RUN_NAME:+_${RUN_NAME}}"
ROOT="${PROJ}/output/reanalyze${RUN_NAME}"
REFS="${PROJ}/output/reference_scoring${RUN_NAME}"

python3 "${PROJ}/reproduce_scripts/compile_flagged_results.py" "${ROOT}" \
    --outdir "${PROJ}/output/compiled_flags_1000${RUN_NAME}" \
    --batches 001 002 003 004 005 006 007 008 009 010 011 013 014 015 016 \
    --accessions "${PROJ}/accession_lists/bacterial_1000_accessions.txt"

python3 "${PROJ}/reproduce_scripts/compile_flagged_results.py" "${ROOT}" \
    --outdir "${PROJ}/output/compiled_flags_phage${RUN_NAME}" \
    --batches 012 \
    --accessions "${PROJ}/accession_lists/phage_250_accessions.txt"

for d in compiled_flags_1000${RUN_NAME} compiled_flags_phage${RUN_NAME}; do
    cp -f "${ROOT}"/rules_used* "${ROOT}/code_commit.txt" "${PROJ}/output/${d}/"
done

python3 "${PROJ}/reproduce_scripts/score.py" "${REFS}" \
    --write-details "${REFS}/details.tsv" \
    --write-family-summary "${REFS}/family_summary.tsv" \
    --write-overall-summary "${REFS}/overall_summary.tsv"

echo
echo "=== 1,000-genome screen ==="
sed -n '/Per-family/,$p' "${PROJ}/output/compiled_flags_1000${RUN_NAME}/summary_stats.txt"
grep -E "unique flagged|multiple families" "${PROJ}/output/compiled_flags_1000${RUN_NAME}/summary_stats.txt"
echo
echo "=== phage set ==="
sed -n '/Per-family/,$p' "${PROJ}/output/compiled_flags_phage${RUN_NAME}/summary_stats.txt"

# The 637 of the 1,000 that sit in chunks 001-010.
python3 - "${PROJ}" "${RUN_NAME}" <<'EOF'
import csv, sys, collections
proj, run = sys.argv[1:]
new = set()
for b in ("011", "013", "014", "015", "016"):
    new |= {l.strip() for l in open(f"{proj}/accession_lists/fetch_chunks/fetch_{b}.txt") if l.strip()}
fam = collections.defaultdict(set)
anyf = set()
for r in csv.DictReader(open(f"{proj}/output/compiled_flags_1000{run}/all_flagged_files.tsv"), delimiter="\t"):
    if r["accession"] not in new:
        fam[r["family"]].add(r["accession"])
        anyf.add(r["accession"])
print("\n=== 637 genomes from chunks 001-010 (final1000's set) ===")
print({k: len(v) for k, v in sorted(fam.items())}, "any:", len(anyf))
EOF
