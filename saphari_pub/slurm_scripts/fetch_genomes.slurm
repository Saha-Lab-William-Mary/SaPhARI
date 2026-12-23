#!/bin/bash
#SBATCH --job-name=fetch_genomes
# Downloads genome FASTAs, one array task per chunk.
#   sbatch --array=11-16 slurm_scripts/fetch_genomes.slurm
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=06:00:00
#SBATCH --output=slurm_scripts/slurm_logs/%x.%A_%a.out
#SBATCH --error=slurm_scripts/slurm_logs/%x.%A_%a.err

# Submit from the saphari_pub directory; log paths above are relative to it.
# Pass NCBI_API_KEY=... to raise the rate limit from 3/s to 10/s.

set -euo pipefail

PROJ="${PROJ:-${SLURM_SUBMIT_DIR:-$PWD}}"

TASK="${SLURM_ARRAY_TASK_ID:?submit with --array}"
CHUNK=$(printf "%03d" "${TASK}")

# 011 and 013-016 are bacterial chunks; 012 is the phage set.
case "${TASK}" in
    11|13|14|15|16) LIST="${PROJ}/accession_lists/fetch_chunks/fetch_${CHUNK}.txt" ;;
    12) LIST="${PROJ}/accession_lists/phage_250_accessions.txt" ;;
    *)  echo "ERROR: no accession list defined for chunk ${TASK}"; exit 1 ;;
esac
OUT="${PROJ}/assembled_genomes/${CHUNK}"

echo "Chunk ${CHUNK} on $(hostname)"
echo "List:   ${LIST} ($(wc -l < "${LIST}") accessions)"
echo "Output: ${OUT}"

# Fail fast with a clear message if compute nodes have no route to NCBI.
if ! curl -s -m 20 -o /dev/null https://eutils.ncbi.nlm.nih.gov/entrez/eutils/einfo.fcgi; then
    echo "ERROR: $(hostname) cannot reach eutils.ncbi.nlm.nih.gov."
    exit 1
fi

KEY_ARGS=()
if [[ -n "${NCBI_API_KEY:-}" ]]; then
    KEY_ARGS=(--api-key "${NCBI_API_KEY}")
fi

# Resumable: a re-run retries only the failures.
python3 "${PROJ}/reproduce_scripts/fetch_genome_fastas.py" \
    --accessions "${LIST}" \
    --out-dir "${OUT}" \
    "${KEY_ARGS[@]}"

echo "FASTAs in ${OUT}: $(ls "${OUT}" | wc -l)"
