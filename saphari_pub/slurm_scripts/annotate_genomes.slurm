#!/bin/bash
#SBATCH --job-name=annotate_genomes
# Annotates one chunk of genomes per array task (Prodigal + DIAMOND).
#   sbatch --array=11-15 slurm_scripts/annotate_genomes.slurm
#SBATCH --cpus-per-task=64
#SBATCH --mem=128G
#SBATCH --time=2-00:00:00
#SBATCH --output=slurm_scripts/slurm_logs/%x.%A_%a.out
#SBATCH --error=slurm_scripts/slurm_logs/%x.%A_%a.err

# Submit from the saphari_pub directory; log paths above are relative to it and
# slurm_scripts/slurm_logs must exist before submitting. Pass PROJ=... to submit from
# anywhere else.

set -euo pipefail

PROJ="${PROJ:-${SLURM_SUBMIT_DIR:-$PWD}}"

[[ -d "${PROJ}/output" ]] || { echo "ERROR: submit from saphari_pub, or pass PROJ="; exit 1; }

REPO_ROOT="$(cd "${PROJ}/.." && pwd)"
IMG="${IMG:-${REPO_ROOT}/containers/saphari_0.2.0.sif}"

# The curated rule set. Override with FAMILIES_JSON=... sbatch ... to compare
# against another rule file without editing this file.
FAMILIES_JSON="${FAMILIES_JSON:-${REPO_ROOT}/src/saphari/data/Families.json}"

# DIAMOND reference database; pass DB=... to use a different one. Symlinks
# are resolved because the container binds the real directory.
DB="${DB:-${REPO_ROOT}/SaPhARI_11_18_25.dmnd}"
[[ -f "${DB}" ]] || { echo "ERROR: no DIAMOND database at ${DB}. Pass DB="; exit 1; }
DB_HOST="$(readlink -f "${DB}")"

# STAGE_DB=1 copies the ~150 GB database to node-local scratch first, since
# DIAMOND re-reads it for every genome. Needs --mem large enough to hold it
# (e.g. --mem=240G), as the page cache counts against the job.
if [[ "${STAGE_DB:-0}" == "1" ]]; then
    STAGE_ROOT="${STAGE_ROOT:-/local/scr/${USER}}"
    mkdir -p "${STAGE_ROOT}"
    STAGE_DIR="$(mktemp -d "${STAGE_ROOT}/saphari_db.XXXXXX")"
    trap 'rm -rf "${STAGE_DIR}"' EXIT
    echo "Staging DB to ${STAGE_DIR} on $(hostname) ..."
    SECONDS=0
    cp "${DB_HOST}" "${STAGE_DIR}/"
    echo "Staged in ${SECONDS}s"
    DB_HOST="${STAGE_DIR}/$(basename "${DB_HOST}")"
fi
DB_DIR="$(dirname "${DB_HOST}")"
DB_CONT="/db/$(basename "${DB_HOST}")"

DATA_HOST_ROOT="${PROJ}/assembled_genomes"
DATA_CONT_ROOT="/work/assembled_genomes"
OUT_ROOT="${PROJ}/output/annotations"

TASK="${SLURM_ARRAY_TASK_ID:?submit with --array}"
CHUNK=$(printf "%03d" "${TASK}")
DATA_HOST="${DATA_HOST_ROOT}/${CHUNK}"
DATA_CONT="${DATA_CONT_ROOT}/${CHUNK}"
OUT="${OUT_ROOT}/${CHUNK}"

mkdir -p "${PROJ}/slurm_scripts/slurm_logs"
mkdir -p "${OUT}/work" "${OUT}/.nextflow/plugins" "${OUT}/tmp"

echo "Running array task ${TASK} on chunk ${CHUNK}"
echo "Project: ${PROJ}"
echo "Input:   ${DATA_HOST}"
echo "Output:  ${OUT}"
echo "Image:   ${IMG}"
echo "DB:      ${DB_HOST}"

for f in "${IMG}" "${FAMILIES_JSON}" "${DB_HOST}"; do
    [[ -f "${f}" ]] || { echo "ERROR: not found: ${f}"; exit 1; }
done
[[ -d "${DATA_HOST}" ]] || { echo "ERROR: not found: ${DATA_HOST}"; exit 1; }

# PROJ is bound to /work and the repository to /repo.
case "${FAMILIES_JSON}" in
    "${PROJ}"/*)      FAMILIES_CONT="/work/${FAMILIES_JSON#"${PROJ}"/}" ;;
    "${REPO_ROOT}"/*) FAMILIES_CONT="/repo/${FAMILIES_JSON#"${REPO_ROOT}"/}" ;;
    *) echo "ERROR: rule file must live under ${PROJ} or ${REPO_ROOT}"; exit 1 ;;
esac
echo "Rule file: ${FAMILIES_JSON}"
echo "        -> ${FAMILIES_CONT} (in container)"

export SINGULARITYENV_NXF_HOME=/out
export SINGULARITYENV_NXF_ASSETS=/out/.nextflow/assets
export SINGULARITYENV_NXF_TEMP=/out/tmp
export SINGULARITYENV_TMPDIR=/out/tmp

singularity exec --home "${OUT}" \
  -B "${PROJ}":/work \
  -B "${REPO_ROOT}":/repo \
  -B "${OUT}":/out \
  -B "${DB_DIR}":/db \
  "${IMG}" \
  saphari \
    --workflow m_n_t_a \
    --data_dir "${DATA_CONT}" \
    --db "${DB_CONT}" \
    --out_dir /out \
    --cpus "${SLURM_CPUS_PER_TASK}" \
    --memory "128 GB" \
    --families_file "${FAMILIES_CONT}"
