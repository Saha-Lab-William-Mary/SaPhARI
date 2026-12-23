#!/bin/bash
#SBATCH --job-name=reanalyze
# Re-runs the family search over annotated TSVs, without Prodigal or DIAMOND.
#   sbatch --array=1-16,101-106 slurm_scripts/reanalyze.slurm
#
# Array tasks:
#   1-16    genome chunks under output/annotations/ (012 = the phage set)
#   101-106 the curated reference families under annotated/, for score.py
#
# FAMILIES_JSON=<path>  rule file (must live under the project directory)
# RUN_NAME=<name>       output suffix: output/reanalyze<name>/ and
#                       output/reference_scoring<name>/, for a trial rule file
# USE_REPO_SRC=1        import src/ instead of the package inside the image,
#                       for an image that predates a code change. With it unset
#                       the image's own package must carry the fix.
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=slurm_scripts/slurm_logs/%x.%A_%a.out
#SBATCH --error=slurm_scripts/slurm_logs/%x.%A_%a.err

set -euo pipefail

PROJ="${PROJ:-${SLURM_SUBMIT_DIR:-$PWD}}"
REPO_ROOT="$(cd "${PROJ}/.." && pwd)"
IMG="${IMG:-${REPO_ROOT}/containers/saphari_0.2.0.sif}"
FAMILIES_JSON="${FAMILIES_JSON:-${PROJ}/src/saphari/data/Families.json}"
[[ -f "${FAMILIES_JSON}" ]] || FAMILIES_JSON="${REPO_ROOT}/src/saphari/data/Families.json"
RUN_NAME="${RUN_NAME:+_${RUN_NAME}}"
USE_REPO_SRC="${USE_REPO_SRC:-0}"

for f in "${IMG}" "${FAMILIES_JSON}"; do
    [[ -f "${f}" ]] || { echo "ERROR: not found: ${f}"; exit 1; }
done

TASK="${SLURM_ARRAY_TASK_ID:?submit with --array}"
FAMS=(CFPICI EPIP MFMR P4 PHANIE PICI)
if (( TASK >= 1 && TASK <= 16 )); then
    CHUNK=$(printf "%03d" "${TASK}")
    IN_CONT="/work/output/annotations/${CHUNK}/annotated"
    OUT="${PROJ}/output/reanalyze${RUN_NAME}/${CHUNK}"
elif (( TASK >= 101 && TASK <= 106 )); then
    FAM="${FAMS[$((TASK - 101))]}"
    IN_CONT="/work/annotated/${FAM}/annotated"
    OUT="${PROJ}/output/reference_scoring${RUN_NAME}/out_${FAM}"
else
    echo "ERROR: array index ${TASK} is not 1-16 or 101-106"; exit 1
fi
[[ -d "${PROJ}/${IN_CONT#/work/}" ]] || { echo "ERROR: no input at ${PROJ}/${IN_CONT#/work/}"; exit 1; }

rm -rf "${OUT}"; mkdir -p "${OUT}"

# The rule file is read inside the container, so it has to be under PROJ.
case "${FAMILIES_JSON}" in
    "${PROJ}"/*)      FAMILIES_CONT="/work/${FAMILIES_JSON#"${PROJ}"/}" ;;
    "${REPO_ROOT}"/*) FAMILIES_CONT="/repo/${FAMILIES_JSON#"${REPO_ROOT}"/}" ;;
    *) echo "ERROR: rule file must live under ${PROJ} or ${REPO_ROOT}"; exit 1 ;;
esac

SING=(singularity exec --home "${OUT}"
      -B "${PROJ}":/work -B "${REPO_ROOT}":/repo -B "${OUT}":/out)
if [[ "${USE_REPO_SRC}" == "1" ]]; then
    SING+=(--env PYTHONPATH=/repo/src)
fi
SING+=("${IMG}")

# Record which code ran: the two versions are not comparable.
"${SING[@]}" python3 - <<'EOF' > "${OUT}/code_provenance.txt"
import saphari, saphari.cli as cli
print("saphari package:", saphari.__file__)
print("synonym grouping:", "_group_proteins" if hasattr(cli, "_group_proteins") else "_flatten_proteins (pre-fix)")
EOF
cat "${OUT}/code_provenance.txt"
# Assert the code that ran is the code that was asked for, in both directions:
# a stray PYTHONPATH is as damaging as a stale image.
if [[ "${USE_REPO_SRC}" == "1" ]]; then
    grep -q "^saphari package: /repo/src/" "${OUT}/code_provenance.txt" \
        || { echo "ERROR: USE_REPO_SRC=1 but the image's own package was imported"; exit 1; }
else
    grep -q "^saphari package: /repo/src/" "${OUT}/code_provenance.txt" \
        && { echo "ERROR: the repo's src/ was imported; unset PYTHONPATH"; exit 1; }
    grep -q "^synonym grouping: _group_proteins" "${OUT}/code_provenance.txt" \
        || { echo "ERROR: image predates the synonym-grouping fix; rebuild it"; exit 1; }
fi

"${SING[@]}" python3 -m saphari --reanalyze \
    --data_dir "${IN_CONT}" --out_dir /out --families_file "${FAMILIES_CONT}"

cp "${FAMILIES_JSON}" "${OUT}/rules_used.json"
md5sum "${FAMILIES_JSON}" > "${OUT}/rules_used.md5"
echo "done: ${OUT}"
