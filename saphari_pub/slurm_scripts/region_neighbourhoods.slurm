#!/bin/bash
#SBATCH --job-name=region_neighbourhoods
# Reports the genes in each flagged region and in the flanking sequence.
#   cd saphari_pub && sbatch slurm_scripts/region_neighbourhoods.slurm
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=slurm_scripts/slurm_logs/%x.%j.out
#SBATCH --error=slurm_scripts/slurm_logs/%x.%j.err

set -euo pipefail

PROJ="${SLURM_SUBMIT_DIR:-$PWD}"
O="${PROJ}/output"
SRC="${O}/reanalyze"
OUT="${O}/region_neighbourhoods"
ANN="${O}/annotations"
BAC_LIST="${PROJ}/accession_lists/bacterial_1000_accessions.txt"
PHG_LIST="${PROJ}/accession_lists/phage_250_accessions.txt"

rm -rf "${OUT}"; mkdir -p "${OUT}"/{bacteria_1000,phages_250}

# The script wants a root laid out <root>/<chunk>/RESULTS/<FAMILY>/, so give it
# one root per set via symlinks rather than mixing bacteria and phages.
ROOTS="${OUT}/.roots"
mkdir -p "${ROOTS}/bacteria" "${ROOTS}/phage"
for c in 001 002 003 004 005 006 007 008 009 010 011 013 014 015 016; do
    [[ -d "${SRC}/${c}" ]] && ln -sfn "${SRC}/${c}" "${ROOTS}/bacteria/${c}"
done
[[ -d "${SRC}/012" ]] && ln -sfn "${SRC}/012" "${ROOTS}/phage/012"

run_set () {   # $1=root  $2=outdir  $3=accession list
    python3 "${PROJ}/reproduce_scripts/extract_region_neighbourhoods.py" \
        --results "$1" \
        --annotations "${ANN}" \
        --out-dir "$2" \
        --flank-bp 5000 \
        --per-accession-dir "$2/per_accession"

    # keep only study-set accessions
    awk 'NF{print $1}' "$3" | sort -u > "$2/.keep"
    for t in region_neighbourhood_proteins.tsv region_neighbourhood_summary.tsv; do
        [[ -f "$2/$t" ]] || continue
        python3 - "$2/$t" "$2/.keep" <<'EOF'
import csv, sys
path, keep = sys.argv[1], sys.argv[2]
want = {l.strip() for l in open(keep) if l.strip()}
rows = list(csv.DictReader(open(path), delimiter="\t"))
kept = [r for r in rows if r.get("accession") in want]
with open(path, "w", newline="") as fh:
    w = csv.DictWriter(fh, rows[0].keys(), delimiter="\t")
    w.writeheader(); w.writerows(kept)
print(f"  {path.split('/')[-1]}: kept {len(kept)} of {len(rows)} rows")
EOF
    done
    if [[ -d "$2/per_accession" ]]; then
        find "$2/per_accession" -maxdepth 1 -name "*.tsv" | while read -r p; do
            acc="${p##*/}"; acc="${acc%.tsv}"
            if ! grep -qxF "${acc}" "$2/.keep"; then rm -f "${p}"; fi
        done
    fi
    rm -f "$2/.keep"
    echo "  per_accession files: $(ls "$2/per_accession" 2>/dev/null | wc -l)"
}

echo "=== bacteria (1,000)"; run_set "${ROOTS}/bacteria" "${OUT}/bacteria_1000" "${BAC_LIST}"
echo "=== phages (250)";    run_set "${ROOTS}/phage"    "${OUT}/phages_250"    "${PHG_LIST}"

rm -rf "${ROOTS}"

echo "=== done"
du -sh "${OUT}"
head -1 "${OUT}/bacteria_1000/region_neighbourhood_proteins.tsv" | tr '\t' ' '
wc -l "${OUT}"/*/region_neighbourhood_*.tsv
