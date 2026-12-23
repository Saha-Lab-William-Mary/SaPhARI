#!/bin/bash
#SBATCH --job-name=build_release_tree
# Assembles the release data archive from a finished run.
#   cd saphari_pub && sbatch slurm_scripts/build_release_tree.slurm
#
# REL_NAME=<name>  build output/<name>/ (default: release)
# CARRY=<dir>      an existing archive to take the pieces no script regenerates
#                  from: the taxonomy summaries, the SatelliteFinder
#                  comparison, the window sweep, the flagged-protein package
#                  and the phage taxonomy tables.
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=slurm_scripts/slurm_logs/%x.%j.out
#SBATCH --error=slurm_scripts/slurm_logs/%x.%j.err

set -euo pipefail

PROJ="${SLURM_SUBMIT_DIR:-$PWD}"
cd "${PROJ}"
O="${PROJ}/output"
REPO_ROOT="$(cd "${PROJ}/.." && pwd)"
IMG="${IMG:-${REPO_ROOT}/containers/saphari_0.2.0.sif}"
GEN="${PROJ}/reproduce_scripts/build_release_tables.py"
REL_NAME="${REL_NAME:-release}"
R="${O}/${REL_NAME}"
CARRY="${CARRY:-${O}/release}"
RULES="${REPO_ROOT}/src/saphari/data/Families.json"
TAX1="${PROJ}/accession_lists/taxonomy_1000.tsv"
TAXP="${PROJ}/accession_lists/taxonomy_phage_250.tsv"
L1000="${PROJ}/accession_lists/bacterial_1000_accessions.txt"
LPHG="${PROJ}/accession_lists/phage_250_accessions.txt"

for f in "${RULES}" "${GEN}" "${TAX1}" "${TAXP}" "${L1000}" "${LPHG}"; do
    [[ -f "${f}" ]] || { echo "ERROR: not found: ${f}"; exit 1; }
done
[[ -d "${O}/reanalyze" ]] || { echo "ERROR: no ${O}/reanalyze; run reanalyze.slurm first"; exit 1; }

B="${O}/compiled_flags_1000"
P="${O}/compiled_flags_phage"

# ---- 1. compile the flag tables -------------------------------------------
echo "=== 1. compiling flag tables"
python3 -I "${GEN}" --results-root "${O}/reanalyze" --taxonomy "${TAX1}" \
    --accessions "${L1000}" --out-dir "${B}"
python3 -I "${GEN}" --mode phage --results-root "${O}/reanalyze/012" \
    --taxonomy "${TAXP}" --phage-metadata "${PROJ}/accession_lists/phage_250_lengths.tsv" \
    --accessions "${LPHG}" --out-dir "${P}"

# ---- 2. assemble the tree -------------------------------------------------
# CARRY usually is ${R}, so stage what it provides before the tree is wiped.
[[ -d "${CARRY}" ]] || { echo "ERROR: CARRY=${CARRY} not found"; exit 1; }
STAGE=$(mktemp -d); trap 'rm -rf "${STAGE}"' EXIT
for item in 04_taxonomy 05_validation_satellitefinder 08_sensitivity \
            03_phage_set/phage_250_taxid_lineage.tsv \
            03_phage_set/phage_250_genome_type_assigned.tsv README.md; do
    if [[ -e "${CARRY}/${item}" ]]; then
        mkdir -p "$(dirname "${STAGE}/${item}")"
        cp -r "${CARRY}/${item}" "${STAGE}/${item}"
    else
        echo "WARNING: not in CARRY, will be absent: ${item}"
    fi
done

echo
echo "=== 2. assembling ${R}"
rm -rf "${R}"
mkdir -p "${R}"/{00_provenance,01_reference_scoring,02_screen_1000,03_phage_set}

cp "${RULES}" "${R}/00_provenance/Families.json"
md5sum "${RULES}"    | awk '{print $1}' > "${R}/00_provenance/Families.json.md5"
sha256sum "${RULES}" | awk '{print $1}' > "${R}/00_provenance/Families.json.sha256"
grep '__version__' "${REPO_ROOT}/src/saphari/__init__.py" > "${R}/00_provenance/software_version.txt"
cp "${REPO_ROOT}/containers/package_manifest.txt" "${R}/00_provenance/" 2>/dev/null || true

cp "${O}/reference_scoring"/{details.tsv,family_summary.tsv,overall_summary.tsv} \
   "${R}/01_reference_scoring/"
for fam in CFPICI EPIP MFMR P4 PHANIE PICI; do
    cp -r "${O}/reference_scoring/out_${fam}" "${R}/01_reference_scoring/"
done
# Reference recovery, scored inside the image so the saphari package is importable.
singularity exec -B "${REPO_ROOT}":/repo "${IMG}" python3 -I \
    /repo/saphari_pub/reproduce_scripts/score_rules_on_references.py \
    --families-json /repo/src/saphari/data/Families.json \
    --annotated-root /repo/saphari_pub/annotated \
    > "${R}/01_reference_scoring/recovery_table_one_vs_rest.txt"

# Hits sit under family folders, one TSV per genome; compiled_flags/ records
# every genome searched, including those with no hit.
for pair in "${B}:02_screen_1000" "${P}:03_phage_set"; do
    src="${pair%%:*}"; dst="${R}/${pair##*:}"
    mkdir -p "${dst}/compiled_flags"
    cp -r "${src}/saphari_results" "${dst}/saphari_results"
    cp "${src}"/*.tsv "${src}"/*.txt "${dst}/compiled_flags/"
    [[ -d "${src}/family_lists" ]] && cp -r "${src}/family_lists" "${dst}/compiled_flags/"
done
cp "${L1000}" "${R}/02_screen_1000/"
cp "${LPHG}" "${R}/03_phage_set/"

# One table per family, each row carrying its accession and chunk.
python3 -I - "${O}/reanalyze" "${R}" "${L1000}" "${LPHG}" <<'EOF'
import csv, os, sys
root, rel, l1000, lphg = sys.argv[1:]
FAMILIES = ["CFPICI", "EPIP", "MFMR", "P4", "PHANIE", "PICI"]


def accessions(path):
    with open(path) as fh:
        return {ln.strip() for ln in fh if ln.strip()}
for dst, keep, wanted in (("02_screen_1000", lambda c: c != "012", accessions(l1000)),
                          ("03_phage_set",   lambda c: c == "012", accessions(lphg))):
    out = os.path.join(rel, dst, "per_family_combined")
    os.makedirs(out, exist_ok=True)
    rows, counts, seen, dropped = {}, {}, {}, []
    for chunk in sorted(os.listdir(root)):
        base = os.path.join(root, chunk, "RESULTS")
        if not keep(chunk) or not os.path.isdir(base):
            continue
        for fam in sorted(os.listdir(base)):
            for name in sorted(os.listdir(os.path.join(base, fam))):
                with open(os.path.join(base, fam, name), newline="") as fh:
                    r = list(csv.reader(fh, delimiter="\t"))
                if len(r) < 2:
                    continue
                acc = name.split(f"_{fam}_output.tsv")[0]
                if acc not in wanted:
                    continue
                if (fam, acc) in seen:
                    dropped.append([fam, acc, chunk, seen[(fam, acc)]])
                    continue
                seen[(fam, acc)] = chunk
                rows.setdefault(fam, (r[0], []))[1].extend([acc, chunk] + x for x in r[1:])
                counts[fam] = counts.get(fam, 0) + 1
    with open(os.path.join(out, "per_family_counts.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["family", "files"])
        for fam in FAMILIES:
            w.writerow([fam, counts.get(fam, 0)])
    with open(os.path.join(out, "duplicates_dropped.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["family", "accession", "chunk_dropped", "chunk_kept"])
        w.writerows(dropped)
    for fam, (header, body) in rows.items():
        with open(os.path.join(out, f"{fam}_all_hits.tsv"), "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["accession", "chunk"] + header)
            w.writerows(body)
EOF

cp -r "${O}/region_neighbourhoods" "${R}/09_region_neighbourhoods"

# A header-only TSV means the rule fired on nothing. details.tsv and
# compiled_flags/ already record every pair searched, so drop them.
find "${R}" -name '*_output.tsv' -exec sh -c '[ "$(wc -l < "$1")" -le 1 ] && rm -f "$1"' _ {} \;
find "${R}" -type d -empty -delete

# ---- 3. carry over what no script regenerates -----------------------------
echo
echo "=== 3. carrying over from ${CARRY}"
for item in 04_taxonomy 05_validation_satellitefinder 08_sensitivity \
            03_phage_set/phage_250_taxid_lineage.tsv \
            03_phage_set/phage_250_genome_type_assigned.tsv README.md; do
    if [[ -e "${STAGE}/${item}" ]]; then
        mkdir -p "$(dirname "${R}/${item}")"
        cp -r "${STAGE}/${item}" "${R}/${item}"
        echo "    ${item}"
    fi
done

# Recorded paths would otherwise carry the build machine's layout.
grep -rl "${PROJ}\|${REPO_ROOT}" "${R}" 2>/dev/null | while read -r f; do
    sed -i "s#${O}/#<output>/#g; s#${PROJ}/#<saphari_pub>/#g; s#${REPO_ROOT}/#<repo>/#g" "${f}"
done

# ---- 4. report ------------------------------------------------------------
echo
echo "=== 4. ${R}"
for d in "${R}"/*/; do
    printf "    %-34s %5d files\n" "$(basename "${d}")/" "$(find "${d}" -type f | wc -l)"
done
echo "    total: $(du -sh "${R}" | cut -f1), $(find "${R}" -type f | wc -l) files"
for fam in CFPICI EPIP P4 PICI; do
    n=$(ls "${R}/02_screen_1000/saphari_results/${fam}" 2>/dev/null | wc -l)
    [[ "${n}" -gt 0 ]] && echo "    ${fam}: ${n} genomes with a hit"
done
