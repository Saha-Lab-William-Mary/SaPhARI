# SaPhARI Study Workflow

This directory documents how the rules in `src/saphari/data/Families.json` were derived, validated, and applied in the SaPhARI manuscript. The tool itself is documented in the repository root `README.md`; this directory is the study built around it.

## Layout

| Path | Contents |
|---|---|
| `annotated_satellites.zip` | The 139 curated reference elements, annotated. Input to rule derivation and to Table 2. |
| `accession_lists/` | Screened accession lists and the reference elements (Supplementary Tables S1, S4, S5). `phage_250_lengths.tsv` gives each phage's length; `fetch_chunks/` records how the 363 genomes added after the first fetch were split across array tasks. |
| `reproduce_scripts/` | Portable scripts that regenerate the paper's tables from retained outputs. |
| `slurm_scripts/` | The cluster jobs used to run those scripts at W&M, included as worked examples. |

Generated results are not tracked. They are published as the supplementary data archive, which `slurm_scripts/build_release_tree.slurm` assembles.

## Running the Scripts

Several scripts import the `saphari` package, so install it from the clone first:

```bash
pip install .
```

Setting `PYTHONPATH=$PWD/src` works too, but only where pandas and biopython are already available, as they are inside the container image. Do not add `python -I`: isolated mode implies `-E`, which ignores `PYTHONPATH`, so the import resolves against an installed copy instead.

### Regenerating Table 2

Table 2 regenerates from tracked files alone:

```bash
unzip saphari_pub/annotated_satellites.zip -d .
PYTHONPATH=src python3 saphari_pub/reproduce_scripts/score_rules_on_references.py \
    --families-json src/saphari/data/Families.json \
    --annotated-root annotated
```

Expect TP 127, FP 1, and FN 12 over the 139 reference elements: recall 0.914, precision 0.992, F1 0.951.

## Workflow

1.  **Reference annotation:** The 139 curated elements, whose nucleotide sequences were taken from the satellite database compiled for the William & Mary 2024 iGEM wiki, were annotated with the SaPhARI `m_n_t_a` workflow (Prodigal `-p meta` → DIAMOND). Those annotation TSVs are `annotated_satellites.zip`, and every later step reads them.

2.  **Rule derivation:** `slurm_scripts/derive_rules.slurm` runs `reproduce_scripts/extract_clusters.py`, which infers candidate family rules by beam search over the annotated reference set, writing marker sets and diagnostics (`family_rules_best.tsv`, `cluster_backmap.tsv`, `pairwise_confusion.tsv`). Candidates were reviewed against the primary literature, and `reproduce_scripts/clean_curated_families.py` turns a hand-curated rule file into one SaPhARI can match without altering its rules.

3.  **Reference recovery:** `slurm_scripts/reanalyze.slurm` (array 101–106) rescores the reference elements against the finalized rule file, and `reproduce_scripts/score.py` scores that run tree for Table 2: 139 elements × 6 family rules = 834 output files, with false positives tabulated in both directions. `reproduce_scripts/score_rules_on_references.py` reaches the same numbers by a different route — it applies a rule file to the annotated elements in process, so it needs no prior run and regenerates Table 2 from tracked files alone, and its `--sweep` option reports the recall/false-positive trade-off across values of `minnumber`, which is how the thresholds were chosen.

4.  **Genome screen:** `slurm_scripts/fetch_genomes.slurm` downloads the genomes with `reproduce_scripts/fetch_genome_fastas.py`, `slurm_scripts/annotate_genomes.slurm` annotates the 1,000 bacterial and 250 phage genomes, and `slurm_scripts/reanalyze.slurm` (array 1–16) applies a rule file to those annotations without repeating Prodigal or DIAMOND. `slurm_scripts/compile_flags.slurm` runs `reproduce_scripts/compile_flagged_results.py` to compile the flagged calls into accession and family tables.

5.  **Region tables:** `reproduce_scripts/build_release_tables.py` builds the per-region `hits_table.tsv` and the flat per-family collection. `slurm_scripts/region_neighbourhoods.slurm` runs `reproduce_scripts/extract_region_neighbourhoods.py`, which reports the genes inside each region and in the flanking sequence either side.

6.  **Taxonomy:** `reproduce_scripts/classify_accessions.py` resolves NCBI lineages for the screened accessions, giving Tables 3 and 4.

7.  **Comparison with SatelliteFinder:** `reproduce_scripts/compare_satellitefinder.py` scores locus-level agreement between the two tools over the 1,000 bacterial genomes, for the three families both of them model (cfPICI, PICI, P4).

## Database Snapshot

Annotation used `SaPhARI_11_18_25.dmnd`, a DIAMOND-formatted snapshot of the RefSeq archaeal, bacterial, and viral protein sets dated **18 November 2025**. The database is not in the repository; rebuild it with `diamond makedb` from that RefSeq release.

## Reproducibility

`reproduce_scripts/` is portable Python and should run anywhere the retained outputs are available. `slurm_scripts/` encodes W&M cluster specifics such as resource requests, directory layout, and container paths, and is included to document how the study was run rather than as a dependency.

Genome FASTAs, DIAMOND and BLAST databases, and runtime directories are excluded. They are large and regenerable from the accession lists, the rule file, and the recorded database snapshot.
