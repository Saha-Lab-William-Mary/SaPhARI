# SaPhARI — Satellite Phage Algorithmic Recognition and Interpretation

**SaPhARI** (Satellite Phage Algorithmic Recognition and Interpretation) is a flexible bioinformatics tool for identifying satellite phages in bacterial and phage genomes. Rather than relying solely on sequence conservation, SaPhARI detects co-localized clusters of hallmark genes based on annotated function and positional context.

The pipeline begins with ORF prediction, followed by functional annotation from a fast homology search using DIAMOND or BLASTn. Annotated proteins are passed through a rule-based filter where users can define required, synonym, and forbidden proteins, along with a maximum cluster span, a minimum marker count, and optional distance constraints between named protein pairs. These customizable rules enable both targeted searches and exploratory discovery of novel or lineage-specific satellite families, even when involving hypothetical proteins.

SaPhARI produces easily-readable TSV reports and is distributed as a fully containerized package (Docker/Apptainer/Singularity) for reproducibility across local, cloud, and HPC environments.

> Developed for the 2024 William & Mary iGEM Team, SaPhARI was nominated for **Best Software Tool** at the iGEM Grand Jamboree.  
> Project page: [https://2024.igem.wiki/william-and-mary/software](https://2024.igem.wiki/william-and-mary/software)

> **Reproducing the manuscript.** The study workflow — rule derivation,
> reference recovery, the 1,000-genome screen and the supplementary data
> archive — is documented in [`saphari_pub/README.md`](saphari_pub/README.md).

## Installation

SaPhARI can be installed in multiple ways depending on your environment:

1.  **Docker (recommended):** Build the container image using the included `Dockerfile`.
    
2.  **Apptainer/Singularity:** Convert the Docker image to an `.sif` file for HPC clusters.
    
3.  **Conda environment:** Use the provided `environment.linux.yml` file to create a conda environment with all dependencies. Note that it pins different tool versions from the published container; use the container to reproduce the manuscript.
    
4.  **Source install (developers):** Clone the repository and install with pip (`pip install -e .`).
    

### Example (Docker)

```bash
git clone https://github.com/Saha-Lab-William-Mary/SaPhARI.git
cd SaPhARI
docker build -t saphari:0.2.0 -f containers/Dockerfile .
```

### Example (Conda)

```bash
git clone https://github.com/Saha-Lab-William-Mary/SaPhARI.git
cd SaPhARI
conda env create -f environment.linux.yml
conda activate saphari
saphari --help
```

## Quick Start

```bash
# Run an example
mkdir -p out

docker run --rm \
  -u $(id -u):$(id -g) \
  -v "$PWD":/work -v "$PWD/out":/out -w /work \
  saphari:0.2.0 \
  saphari --workflow n_t_a \
    --data_dir <your-genomes-dir> \
    --db <your-diamond-db>.dmnd \
    --families_file src/saphari/data/Families.json \
    --out_dir /out/run1 \
    --cpus 4 --memory "4 GB"

```

## Key Features

-   **Annotation + Family Search:** ORF prediction → DIAMOND/BLASTn → rule-based family classification.
    
-   **Flexible Rules:** Required, forbidden, and synonym proteins; max intergenic distances; cluster span; minimum match count across proteins.
    
-   **Multiple Modes:** Full pipeline (annotation+search) or reuse existing CDS/TSVs for reanalysis.
    
-   **Containerized & Reproducible:** Identical runs on laptops, servers, or HPC.
    
-   **HPC-Ready:** Scales via Nextflow.
    

## CLI Usage

```text
usage: saphari [-h] [--code_dir CODE_DIR]
               [--workflow {n_t_a,m_n_t_a,a_t_a,n_b_a,m_n_b_a}] [--CDS]
               [--reanalyze] [--db DB] [--ndb NDB]
               [--families_file FAMILIES_FILE] [--search SEARCH [SEARCH ...]]
               [--output_type {pfpf,pf}] --data_dir DATA_DIR --out_dir OUT_DIR
               [--dim_e DIM_E] [--dim_m DIM_M] [--dim_c DIM_C] [--dim_p DIM_P]
               [--nb_e NB_E] [--nb_m NB_M] [--nb_c NB_C] [--nb_p NB_P]
               [--cpus CPUS] [--memory MEMORY] [--profile PROFILE]
               [--container CONTAINER]

```


#### Annotation Pipeline
Options controlling the initial annotation step and database selection.
- `--workflow` (`-w`): Selects the Nextflow workflow to execute (`n_t_a`, `m_n_t_a`, `a_t_a`, `n_b_a`, `m_n_b_a`). Required unless `--CDS` or `--reanalyze` is specified.  
- `--CDS`: Skips annotation and treats input files as GenBank CDS (protein sequences).  
- `--reanalyze`: Re-runs the family search using existing annotated TSV files without repeating annotation.  
- `--db` (`-d`): Path to DIAMOND protein database (`.dmnd`). Required for the annotation workflows; unused with `--CDS` or `--reanalyze`.
- `--ndb` (`-n`): Path to nucleotide BLAST database, used only for BLASTn-based workflows.  
- `--code_dir` (`-c`): Path to the SaPhARI source directory containing `annotation/main.nf`. Defaults to the installed package location; only needed when running from a source tree.


#### Family Search
Options defining which families to detect and the output structure.
- `--families_file` (`-F`): Path to a custom `Families.json`. If not provided, the packaged default is used.  
- `--search` (`-f`): One or more family names to restrict the search. Defaults to all families in the JSON file.  
- `--output_type` (`-t`): Output format:  
  - `pfpf`: per-file-per-family (default)  
  - `pf`: per-family aggregated across all files.


#### Input / Output
Options specifying input data location and output directory.
- `--data_dir` (`-i`): Required. Directory containing input genomes (FASTA/GenBank) or annotated TSVs if `--reanalyze` is used.  
- `--out_dir` (`-o`): Required. Output directory. The subdirectories shown under [Output Structure](#output-structure) are created inside it.


#### Annotation Tuning
Parameters for homology search sensitivity and thresholds.
- **DIAMOND:** `--dim_e` (default `0.0001`), `--dim_m` (`10`), `--dim_c` (`20`), `--dim_p` (`20`)  
- **BLASTn:** `--nb_e` (default `0.0001`), `--nb_m` (`5`), `--nb_c` (`20`), `--nb_p` (`20`)  

These correspond to e-value cutoff, maximum hits retained per query, minimum query coverage (%), and minimum percent identity. The DIAMOND defaults above are the settings used throughout the manuscript (`--id 20 --query-cover 20 -k 10 -e 0.0001`); values can be adjusted to balance sensitivity and specificity.

#### Runtime / Resources
Options controlling computational resources and execution environment.
- `--cpus`: Number of CPU cores allocated (default: 4).  
- `--memory`: Memory limit (default: `8 GB`).  
- `--profile`: Nextflow profile to use (default: `local`).  
- `--container`: Docker or Singularity/Apptainer container image to execute within (optional).



## Modes and Workflows

### Modes

-   **Default (full pipeline):** Annotates FASTA input then performs family search.
    
-   `--CDS`: Use GenBank CDS (AA). Skips annotation.
    
-   `--reanalyze`: Reuse annotated TSVs. Skips annotation.
    

### Workflows


Workflow   | Input Type          | Typical Length      | Method
-----------|---------------------|----------------------|------------------------------------------------------
n_t_a      | Nucleotide FASTA    | > 20 kb              | Prodigal ORFs → DIAMOND search (general use)
m_n_t_a    | Nucleotide FASTA    | 5–20 kb              | Prodigal `-p meta` (pre-trained gene models) → DIAMOND
a_t_a      | GenBank (with CDS)  | n/a                  | Extract CDS translations from GenBank → DIAMOND (skips ORF prediction)
n_b_a      | Nucleotide FASTA    | > 20 kb              | Direct BLASTn search (useful for high identity at nucleotide level)
m_n_b_a    | Nucleotide FASTA    | 5–20 kb              | Prodigal `-p meta` → BLASTn

The length column is guidance: Prodigal trains its own gene model on the input
in normal mode, which needs a long enough sequence, while `-p meta` uses
pre-trained models and so suits short ones. The manuscript used `m_n_t_a` for
every input, whole bacterial genomes included, so that gene calling stayed
identical across the training and search sets.


## Families JSON Schema

The **Families JSON** file defines the rules that SaPhARI uses to detect specific satellite phage families. Each object corresponds to a family and specifies its required hallmark proteins, optional synonyms, and any disqualifying conditions.

| Field             | Type                                | Meaning                                                                 |
|-------------------|--------------------------------------|-------------------------------------------------------------------------|
| `title`           | string                              | Family name                                                             |
| `proteins`        | list[string or list[string]]        | Markers to look for; a nested list is one synonym group, counting once |
| `length`          | int                                 | Co-occurrence window in bp, measured from the start of the first gene considered to the end of the last matched marker |
| `minnumber`       | int                                 | Minimum number of *distinct* markers a window must contain for the family to be called |
| `forbidden`       | list[string] (optional)             | Markers that disqualify a window, counted only at or after its start   |
| `specific_distances` | list[{pair, distance}] (optional) | Max distance between specific pairs; `pair` may contain synonym lists  |


**Example:**

```json
{
  "title": "EXAMPLE",
  "proteins": ["integrase", "primase", ["major head", "major capsid"]],
  "length": 15000,
  "minnumber": 3,
  "forbidden": ["PhoQ"],
  "specific_distances": [
    {"pair": ["integrase", "icd-like"], "distance": 5000}
  ]
}

```

This illustrates the fields only. The six family rules used in the manuscript
are in [`src/saphari/data/Families.json`](src/saphari/data/Families.json); they
carry many more markers, and none of them sets `specific_distances`.
## Database Considerations  

The satellite phage families (**PICI**, **CFPICI**, **EPIP**, **P4**, **MFMR**, and **PHANIE**) defined in `Families.json` require a database that actually contains these proteins.  

### Recommended Databases  
- **RefSeq proteins (Bacteria, Archaea, Viruses)**: Deep coverage of microbial and viral proteins.  
- **Custom-augmented RefSeq**: RefSeq plus selected satellite phage proteins (e.g., PLE proteins) for better sensitivity.  

Large protein databases can exceed **100–400 GB** once indexed with DIAMOND. Make sure your system has sufficient storage and memory before running searches.  

### Build a Custom Database  
```bash
diamond makedb --in protein_fasta.faa --db db_name.dmnd --threads num_of_threads
````

* `protein_fasta.faa` → multi-FASTA of amino acid sequences
* `db_name.dmnd` → name of the output database
* `num_of_threads` → CPUs to allocate during indexing

See the [DIAMOND documentation](https://github.com/bbuchfink/diamond) for more options.

## Output Structure
SaPhARI creates a structured output directory. This ensures that intermediate files (annotation, BLAST results, etc.) are separated from the final per-family reports.
```
<out_dir>/
├── amino_acid_orf/ 
├── nucleotide_orf/
├── cleaned_orfs/
├── genbanktofasta/
├── protein_DIAMOND_BLAST/
├── BLASTn/
├── annotated/
├── RESULTS/
│   └── <FAMILY>/
│       ├── <sample>_<FAMILY>_output.tsv
├── work/
├── .nextflow/
├── .nextflow.log

```

## Example Per-Family Output

A typical per-family TSV (here: `test_genome_PICI_output.tsv`) is written to:

```
<out_dir>/RESULTS/<FAMILY>/<sample>_<FAMILY>_output.tsv
```

Each row corresponds to an ORF (open reading frame) within the detected satellite region, annotated with positional and BLAST/DIAMOND information.


### Core Region Example

Below is an excerpt from the **Core** section of `PICI REGION 1 - test_genome`:

| Region | Section | ORF No. | ORF ID | Start | Stop | Strand | Protein ID | %ID | %Cov | Blast e-value | Protein Name | Is Core |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| PICI REGION 1 - test_genome | Core | 1308 | test_genome_1308 | 1377930 | 1379159 | 1 | WP_000085269.1 | 100.0 | 99.8 | 6.49e-308 | MULTISPECIES: site-specific recombinase [Enterobacteriaceae] | 1 |
| PICI REGION 1 - test_genome | Core | 1309 | test_genome_1309 | 1379766 | 1381052 | 1 | WP_327058574.1 | 55.9 | 80.2 | 3.09e-117 | host cell division inhibitor [Enterobacteriaceae] | 1 |
| PICI REGION 1 - test_genome | Core | 1310 | test_genome_1310 | 1381049 | 1381279 | 1 | WP_000076671.1 | 100.0 | 98.7 | 4.57e-51 | MULTISPECIES: hypothetical protein [Enterobacteriaceae] | 0 |
| PICI REGION 1 - test_genome | Core | 1314 | test_genome_1314 | 1381945 | 1382244 | 1 | WP_000770152.1 | 100.0 | 99.0 | 1.72e-70 | DUF4222 domain-containing protein [Escherichia coli] | 0 |
| PICI REGION 1 - test_genome | Core | 1315 | test_genome_1315 | 1382241 | 1383995 | 1 | WP_000761835.1 | 100.0 | 99.8 | 0.0 | phage/plasmid primase, replication protein | 1 |
| PICI REGION 1 - test_genome | Core | 1317 | test_genome_1317 | 1384538 | 1384948 | 1 | WP_000126698.1 | 100.0 | 99.3 | 2.27e-97 | MULTISPECIES: single-stranded DNA-binding protein [Enterobacteriaceae] | 0 |


### Understanding the Columns

- **Region**: Locus detected as a candidate satellite (e.g. *PICI REGION 1*).  

- **Section**: Subdivision of the locus for contextual interpretation:  
  - *Upstream* – genes flanking the family region  
  - *Core* – hallmark gene cluster that defines the family  
  - *Downstream* – genes flanking the family region  
  
- **ORF No.**: Identifier of the open reading frame from Prodigal.  
- **Start / Stop**: Genomic coordinates (bp).  
- **Strand**: `1` (forward) or `-1` (reverse), as emitted by Prodigal.  
- **ORF ID**: Full Prodigal ORF identifier, `<record>_<n>`. Names the contig or
  replicon the region was called on, which the coordinates alone do not.
- **Protein ID**: Best BLAST/DIAMOND hit accession.
- **Is Core**: `1` when the gene matched one of the family's hallmark proteins,
  i.e. a rule-defining protein from the families JSON, otherwise `0`. Earlier
  versions wrote the literal string `CORE` into **Protein ID** for these rows,
  which displaced the accession into the middle of **Protein Name**.  
- **%ID / %Cov**: Percent identity and coverage of the alignment.  
- **Blast e-value**: Statistical significance of the match. Lower is stronger.  
- **Protein Name**: Functional annotation of the top hit.  


## Example Runs

### Full Pipeline

```bash
saphari --workflow n_t_a --data_dir <your-genomes-dir> --db <your-diamond-db>.dmnd \
  --families_file src/saphari/data/Families.json --out_dir out/run1 --cpus 4

```

### Reanalysis

```bash
saphari --reanalyze --data_dir out/run1/annotated \
  --out_dir out/search_only --search PICI CFPICI --output_type pf

```

### CDS Mode

```bash
saphari --CDS --data_dir <your-genbank-dir> --out_dir out/cds_run

```

## Input Assumptions

Markers are matched as case-insensitive substrings of the whole annotation
line, so a marker also matches any longer description containing it.

Each input file is expected to hold **one record** — a single replicon or
contig. Gene coordinates restart at every record, so a window opened near the
end of one record does not close at the start of the next, and a region can be
reported that spans two records. Split multi-contig assemblies into one file
per contig before searching them.


## HPC Usage

### Singularity

```bash
export SINGULARITYENV_NXF_HOME=$PWD/out
singularity exec --home $PWD/out -B $PWD:/work -B $PWD/out:/out saphari.sif \
  saphari --workflow n_t_a --data_dir /work/<your-genomes-dir> \
    --db /work/<your-diamond-db>.dmnd --out_dir /out/run1

```

### SLURM

```bash
#!/bin/bash -l
#SBATCH --job-name=saphari
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=job.%j.out

module load singularity
export SINGULARITYENV_NXF_HOME=/out

singularity exec --home $PWD/out -B $PWD:/work -B $PWD/out:/out saphari.sif \
  saphari --workflow n_t_a --data_dir /work/<your-genomes-dir> \
    --db /work/<your-diamond-db>.dmnd --out_dir /out/run1 --cpus $SLURM_CPUS_PER_TASK

```


## Troubleshooting

-   **No input files found** → Check `--data_dir` and bind mounts.
    
-   **No TSVs produced** → Ensure annotation finished, or provide the right `--reanalyze` path.
    
-   **Permissions errors** → Add `-u $(id -u):$(id -g)` in Docker.
    
-   **Slow performance** → Increase `--cpus`/`--memory`; place DBs on SSD/local disk.
    

## Feedback & Issues

Please use the repository’s **Issues** page to report problems or suggest features.

## Contributing

We welcome contributions! Use GitHub Flow:

1.  **Fork** the repo, create a feature branch.
    
2.  Implement changes with clear commits.
    
3.  Open a **Pull Request** against `main` with details.
    
4.  We’ll review, provide feedback, and merge when ready.
    


## License

MIT License

## Authors and Acknowledgements

Rebecca Zheleznyak, Celia Schaefers, and Margaret Saha.
Department of Applied Science, William & Mary.

The initial software version was developed by Namit Nallapaneni as part of the
2024 William & Mary iGEM team. Thank you to Emma Holley, Eric Walter, Eric
Bradley, and all of our project sponsors for their advice in developing this tool.
