# long_reads_microbiome_identification

A pipeline for detecting genuine microbiome signals in low-biomass tissues using long-read sequencing (ONT/PacBio). Available in both **Nextflow** and **Snakemake** implementations.

**[Quick demo without databases](#quick-demo-on-a-laptop)** · [Full installation](#full-workflow-on-linux-hpc) · [Database sources and downloads](#reference-databases-and-downloads)

## Background

Microbial DNA detection in human tissues is often confounded by contamination. This pipeline implements a DNA fragment length-based metric to discriminate genuine microbial DNA (long fragments) from contaminant DNA (short fragments), as described in:

> Zhang et al. (2026). *Critical assessment of intratumor and low-biomass microbiome using long-read sequencing.* bioRxiv. https://www.biorxiv.org/content/10.64898/2026.02.02.703393v2

## Pipeline Overview

```
BAM (long-read, aligned to human reference)
  │
  ├── 1. Extract unmapped reads (two-round filtering: GRCh38 → T2T CHM13v2)
  │
  ├── 2a. KrakenUniq — primary microbial DB
  ├── 2b. KrakenUniq — supplemental viral+fungal DB (optional, use_suppl_db=true)
  │         └── merge primary + supplemental hits (primary DB has priority)
  │
  ├── 3. megaBLAST validation (parallelized by chunk)
  │
  ├── 4. ONT end-barcode/adapter evidence filter (configurable)
  │
  ├── 5. Fragment length normalization (host vs. microbial read lengths)
  │
  └── 6. Per-sample genus-level microbiome abundance
```

## How It Works

1. **Human read filtering** — Unmapped reads are extracted from the input BAM (hg38-aligned) using samtools, then re-aligned to the T2T CHM13v2 reference with minimap2. Reads remaining unmapped after both steps are retained as candidate non-human reads.
2. **Human read length distribution** — `samtools stats` is run on the original BAM to obtain the median human read length, used later for normalization.
3. **Taxonomic classification** — Candidate reads are classified with KrakenUniq against the primary MicrobialDB database. If `use_suppl_db=true`, a supplemental viral+fungal database is run in parallel and the results are merged (primary DB has priority; duplicate read IDs are deduplicated).
4. **BLAST validation** — KrakenUniq-classified microbial reads are aligned to NCBI nt using megaBLAST. Each target is scored by the summed bit score of its non-overlapping alignments to the read, which reflects both identity and alignment length, and the best hit is the target with the highest score. Targets tied at that score are equivalent: their taxids are passed to `taxonkit lca`, so the read is assigned to their lowest common ancestor, and a read tied across genera has no genus and is removed by the genus filter. Taxids listed in `resources/taxid_synonyms.tsv` (reference records deposited under a placeholder name for a strain of a named species) are replaced before scores are compared. Only reads whose best target covers >0.5 of the read are kept. Before this rule (up to commit 99b83fb, kept on branch `legacy-evalue-coverage`), the best hit was the target with the lowest E-value and then the largest merged coverage, with remaining ties broken by BLAST output order.
5. **ONT artifact filter** — Complete NB01–NB24 native-barcode constructs and common ONT adapter sequences are searched against both read orientations. Hits with E-value at most 10, alignment length of at least 12 bp, and identity of at least 90% are merged without double-counting; a call is removed when ONT technical sequence covers at least 40% of the full read. This single construct-dominance rule replaces the earlier adjusted-BLAST-coverage rule. Enable it only for ONT data with compatible, documented library chemistry; set `filter_ont_adapters=false` for Illumina, PacBio/HiFi, already adapter-trimmed data, or ONT data with unknown/incompatible chemistry.

   The bundled reference records the exact NB01–NB24 cores used by the GFM mock workflow, their complete LSK110/native-barcode constructs, and the Rapid, SQK-MAP006/short, and PCR adapter definitions from Porechop's adapter catalogue. Its SHA-256 is `2e512a246a28ebd30c5ca33644e6d9c2d56d7872af00ea73ef66e3384402e4c9`.
6. **Genus-level aggregation** — Microbial reads are grouped by genus (≥5 reads per genus required).
7. **Median(L)adj calculation** — The key metric:

   **Median(L)adj** = median microbial read length (per genus) / median human read length

   Genuine microbial DNA has long fragments; contaminant DNA is short. This ratio discriminates between them.

## Choosing a Workflow

| Feature | Nextflow | Snakemake |
|---|---|---|
| Language | Groovy/DSL2 | Python |
| Resumability | Built-in (`-resume`) | Built-in (`--rerun-incomplete`) |
| Container support | Native | Via `--use-singularity` |
| HPC executor | LSF / SLURM | LSF / SLURM |
| Parallelism | Automatic via channels | Checkpoint-based |

Use `snakemake/` or `nextflow/` for the bit-score workflow. The legacy
`snakemake_suppl_blast/` directory uses the earlier E-value and coverage rule.

## Installation

Choose the starting point that matches what you want to test.

| Starting point | What runs | External data required |
|---|---|---|
| [Quick demo](test/README.md) | Recalculate three summaries from supplied bacterial calls and a host read-length histogram | None |
| [Demo FASTA](test/data/demo) | Classify 25 reads and calculate summaries | KrakenUniq, BLAST nt and NCBI taxonomy |
| Host-aligned BAM | Run the full workflow, including a second host filter | Same as FASTA, plus a host minimap2 index |

The supplemental KrakenUniq database is enabled by default for classification.
Disable it if you only have the primary database.

### Quick demo on a laptop

Clone the repository and run the examples from its root.

```bash
git clone https://github.com/fanglab/long_reads_microbiome_identification.git
cd long_reads_microbiome_identification
```

The summary check only needs Python and pandas. If you already have them,
you can go straight to the [test instructions](test/README.md#check-the-summary-calculation-without-databases).

We tested this isolated environment on Apple Silicon with Python 3.10.22,
pandas 1.3.5 and NumPy 1.21.6.

```bash
conda create -n longread-demo --override-channels -c conda-forge python=3.10 pandas=1.3.5 numpy=1.21.6
conda activate longread-demo
```

Follow the [database-free check](test/README.md#check-the-summary-calculation-without-databases).
It compares three generated files with the bundled results. This test uses
precomputed calls and skips classification. Expect `All three summaries match`
and two genera with at least five reads each, *Alistipes* and *Bacteroides*.

### Full workflow on Linux HPC

Conda isolates the analysis dependencies from site-provided command-line tools.
For the software versions used in the study, use the [Linux x86-64 lock file](env/myenv.explicit.lock.txt).

```bash
conda create -n longread-microbiome --file env/myenv.explicit.lock.txt
conda activate longread-microbiome
```

The [environment YAML](nextflow/environment.yml) lists the main pinned packages.
Resolving it against current channels may fail. On Apple Silicon, the configured
channels did not provide KrakenUniq 1.0.4 for `osx-arm64`.

The lock file includes Nextflow 25.04.6 and Snakemake 7.24.0. Choose one
workflow engine. If you use the smaller YAML instead, install Nextflow
separately to run the Nextflow workflow. Supply samtools, minimap2, seqkit,
BLAST+ and TaxonKit on `PATH` through local installations or site modules.
You can set `PIPELINE_ENV_BIN` and `PIPELINE_TOOLS` to extra tool directories.

#### Full workflow software

| Tool | Study version or minimum | Availability |
|---|---|---|
| samtools | ≥1.18 | conda / module |
| minimap2 | ≥2.24 | conda / module |
| seqkit | ≥0.10.1 | conda / module |
| blastn (BLAST+) | ≥2.13.0 | conda / module |
| krakenuniq | 1.0.4 | conda |
| taxonkit | 0.14.1 | standalone binary (not in the conda env) |
| python | **3.7.12** | conda |
| pandas | **1.3.5** | conda |
| Nextflow | ≥22.10 | Linux lock file or [Nextflow](https://www.nextflow.io/) |
| Snakemake | 7.24.0 | conda |

For study reproduction, keep Python 3.7.12 and pandas 1.3.5 pinned. The
Apple Silicon check above covers only the three bundled summaries.

#### Optional Singularity profile

The [container recipe](nextflow/pipeline.def) is experimental. It does not pin
the study package versions. No image is bundled. If you build and validate
an image, use `-profile lsf,singularity --container_sif /path/to/pipeline.sif`
with Nextflow. All installation methods require separate reference data for
classification.

## Reference databases and downloads

**For new analyses, we recommend downloading the latest NCBI nt database.**
The study used the **2024-08-31** snapshot (179 volumes). For help obtaining
that snapshot for reproducibility, please contact the authors. Database
updates can change taxonomic assignments and downstream summaries. Record
the build dates of your databases and taxonomy files with each run.

The [quick demo](#quick-demo-on-a-laptop) needs **no external databases**.
For classification, check whether your site already hosts the following resources.

| Resource | Source and study version | Size on the study system |
|---|---|---:|
| Primary KrakenUniq index | [Langmead Lab public indexes](https://benlangmead.github.io/aws-indexes/k2#krakenuniq), **Microbial2023** (formerly MicrobialDB, 2023-08-08) | 544 GB |
| BLAST nt | [NCBI BLAST databases](https://blast.ncbi.nlm.nih.gov/doc/blast-help/downloadblastdata.html), 2024-08-31 | 534 GB |
| TaxonKit taxonomy | [NCBI taxonomy dump](https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz) | — |
| Supplemental KrakenUniq index | [NCBI RefSeq](https://www.ncbi.nlm.nih.gov/refseq/) viral and fungal assemblies, built with the [project script](db/build_supplemental_db_v2.sh) | 130 GB |
| Human reference for BAM input | [T2T-CHM13v2.0](https://github.com/marbl/CHM13), minimap2 index | 7.1 GB for the index, 28 GB for the reference directory |

### NCBI nt and taxonomy

For a new analysis, use the [BLAST+ downloader](https://www.ncbi.nlm.nih.gov/sites/books/NBK569850/?report=reader)
in a dedicated directory with sufficient space. The command retrieves the
current nt release. Replace `/data/blast/current` with a writable path.
Keep any older snapshot in a separate directory.

```bash
(
  set -e
  mkdir -p /data/blast/current
  cd /data/blast/current
  update_blastdb.pl --decompress nt
  blastdbcmd -db "$PWD/nt" -info
)
```

Use the database **prefix** ending in `/nt` for `PIPELINE_BLASTDB`.
Separately, extract the [taxonomy archive](https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz)
as described in the [TaxonKit setup guide](https://bioinf.shenwei.me/taxonkit/).
The taxonomy directory must contain `nodes.dmp`, `names.dmp`, `merged.dmp` and
`delnodes.dmp`.

### KrakenUniq indexes

In the [KrakenUniq section of the public catalog](https://benlangmead.github.io/aws-indexes/k2#krakenuniq),
find **Microbial2023** to match the study. Download both `database.kdb` and
the companion archive from that row. Extract the archive in the directory
containing `database.kdb`. The Kraken 2 indexes on the same page use a different format.

The supplemental index is enabled by default. See the [database notes](db/supplemental_database.md)
and [build script](db/build_supplemental_db_v2.sh) for its RefSeq sources.
The script requires `SUPDB` to point to an empty output directory and assumes
a Conda environment called `myenv`. Adapt the activation line to your site.
To use only the primary index, set `--use_suppl_db false` in Nextflow or
`use_suppl_db: false` in the Snakemake configuration.

### Host reference and hardware

For human BAM input, obtain [T2T-CHM13v2.0](https://github.com/marbl/CHM13)
and prepare a minimap2 `.mmi` index for the second host filter. Nextflow's
FASTA resume mode skips this step and uses the supplied host length statistics.

The study installation used about **1.2 TB** of references. Current sizes may
differ. The Nextflow and LSF configurations request **180 GB RAM** for the
primary KrakenUniq job and **60 GB** for the supplemental job. Even the
25-read FASTA uses the full databases.

## Running on your own system

Run workflow commands from the repository root. Replace the example paths
below with absolute paths on your system. Both workflows read these variables.

```bash
export PIPELINE_KRAKEN_DB=/data/krakenuniq/Microbial2023
export PIPELINE_BLASTDB=/data/blast/current/nt
export PIPELINE_TAXONKIT_DB=/data/taxonomy
export TAXONKIT_DB="$PIPELINE_TAXONKIT_DB"
export PIPELINE_KRAKEN_DB_SUPPL=/data/krakenuniq/supplemental  # if enabled
export PIPELINE_T2T_REF=/data/reference/chm13v2.0.mmi          # BAM input
```

Set both taxonomy variables because some annotation steps rely on TaxonKit's
default lookup. For Snakemake, you can also fill in a copy of the
[configuration template](snakemake/config.template.yaml). The `PIPELINE_*`
database variables take precedence over the YAML settings.

For BAM runs with both indexes enabled, check tool and database access first.

```bash
bash check_env.sh -c snakemake/config.yaml
```

The checker also tests the host index, supplemental index and Snakemake even
when your selected mode skips them. It does not check Nextflow itself.
For the database-free demo, go directly to the [summary check](test/README.md#check-the-summary-calculation-without-databases).

## Nextflow Usage

With the paths above set, choose one of the following starting points.
Nextflow runs locally by default. Use `-profile lsf` on LSF. The
`-profile slurm` configuration is untested. Set `SLURM_PARTITION` and
`SLURM_ACCOUNT` as needed and inspect the generated job scripts.

### Classify the demo FASTA

This runs classification and downstream processing. Compare the outputs in
`results/demo/` with the [reference summaries](test/expected/demo). For
your own data, use the same directory layout and adjust `--samples`.

```bash
nextflow run nextflow/main.nf -profile local \
  --resume_from_fasta true --samples demo \
  --fasta_dir "$PWD/test/data" --stats_dir "$PWD/test/data" \
  --outdir "$PWD/results"
```

### Start from host-aligned BAMs

Organize inputs as `/path/to/bams/SAMPLE/SAMPLE.bam`. Retain unmapped reads
in the BAM. The example below runs both KrakenUniq indexes on LSF.

```bash
nextflow run nextflow/main.nf -profile lsf --bam_dir /path/to/bams
```

Append `--samples sample1,sample2` to select samples, `--use_suppl_db false`
to run only the primary database, or `-resume` to reuse cached results.

### Nextflow Parameters

| Parameter | Description | Default |
|---|---|---|
| `--bam_dir` | Root containing `SAMPLE/SAMPLE.bam` | `.` |
| `--samples` | Comma-separated sample list | auto-discover `*/*.bam` |
| `--resume_from_fasta` | Start from existing per-sample `*.after_t2t.unmapped.fasta.gz` and mapped-human stats files | `false` |
| `--fasta_dir` | Directory containing `SAMPLE/SAMPLE.after_t2t.unmapped.fasta.gz` for FASTA-resume mode | `.` |
| `--stats_dir` | Directory containing `SAMPLE/SAMPLE.bam.mapped_human_reads_only.stats.txt.gz` for FASTA-resume mode | `.` |
| `--kraken_db` | Path to primary KrakenUniq database | required |
| `--kraken_db_suppl` | Path to supplemental KrakenUniq database | required if `use_suppl_db=true` |
| `--use_suppl_db` | Run supplemental DB and merge results | `true` |
| `--blastdb` | NCBI nt BLAST database prefix | required |
| `--taxonkit_data_dir` | Extracted NCBI taxonomy directory | required |
| `--t2t_ref` | Path to T2T CHM13v2 minimap2 index | required for BAM input |
| `--outdir` | Output directory | `results/` |
| `--scratch_dir` | Scratch space for BLAST temp files | `/tmp` |
| `--blast_split_nseq` | Reads per BLAST chunk | `5000` |

## Snakemake Usage

Use a writable run directory containing `SAMPLE/SAMPLE.bam` for each sample.
The launcher uses [config.yaml](snakemake/config.yaml) and writes outputs
under each sample directory. With the database variables set above, start
with a dry run and then choose one execution mode.

```bash
run_dir=/path/to/run_dir
bash snakemake/run_snakemake.sh "$run_dir" --local -n --extra "--cores 8"

# Local
bash snakemake/run_snakemake.sh "$run_dir" --local --extra "--cores 8"

# LSF
bash snakemake/run_snakemake.sh "$run_dir" -A your_account -j 20
```

For other schedulers, see `--cluster-cmd` in the [launcher](snakemake/run_snakemake.sh).
Rerun the same command after a failure to resume incomplete jobs.

### Snakemake Configuration (`config.yaml`)

```yaml
samples: []                  # leave empty to auto-discover */*.bam

scriptsdir: "scripts"
kraken_db: "/path/to/krakenuniq_db"
kraken_db_suppl: "/path/to/supplemental_db"  # required if use_suppl_db: true
use_suppl_db: true           # set false to skip supplemental DB
blastdb: "/path/to/nt"
taxonkit_data_dir: "/path/to/taxonomy"
t2t_ref: "/path/to/chm13v2.0.mmi"

threads:
  unmapped_analysis: 10
  krakenuniq: 2
  megablast: 16

resources:
  krakenuniq_mem_mb: 180000
  megablast_mem_mb: 30000
```

## Output

Per sample:

| File | Description |
|---|---|
| `<sample>.after_t2t.unmapped.fasta.gz` | Unmapped reads after T2T filtering |
| `<sample>.krakenuniq.report` | KrakenUniq classification report |
| `<sample>.krakenuniq.info_collection.flt` | Filtered KrakenUniq hits |
| `<sample>.blast.txt` | Merged megaBLAST results |
| `<sample>.blast.microbiome.pre_ont_filter.txt` | BLAST-validated microbial hits before ONT filtering (preserved legacy-style result) |
| `<sample>.blast.ont_adapter_hits.tsv` | Raw short-BLAST matches to the ONT barcode/adapter reference |
| `<sample>.blast.ont_adapter_filter.audit.tsv` | Per-affected-read merged technical coverage and retain/filter decision |
| `<sample>.blast.ont_adapter_filtered_out.txt` | Calls removed by the ONT construct-dominance rule |
| `<sample>.blast.microbiome.txt` | Final BLAST-validated microbial hits used downstream |
| `<sample>.microbiome.sum_by_length_per_genus.txt` | Genus-level abundance |
| `<sample>.human_median_length.tsv` | Median host read length in bp |
| `<sample>.median_l_adj.txt` | Fragment length-adjusted microbiome metric |

## Repository Structure

```
long_reads_microbiome_identification/
├── README.md
├── check_env.sh                      # preflight: is every DB/tool readable by you?
├── test/
│   ├── README.md                     # quick summary check and FASTA demo
│   ├── data/demo/                    # bacterial FASTA and host length histogram
│   └── expected/demo/                # reference calls and summaries
├── lib/
│   └── hpc_modules.sh                # conditional `module load` (no-op off Lmod)
├── env/
│   ├── myenv.explicit.lock.txt       # exact 341-package conda lock (paper env)
│   └── myenv.full_versions.txt
├── db/
│   └── build_supplemental_db_v2.sh   # build viral+fungal supplemental KrakenUniq DB
├── nextflow/
│   ├── main.nf
│   ├── nextflow.config
│   ├── environment.yml
│   ├── pipeline.def
│   ├── modules/
│   │   ├── unmapped.nf
│   │   ├── krakenuniq.nf
│   │   ├── krakenuniq_suppl.nf       # supplemental DB classification
│   │   ├── kraken_process.nf
│   │   ├── kraken_process_suppl.nf   # supplemental DB post-processing
│   │   ├── merge_kraken.nf           # merge primary + supplemental hits
│   │   ├── blast.nf
│   │   ├── blast_process.nf
│   │   ├── samtools_stats.nf
│   │   └── median_length_adj.nf
│   └── scripts/
│       ├── unmapped_analysis.sh
│       ├── get_unmapped.sh
│       ├── long_read.mm2.no_sort.sh
│       ├── krakenuniq.single.sh
│       ├── post_kraken_filter.sh
│       ├── megablast.sh
│       ├── median_length_adj.py
│       └── blast_result_process.mt.py
└── snakemake/
    ├── snakefile
    ├── config.yaml                    # site-specific paths
    ├── config.template.yaml           # start here at any other site
    ├── run_snakemake.sh
    ├── rules/
    │   ├── unmapped.smk
    │   ├── krakenuniq.smk
    │   ├── krakenuniq_suppl.smk       # supplemental DB classification
    │   ├── kraken_process.smk
    │   ├── kraken_process_suppl.smk   # supplemental DB post-processing
    │   ├── merge_kraken.smk           # merge primary + supplemental hits
    │   ├── blast.smk
    │   ├── blast_process.smk
    │   ├── samtools_stats.smk
    │   └── median_length_adj.smk
    └── scripts/
        ├── unmapped_analysis.sh
        ├── get_unmapped.sh
        ├── long_read.mm2.no_sort.sh
        ├── krakenuniq.single.sh
        ├── post_kraken_filter.sh
        ├── megablast.sh
        ├── median_length_adj.py
        └── blast_result_process.mt.py
```

## Citation

If you use this pipeline, please cite:

Zhang et al. (2026). *Critical assessment of intratumor and low-biomass microbiome using long-read sequencing.* bioRxiv. https://www.biorxiv.org/content/10.64898/2026.02.02.703393v2
