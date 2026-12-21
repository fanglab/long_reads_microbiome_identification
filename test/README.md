# Public example

The two input files in [data/demo](data/demo) total about 59 KiB. Use them to
resume after host filtering. The original BAM is private.

* `demo.after_t2t.unmapped.fasta.gz` contains **25 bacterial reads** (118,473 bp)
  with new identifiers. They come from the archived post-T2T FASTA and match
  unmapped read IDs in the test BAM. The two versions have different base calls
  and trimming, so the FASTA and the reference calls use the same archived version.
  Each retained read has a bacterial BLAST alignment with at least 97% identity
  covering all but at most one query base. This selected subset is for software
  tests and cannot estimate classification sensitivity or sample composition.
* `demo.bam.mapped_human_reads_only.stats.txt.gz` contains only the tab-separated
  `RL`, length in bp and count columns from the test BAM's mapped-read
  `samtools stats` output. Its 19,834 primary reads have a median length of
  **6,301.5 bp**. It contains no human read sequences, identifiers or alignments.

## Check the summary calculation without databases

Run from the repository root with Python and pandas. This uses the supplied
bacterial calls and the length histogram. It checks all three summary files.

```bash
(
  set -eu
  tmp=$(mktemp -d)
  ref=test/expected/demo/demo
  python snakemake/scripts/median_length_adj.py \
    --sample demo \
    --stats test/data/demo/demo.bam.mapped_human_reads_only.stats.txt.gz \
    --microbe "$ref.blast.microbiome.txt" \
    --sum_out "$tmp/demo.microbiome.sum_by_length_per_genus.txt" \
    --gt5_out "$tmp/demo.median_l_adj.txt" \
    --human_median_out "$tmp/demo.human_median_length.tsv"
  for suffix in human_median_length.tsv microbiome.sum_by_length_per_genus.txt median_l_adj.txt
  do
    diff -u "$ref.$suffix" "$tmp/demo.$suffix"
  done
  echo "All three summaries match. Outputs in $tmp"
)
```

The [reference results](expected/demo) use archived BLAST hits and taxonomy.
The repository's bit-score selection was checked against those hits and the
ONT filter and length summaries were rerun for this subset. There are 11 genera.
Two meet the five-read threshold.

| Genus | Reads | Median length (bp) | Median(L)adj |
|---|---:|---:|---:|
| Alistipes | 5 | 2,193 | 0.348012 |
| Bacteroides | 9 | 3,431 | 0.544474 |

## Run from FASTA with databases

Use the [environment variables](../README.md#running-on-your-own-system) for the
KrakenUniq databases, BLAST nt and TaxonKit taxonomy. This mode skips both
host alignment and human statistics generation. Run from the repository root.

```bash
nextflow run nextflow/main.nf -profile local \
  --resume_from_fasta true --samples demo \
  --fasta_dir "$PWD/test/data" --stats_dir "$PWD/test/data" \
  --outdir "$PWD/results"
```

Compare the three summaries under `results/demo/` with `test/expected/demo/`.
A fresh classification can differ with database and taxonomy versions.
The small input does not reduce the database memory requirements.

---

# Original BAM test (restricted data)

The instructions below apply only to users with separate access to the
original test BAM. The 63-read input and `verify_baseline.sh` refer to that
older test. Its baseline files are not bundled. Use the check above for the
public demo.

A smoke test that exercises all 13 pipeline rules on a small BAM. Run this once
on a new system, before committing a real sample to the queue.

Files used by this test:

| File | |
|---|---|
| `CO4_T1.test.bam` | 19,899 reads — 19,836 mapped human + **63 unmapped** |
| `CO4_T1.test.bam.bai` | index |
| `create_test_bam.sh` | how the BAM was built (see the warning at the end) |

Only the **63 unmapped** reads feed the microbiome branch; the mapped reads
exercise the human-stats rule and provide the host median length that MLA is
calculated against. Read lengths of the unmapped set span 45–12,896 bp
(median 3,453), so the long-read behaviour is genuinely tested.

---

## Before you start

```bash
bash check_env.sh -c /path/to/config.mysite.yaml
```

Expect `failures 0`. If databases fail here, stop and fix that first.
Everything below assumes the preflight is green.

## Run it

```bash
P=/path/to/long_reads_microbiome_identification   # your clone of this repo
R=/path/to/scratch/pipeline_test_run              # a scratch directory

mkdir -p $R/CO4_T1
cp $P/test/CO4_T1.test.bam     $R/CO4_T1/CO4_T1.bam
cp $P/test/CO4_T1.test.bam.bai $R/CO4_T1/CO4_T1.bam.bai

bash $P/snakemake/run_snakemake.sh $R -n  -A <lsf_account>   # dry run: expect 13 rules
bash $P/snakemake/run_snakemake.sh $R -j 20 -A <lsf_account> # real run
```

## Four things that catch people out

**1. The file must be renamed on the way in.** Samples are discovered as
`<run_dir>/<sample>/<sample>.bam`. The test ships as `CO4_T1.test.bam` and must
land as `CO4_T1/CO4_T1.bam`. Copy it under its own name and the sample becomes
`CO4_T1.test`, the expected `.bam` never matches, and Snakemake reports *nothing
to do* rather than an error — the most confusing possible failure.

**2. On LSF, `-A` must match your billing account.** Pass `-A <lsf_account>`
(or `export LSF_ACCOUNT=<lsf_account>`). The Unix group and the LSF account are
different things: `check_env.sh` will pass and then every `bsub` is rejected at
submission. With `--local` or a non-LSF `--cluster-cmd`, `-A` is ignored.

**3. Run inside `tmux` or `screen`.** The launcher stays alive managing the DAG
for the whole run; if your SSH session drops, the run dies. To recover:
`bash $P/snakemake/run_snakemake.sh $R -u` unlocks the directory, then re-run.

**4. Write to scratch, not into the pipeline directory.** Outputs go back into
the run directory. Use a scratch filesystem.

## How long it takes

Roughly an hour, and **it is not proportional to the test size**. Runtime is
dominated by KrakenUniq loading the 544 GB primary database into a 180 GB
high-memory node. A 63-read input costs nearly what a real sample costs, so
don't read a slow run as a problem.

Rules run mostly one at a time for a single sample; `bjobs` will usually show
one job. The megablast step fans out into chunks.

## What you should see

Progress in order: `mapped_human_stats` → `unmapped_analysis` → `krakenuniq` +
`krakenuniq_suppl` → `kraken_process*` → `merge_kraken` →
`split_blast_query_fasta` → `megablast_chunk` → `merge_blast_chunks` →
`process_blast` → `annotate_blast_lengths` → `median_length_adj`.

Key outputs in `$R/CO4_T1/`:

```
CO4_T1.after_t2t.unmapped.fasta.gz          reads surviving both host filters
CO4_T1.krakenuniq / .suppl.krakenuniq       primary and supplemental classification
CO4_T1.merged.krakenuniq.microbiome.fasta   merged, human/synthetic removed
CO4_T1.blast.microbiome.txt                 validated microbial reads
CO4_T1.microbiome.sum_by_length_per_genus.txt
CO4_T1.median_l_adj.txt                     the MLA values
CO4_T1.human_median_length.tsv              host median (MLA denominator)
```

Only use the original BAM baseline if supplied separately.

---

## Note: the test BAM is not in this repository

`CO4_T1.test.bam` (138 MB) exceeds GitHub's 100 MB file limit, so it is
`.gitignore`d and does not ship with the public repository.

`create_test_bam.sh` documents how the BAM was built from a full sample. Its
source files are not distributed, so the script is kept for provenance.
