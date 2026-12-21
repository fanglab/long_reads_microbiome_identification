# Public example

The two input files in [data/demo](data/demo) total about 59 KiB. Use them to
resume after host filtering.

* `demo.after_t2t.unmapped.fasta.gz` contains **25 bacterial reads** (118,473 bp)
  with new identifiers. The sequences and reference calls come from the same
  archived post-T2T dataset. Each read has a bacterial BLAST alignment
  with at least 97% identity covering all but at most one query base. This
  subset is for software tests and cannot estimate classification sensitivity
  or sample composition.
* `demo.bam.mapped_human_reads_only.stats.txt.gz` contains only the tab-separated
  `RL`, length in bp and count columns from `samtools stats` for mapped reads.
  Its 19,834 primary reads have a median length of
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

Compare the outputs under `results/demo/` with `test/expected/demo/`:

```bash
bash test/verify_baseline.sh results/demo
```

The verifier requires the three summaries and `demo.blast.microbiome.txt` in
both directories. It compares the summaries exactly and ignores row order
in the bacterial calls. Each of the four demo reference files must be nonempty.
The two optional ONT reports have no bundled reference, so a matching run
prints `passed 4, failed 0, skipped 2`.

For optional record counts, place a tab-separated `record_counts.tsv` in
`test/expected/demo/` with columns `file` and `count`. Use filenames relative
to the run directory. The verifier counts headers in `.fa`, `.fna` and
`.fasta` files and lines in other text files. It supports gzip compression
for both and fails if a listed file cannot be read or decompressed.

A fresh classification can differ with database and taxonomy versions.
The small input does not reduce the database memory requirements.
