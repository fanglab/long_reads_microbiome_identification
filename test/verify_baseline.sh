#!/usr/bin/env bash
###############################################################################
# verify_baseline.sh
#
# Compare a completed run against the recorded baseline in test/expected/.
#
#   bash test/verify_baseline.sh <run_dir>/<sample>
#
# e.g. after the FASTA demo in test/README.md:
#
#   bash test/verify_baseline.sh results/demo
#
# The sample name is the last component of <run_dir>/<sample>. The run's files
# are read as <run_dir>/<sample>/<sample>.<suffix> and compared with
# test/expected/<sample>/<sample>.<suffix>.
#
# Every output that has a baseline file is checked. Summary tables are compared
# exactly. blast.microbiome.txt is compared after sorting, because its row order
# follows the BLAST chunk order. Outputs without a baseline file are listed as
# skipped. If test/expected/<sample>/record_counts.tsv exists (columns: file,
# expected count), record counts are checked as well.
#
# The demo baseline uses archived BLAST hits and taxonomy (NCBI nt 2024-08-31,
# KrakenUniq MicrobialDB 2023-08-08). Different database versions WILL produce
# different results -- that is expected, not a regression.
###############################################################################
set -uo pipefail

DIR="${1:-}"
if [[ -z "$DIR" || ! -d "$DIR" ]]; then
    echo "usage: bash test/verify_baseline.sh <run_dir>/<sample>" >&2; exit 2
fi
DIR="${DIR%/}"
SAMPLE=$(basename "$DIR")
EXPECTED="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/expected/$SAMPLE"
if [[ ! -d "$EXPECTED" ]]; then
    echo "no baseline for sample '$SAMPLE': $EXPECTED does not exist" >&2
    echo "available baselines: $(ls "$(dirname "$EXPECTED")" | tr '\n' ' ')" >&2
    exit 2
fi

PASS=0; FAIL=0; SKIP=0
ok()   { printf '  \033[32m[ OK ]\033[0m %s\n' "$*"; PASS=$((PASS+1)); }
bad()  { printf '  \033[31m[FAIL]\033[0m %s\n' "$*"; FAIL=$((FAIL+1)); }
skip() { printf '  \033[33m[SKIP]\033[0m %s\n' "$*"; SKIP=$((SKIP+1)); }

echo "run      : $DIR"
echo "baseline : $EXPECTED"
echo

# suffix  comparison (exact | sorted)
CHECKS="median_l_adj.txt                        exact
human_median_length.tsv                 exact
microbiome.sum_by_length_per_genus.txt  exact
blast.microbiome.txt                    sorted
blast.ont_adapter_filter.audit.tsv      exact
blast.ont_adapter_filtered_out.txt      sorted"

echo "Outputs"
while read -r f mode; do
    got="$DIR/$SAMPLE.$f"; want="$EXPECTED/$SAMPLE.$f"
    if [[ ! -f "$want" ]]; then skip "$f: no baseline file"; continue; fi
    if [[ ! -f "$got" ]]; then bad "$f: not produced by the run"; continue; fi
    if [[ "$mode" == sorted ]]; then
        out=$(diff <(LC_ALL=C sort "$want") <(LC_ALL=C sort "$got"))
    else
        out=$(diff "$want" "$got")
    fi
    if [[ $? -eq 0 ]]; then ok "$f"
    else
        bad "$f: differs from baseline (< baseline, > run)"
        printf '%s\n' "$out" | head -10 | sed 's/^/         /'
    fi
done <<< "$CHECKS"

COUNTS="$EXPECTED/record_counts.tsv"
if [[ -f "$COUNTS" ]]; then
    echo
    echo "Record counts"
    while IFS=$'\t' read -r name want; do
        [[ "$name" == "file" || -z "$name" ]] && continue
        f="$DIR/$name"
        if [[ ! -f "$f" ]]; then bad "$name: missing"; continue; fi
        case "$name" in
            *.gz)    got=$(gzip -dc "$f" | grep -c '^>') ;;
            *.fasta) got=$(grep -c '^>' "$f") ;;
            *)       got=$(wc -l < "$f" | tr -d "[:space:]") ;;
        esac
        [[ "$got" == "$want" ]] && ok "$name: $got" || bad "$name: got $got, expected $want"
    done < "$COUNTS"
fi

echo
echo "Summary: passed $PASS, failed $FAIL, skipped $SKIP"
if [[ "$PASS" -eq 0 && "$FAIL" -eq 0 ]]; then
    echo "Nothing was compared: no baseline files found in $EXPECTED." >&2
    exit 1
fi
if [[ "$FAIL" -gt 0 ]]; then
    cat >&2 <<'EOM'

Differences are not automatically a bug. Check these first:
  * Database versions. NCBI nt grows and its taxonomy changes; the baseline used
    the 2024-08-31 release. A different nt will change assignments legitimately.
  * filter_ont_adapters. The baseline has it enabled (the default). Disabling
    it can keep extra reads in blast.microbiome.txt.
If neither explains it, the pipeline has changed behaviour -- investigate.
EOM
    exit 1
fi
echo "Matches the baseline."
