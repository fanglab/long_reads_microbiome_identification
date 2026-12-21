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
# The public demo requires the three summary baselines and the bacterial calls.
# Compare summaries exactly and sort calls to ignore BLAST chunk order.
# Other checks run when their reference files are available.
#
# The demo baseline uses archived BLAST hits and taxonomy (NCBI nt 2024-08-31,
# KrakenUniq MicrobialDB 2023-08-08). Database updates may change results.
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

# suffix, comparison, requirement for the public demo
CHECKS="median_l_adj.txt                        exact   required
human_median_length.tsv                 exact   required
microbiome.sum_by_length_per_genus.txt  exact   required
blast.microbiome.txt                    sorted  required
blast.ont_adapter_filter.audit.tsv      exact   optional
blast.ont_adapter_filtered_out.txt      sorted  optional"

echo "Outputs"
while read -r f mode requirement; do
    got="$DIR/$SAMPLE.$f"; want="$EXPECTED/$SAMPLE.$f"
    if [[ "$SAMPLE" == demo && "$requirement" == required && ( ! -f "$want" || ! -s "$want" ) ]]; then
        bad "$f: required baseline missing or empty: $want"
        continue
    fi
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

count_records() {
    local path="$1" fasta=0
    case "${path%.gz}" in
        *.fa|*.fna|*.fasta) fasta=1 ;;
    esac
    # Read the entire stream. With pipefail, a bad gzip trailer fails the
    # check even when awk has already counted all the expected records.
    case "$path" in
        *.gz) gzip -dc < "$path" ;;
        *)    cat < "$path" ;;
    esac | awk -v fasta="$fasta" '!fasta || /^>/ {n++} END {print n+0}'
}

COUNTS="$EXPECTED/record_counts.tsv"
if [[ -f "$COUNTS" ]]; then
    echo
    echo "Record counts"
    while IFS=$'\t' read -r name want || [[ -n "$name" ]]; do
        [[ "$name" == "file" || -z "$name" ]] && continue
        f="$DIR/$name"
        if [[ ! -f "$f" ]]; then bad "$name: missing"; continue; fi
        if ! got=$(count_records "$f"); then
            bad "$name: could not count records. Check file access and gzip integrity."
            continue
        fi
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

Check the failed files above first. For differences in classification,
compare database versions and filter_ont_adapters settings. The demo used
NCBI nt from 2024-08-31 with the adapter filter enabled.
EOM
    exit 1
fi
echo "Matches the baseline."
