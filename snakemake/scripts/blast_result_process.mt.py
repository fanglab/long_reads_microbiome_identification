#!/usr/bin/env python3

import argparse
from pathlib import Path
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from itertools import islice


def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Process BLAST hits to find best target per read, with multiprocessing."
    )
    parser.add_argument("--input", required=True, help="Input BLAST result file")
    parser.add_argument("--output", required=True, help="Output summary file")
    parser.add_argument(
        "--audit-output",
        help=("Optional headered table of equivalent top targets. The legacy "
              "four-column --output remains unchanged.")
    )
    parser.add_argument("--threads", type=int, default=1, help="Number of worker processes")
    parser.add_argument(
        "--batch-reads",
        type=int,
        default=5000,
        help="Number of read groups submitted per worker batch"
    )
    return parser.parse_args()


def merge_intervals(intervals):
    if not intervals:
        return 0

    fixed = []
    for s, e in intervals:
        if s <= e:
            fixed.append((s, e))
        else:
            fixed.append((e, s))

    fixed.sort()
    total = 0
    cur_s, cur_e = fixed[0]

    for s, e in fixed[1:]:
        if s <= cur_e + 1:
            if e > cur_e:
                cur_e = e
        else:
            total += cur_e - cur_s + 1
            cur_s, cur_e = s, e

    total += cur_e - cur_s + 1
    return total


SYNONYM_FILE = Path(__file__).resolve().parent.parent / "resources/taxid_synonyms.tsv"


def load_synonyms(path=SYNONYM_FILE):
    """taxid -> replacement taxid for reference records filed under a placeholder name (resources/taxid_synonyms.tsv)."""
    out = {}
    if Path(path).exists():
        for line in open(path):
            if line.strip() and not line.startswith("#"):
                f = line.rstrip("\n").split("\t")
                out[f[0]] = f[1]
    return out


SYNONYMS = load_synonyms()


def parse_blast_line(line):
    # megablast -outfmt "6 qseqid sseqid evalue pident length qstart qend sstart send bitscore stitle staxids sscinames"
    f = line.rstrip("\n").split("\t")
    f[11] = ";".join(SYNONYMS.get(t, t) for t in f[11].split(";"))
    return {
        "read_id": f[0],
        "target": f[1],
        "score": float(f[2]),
        "cover1": float(f[3]),
        "cover2": float(f[4]),
        "qstart": int(f[5]),
        "qend": int(f[6]),
        "bitscore": float(f[9]),
        "taxon": f[11],
    }


def target_score(hsps):
    """Summed bitscore of the target's non-overlapping HSPs (best first), rounded to BLAST's printed precision."""
    used, total = [], 0.0
    for h in sorted(hsps, key=lambda h: -h["bitscore"]):
        s, e = sorted((h["qstart"], h["qend"]))
        if all(e < us or s > ue for us, ue in used):
            used.append((s, e))
            total += h["bitscore"]
    return round(total, 1)


def choose_best_target(read_hits):
    """Best target = highest summed bitscore (2026-10-09).

    The bitscore reflects both sequence identity and alignment length. The previous rule (minimum e-value, then
    the largest merged query coverage, then BLAST output order; commit 99b83fb, branch legacy-evalue-coverage)
    could not rank long-read hits, whose e-values are all 0, and ignored identity, so a target covering a few more
    bases at lower identity won. Targets with the same top score are equivalent; when they carry different taxids,
    all of them are written to the taxid column, and the existing `taxonkit lca` step of annotate_blast_lengths
    assigns the read to their lowest common ancestor (a read whose equivalent targets span genera then has no genus
    and is removed by the g__unclass filter). The representative target is the first equivalent target in BLAST
    output order.
    """
    by_target, order = defaultdict(list), []
    for h in read_hits:
        if h["target"] not in by_target:
            order.append(h["target"])
        by_target[h["target"]].append(h)

    scores = {t: target_score(hs) for t, hs in by_target.items()}
    top = max(scores.values())
    best_targets = [t for t in order if scores[t] == top]
    best_target_name = best_targets[0]

    equivalent_taxa = []
    for target in best_targets:
        for h in by_target[target]:
            for taxon in h["taxon"].split(";"):
                if taxon and taxon not in equivalent_taxa:
                    equivalent_taxa.append(taxon)
    best_target_taxon = ";".join(equivalent_taxa)

    hit_len_combine = merge_intervals(
        [(h["qstart"], h["qend"]) for h in by_target[best_target_name]])

    legacy = [read_hits[0]["read_id"], best_target_name,
              best_target_taxon, hit_len_combine]
    audit = legacy + [
        len(best_targets),
        ";".join(best_targets),
        ";".join(equivalent_taxa),
        len(equivalent_taxa),
        "yes" if len(equivalent_taxa) > 1 else "no",
    ]
    return legacy, audit


def read_groups(blast_file):
    current_read = None
    current_hits = []

    with open(blast_file) as f:
        for line in f:
            if not line.strip():
                continue
            rec = parse_blast_line(line)

            if current_read is None:
                current_read = rec["read_id"]

            if rec["read_id"] != current_read:
                yield current_hits
                current_hits = [rec]
                current_read = rec["read_id"]
            else:
                current_hits.append(rec)

    if current_hits:
        yield current_hits


def chunked(iterable, size):
    it = iter(iterable)
    while True:
        batch = list(islice(it, size))
        if not batch:
            break
        yield batch


def process_batch(batch):
    return [choose_best_target(read_hits) for read_hits in batch]


def main():
    args = parse_arguments()

    audit_header = [
        "read_id", "representative_target", "representative_taxids",
        "representative_query_covered_bp", "equivalent_target_count",
        "equivalent_targets", "equivalent_taxids", "equivalent_taxid_count",
        "multiple_equivalent_taxids",
    ]

    with open(args.output, "w") as out, \
            (open(args.audit_output, "w") if args.audit_output else open("/dev/null", "w")) as audit_out:
        if args.audit_output:
            audit_out.write("\t".join(audit_header) + "\n")
        if args.threads <= 1:
            for read_hits in read_groups(args.input):
                legacy, audit = choose_best_target(read_hits)
                out.write("\t".join(map(str, legacy)) + "\n")
                if args.audit_output:
                    audit_out.write("\t".join(map(str, audit)) + "\n")
        else:
            with ProcessPoolExecutor(max_workers=args.threads) as ex:
                for results in ex.map(
                    process_batch,
                    chunked(read_groups(args.input), args.batch_reads),
                    chunksize=1
                ):
                    for legacy, audit in results:
                        out.write("\t".join(map(str, legacy)) + "\n")
                        if args.audit_output:
                            audit_out.write("\t".join(map(str, audit)) + "\n")


if __name__ == "__main__":
    main()
