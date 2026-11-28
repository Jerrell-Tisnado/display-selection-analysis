"""Command line interface.

Two steps:

    python -m displayseq count   -1 R1.fastq.gz -2 R2.fastq.gz -o work/sample
    python -m displayseq enrich  --unselected a.counts.tsv --positive b.counts.tsv \
                                 --negative c.counts.tsv -o work/enrichment.tsv
"""

import argparse
import sys

from .count import count_sample, read_counts, write_counts, write_stats
from .enrichment import CRITERIA, collapse_to_peptides, compute_enrichment, write_enrichment
from .extract import ExtractionSettings


def build_parser():
    parser = argparse.ArgumentParser(
        prog="displayseq",
        description="Count peptides and compute enrichment for yeast display selections.",
    )
    commands = parser.add_subparsers(dest="command", required=True)

    count = commands.add_parser(
        "count", help="Merge read pairs, filter, and count unique peptide sequences in one sample")
    count.add_argument("-1", "--fastq-1", required=True, help="Forward reads (FASTQ or FASTQ.gz)")
    count.add_argument("-2", "--fastq-2", required=True, help="Reverse reads (FASTQ or FASTQ.gz)")
    count.add_argument("-o", "--output-prefix", required=True,
                       help="Writes <prefix>.counts.tsv and <prefix>.stats.tsv")
    defaults = ExtractionSettings()
    count.add_argument("--flank-5", default=defaults.flank_5, help="Constant DNA just before the peptide")
    count.add_argument("--flank-3", default=defaults.flank_3, help="Constant DNA just after the peptide")
    count.add_argument("--min-length", type=int, default=defaults.min_length,
                       help="Shortest accepted peptide DNA, in nucleotides (default: %(default)s)")
    count.add_argument("--max-length", type=int, default=defaults.max_length,
                       help="Longest accepted peptide DNA, in nucleotides (default: %(default)s)")
    count.add_argument("--max-expected-errors", type=float, default=defaults.max_expected_errors,
                       help="Drop reads whose peptide has more expected errors than this (default: %(default)s)")
    count.add_argument("--max-flank-mismatches", type=int, default=defaults.max_flank_mismatches,
                       help="Mismatches allowed when locating each flank (default: %(default)s)")
    count.add_argument("--min-overlap", type=int, default=20, help="Minimum pair overlap in nt (default: %(default)s)")
    count.add_argument("--max-overlap-mismatch-rate", type=float, default=0.1,
                       help="Maximum fraction of mismatches in the pair overlap (default: %(default)s)")
    count.add_argument("--limit", type=int, default=None, help="Only process the first N read pairs (for quick tests)")

    enrich = commands.add_parser(
        "enrich", help="Compute per-sequence enrichment from counts files")
    enrich.add_argument("--unselected", required=True,
                        help="Reference counts.tsv (round 0, or round 1 positive for --criterion paper-ratio)")
    enrich.add_argument("--positive", required=True, help="counts.tsv of the positive sort fraction")
    enrich.add_argument("--negative", default=None,
                        help="counts.tsv of the negative sort fraction (required for background-subtracted)")
    enrich.add_argument("--doped", default=None,
                        help="Optional doped-library counts.tsv (used with --criterion paper-ratio)")
    enrich.add_argument("-o", "--output", required=True, help="Enrichment table to write (TSV)")
    enrich.add_argument("--criterion", choices=CRITERIA, default="background-subtracted",
                        help="Hit-calling rule: background-subtracted (default, needs a true null --negative), "
                             "unselected-only (same statistical thresholds without subtracting --negative), "
                             "or paper-ratio (Huisman et al. 2022: freq_pos > freq_unsel, plus --doped >= 10)")
    enrich.add_argument("--by", choices=["peptide", "dna"], default="peptide",
                        help="Compare translated peptides (default) or exact DNA sequences")
    enrich.add_argument("--pseudocount", type=float, default=0.5, help="Added to every count (default: %(default)s)")
    enrich.add_argument("--min-positive-count", type=int, default=10,
                        help="A hit needs at least this many reads in the positive sample (default: %(default)s)")
    enrich.add_argument("--min-log2", type=float, default=1.0,
                        help="A hit needs at least this log2 fold change (default: %(default)s)")
    enrich.add_argument("--z-cutoff", type=float, default=3.0,
                        help="Number of standard errors the fold change must clear zero by (default: %(default)s)")
    enrich.add_argument("--min-doped-count", type=int, default=10,
                        help="Minimum reads in --doped for --criterion paper-ratio (default: %(default)s)")
    return parser


def run_count(args):
    settings = ExtractionSettings(
        flank_5=args.flank_5.upper(),
        flank_3=args.flank_3.upper(),
        min_length=args.min_length,
        max_length=args.max_length,
        max_flank_mismatches=args.max_flank_mismatches,
        max_expected_errors=args.max_expected_errors,
    )
    counts, stats = count_sample(
        args.fastq_1, args.fastq_2, settings,
        min_overlap=args.min_overlap, max_mismatch_rate=args.max_overlap_mismatch_rate, limit=args.limit,
    )
    write_counts(counts, f"{args.output_prefix}.counts.tsv")
    write_stats(stats, counts, f"{args.output_prefix}.stats.tsv")
    kept_percent = 100 * stats["kept"] / max(1, stats["pairs_total"])
    print(f"{args.output_prefix}: {stats['pairs_total']} pairs, {stats['kept']} kept "
          f"({kept_percent:.1f}%), {len(counts)} unique sequences")


def _load_sample(path, by):
    counts = read_counts(path)
    return collapse_to_peptides(counts) if by == "peptide" else counts


def run_enrich(args):
    if args.criterion == "background-subtracted" and args.negative is None:
        raise SystemExit("error: --negative is required for --criterion background-subtracted")
    unselected = _load_sample(args.unselected, args.by)
    positive = _load_sample(args.positive, args.by)
    negative = _load_sample(args.negative, args.by) if args.negative is not None else None
    doped = _load_sample(args.doped, args.by) if args.doped is not None else None

    rows = compute_enrichment(
        unselected, positive, negative,
        pseudocount=args.pseudocount, min_positive_count=args.min_positive_count,
        min_log2=args.min_log2, z_cutoff=args.z_cutoff,
        criterion=args.criterion, doped=doped, min_doped_count=args.min_doped_count,
    )
    write_enrichment(rows, args.output)
    n_hits = sum(row["is_hit"] for row in rows)
    print(f"{args.output}: {len(rows)} sequences, {n_hits} called as hits ({args.criterion})")


def main(argv=None):
    args = build_parser().parse_args(argv)
    {"count": run_count, "enrich": run_enrich}[args.command](args)
    return 0


if __name__ == "__main__":
    sys.exit(main())
