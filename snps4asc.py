#!/usr/bin/env python3
# -*- coding: utf-8 -*-
#
# This script was written with Claude (Anthropic; model Claude Opus 5.5),
# December 2026, and checked and tested by the author(s). See README.md.
"""
snps4asc.py - convert a SNP VCF into a relaxed PHYLIP alignment that is
ready for maximum-likelihood inference with ascertainment bias correction
(e.g. RAxML-NG "+ASC_LEWIS", IQ-TREE "+ASC").

Genotype coding
  homozygous genotype (all alleles identical, any ploidy) -> that base
  heterozygous genotype (0/1, 1|2, ...)  -> IUPAC code   (--het iupac, default; A/G -> R)
                                         -> N            (--het missing)
  missing or partly missing genotype (./., 0/., .)         -> N
  genotype with an allele that is not A/C/G/T ('*', <*>)   -> N

Record and site filtering
  * Only single-nucleotide records are used: REF and every non-symbolic ALT
    must be one base long. Indels, MNPs and breakends are skipped.
  * Symbolic ALT alleles such as <*> or <NON_REF> are ignored when deciding
    whether a record is a SNP; genotypes that call them become N.
  * A site is kept only if at least --min-samples samples are not N.
  * By default (--drop-invariant) a site is dropped when it is invariant in
    the sense used by RAxML-NG for DNA data: some base is compatible with
    every non-N character in the column (e.g. A A R, or M R, or C C N).
    Such columns make RAxML-NG and IQ-TREE refuse +ASC models.
"""

import argparse
import gzip
import re
import sys
from collections import Counter

__version__ = "1.0.0"

# Bit masks: A=1, C=2, G=4, T=8. A character is the set of bases it allows.
BASE_MASK = {"A": 1, "C": 2, "G": 4, "T": 8}
ALL = 15                                  # N: any base, i.e. missing
MASK_CHAR = {
    1: "A", 2: "C", 4: "G", 8: "T",
    3: "M", 5: "R", 9: "W", 6: "S", 10: "Y", 12: "K",
    14: "B", 13: "D", 11: "H", 7: "V",
    15: "N",
}
MASK_BYTE = {m: c.encode("ascii") for m, c in MASK_CHAR.items()}
GT_SPLIT = re.compile(r"[/|]")
# Characters that break Newick trees or relaxed PHYLIP parsing
NEWICK_UNSAFE = set("()[]:;,'\"")


def die(msg):
    sys.exit(f"ERROR: {msg}")


def warn(msg):
    print(f"WARNING: {msg}", file=sys.stderr)


def open_text(path):
    if path == "-":
        return sys.stdin
    if path.endswith((".gz", ".bgz")):
        return gzip.open(path, "rt")
    return open(path, "r")


def parse_args(argv=None):
    ap = argparse.ArgumentParser(
        prog="snps4asc.py",
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument("-i", "--vcf", required=True,
                    help="input VCF (.vcf, .vcf.gz or .vcf.bgz; '-' for stdin)")
    ap.add_argument("-o", "--out", required=True,
                    help="output alignment (relaxed sequential PHYLIP)")
    ap.add_argument("--het", choices=("missing", "iupac"), default="iupac",
                    help="how to code heterozygous genotypes: 'missing' writes N, "
                         "'iupac' writes the IUPAC ambiguity code (default: iupac)")
    ap.add_argument("--keep-sites", metavar="TSV", default=None,
                    help="write the CHROM and POS of every site in the alignment, "
                         "tab-separated, no header, in alignment order")
    ap.add_argument("--only-pass", action="store_true",
                    help="keep only records whose FILTER is PASS or '.' (not filtered)")
    ap.add_argument("--min-samples", type=int, default=1, metavar="INT",
                    help="minimum number of samples that must not be N at a site "
                         "(default: 1, no filter)")
    ap.add_argument("--drop-invariant", action=argparse.BooleanOptionalAction,
                    default=True,
                    help="drop sites that RAxML-NG would treat as invariant; needed "
                         "for +ASC (default: on; use --no-drop-invariant to keep them)")
    ap.add_argument("-v", "--version", action="version",
                    version=f"%(prog)s {__version__}")
    args = ap.parse_args(argv)
    if args.min_samples < 1:
        ap.error("--min-samples must be 1 or larger")
    return args


def check_samples(samples):
    if not samples:
        die("no sample columns in the #CHROM header line")
    seen = Counter(samples)
    dups = [s for s, n in seen.items() if n > 1]
    if dups:
        die("duplicate sample names: " + ", ".join(dups))
    for s in samples:
        if s == "" or any(c.isspace() for c in s):
            die(f"sample name {s!r} is empty or contains whitespace; "
                "rename it (e.g. bcftools reheader) before conversion")
        if NEWICK_UNSAFE & set(s):
            warn(f"sample name {s!r} contains characters that may break "
                 "Newick trees: ( ) [ ] : ; , ' \"")


def allele_mask(allele):
    """Bit mask of a single REF/ALT allele, or None if it is not A/C/G/T."""
    return BASE_MASK.get(allele.upper())


def gt_to_mask(gt, alleles, het_iupac):
    """Return (mask, kind) for one genotype string.

    alleles: list of masks (None for non-ACGT alleles), index 0 = REF.
    kind is one of 'hom', 'het', 'missing', 'bad'.
    """
    calls = GT_SPLIT.split(gt)
    if any(c == "." for c in calls):
        return ALL, "missing"
    masks = []
    for c in calls:
        try:
            k = int(c)
        except ValueError:
            return ALL, "bad"
        if not 0 <= k < len(alleles):
            return ALL, "bad"
        m = alleles[k]
        if m is None:                     # '*', <*>, N ...
            return ALL, "missing"
        masks.append(m)
    first = masks[0]
    if all(m == first for m in masks[1:]):
        return first, "hom"
    if not het_iupac:
        return ALL, "het"
    union = 0
    for m in masks:
        union |= m
    return union, "het"


def is_invariant(masks):
    """RAxML-NG rule for DNA data: invariant if some base fits every character."""
    common = ALL
    for m in masks:
        common &= m
        if common == 0:
            return False
    return True


def main(argv=None):
    args = parse_args(argv)
    het_iupac = args.het == "iupac"
    stats = Counter()
    samples = None
    n_fields = None
    seqs = None
    kept_sites = []

    with open_text(args.vcf) as fh:
        for lineno, line in enumerate(fh, 1):
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                header = line.rstrip("\r\n").split("\t")
                if len(header) < 10:
                    die("the #CHROM header line has no sample columns")
                samples = header[9:]
                check_samples(samples)
                n_fields = len(header)
                seqs = [bytearray() for _ in samples]
                continue
            if not line.strip():
                continue
            if samples is None:
                die(f"line {lineno}: data record found before the #CHROM header line")

            stats["records"] += 1
            f = line.rstrip("\r\n").split("\t")
            if len(f) != n_fields:
                die(f"line {lineno}: expected {n_fields} columns, found {len(f)}")

            if args.only_pass and f[6] not in ("PASS", "."):
                stats["skip_filter"] += 1
                continue

            ref = f[3]
            alts = [] if f[4] == "." else f[4].split(",")
            is_symbolic = [a.startswith("<") and a.endswith(">") for a in alts]
            if len(ref) != 1 or any(len(a) != 1 for a, sym in zip(alts, is_symbolic)
                                    if not sym):
                stats["skip_not_snp"] += 1
                continue

            fmt = f[8].split(":")
            try:
                gi = fmt.index("GT")
            except ValueError:
                stats["skip_no_gt"] += 1
                continue

            alleles = [allele_mask(ref)] + [
                None if sym else allele_mask(a) for a, sym in zip(alts, is_symbolic)
            ]

            column = []
            site_kinds = Counter()
            for sample_field in f[9:]:
                parts = sample_field.split(":")
                gt = parts[gi] if gi < len(parts) else "."
                mask, kind = gt_to_mask(gt, alleles, het_iupac)
                site_kinds[kind] += 1
                column.append(mask)

            called = [m for m in column if m != ALL]
            if len(called) < args.min_samples:
                stats["skip_min_samples"] += 1
                continue
            if args.drop_invariant and is_invariant(called):
                stats["skip_invariant"] += 1
                continue

            stats["bad_gt"] += site_kinds["bad"]
            stats["het_written"] += site_kinds["het"]
            for seq, m in zip(seqs, column):
                seq += MASK_BYTE[m]
            kept_sites.append((f[0], f[1]))

    if samples is None:
        die("no #CHROM header line found; is this a VCF?")
    if not kept_sites:
        die("no sites remain after filtering; nothing was written. "
            "Check the input or relax --min-samples / --only-pass.")

    if stats["bad_gt"]:
        warn(f"{stats['bad_gt']} genotype(s) in the output had an unreadable or "
             "out-of-range allele index and were coded as N")
    for name, seq in zip(samples, seqs):
        if seq.count(b"N") == len(seq):
            warn(f"sample {name!r} has no data (all N) in the output alignment; "
                 "RAxML-NG and IQ-TREE may reject or drop it")

    width = max(len(s) for s in samples)
    with open(args.out, "w") as out:
        out.write(f"{len(samples)} {len(kept_sites)}\n")
        for name, seq in zip(samples, seqs):
            out.write(f"{name.ljust(width)} {seq.decode('ascii')}\n")

    if args.keep_sites:
        with open(args.keep_sites, "w") as fo:
            for chrom, pos in kept_sites:
                fo.write(f"{chrom}\t{pos}\n")

    het_label = "IUPAC" if het_iupac else "N"
    log = sys.stderr
    print(f"snps4asc.py {__version__} (heterozygotes -> {het_label})", file=log)
    print(f"  records read                     : {stats['records']}", file=log)
    if args.only_pass:
        print(f"  skipped, FILTER not PASS         : {stats['skip_filter']}", file=log)
    print(f"  skipped, not a SNP               : {stats['skip_not_snp']}", file=log)
    print(f"  skipped, no GT field             : {stats['skip_no_gt']}", file=log)
    print(f"  skipped, < {args.min_samples} sample(s) not N      : "
          f"{stats['skip_min_samples']}", file=log)
    if args.drop_invariant:
        print(f"  skipped, invariant               : {stats['skip_invariant']}", file=log)
    print(f"  sites written                    : {len(kept_sites)}", file=log)
    print(f"  heterozygous genotypes written as {het_label:<5}: "
          f"{stats['het_written']}", file=log)
    print(f"  taxa                             : {len(samples)}", file=log)
    print(f"  alignment                        : {args.out}", file=log)
    if args.keep_sites:
        print(f"  site list                        : {args.keep_sites}", file=log)


if __name__ == "__main__":
    main()
