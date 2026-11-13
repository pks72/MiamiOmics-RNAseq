#!/usr/bin/env python3
"""Merge per-sample featureCounts tables into one gene x sample counts matrix.

Each input is a featureCounts output (comment line, then Geneid, Chr, Start, End, Strand,
Length, [extra attributes...], <count column>). The sample name is taken from the file name
(<sample>.featureCounts.tsv) unless --names is given. Output columns:
gene_id, gene_name (if --name-attribute is present in the inputs), <sample1>, <sample2>, ...
Uses only the Python standard library.
"""
import argparse
import csv
import os
import sys

FIXED = ["Geneid", "Chr", "Start", "End", "Strand", "Length"]


def read_featurecounts(path, name_attribute):
    with open(path, newline="") as handle:
        rows = [r for r in csv.reader(handle, delimiter="\t") if r and not r[0].startswith("#")]
    if not rows or rows[0][: len(FIXED)] != FIXED:
        sys.exit(f"ERROR: {path} does not look like a featureCounts table (header {rows[0][:6] if rows else 'empty'})")
    header = rows[0]
    name_idx = header.index(name_attribute) if name_attribute in header else None
    counts, names = {}, {}
    order = []
    for r in rows[1:]:
        gene = r[0]
        order.append(gene)
        counts[gene] = r[-1]
        if name_idx is not None:
            names[gene] = r[name_idx]
    return order, counts, names


def sample_name(path):
    base = os.path.basename(path)
    for suffix in (".featureCounts.tsv", ".featureCounts.txt", ".tsv", ".txt"):
        if base.endswith(suffix):
            return base[: -len(suffix)]
    return base


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("tables", nargs="+", help="per-sample featureCounts output files")
    p.add_argument("-o", "--output", required=True, help="merged TSV to write")
    p.add_argument("--name-attribute", default="gene_name", help="GTF attribute holding gene symbols [gene_name]")
    p.add_argument("--names", nargs="*", help="sample names (default: derived from file names)")
    args = p.parse_args(argv)

    samples = args.names or [sample_name(t) for t in args.tables]
    if len(samples) != len(args.tables):
        sys.exit("ERROR: --names must have one entry per table")
    if len(set(samples)) != len(samples):
        sys.exit("ERROR: duplicate sample names: " + ", ".join(sorted(s for s in samples if samples.count(s) > 1)))

    # Sort by sample name so the matrix is reproducible regardless of task completion order.
    pairs = sorted(zip(samples, args.tables))
    gene_order, all_counts, gene_names = None, {}, {}
    for sample, table in pairs:
        order, counts, names = read_featurecounts(table, args.name_attribute)
        if gene_order is None:
            gene_order = order
        elif order != gene_order:
            sys.exit(f"ERROR: gene order/content of {table} differs; were all samples counted with the same GTF?")
        all_counts[sample] = counts
        gene_names.update(names)

    with open(args.output, "w", newline="") as out:
        w = csv.writer(out, delimiter="\t", lineterminator="\n")
        has_names = bool(gene_names)
        w.writerow(["gene_id"] + (["gene_name"] if has_names else []) + [s for s, _ in pairs])
        for gene in gene_order:
            name = gene_names.get(gene, "") if has_names else None
            w.writerow([gene] + ([name] if has_names else []) + [all_counts[s][gene] for s, _ in pairs])
    print(f"Merged {len(pairs)} samples x {len(gene_order)} genes -> {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
