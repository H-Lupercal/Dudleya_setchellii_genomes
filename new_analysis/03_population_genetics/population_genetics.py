#!/usr/bin/env python3
"""Report within-population π and between-population Hudson FST for CP or MT.

Supply an aligned FASTA with invariant sites retained and a TSV with population
and either sample (as in Evan's sheet) or sample_id. The TSV and FASTA must describe the same eligible
samples. Outputs go into OUTPUT_DIR/<organelle>/; undefined values are NaN.
"""
import argparse
import csv
from collections import defaultdict
from itertools import combinations
from pathlib import Path

import allel
import numpy as np
from Bio import AlignIO


def population_counts(alignment_path, metadata_path):
    """Count A/C/G/T per population and site, omitting ambiguous calls."""
    with metadata_path.open(newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        fields = set(reader.fieldnames or [])
        id_fields = fields & {'sample_id', 'sample'}
        if 'population' not in fields or len(id_fields) != 1:
            raise ValueError('Metadata needs population and exactly one of sample_id or sample.')
        id_field = next(iter(id_fields))
        populations = {}
        for row in reader:
            sample, population = row[id_field], row['population']
            if not sample or not population or sample in populations:
                raise ValueError('Metadata IDs must be unique and populations cannot be blank.')
            populations[sample] = population
    alignment = AlignIO.read(alignment_path, 'fasta')
    ids = [record.id for record in alignment]
    if len(ids) != len(set(ids)) or set(ids) != set(populations):
        raise ValueError('Alignment and metadata must have the same unique sample IDs.')

    # One aligned base per plant is treated as one haploid allele. Ambiguous
    # bases and gaps contribute zero to all four allele counts.
    groups = defaultdict(list)
    for record in alignment:
        groups[populations[record.id]].append(np.frombuffer(str(record.seq).upper().encode(), dtype=np.uint8))
    counts = {}
    for population, sequences in groups.items():
        bases = np.stack(sequences)
        counts[population] = (len(sequences), np.column_stack([(bases == base).sum(axis=0) for base in b'ACGT']))
    return counts


def nucleotide_diversity(size, counts):
    """Average pairwise differences per site callable in every sample."""
    complete = counts[counts.sum(axis=1) == size]
    # Invariant callable sites add zero to the numerator, but still count in
    # the denominator. A singleton has no pairs from which to estimate π.
    pi = float(allel.mean_pairwise_difference(complete).mean()) if size >= 2 and len(complete) else np.nan
    return len(complete), pi


def hudson_fst(left, right):
    """Use all callable alleles at pairwise biallelic sites with at least two per group."""
    eligible = (left.sum(axis=1) >= 2) & (right.sum(axis=1) >= 2)
    biallelic = ((left + right) > 0).sum(axis=1) == 2
    sites = eligible & biallelic
    numerator, denominator = allel.hudson_fst(left[sites], right[sites])
    total = denominator.sum()
    # Sum components before dividing, retaining negative estimates and treating
    # a zero denominator as undefined rather than as zero differentiation.
    return int(sites.sum()), float(numerator.sum() / total) if total else np.nan


def write_tsv(path, headers, rows):
    """Write a consistent tab-delimited table for downstream summaries."""
    with path.open('w', newline='') as handle:
        writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
        writer.writerow(headers)
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--organelle', choices=('cp', 'mt'), required=True)
    parser.add_argument('--alignment', type=Path, required=True)
    parser.add_argument('--metadata', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    args = parser.parse_args()

    # A fresh location for the selected organelle keeps separate runs from
    # overwriting one another. No files from the other organelle are needed.
    counts = population_counts(args.alignment, args.metadata)
    out = args.output_dir / args.organelle
    out.mkdir(parents=True, exist_ok=False)
    names = sorted(counts)
    diversity = [(name, counts[name][0], *nucleotide_diversity(*counts[name])) for name in names]
    pairs = [(a, b, *hudson_fst(counts[a][1], counts[b][1])) for a, b in combinations(names, 2)]
    write_tsv(out / 'nucleotide_diversity.tsv', ('population', 'samples', 'callable_sites', 'pi'), diversity)
    write_tsv(out / 'hudson_fst.tsv', ('population_a', 'population_b', 'informative_sites', 'fst'), pairs)

    # These summaries give each defined population or population pair equal
    # weight. Report denominators so the average isn't mistaken for pooled π/FST.
    pi = [row[-1] for row in diversity if np.isfinite(row[-1])]
    fst = [row[-1] for row in pairs if np.isfinite(row[-1])]
    write_tsv(out / 'summary.tsv', ('organelle', 'pi_populations', 'mean_pi', 'fst_pairs', 'mean_fst'),
              [(args.organelle, len(pi), np.mean(pi) if pi else np.nan, len(fst), np.mean(fst) if fst else np.nan)])


if __name__ == '__main__':
    main()
