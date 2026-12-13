#!/usr/bin/env python3
"""Infer one organelle's maximum-likelihood tree from an aligned DNA FASTA.

Choose cp or mt explicitly. IQ-TREE writes to OUTPUT_DIR/<organelle>/ml.*.
Build a Neighbor Joining tree (nj.nwk) by supplying a matrix with
--distance-matrix or explicitly requesting hard-call --compute-p-distance.
These are separate from the model-based distances emitted by IQ-TREE.
"""
import argparse
import csv
import math
import subprocess
from pathlib import Path

from Bio import AlignIO, Phylo
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

from sample_distances import write_distances


def read_distances(path, samples):
    """Validate the matrix and translate it to Biopython's lower triangle."""
    with path.open(newline='') as handle:
        reader = csv.reader(handle, delimiter='\t')
        header, rows = next(reader, []), list(reader)
    names = header[1:]
    if header[:1] != ['sample_id'] or set(names) != samples or len(names) != len(samples):
        raise ValueError('Distance matrix columns must match the alignment sample IDs.')
    if any(len(row) != len(header) for row in rows) or [row[0] for row in rows] != names:
        raise ValueError('Distance matrix rows must match the columns in order.')
    values = [[float(value) for value in row[1:]] for row in rows]
    for i, row in enumerate(values):
        if row[i] != 0 or any(not math.isfinite(x) or x < 0 for x in row):
            raise ValueError('Distances must be finite and nonnegative, with a zero diagonal.')
        if any(not math.isclose(row[j], values[j][i]) for j in range(i)):
            raise ValueError('Distance matrix must be symmetric.')
    return DistanceMatrix(names, [row[:i + 1] for i, row in enumerate(values)])


def main():
    # Let the caller specify model and support settings rather than silently
    # carrying scientific parameters over from the archived analysis.
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--organelle', choices=('cp', 'mt'), required=True)
    parser.add_argument('--alignment', type=Path, required=True)
    distance = parser.add_mutually_exclusive_group()
    distance.add_argument('--distance-matrix', type=Path, help='Square TSV with sample_id first.')
    distance.add_argument('--compute-p-distance', action='store_true',
                          help='Use the proportion of mismatches at jointly called A/C/G/T sites.')
    parser.add_argument('--model', required=True, help='IQ-TREE model, e.g. MFP for model selection.')
    parser.add_argument('--ufboot', type=int, default=0, help='Ultrafast bootstrap replicates; 0 disables.')
    parser.add_argument('--shalrt', type=int, default=0, help='SH-aLRT replicates; 0 disables.')
    parser.add_argument('--threads', type=int, default=1)
    parser.add_argument('--seed', type=int, default=42)
    parser.add_argument('--output-dir', type=Path, required=True)
    args = parser.parse_args()
    if args.threads < 1 or min(args.ufboot, args.shalrt) < 0:
        parser.error('Threads must be positive and support counts cannot be negative.')

    # Validate sample labels before launching external software. A new output
    # directory prevents mixing files from different runs for the same organelle.
    alignment = AlignIO.read(args.alignment, 'fasta')
    samples = {record.id for record in alignment}
    if len(samples) != len(alignment) or len(samples) < 3:
        parser.error('A tree needs at least three samples with unique IDs.')
    matrix = read_distances(args.distance_matrix, samples) if args.distance_matrix else None
    out = args.output_dir / args.organelle
    out.mkdir(parents=True, exist_ok=False)
    if args.compute_p_distance:
        # Save the matrices before validating them for NJ. Pairs with no
        # overlap remain NaN in the TSV and must not turn into zero distance.
        write_distances(alignment, out)
        matrix = read_distances(out / 'p_distance.tsv', samples)

    # IQ-TREE does ML inference; Biopython reads back the result and handles NJ.
    # Heavily masked DNA may have enough Ns to defeat auto-detection.
    command = ['iqtree3', '-s', str(args.alignment), '-st', 'DNA', '-m', args.model, '-T', str(args.threads),
               '--seed', str(args.seed), '--prefix', str(out / 'ml')]
    if args.ufboot:
        command.extend(['-B', str(args.ufboot)])
    if args.shalrt:
        command.extend(['--alrt', str(args.shalrt)])
    subprocess.run(command, check=True)
    tree = Phylo.read(out / 'ml.treefile', 'newick')
    labels = [leaf.name for leaf in tree.get_terminals()]
    if len(labels) != len(samples) or set(labels) != samples:
        raise ValueError('IQ-TREE terminal labels do not match the input alignment.')
    if matrix is not None:
        Phylo.write(DistanceTreeConstructor().nj(matrix), out / 'nj.nwk', 'newick')


if __name__ == '__main__':
    main()
