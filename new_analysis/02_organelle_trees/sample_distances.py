"""Write hard-call genetic distance and shared-callability matrices from a DNA alignment."""
import csv
from itertools import combinations

import numpy as np


def pack_bases(sequence):
    """Represent each called base by a bitset; gaps and ambiguous bases are uncalled."""
    bases = np.frombuffer(str(sequence).upper().encode('ascii'), dtype=np.uint8)
    masks = tuple(int.from_bytes(np.packbits(bases == base).tobytes(), 'big') for base in b'ACGT')
    a, c, g, t = masks
    return masks, a | c | g | t


def write_distances(alignment, output):
    """Calculate uncorrected p-distance using each pair's jointly called sites."""
    names = [record.id for record in alignment]
    packed = [pack_bases(record.seq) for record in alignment]
    sites = np.diag([called.bit_count() for _, called in packed])
    distances = np.zeros((len(names), len(names)), dtype=float)
    differences = np.zeros_like(sites)

    # Bit operations compare many alignment columns at once. Compare each
    # unordered pair only once, then mirror the values across the diagonal.
    for i, j in combinations(range(len(names)), 2):
        left, left_called = packed[i]
        right, right_called = packed[j]
        shared = (left_called & right_called).bit_count()
        matches = sum((a & b).bit_count() for a, b in zip(left, right, strict=True))
        sites[i, j] = sites[j, i] = shared
        differences[i, j] = differences[j, i] = shared - matches
        distances[i, j] = distances[j, i] = (shared - matches) / shared if shared else np.nan

    # Keep the denominator alongside p-distance so small overlaps can be audited.
    for filename, matrix in (('p_distance.tsv', distances), ('sites_compared.tsv', sites),
                             ('differences.tsv', differences)):
        with (output / filename).open('w', newline='') as handle:
            writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
            writer.writerow(['sample_id', *names])
            writer.writerows([name, *row] for name, row in zip(names, matrix, strict=True))
