"""Plot one organelle's existing Hudson estimates, without refitting."""
import argparse
from itertools import combinations
from pathlib import Path

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Patch

SPECIES = {'DUSE': '#006b60', 'DUCY': '#3155ac', 'DUAB': '#a2440b',
           'DULA': '#8d3287', 'DUBL': '#825900', 'UNK': '#555968'}


def load(args):
    def table(path):
        return pd.read_csv(path, sep='\t', dtype=str, keep_default_na=False)

    manifest = table(args.manifest).set_index('sample')
    eligible = table(args.eligible).set_index('sample')
    if not manifest.index.is_unique or not eligible.index.is_unique:
        raise ValueError('Duplicate sample IDs')
    # Join by sample ID, never by row order or a prefix in the sample name.
    tips = manifest.loc[eligible.index, ['population', 'species']]
    if not tips.population.equals(eligible.population) or tips.eq('').any().any():
        raise ValueError('Missing or inconsistent sample metadata')
    groups = tips.drop_duplicates().set_index('population').species
    if not groups.index.is_unique:
        raise ValueError('A population has multiple species codes')
    groups = groups.sort_index().sort_values(kind='stable')
    # Require one row per unordered pair, including pairs with undefined FST.
    pairs = table(args.fst)
    keys = list(zip(pairs.population_a, pairs.population_b))
    expected = set(combinations(sorted(groups.index), 2))
    if len(keys) != len(expected) or {tuple(sorted(k)) for k in keys} != expected:
        raise ValueError('Expected all distinct population pairs exactly once')
    matrix = pd.DataFrame(np.nan, index=groups.index, columns=groups.index)
    for (a, b), value in zip(keys, pairs.fst):
        matrix.at[a, b] = matrix.at[b, a] = float(value)
    return groups, matrix


def draw_fst(matrix, groups, title, path):
    # Unknown species are visible in the overview but cannot establish either relationship.
    species = groups.to_numpy()
    known = (species[:, None] != 'UNK') & (species[None, :] != 'UNK')
    same = species[:, None] == species[None, :]
    pages = [('All populations', np.ones_like(same)), ('Within species', known & same),
             ('Between species', known & ~same)]
    cmap = plt.get_cmap('viridis').with_extremes(under='#c03957', bad='#c3cbd2')
    with path.open('xb') as stream, PdfPages(stream) as pdf:
        for heading, include in pages:
            fig, ax = plt.subplots(figsize=(17, 17))
            fig.subplots_adjust(left=0.12, right=0.985, top=0.91, bottom=0.125)
            # A masked cell (gray) is undefined. Cover excluded cells in white.
            labels = [f'{s}  {p}' for p, s in groups.items()]
            sns.heatmap(matrix, ax=ax, cmap=cmap, vmin=0, vmax=1, square=True,
                        xticklabels=labels, yticklabels=labels,
                        cbar_kws={'label': 'Hudson FST', 'shrink': 0.56, 'pad': 0.025, 'fraction': 0.045})
            excluded = ~include | np.eye(len(groups), dtype=bool)
            ax.pcolormesh(np.ma.masked_where(~excluded, excluded.astype(float)),
                          cmap=matplotlib.colors.ListedColormap(['white']), zorder=2)
            ax.tick_params(length=0, labelsize=8)
            ax.set(xlabel='', ylabel='')
            for ticks in (ax.get_xticklabels(), ax.get_yticklabels()):
                for label, code in zip(ticks, species):
                    label.set_color(SPECIES.get(code, '#222222'))
            for i in np.flatnonzero(species[1:] != species[:-1]) + 1:
                ax.axhline(i, color='#83909d', lw=0.6, zorder=3)
                ax.axvline(i, color='#83909d', lw=0.6, zorder=3)
            count = np.triu(include & matrix.notna().to_numpy(), 1).sum()
            fig.text(0.055, 0.958, f'{title}   /   {heading}', size=21, weight='bold')
            fig.text(0.055, 0.931, f'{len(groups)} populations   ·   {count:,} defined pairs   ·   '
                     'Sorted by species code and population. UNK pairs are shown only in the overview.')
            fig.legend(handles=[Patch(color='#c03957', label='Negative estimate'),
                                Patch(color='#c3cbd2', label='Undefined'),
                                Patch(facecolor='white', edgecolor='gray', label='Diagonal or outside selection')],
                       loc='lower center', ncol=3, frameon=False, bbox_to_anchor=(0.5, 0.012))
            pdf.savefig(fig)
            plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--organelle', choices=['cp', 'mt'], required=True)
    for name in ('manifest', 'eligible', 'fst', 'output-dir'):
        parser.add_argument('--' + name, type=Path, required=True)
    args = parser.parse_args()
    groups, matrix = load(args)
    out = args.output_dir / args.organelle
    out.mkdir(parents=True, exist_ok=True)
    title = 'Chloroplast' if args.organelle == 'cp' else 'Mitochondrial'
    plt.rcParams['pdf.fonttype'] = 42
    draw_fst(matrix, groups, f'{title} Hudson FST', out / 'fst.pdf')


if __name__ == '__main__':
    main()