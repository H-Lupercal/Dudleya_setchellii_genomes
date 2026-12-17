"""Plot one organelle's existing Newick trees, without refitting."""
import argparse
from copy import deepcopy
from pathlib import Path

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import Phylo
from matplotlib.backends.backend_pdf import PdfPages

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
    trees = {}
    for method, filename in [('ml', 'ml.treefile'), ('nj', 'nj.nwk')]:
        tree = Phylo.read(args.trees / filename, 'newick')
        if sorted(t.name for t in tree.get_terminals()) != sorted(tips.index):
            raise ValueError(f'{method} tip IDs differ from eligible samples')
        trees[method] = tree
    return tips, trees


def tree_page(tree, tips, title, units, pdf):
    fig, ax = plt.subplots(figsize=(17, max(6, len(tips) * 0.145 + 2)))
    fig.subplots_adjust(left=0.035, right=0.96, bottom=0.65 / fig.get_figheight(),
                        top=1 - 1.05 / fig.get_figheight())
    # Bio.Phylo computes branch positions and tip order; move only the text.
    with plt.rc_context({'lines.linewidth': 0.65, 'font.size': 7}):
        Phylo.draw(tree, axes=ax, do_show=False, show_confidence=False,
                   label_func=lambda node: node.name if node.is_terminal() else None)
    depths = tree.depths()
    span = max(depths.values()) - min(depths.values()) or 1
    ax.set_xlim(min(depths.values()) - 0.01 * span, max(depths.values()) + 0.65 * span)
    ax.set_ylim(len(tips) + 0.6, 0.4)
    for text in ax.texts:
        sample = text.get_text().strip()
        row = tips.loc[sample]
        x, y = text.get_position()
        start = max(depths.values()) + 0.02 * span
        ax.hlines(y, x, start, color='#bcc7cd', lw=0.35, linestyle=':', zorder=0)
        text.set_x(start)
        text.set_text(f' {row.species:<6} {row.population:<12} {sample}')
        text.set_fontfamily('monospace')
        text.set_color(SPECIES.get(row.species, '#222222'))
    ax.set_xticks(np.linspace(0, max(depths.values()), 5) if units else [])
    ax.set_xlabel('Branch length  /  ' + units if units else 'Topology only: each edge has unit length')
    ax.set_ylabel('')
    ax.set_yticks([])
    ax.spines[:].set_visible(False)
    fig.text(0.035, 1 - 0.38 / fig.get_figheight(), title, size=18, weight='bold')
    fig.text(0.035, 1 - 0.73 / fig.get_figheight(),
             f'{len(tips)} tips   /   Baseline, no rerooting   /   Dotted guides are not branches. '
             'Support labels omitted.   /   Species code   ·   Population   ·   Sample ID')
    pdf.savefig(fig)
    plt.close(fig)


def draw_tree(tree, tips, title, path):
    units = 'substitutions per site' if path.stem == 'ml' else 'p-distance units'
    with path.open('xb') as stream, PdfPages(stream) as pdf:
        if max(tree.depths().values()) > 0:
            tree_page(tree, tips, title + '   /   Scaled', units, pdf)
        # Display near-zero splits without changing the Newick or its tip order.
        topology = deepcopy(tree)
        for node in topology.find_clades():
            node.branch_length = 1 if node is not topology.root else 0
        tree_page(topology, tips, title + '   /   Topology only (not genetic distance)', None, pdf)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--organelle', choices=['cp', 'mt'], required=True)
    for name in ('manifest', 'eligible', 'trees', 'output-dir'):
        parser.add_argument('--' + name, type=Path, required=True)
    args = parser.parse_args()
    tips, trees = load(args)
    out = args.output_dir / args.organelle
    out.mkdir(parents=True, exist_ok=True)
    title = 'Chloroplast' if args.organelle == 'cp' else 'Mitochondrial'
    plt.rcParams['pdf.fonttype'] = 42
    # Avoid leaving half a set if either PDF already exists.
    for filename in ('ml.pdf', 'nj.pdf'):
        if (out / filename).exists():
            raise FileExistsError(out / filename)
    for method, label in [('ml', 'Maximum likelihood'), ('nj', 'Neighbor joining')]:
        draw_tree(trees[method], tips, f'{title}   /   {label}', out / f'{method}.pdf')


if __name__ == '__main__':
    main()