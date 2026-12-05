"""Comparative-analysis invariants and tree operations."""

from __future__ import annotations

import copy
from pathlib import Path

from Bio import Phylo


def expected_pair_count(population_count: int) -> int:
    if population_count < 0:
        raise ValueError("population_count must be nonnegative")
    return population_count * (population_count - 1) // 2


def validate_resampling_spec(*, site_draws: int, site_seed: int, pi_draws: int, pi_seed: int, common_n: int) -> None:
    observed = (site_draws, site_seed, pi_draws, pi_seed, common_n)
    required = (1000, 424200, 1000, 424201, 4)
    if observed != required:
        raise ValueError(f"Resampling specification changed: observed={observed}, required={required}")


def _support_pair(name: str | None) -> tuple[float, float]:
    if not name or "/" not in name:
        return 0.0, 0.0
    try:
        left, right = name.split("/", 1)
        return float(left), float(right)
    except ValueError:
        return 0.0, 0.0


def _canonical_split(side: set[str], taxa: set[str]) -> frozenset[str] | None:
    complement = taxa - side
    if len(side) < 2 or len(complement) < 2:
        return None
    canonical = side if (len(side), sorted(side)) <= (len(complement), sorted(complement)) else complement
    return frozenset(canonical)


def supported_contracted_tree(path: Path, taxa: set[str]):
    """Read, prune, and contract an unrooted IQ-TREE topology."""
    tree = Phylo.read(path, "newick")
    terminal_names = [terminal.name for terminal in tree.get_terminals()]
    if len(terminal_names) != len(set(terminal_names)):
        raise ValueError(f"Tree contains duplicate terminal names: {path}")
    if not taxa <= set(terminal_names):
        raise ValueError(f"Tree is missing requested shared taxa: {path}")
    strongest_support: dict[frozenset[str], tuple[float, float]] = {}
    for clade in tree.get_nonterminals(order="postorder"):
        side = {terminal.name for terminal in clade.get_terminals()} & taxa
        split = _canonical_split(side, taxa)
        if split is None:
            continue
        support = _support_pair(clade.name)
        previous = strongest_support.get(split)
        if previous is None or (min(support), *support) > (min(previous), *previous):
            strongest_support[split] = support
    supported_splits = {
        split for split, (sh_alrt, ufboot) in strongest_support.items() if sh_alrt >= 80 and ufboot >= 95
    }
    for terminal in list(tree.get_terminals()):
        if terminal.name not in taxa:
            tree.prune(terminal)
    changed = True
    while changed:
        changed = False
        for clade in list(tree.get_nonterminals(order="postorder")):
            if clade is tree.root:
                continue
            side = {terminal.name for terminal in clade.get_terminals()}
            split = _canonical_split(side, taxa)
            if split is not None and split not in supported_splits:
                tree.collapse(clade)
                changed = True
                break
            if split is not None:
                sh_alrt, ufboot = strongest_support[split]
                clade.name = f"{sh_alrt:g}/{ufboot:g}"
    tree.rooted = False
    return tree


def unrooted_splits(tree) -> set[frozenset[str]]:
    terminals = {tip.name for tip in tree.get_terminals()}
    splits: set[frozenset[str]] = set()
    for clade in tree.get_nonterminals():
        split = _canonical_split({tip.name for tip in clade.get_terminals()}, terminals)
        if split is not None:
            splits.add(split)
    return splits


def normalized_unrooted_rf(left, right) -> tuple[int, int, float]:
    left_taxa = {tip.name for tip in left.get_terminals()}
    right_taxa = {tip.name for tip in right.get_terminals()}
    if left_taxa != right_taxa:
        raise ValueError("RF trees do not have identical taxon sets")
    a, b = unrooted_splits(left), unrooted_splits(right)
    numerator = len(a - b) + len(b - a)
    denominator = len(a) + len(b)
    return numerator, denominator, numerator / denominator if denominator else 0.0


def prune_copy(tree, taxa: set[str]):
    result = copy.deepcopy(tree)
    for terminal in list(result.get_terminals()):
        if terminal.name not in taxa:
            result.prune(terminal)
    return result
