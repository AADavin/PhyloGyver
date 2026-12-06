"""Species trees: picking genomes along a tree, pruning to them, naming internal nodes, and listing
the branches a root can go on."""

from __future__ import annotations

import csv
from collections import Counter

from . import newick
from .newick import Node, Tree


class SpeciesError(ValueError):
    pass


def genomes_of(tree: Tree) -> list[str]:
    """The genomes (leaves), left to right."""
    return [node.name for node in tree.preorder() if not node.children]


def read_names(path) -> list[str]:
    """Names from a file, separated by whitespace (one per line, or several on a line)."""
    with open(path, encoding="utf-8") as handle:
        return handle.read().split()


def pick(tree: Tree, n: int, forced: list[str] | None = None) -> list[str]:
    """N genomes spread evenly along the tree, with the forced ones always in.

    The leaves are taken left to right. Without forced genomes, leaf int(i*step + step/2) is
    taken for i = 0..N-1, with step = leaves / N. With forced genomes, the same rule picks the
    other N - F among the leaves that are not forced.
    """
    tips = genomes_of(tree)
    if len(set(tips)) != len(tips):
        raise SpeciesError("two leaves of the species tree have the same name")
    if n < 1 or n > len(tips):
        raise SpeciesError(f"cannot pick {n} genomes from a tree of {len(tips)}")
    forced_set = set(forced or [])
    unknown = sorted(forced_set - set(tips))
    if unknown:
        raise SpeciesError(f"forced genomes not in the species tree: {', '.join(unknown[:5])}")
    if len(forced_set) > n:
        raise SpeciesError(f"{len(forced_set)} forced genomes do not fit in {n}")
    if forced_set:
        rest = [x for x in tips if x not in forced_set]
        free = n - len(forced_set)
        if free == 0:
            return [x for x in tips if x in forced_set]
        step = len(rest) / free
        keep = set(forced_set) | {rest[int(i * step + step / 2)] for i in range(free)}
    else:
        step = len(tips) / n
        keep = {tips[int(i * step + step / 2)] for i in range(n)}
    return [x for x in tips if x in keep]


def prune(tree: Tree, keep: set[str]) -> Tree:
    """The tree cut to the genomes in `keep`. A node left with one child is joined into its
    parent's edge: the child takes the node's place, the two lengths added. Internal names are
    kept on the nodes that stay."""
    missing = sorted(set(keep) - set(genomes_of(tree)))
    if missing:
        raise SpeciesError(f"genomes not in the species tree: {', '.join(missing[:5])}")
    result: dict[int, Node | None] = {}
    for node in tree.postorder():
        if not node.children:
            if node.name in keep:
                copy = Node()
                copy.name, copy.quoted, copy.length = node.name, node.quoted, node.length
                copy.length_text = node.length_text
                result[id(node)] = copy
            else:
                result[id(node)] = None
            continue
        kids = [result[id(child)] for child in node.children]
        kids = [kid for kid in kids if kid is not None]
        if not kids:
            result[id(node)] = None
        elif len(kids) == 1:
            only = kids[0]
            if node.length is not None:
                only.length = (only.length if only.length is not None else 0.0) + node.length
                only.length_text = None
            result[id(node)] = only
        else:
            copy = Node()
            copy.name, copy.quoted, copy.support = node.name, node.quoted, node.support
            copy.length, copy.length_text = node.length, node.length_text
            copy.children = kids
            for kid in kids:
                kid.parent = copy
            result[id(node)] = copy
    root = result[id(tree.root)]
    if root is None:
        raise SpeciesError("no genome of the species tree is kept")
    root.parent = None
    return Tree(root)


def name_internal(tree: Tree, prefix: str = "b", start: int = 100, root_name: str | None = None) -> Tree:
    """Names every internal node below the root prefix+number, in postorder from `start`. The root
    takes `root_name`, or no name."""
    number = start
    for node in tree.postorder():
        if not node.children:
            continue
        if node is tree.root:
            node.name = root_name or ""
            node.quoted = False
            continue
        node.name = f"{prefix}{number}"
        node.quoted = False
        number += 1
    return tree


def read_taxonomy(path, id_column: str | None = None, lineage_column: str = "GTDB Taxonomy", level: int = 1) -> dict[str, str]:
    """Genome name -> the rank at `level` of its lineage (fields split on ';'), its x__ prefix
    removed. Level 1 of a GTDB lineage is the phylum."""
    with open(path, encoding="utf-8", newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        if rows.fieldnames is None:
            raise SpeciesError(f"{path} is empty")
        key = id_column or rows.fieldnames[0]
        if key not in rows.fieldnames or lineage_column not in rows.fieldnames:
            raise SpeciesError(f"{path} has no column '{key}' or '{lineage_column}'")
        taxa = {}
        for row in rows:
            fields = (row[lineage_column] or "").split(";")
            rank = fields[level].strip() if level < len(fields) else ""
            if len(rank) > 3 and rank[1:3] == "__":
                rank = rank[3:]
            taxa[row[key]] = rank or "unknown"
        return taxa


def describe_groups(names: list[str], taxa: dict[str, str]) -> str:
    counts = Counter(taxa.get(name, "unknown") for name in names)
    return ", ".join(f"{group} ({count})" for group, count in sorted(counts.items(), key=lambda x: (-x[1], x[0])))


def root_positions(tree: Tree, examples: int = 3, taxa: dict[str, str] | None = None) -> list[dict]:
    """One row per branch of the tree: each node below the root, with the clade under it.

    A root placed on a branch puts the clade below on one side and every other genome on the
    other. With a root of two children, its two branches are one edge, so both rows say they are
    the tree's own root.
    """
    below: dict[int, list[str]] = {}
    for node in tree.postorder():
        if not node.children:
            below[id(node)] = [node.name]
        else:
            below[id(node)] = [name for child in node.children for name in below[id(child)]]
    everyone = below[id(tree.root)]
    rows = []
    for node in tree.preorder():
        if node is tree.root:
            continue
        clade = below[id(node)]
        if not node.name:
            raise SpeciesError("a node of the tree has no name; name the internal nodes first (phylogyver name)")
        row = {
            "branch": node.name,
            "genomes_below": len(clade),
            "genomes_above": len(everyone) - len(clade),
            "examples": ",".join(clade[:examples]),
            "given_root": "yes" if node.parent is tree.root and len(tree.root.children) == 2 else "no",
        }
        if taxa is not None:
            row["groups_below"] = describe_groups(clade, taxa)
        rows.append(row)
    return rows


def write_tree(tree: Tree, path, decimals: int | None = 6, internal_names: bool = True) -> None:
    with open(path, "w", encoding="utf-8", newline="") as handle:
        handle.write(newick.write(tree, decimals=decimals, internal_names=internal_names) + "\n")


def _listed(names) -> str:
    shown = list(names[:5])
    more = len(names) - len(shown)
    return ", ".join(shown) if more == 0 else f"{', '.join(shown)} and {more} more"


def _node_in_words(tree: Tree, node: Node) -> str:
    if node is tree.root:
        return "the root"
    if node.name:
        return f"the node '{node.name}'"
    below = sorted(leaf.name for leaf in Tree(node).leaves())
    return f"the node above {_listed(below)}"


def check_species_tree(tree: Tree) -> Tree:
    """The species tree as a reconciliation reads it, or a SpeciesError for one the earlier
    HAMMOND refuses: after nodes of one child are merged, every node has 0 or 2 children (the root
    too), every genome has a name, no genome is named twice, and no genome is named like the
    number an internal branch takes when names clash. The tree is changed in place."""
    tree.suppress_unary()
    nodes = tree.postorder()
    for node in nodes:
        if len(node.children) not in (0, 2):
            raise SpeciesError(
                f"the species tree must be rooted and binary, and {_node_in_words(tree, node)} "
                f"has {len(node.children)} children")
    leaves = sorted((node for node in nodes if not node.children), key=lambda node: node.name)
    if any(not leaf.name for leaf in leaves):
        raise SpeciesError("every genome of the species tree needs a name")
    twice = sorted({a.name for a, b in zip(leaves, leaves[1:]) if a.name == b.name})
    if twice:
        raise SpeciesError(
            f"the genomes of the species tree must have unique names, and the tree names {_listed(twice)} twice")
    # ALE's numbering: a parent takes the next number as soon as both its children have one
    number = {id(leaf): k for k, leaf in enumerate(leaves)}
    order = list(leaves)
    generation = list(leaves)
    while generation:
        following = []
        for node in generation:
            parent = node.parent
            if parent is None:
                continue
            kids = parent.children
            sister = kids[1] if kids[0] is node else kids[0]
            if id(parent) not in number and id(sister) in number:
                number[id(parent)] = len(order)
                order.append(parent)
                following.append(parent)
        generation = following
    genomes = len(leaves)
    n = len(order)
    names = [node.name if (e < genomes or node.name) else str(e) for e, node in enumerate(order)]
    if len(set(names)) != n:
        names = [node.name if e < genomes else str(e) for e, node in enumerate(order)]
        if len(set(names)) != n:
            internal = set(names[genomes:])
            clash = next((name for name in names[:genomes] if name in internal), "")
            raise SpeciesError(f"the genome '{clash}' is named like the number of an internal branch; rename it")
    return tree


def read_species_tree(path) -> Tree:
    """Reads a species tree (Newick or Nexus) and checks it as a reconciliation reads it."""
    tree = newick.read(path)
    try:
        return check_species_tree(tree)
    except SpeciesError as error:
        raise SpeciesError(f"{path}: {error}") from None
