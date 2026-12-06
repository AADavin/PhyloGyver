"""How uncertain the gene trees of each family are: one row per family, from its .ale file, its
sample of gene trees, or its clades file.

All three forms count, over the N trees of the sample, every side of every edge of the unrooted
tree: a clade and its complement. A side with 2 to n - 2 of the n genes is one side of an internal
split, and both sides carry the split's count c. A tree of n genes has n - 3 internal splits.

- support: the sum over the internal splits, each once, of c^2 / (N^2 (n - 3)). It is the mean
  over the trees of the mean frequency of their internal splits, and 1 when all N trees agree.
- resolved95: the internal splits held by at least 95% of the trees, over n - 3.
- check: the sum over the internal splits, each once, of c / ((n - 3) N). Each binary tree holds
  n - 3 internal splits, so it is 1 when the file holds every count, unchanged. It is not 1 when
  counts were lost or damaged in the file, for example in a hand-edited clades file. Unresolved
  gene trees are refused, as summarise refuses them, so they never change check.

A family with fewer than 4 genes has no internal split, and a family of one tree has a support of
1 by construction; both are left out.
"""

from __future__ import annotations

import math
from pathlib import Path

from . import bundle as bundles
from . import cut as cut_
from . import summary as summaries
from . import text as rules

COLUMNS = ("family", "genes", "trees", "support", "resolved95", "check")
MIN_GENES = 4
# the first three columns of the section clades: the clade, its genes, the trees that hold it
CLADE_COLUMNS = ("clade", "genes", "trees")


class UncertaintyError(ValueError):
    pass


def measure(genes: int, trees: int, sides) -> tuple[float, float, float]:
    """(support, resolved95, check) from (size, count) for every side of every edge. Sides of 1
    gene, of n - 1 genes and the whole tree are passed over; each internal split comes as two
    sides, so the sums are halved. The counts of a sample are whole numbers, so the sums are exact."""
    n, N = genes, float(trees)
    total = squares = held = 0.0
    for size, count in sides:
        if 2 <= size <= n - 2:
            total += count
            squares += count * count
            # c >= 0.95 N, without the rounding of 0.95
            if 20.0 * count >= 19.0 * N:
                held += 1.0
    k = n - 3
    return squares / 2.0 / (N * N * k), held / 2.0 / k, total / 2.0 / (k * N)


def row(family: str, genes: int, trees: int, values) -> str:
    support, resolved, check = values
    return f"{family}\t{genes}\t{trees}\t{support:.5f}\t{resolved:.5f}\t{check:.4f}"


def check_is_one(values) -> bool:
    """True when check is 1 to 4 decimals, as the row writes it."""
    return f"{values[2]:.4f}" == "1.0000"


def _of_summary(family, s: summaries.Summary):
    """The result of a family read as a summary: of an .ale file or of a sample of gene trees."""
    n = len(s.genes)
    if n < MIN_GENES:
        return ("few genes", family, n)
    if s.trees == 1:
        return ("one tree", family, n)
    sides = ((len(members), count.trees) for members, count in zip(s.sets, s.counts))
    return ("row", family, n, s.trees, measure(n, s.trees, sides), None)


def _of_block(block: bundles.CladesBlock):
    """The result of one block of a clades file, from its line #trees, its genes and the rows of
    its section clades: each row is one side of an edge, with the genes it holds and its trees."""
    family, n = block.family, block.genes
    if block.header.get("#rooted", ["false"])[0] != "false":
        raise UncertaintyError(f"family {family}: the clades file counts rooted trees (#rooted true); uncertainty "
                               "reads clades files of unrooted trees, as phylogyver writes them")
    if "#effective_trees" in block.header:
        raise UncertaintyError(f"family {family}: the clades file counts a sample with weights (#effective_trees), "
                               "which uncertainty does not read")
    said = block.header.get("#trees")
    trees = rules.parse_u64(said[0]) if said and len(said) == 1 else None
    if trees is None or trees < 1:
        raise UncertaintyError(f"family {family}: the clades file needs a line #trees with a whole number of 1 or more")
    if n < MIN_GENES:
        return ("few genes", family, n)
    if trees == 1:
        return ("one tree", family, n)
    if block.clade_columns is None or tuple(block.clade_columns.split("\t")[:3]) != CLADE_COLUMNS:
        raise UncertaintyError(f"family {family}: the section clades starts with the columns "
                               f"{', '.join(CLADE_COLUMNS)}")
    sides = []
    for fields in block.clades:
        count = rules.parse_f64(fields[2]) if len(fields) >= 3 else None
        if count is None or not math.isfinite(count) or count < 0.0:
            raise UncertaintyError(f"family {family}: clade {fields[0]} has no count of trees that is a number of 0 "
                                   "or more")
        sides.append((fields[1].count(",") + 1, count))
    return ("row", family, n, trees, measure(n, trees, sides), None)


def _read(path) -> str:
    with open(path, encoding="utf-8", newline="") as handle:
        return handle.read()


def of_file(path) -> list[tuple]:
    """The results of one input file, one per family: ("row", family, genes, trees, values, path),
    ("few genes", family, genes), ("one tree", family, genes), or ("failed", where, message).

    A file ending in .clades or .clades.gz, or whose text starts with the mark of a clades file, is
    read as a clades file of one family or many, its families named by their lines #family. Any
    other file is one family, named by its file name without its last extension, as summarise
    names it: an .ale file of ALEobserve, or a sample of gene trees, read by the code summarise
    uses. A tree bundle is refused."""
    path = str(path)
    name = Path(path).name
    try:
        if bundles.is_clades_file(name):
            results = _of_clades(path)
        elif name.endswith(bundles.TREE_ENDINGS) or bundles.is_gzip(path):
            return [("failed", path, "a tree bundle, or a gzip file that is no clades file; uncertainty reads "
                     "tree bundles once summarised: give the clades bundles summarise writes")]
        else:
            text = _read(path)
            results = _of_clades(path) if summaries.is_summary(text) else _of_family(path, text)
    except (*cut_._FAMILY_ERRORS, bundles.BundleError, UncertaintyError, OSError, UnicodeDecodeError,
            EOFError) as error:
        return [("failed", path, str(error))]
    # each row with the file it came from
    return [result[:5] + (path,) if result[0] == "row" else result for result in results]


def _of_family(path, text) -> list[tuple]:
    """The one family of an .ale file or of a sample of gene trees, read as summarise reads it."""
    family = cut_.family_name(path)
    found, genes, _ = cut_.summarise_text(text, min_genes=MIN_GENES)
    if found is None:
        return [("few genes", family, genes)]
    return [_of_summary(family, found)]


def _of_clades(path) -> list[tuple]:
    results = []
    for block in bundles.clades_blocks(path):
        try:
            results.append(_of_block(block))
        except UncertaintyError as error:
            results.append(("failed", f"{path}: {block.family}", str(error)))
    return results


def input_files(paths) -> tuple[list[str], int]:
    """The files to read, and the files passed over. A folder gives its files, sorted, but not its
    hidden files and not its tables: files ending in .tsv or .tsv.gz, such as the index.tsv and
    families.tsv that cut and summarise write beside the clades files."""
    found, passed = [], 0
    for path in paths:
        path = Path(path)
        if path.is_dir():
            for p in sorted(path.iterdir()):
                if not p.is_file() or p.name.startswith("."):
                    continue
                if p.name.endswith(bundles.TREE_ENDINGS):
                    passed += 1
                    continue
                found.append(str(p))
        else:
            found.append(str(path))
    return found, passed


def table(results) -> list[str]:
    """The lines of the table, its column names first, one row per family sorted by family. A
    family that comes twice is refused."""
    rows, where = {}, {}
    for result in results:
        if result[0] != "row":
            continue
        _, family, genes, trees, values, path = result
        if family in rows:
            raise UncertaintyError(f"family {family} comes twice, from {where[family]} and from {path}; "
                                   "each family comes once")
        rows[family] = row(family, genes, trees, values)
        where[family] = path
    return ["\t".join(COLUMNS)] + [rows[family] for family in sorted(rows)]
