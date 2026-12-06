"""Gene-tree summaries: the counts of the clades and splits of a family's sample of gene trees, in
the clades file that HAMMOND reads (first line `#hammond-clades`, format version 3). Version 3 is
version 2 with two more header lines: `#family`, the family's name, and `#genomes`, the genomes of
the summary's genes.

It ports what the earlier HAMMOND's observe does with a species tree: the summary file, an ALE
`.ale` file read as a summary, a summary cut to some of its genes, and the counts of a sample of
binary gene trees read unrooted. The arithmetic is done in the same order, so the numbers come out
bit for bit the same.

A clade is a tuple of gene numbers, sorted. Clades are ordered smallest first, then by their
gene numbers, and the whole tree comes last.
"""

from __future__ import annotations

import math
import os
import re

from . import __version__
from .newick import Tree
from . import text as rules
from .numbers import shortest

MARK = "#hammond-clades"
FORMAT = 3
# the marks of the summary files written before the clades file, as HAMMOND knows them: '#NAME' and
# this ending, NAME one or more lowercase ASCII letters, such as #hammond-gene-tree-summary.
# phylogyver refuses a file that starts with one as input, and writes none of them
OLD_MARK_END = "-gene-tree-summary"
OLD_MARK = re.compile("#[a-z]+" + re.escape(OLD_MARK_END))
# the byte order mark, as text: a family file may start with one; no line of a clades file starts with one
BOM = "\ufeff"
# the ending of a clades file, of one family or of many
ENDING = ".clades"
# the line of column names of the section genes; index refuses a section genes without it
GENES_COLUMNS = "gene\tname\tquoted"
WRITER = f"phylogyver {__version__}"

ALE_MARK = "#constructor_string"
ROOM = 1e-9


class SummaryError(ValueError):
    pass


def genome_part(gene: str, separators: str = "_@") -> str:
    """The genome of a gene: the part of its name before the first separator."""
    for k, c in enumerate(gene):
        if c in separators:
            return gene[:k]
    return gene


def genome_of(gene: str, quoted: bool, separators: str) -> str:
    """A name that stood in quotes is a genome whole; otherwise the part before a separator."""
    return gene if quoted else genome_part(gene, separators)


def family_line(name: str | None) -> str:
    """The name of a family as the line #family holds it: one field, not empty, with no tab, no
    line break and no mark's text."""
    if name is None:
        raise SummaryError("a clades file is written with the name of its family")
    if not name or any(c in name for c in "\t\n\r"):
        raise SummaryError(
            f"the family name {name!r} is empty or holds a tab or a line break, which the line #family "
            "of a clades file cannot keep; rename the family")
    mark = mark_in(name)
    if mark is not None:
        raise SummaryError(
            f"the family name {name!r} holds the text {mark}, a mark of a clades file; 'phylogyver index' "
            "refuses a line that holds a mark after its start, so rename the family")
    return name


def mark_in(name: str, start: int = 0) -> str | None:
    """The mark of a clades file, or an older mark, whose text a name holds from `start` on, or None."""
    if "#" not in name:
        return None
    if name.find(MARK, start) != -1:
        return MARK
    old = OLD_MARK.search(name, start)
    return old.group(0) if old else None


def mark_at_start(line: str) -> str | None:
    """The mark of a clades file, or an older mark, that a line starts with, or None."""
    if line.startswith(MARK):
        return MARK
    old = OLD_MARK.match(line)
    return old.group(0) if old else None


class Count:
    """What the sample says about one clade: the trees that hold it, the mean length of the branch
    above it, the spread of that length, and the trees that gave a length."""

    __slots__ = ("trees", "mean", "spread", "with_length")

    def __init__(self, trees=0.0, mean=0.0, spread=0.0, with_length=0.0):
        self.trees = trees
        self.mean = mean
        self.spread = spread
        self.with_length = with_length

    def __eq__(self, other):
        return (self.trees, self.mean, self.spread, self.with_length) == (
            other.trees, other.mean, other.spread, other.with_length)

    def __repr__(self):
        return f"Count({self.trees}, {self.mean}, {self.spread}, {self.with_length})"


class Summary:
    def __init__(self, genes, quoted, trees, effective, rooted, widest_node, sets, counts, shown,
                 spread_known=True, cut=None, separators="_@", family=None):
        self.genes: list[str] = genes
        self.quoted: list[bool] = quoted
        self.trees: int = trees
        self.effective: float = effective
        self.rooted: bool = rooted
        self.widest_node: int = widest_node
        self.sets: list[tuple] = sets
        self.counts: list[Count] = counts
        self.shown: list[list] = shown
        self.spread_known = spread_known
        # (genes dropped, sorted genome names) after a cut to a subtree
        self.cut: tuple[int, list[str]] | None = cut
        # the characters that end the genome part of a gene name, for the line #genomes
        self.separators = separators
        # the family's name, for the line #family; a summary is written only with one
        self.family: str | None = family
        self.check()

    def check(self):
        if not self.genes or not self.sets:
            raise SummaryError("the clades file holds no gene and no clade")
        if len(set(self.genes)) != len(self.genes):
            raise SummaryError("the genes of a clades file must have unique names")
        if self.sets[-1] != tuple(range(len(self.genes))):
            raise SummaryError("the last clade of a clades file is the whole tree, which holds every gene")
        limit = self.trees * (1.0 + 1e-9)
        for clade, members in enumerate(self.sets):
            if self.counts[clade].trees > limit:
                raise SummaryError(f"clade {clade} is held by more trees than the clades file has")
            if (len(members) == 1) != (not self.shown[clade]):
                raise SummaryError(f"clade {clade} must have splits unless it is one gene, and none if it is")

    @property
    def n_splits(self) -> int:
        return sum(len(splits) for splits in self.shown)

    def genomes(self) -> list[str]:
        """The genomes of the genes, sorted by byte (code-point order is UTF-8 byte order), each once.
        A genome name that is empty or holds a tab or a line break is refused: the #genomes line
        separates the names with tabs."""
        gene_of: dict[str, str] = {}
        for name, quoted in zip(self.genes, self.quoted):
            gene_of.setdefault(genome_of(name, quoted, self.separators), name)
        for genome in sorted(gene_of):
            if not genome or any(c in genome for c in "\t\n\r"):
                raise SummaryError(
                    f"the gene {gene_of[genome]!r} names the genome {genome!r}, which is empty or holds a tab "
                    "or a line break; the #genomes line of a clades file cannot keep it, so rename that gene")
        return sorted(gene_of)

    def check_marks(self) -> None:
        """Refuses a gene name, or the genome of a gene the cut dropped, that holds a mark's text:
        'phylogyver index' refuses a line that holds a mark after its start, so no such clades file
        is written. The family name is checked by family_line."""
        for name in self.genes:
            mark = mark_in(name)
            if mark is not None:
                raise SummaryError(
                    f"family {self.family}: the gene name {name!r} holds the text {mark}, a mark of a clades file; "
                    "'phylogyver index' refuses a line that holds a mark after its start, so rename that gene")
        for genome in (self.cut[1] if self.cut is not None else ()):
            mark = mark_in(genome)
            if mark is not None:
                raise SummaryError(
                    f"family {self.family}: the genome {genome!r} of a dropped gene holds the text {mark}, a mark of "
                    "a clades file; 'phylogyver index' refuses a line that holds a mark after its start, so rename "
                    "the genes of that genome")

    def to_text(self) -> str:
        family = family_line(self.family)
        self.check_marks()
        lines = [f"{MARK}\t{FORMAT}\t{WRITER}", f"#family\t{family}",
                 "\t".join(["#genomes", *self.genomes()]), f"#trees\t{self.trees}"]
        if self.effective != float(self.trees):
            lines.append(f"#effective_trees\t{shortest(self.effective)}")
        lines.append(f"#rooted\t{'true' if self.rooted else 'false'}")
        lines.append("#reroot\tnone")
        lines.append(f"#one_root\t{'true' if self.rooted else 'false'}")
        lines.append(f"#widest_node\t{self.widest_node}")
        if not self.spread_known:
            lines.append("#spread_known\tno")
        if self.cut is not None:
            genes, genomes = self.cut
            lines.append(f"#genes_outside\t{genes}")
            lines.append("\t".join(["#genomes_outside", *genomes]))
        lines.append(f"#clades\t{len(self.sets)}")
        lines.append(f"#splits\t{self.n_splits}")
        lines.append("#section\tgenes")
        lines.append(GENES_COLUMNS)
        for number, name in enumerate(self.genes):
            lines.append(f"{number}\t{name}\t{'yes' if self.quoted[number] else 'no'}")
        lines.append("#section\tclades")
        lines.append("clade\tgenes\ttrees\tmean_length\tlength_spread\tlengths_missing")
        for clade, (members, count) in enumerate(zip(self.sets, self.counts)):
            lines.append(
                f"{clade}\t{','.join(map(str, members))}\t{shortest(count.trees)}\t{shortest(count.mean)}"
                f"\t{shortest(count.spread)}\t{shortest(count.trees - count.with_length)}"
            )
        lines.append("#section\tsplits")
        lines.append("clade\tchild_a\tchild_b\ttrees")
        for clade, splits in enumerate(self.shown):
            for (a, b), times in splits:
                lines.append(f"{clade}\t{a}\t{b}\t{shortest(times)}")
        return "\n".join(lines) + "\n"

    def write(self, path) -> None:
        """Writes the file beside its place and renames it, so a stopped command leaves no half file."""
        text = self.to_text()
        part = str(path) + ".part"
        with open(part, "w", encoding="utf-8", newline="") as handle:
            handle.write(text)
        os.replace(part, path)


def _sort_key(members):
    return (len(members), members)


# ---------------------------------------------------------------------------------------------
# ALE's .ale files

def is_ale(text: str) -> bool:
    return rules.trim_start(text).startswith(ALE_MARK)


def is_summary(text: str) -> bool:
    """True for a clades file, and for a file under one of the older marks, also after a byte
    order mark at the start of the file."""
    return mark_at_start(rules.trim_start(text.removeprefix(BOM))) is not None


def ale_genes(text: str) -> list[str] | None:
    """The gene names of an .ale file, from its #leaf-id section, read line by line as the whole
    file is read; None when the file has no such section, which the whole read then explains."""
    fast = not rules.has_python_only_space(text)
    names = []
    inside = found = False
    for raw in rules.lines(text):
        line = rules.trim(raw)
        if not line:
            continue
        if line.startswith("#"):
            inside = line == "#leaf-id"
            found = found or inside
            continue
        if inside:
            fields = rules.split_whitespace(line, fast)
            names.append(fields[0])
    return names if found else None


def _agrees(a: float, b: float) -> bool:
    return abs(a - b) <= ROOM * max(abs(a), abs(b), 1.0)


def _number(word: str, what: str) -> float:
    found = rules.parse_f64(word)
    if found is None:
        raise SummaryError(f"{what} is a number, not '{word}'")
    if not math.isfinite(found) or found < 0.0:
        raise SummaryError(f"{what} is 0 or more, not '{word}'")
    return found


def _id(word: str, what: str) -> int:
    found = rules.parse_u64(word)
    if found is None:
        raise SummaryError(f"{what} is a whole number, not '{word}'")
    return found


_SECTIONS = {
    "#constructor_string", "#observations", "#Bip_counts", "#Bip_bls", "#Dip_counts",
    "#last_leafset_id", "#leaf-id", "#set-id", "#END",
}
POINTS = "#Bip_length_points"


def parse_ale(text: str) -> Summary:
    """An .ale file of ALE's ALEobserve, read as the summary of the sample it counted.

    ALE's trees are unrooted, so the summary is one of trees read with every rooting. The file
    holds no spread of a clade's length, so the spread is said to be unknown. An .ale file with
    length points (a #Bip_length_points section) is refused.

    The file is read as the earlier HAMMOND reads it: lines end at a line feed (a lone carriage return
    ends none), each line is trimmed of Unicode whitespace, and numbers follow Rust's grammar.
    """
    section = None
    observations = None
    counts: dict[int, float] = {}
    lengths: dict[int, float] = {}
    splits: list[tuple[int, int, int, float]] = []
    leaves: list[tuple[str, int]] = []
    sets: list[tuple[int, list[int]]] = []
    fast = not rules.has_python_only_space(text)
    for number, raw in enumerate(rules.lines(text), start=1):
        line = rules.trim(raw)
        if not line:
            continue
        try:
            if line.startswith("#"):
                if line == POINTS:
                    raise SummaryError(
                        "this .ale file holds length points (#Bip_length_points), which phylogyver "
                        "does not read; give the gene trees, or an .ale file of ALE's ALEobserve")
                if line not in _SECTIONS:
                    raise SummaryError(f"the heading '{line}' is none that ALE writes in an .ale file")
                section = line
                continue
            if section is None:
                raise SummaryError("an .ale file starts with '#constructor_string'")
            if section in ("#constructor_string", "#last_leafset_id"):
                continue
            if section == "#END":
                raise SummaryError("a line comes after #END")
            if section == "#set-id":
                head, colon, rest = line.partition(":")
                if not colon:
                    raise SummaryError("a row of #set-id holds a set id, a colon and the leaf ids of the set")
                key = _id(rules.trim(head), "a set id")
                members = [_id(word, "a leaf id") for word in rules.split_whitespace(rest, fast)]
                if not members:
                    raise SummaryError(f"set {key} holds no gene")
                sets.append((key, members))
                continue
            fields = rules.split_whitespace(line, fast)
            if section == "#observations":
                if len(fields) != 1:
                    raise SummaryError("#observations holds one number")
                observations = _number(fields[0], "the trees of the sample")
            elif section == "#Bip_counts":
                if len(fields) != 2:
                    raise SummaryError("a row of #Bip_counts holds a set id and the trees that hold the set")
                key = _id(fields[0], "a set id")
                value = _number(fields[1], "the trees that hold a set")
                if key in counts:
                    raise SummaryError(f"set {key} is counted twice")
                counts[key] = value
            elif section == "#Bip_bls":
                if len(fields) != 2:
                    raise SummaryError("a row of #Bip_bls holds a set id and the summed length above the set")
                key = _id(fields[0], "a set id")
                length = rules.parse_f64(fields[1])
                if length is None:
                    raise SummaryError(f"'{fields[1]}' is not a summed length")
                if not math.isfinite(length):
                    raise SummaryError(f"the summed length above set {key} must be a finite number")
                if key in lengths:
                    raise SummaryError(f"set {key} has two summed lengths")
                lengths[key] = length
            elif section == "#Dip_counts":
                if len(fields) != 4:
                    raise SummaryError("a row of #Dip_counts holds a set id, its two child set ids and a count")
                splits.append((_id(fields[0], "a set id"), _id(fields[1], "a child set id"),
                               _id(fields[2], "a child set id"), _number(fields[3], "the trees that show a split")))
            elif section == "#leaf-id":
                if len(fields) != 2:
                    raise SummaryError("a row of #leaf-id holds a gene name and its id")
                leaves.append((fields[0], _id(fields[1], "a leaf id")))
        except SummaryError as error:
            raise SummaryError(f"line {number}: {error}") from None
    if section != "#END":
        raise SummaryError("the file does not end with #END, so it is not a whole .ale file")
    if observations is None:
        raise SummaryError("the file does not say how many trees it observed")
    if observations < 1.0 or observations != int(observations):
        raise SummaryError(f"the trees of the sample are a whole number of at least 1, not {observations}")
    trees = int(observations)

    # the genes in the order of their leaf ids
    n = len(leaves)
    if n == 0:
        raise SummaryError("the file names no gene under #leaf-id")
    genes: list[str | None] = [None] * n
    for name, leaf in leaves:
        if leaf < 1 or leaf > n:
            raise SummaryError(f"gene '{name}' has the leaf id {leaf}, and the leaf ids go from 1 to {n}")
        if genes[leaf - 1] is not None:
            raise SummaryError(f"two genes have the leaf id {leaf}")
        genes[leaf - 1] = name

    # every set by its id, as sorted gene numbers from 0, with a bit mask for the complements
    set_of: dict[int, tuple] = {}
    mask_of: dict[int, int] = {}
    id_of_mask: dict[int, int] = {}
    for key, members in sets:
        mask = 0
        for leaf in members:
            if leaf < 1 or leaf > n:
                raise SummaryError(f"set {key} names leaf {leaf}, and the leaf ids go from 1 to {n}")
            mask |= 1 << (leaf - 1)
        ordered = tuple(sorted(leaf - 1 for leaf in members))
        if len(ordered) != bin(mask).count("1"):
            raise SummaryError(f"set {key} names a leaf twice")
        if len(ordered) == n:
            raise SummaryError(f"set {key} holds every gene, and ALE numbers no such set")
        if key in set_of:
            raise SummaryError(f"set {key} is listed twice")
        if mask in id_of_mask:
            raise SummaryError(f"sets {id_of_mask[mask]} and {key} hold the same genes")
        set_of[key] = ordered
        mask_of[key] = mask
        id_of_mask[mask] = key
    for key in list(counts) + list(lengths):
        if key not in set_of:
            raise SummaryError(f"set {key} is counted, and #set-id does not say which genes it holds")

    # the trees that hold each set; a set of one gene is in every tree
    held: dict[int, float] = {}
    for key, members in set_of.items():
        count = counts.get(key)
        if len(members) == 1:
            if count is None:
                count = float(trees)
            elif not _agrees(count, float(trees)):
                raise SummaryError(f"set {key} is one gene, which every tree holds, and it is counted in {count} of {trees} trees")
        elif count is None:
            raise SummaryError(f"set {key} holds {len(members)} genes and no tree is counted for it")
        if count <= 0.0 or count > trees * (1.0 + ROOM):
            raise SummaryError(f"set {key} is held by {count} trees, of {trees}")
        held[key] = count

    full = (1 << n) - 1
    for key in set_of:
        other = id_of_mask.get(full ^ mask_of[key])
        if other is None:
            raise SummaryError(f"set {key} has no complement in the file")
        if not _agrees(held[key], held[other]):
            raise SummaryError(f"set {key} and its complement, set {other}, are held by different numbers of trees")

    # the clades in order, the whole tree last
    ordered_ids = sorted(set_of, key=lambda key: _sort_key(set_of[key]))
    ordered_sets = [set_of[key] for key in ordered_ids] + [tuple(range(n))]
    place_of_id = {key: k for k, key in enumerate(ordered_ids)}
    last = len(ordered_sets) - 1

    without_lengths = all(total == 0.0 for total in lengths.values())
    clade_counts: list[Count] = []
    shown: list[list] = [[] for _ in ordered_sets]
    for k, key in enumerate(ordered_ids):
        count = held[key]
        total = lengths.get(key)
        if total is None:
            raise SummaryError(f"set {key} has no summed length under #Bip_bls, and ALE writes one for every set")
        clade_counts.append(Count(count, total / count, 0.0, 0.0 if without_lengths else count))
        # one rooting per unordered pair of a set and its complement
        other = id_of_mask[full ^ mask_of[key]]
        if set_of[key] <= set_of[other]:
            shown[last].append(((k, place_of_id[other]), count))
    clade_counts.append(Count(float(trees), 0.0, 0.0, 0.0))

    split_trees: dict[int, float] = {}
    for key, a, b, count in splits:
        if key not in set_of or a not in set_of or b not in set_of:
            raise SummaryError(f"the split of set {key} into sets {a} and {b} names a set that #set-id does not list")
        if mask_of[a] & mask_of[b] or mask_of[a] | mask_of[b] != mask_of[key]:
            raise SummaryError(f"sets {a} and {b} do not divide the genes of set {key} between them")
        if count <= 0.0:
            raise SummaryError(f"the split of set {key} into sets {a} and {b} is shown by {count} trees")
        split_trees[key] = split_trees.get(key, 0.0) + count
        first, second = (a, b) if set_of[a] <= set_of[b] else (b, a)
        shown[place_of_id[key]].append(((place_of_id[first], place_of_id[second]), count))
    for key, members in set_of.items():
        if len(members) > 1 and not _agrees(split_trees.get(key, 0.0), held[key]):
            raise SummaryError(f"the splits of set {key} are shown by {split_trees.get(key, 0.0)} trees and the set is held by {held[key]}")
    rootings = sum(count for _, count in shown[last])
    edges = 0 if n < 2 else 2 * n - 3
    if not _agrees(rootings, float(trees * edges)):
        raise SummaryError(f"the sets of the file give the whole tree {rootings} rootings, and {trees} trees of {n} genes have {trees * edges}")
    for splits_of_clade in shown:
        splits_of_clade.sort(key=lambda split: split[0])
    return Summary(
        genes=list(genes), quoted=[False] * n, trees=trees, effective=float(trees), rooted=False,
        widest_node=0, sets=ordered_sets, counts=clade_counts, shown=shown, spread_known=False,
    )


# ---------------------------------------------------------------------------------------------
# a summary kept to some of its genes

class _Gathered:
    __slots__ = ("trees", "length", "chain", "last", "splits")

    def __init__(self):
        self.trees = 0.0
        self.length = 0.0
        self.chain = 0
        self.last = Count()
        self.splits: dict = {}


def _divide(a: float, b: float) -> float:
    """a / b as IEEE floats divide, with no error for a division by 0."""
    if b == 0.0:
        if a == 0.0 or math.isnan(a):
            return math.nan
        return math.copysign(math.inf, a) * math.copysign(1.0, b)
    return a / b


def _ordered(a, b):
    return (a, b) if a <= b else (b, a)


def keep_genes(summary: Summary, keep) -> Summary | None:
    """The summary cut to the genes `keep(name, quoted)` says yes to, as if every tree of the
    sample had been cut to them and summarised again. `None` when no gene is kept.

    A clade of the cut trees gathers the clades of the whole trees that cut to it. Its trees are
    the trees that split it with kept genes on both sides. A branch the cut joined gets the summed
    lengths of its parts over the trees that hold it, and its spread is then unknown.
    """
    n = len(summary.genes)
    number = [-1] * n
    genes, quoted = [], []
    for k, name in enumerate(summary.genes):
        if keep(name, summary.quoted[k]):
            number[k] = len(genes)
            genes.append(name)
            quoted.append(summary.quoted[k])
    m = len(genes)
    if m == 0:
        return None
    if m == n:
        return summary
    counts = summary.counts
    whole = len(summary.sets) - 1
    n_trees = float(summary.trees)
    every_length = summary.widest_node == 0 and all(count.with_length == count.trees for count in counts[:whole])
    cut = []
    for members in summary.sets:
        cut.append(tuple([x for x in map(number.__getitem__, members) if x >= 0]))
    gathered: dict[tuple, _Gathered] = {}
    rooted = summary.rooted
    for k, members in enumerate(cut):
        if not members:
            continue
        if not rooted and len(members) == m:
            continue
        entry = gathered.get(members)
        if entry is None:
            entry = gathered[members] = _Gathered()
        entry.chain += 1
        count = counts[k]
        entry.last = count
        entry.length += count.mean * count.with_length
        if len(summary.sets[k]) == 1:
            entry.trees += count.trees
            continue
        for (a, b), times in summary.shown[k]:
            side_a, side_b = cut[a], cut[b]
            if not side_a or not side_b:
                continue
            entry.trees += times
            key = _ordered(side_a, side_b)
            entry.splits[key] = entry.splits.get(key, 0.0) + times
    if not rooted:
        everyone = tuple(range(m))
        splits = {}
        for side in sorted(gathered):
            inside = set(side)
            rest = tuple(g for g in everyone if g not in inside)
            key = _ordered(side, rest)
            if key not in splits:
                splits[key] = gathered[side].trees
        top = _Gathered()
        top.trees = n_trees
        top.splits = splits
        gathered[everyone] = top
    sets = sorted(gathered, key=_sort_key)
    place = {members: k for k, members in enumerate(sets)}
    spread_known = summary.spread_known
    clade_counts, shown = [], []
    for members in sets:
        found = gathered[members]
        if len(members) == m:
            count = Count(n_trees, 0.0, 0.0, 0.0)
        elif found.chain == 1:
            count = found.last
        elif every_length:
            spread_known = False
            trees = min(found.trees, n_trees)
            count = Count(trees, _divide(found.length, found.trees), 0.0, trees)
        else:
            count = Count(min(found.trees, n_trees), 0.0, 0.0, 0.0)
        clade_counts.append(count)
        listed = [((place[a], place[b]), times) for (a, b), times in sorted(found.splits.items())]
        listed.sort(key=lambda split: split[0])
        shown.append(listed)
    return Summary(
        genes=genes, quoted=quoted, trees=summary.trees, effective=summary.effective, rooted=rooted,
        widest_node=summary.widest_node, sets=sets, counts=clade_counts, shown=shown,
        spread_known=spread_known, separators=summary.separators, family=summary.family,
    )


# ---------------------------------------------------------------------------------------------
# a sample of Newick gene trees

class _Seen:
    __slots__ = ("trees", "mean", "squares", "with_length")

    def __init__(self):
        self.trees = 0.0
        self.mean = 0.0
        self.squares = 0.0
        self.with_length = 0.0

    def add_length(self, length, chance):
        # Welford's rule with a weight per tree, as the earlier HAMMOND keeps it
        if length is not None:
            self.with_length += chance
            was = length - self.mean
            self.mean += chance * was / self.with_length
            self.squares += chance * was * (length - self.mean)

    def count(self) -> Count:
        spread = max(self.squares / self.with_length, 0.0) if self.with_length >= 2.0 else 0.0
        return Count(self.trees, self.mean, spread, self.with_length)


def _unrooted_clades(tree: Tree, number: dict[str, int]):
    """The clades of one binary gene tree read unrooted, as bit masks over the gene numbers.

    Gives (clades, rootings): each clade with the length of its edge and its one split, and each
    edge of the tree as a rooting of the whole tree. A root of two children is no node: its two
    branches are one edge, whose length is the sum of theirs (none if either has none).
    """
    root = tree.root
    below: dict[int, int] = {}
    order = tree.postorder()
    for node in order:
        if not node.children:
            below[id(node)] = 1 << number[node.name]
        else:
            mask = 0
            for child in node.children:
                mask |= below[id(child)]
            below[id(node)] = mask
    full = below[id(root)]
    clades = []  # (mask, length, split or None)
    rootings = []
    at_root = len(root.children)

    def split_of_node(node):
        if not node.children:
            return None
        return (below[id(node.children[0])], below[id(node.children[1])])

    if at_root == 2:
        first, second = root.children
        both = None
        if first.length is not None and second.length is not None:
            both = first.length + second.length
        a, b = below[id(first)], below[id(second)]
        clades.append((a, both, split_of_node(first)))
        clades.append((b, both, split_of_node(second)))
        rootings.append((a, b))
    for node in order:
        if node is root and at_root == 2:
            continue
        for child in node.children:
            inside = below[id(child)]
            outside = full ^ inside
            clades.append((inside, child.length, split_of_node(child)))
            # the far side of the edge, seen from the child: the node's other branches
            if node is root:
                others = [below[id(sib)] for sib in node.children if sib is not child]
            else:
                others = [full ^ below[id(node)]] + [below[id(sib)] for sib in node.children if sib is not child]
            clades.append((outside, child.length, (others[0], others[1])))
            rootings.append((inside, outside))
    return clades, rootings


def _check_binary(tree: Tree) -> None:
    root = tree.root
    for node in tree.postorder():
        children = len(node.children)
        if node is root:
            if children > 3:
                raise SummaryError(f"the root of a gene tree read unrooted has {children} branches; phylogyver reads binary gene trees only, so resolve that node first")
        elif children > 2:
            raise SummaryError(f"a node of a gene tree has {children} children; phylogyver reads binary gene trees only, so resolve that node first")


def _edges(tree: Tree):
    """The edges of the unrooted tree, each with its length: a root of two children is no node, its
    two branches are one edge that comes first; then every branch in postorder."""
    root = tree.root
    edges = []
    if len(root.children) == 2:
        first, second = root.children
        both = None
        if first.length is not None and second.length is not None:
            both = first.length + second.length
        edges.append((first, second, both))
    for node in tree.postorder():
        if node is root and len(root.children) == 2:
            continue
        for child in node.children:
            edges.append((node, child, child.length))
    return edges


def _of_one_tree(tree: Tree, number: dict[str, int]):
    """The counts of a sample of one binary gene tree read unrooted, in the order the earlier HAMMOND
    gives the clades of one tree: the genes,
    then one clade per side of each edge as a walk from the first gene builds them, sorted by size
    and otherwise kept in that order. The splits keep the order they were built in."""
    edges = _edges(tree)
    neighbours: dict[int, list] = {}
    edge_length: dict[tuple, float | None] = {}
    for x, y, length in edges:
        neighbours.setdefault(id(x), []).append(y)
        neighbours.setdefault(id(y), []).append(x)
        edge_length[(id(x), id(y))] = length
        edge_length[(id(y), id(x))] = length
    leaves = tree.leaves()
    # each clade: (its two parts or None, its length)
    parts: list = []
    lengths: list = []
    side: dict[tuple, int] = {}
    for k, leaf in enumerate(leaves):
        near = neighbours[id(leaf)][0]
        parts.append(None)
        lengths.append(edge_length[(id(leaf), id(near))])
        side[(id(leaf), id(near))] = k
    start = leaves[0]
    parent = {id(start): None}
    order = [start]
    seen = {id(start)}
    k = 0
    while k < len(order):
        y = order[k]
        k += 1
        for z in neighbours[id(y)]:
            if id(z) not in seen:
                seen.add(id(z))
                parent[id(z)] = y
                order.append(z)

    def at(y, z):
        for k, w in enumerate(neighbours[id(y)]):
            if w is z:
                return k
        raise AssertionError("a branch of the node")

    def add(y, items, held, mask):
        low = mask & -mask
        high = mask ^ low
        a = items[low.bit_length() - 1]
        b = items[high.bit_length() - 1]
        missing = 7 ^ mask
        parts.append((a, b))
        lengths.append(edge_length[(id(y), id(neighbours[id(y)][missing.bit_length() - 1]))])
        held[mask] = len(parts) - 1

    items: dict[int, list] = {}
    held: dict[int, dict] = {}
    for y in reversed(order):
        if len(neighbours[id(y)]) < 3:
            continue
        up = parent[id(y)]
        items[id(y)] = [None, None, None]
        held[id(y)] = {}
        for k, z in enumerate(neighbours[id(y)]):
            if z is not up:
                items[id(y)][k] = side[(id(z), id(y))]
        towards = 1 << at(y, up)
        for mask in (3, 5, 6):
            if mask & towards == 0:
                add(y, items[id(y)], held[id(y)], mask)
        side[(id(y), id(up))] = held[id(y)][7 ^ towards]
    for y in order:
        if len(neighbours[id(y)]) < 3:
            continue
        up = parent[id(y)]
        towards = 1 << at(y, up)
        items[id(y)][at(y, up)] = side[(id(up), id(y))]
        for mask in (3, 5, 6):
            if mask & towards:
                add(y, items[id(y)], held[id(y)], mask)
        for k, z in enumerate(neighbours[id(y)]):
            if z is not up:
                side[(id(y), id(z))] = held[id(y)][7 ^ (1 << k)]
    rootings = [(side[(id(x), id(y))], side[(id(y), id(x))]) for x, y, _ in edges]

    # sizes, then the clades sorted by size, the whole tree last
    members: list = []
    for c, pair in enumerate(parts):
        if pair is None:
            members.append((number[leaves[c].name],))
        else:
            members.append(tuple(sorted(members[pair[0]] + members[pair[1]])))
    by_size = sorted(range(len(parts)), key=lambda c: len(members[c]))
    position = {c: k for k, c in enumerate(by_size)}
    sets, counts, shown = [], [], []
    for c in by_size:
        sets.append(members[c])
        length = lengths[c]
        counts.append(Count(1.0, length if length is not None else 0.0, 0.0, 1.0 if length is not None else 0.0))
        pair = parts[c]
        shown.append([] if pair is None else [((position[pair[0]], position[pair[1]]), 1.0)])
    sets.append(tuple(range(len(leaves))))
    counts.append(Count(1.0, 0.0, 0.0, 0.0))
    shown.append([((position[a], position[b]), 1.0) for a, b in rootings])
    return sets, counts, shown


def of_trees(trees: list[Tree]) -> Summary:
    """The summary of a sample of binary gene trees, read unrooted (with every rooting), as
    the earlier HAMMOND's observe writes it. A sample of one tree keeps that tree's own order of clades."""
    if not trees:
        raise SummaryError("a family needs at least one gene tree")
    if any(tree.weight is not None for tree in trees):
        raise SummaryError("trees with a weight [&W ...] are not read by phylogyver")
    for tree in trees:
        tree.suppress_unary()
        _check_binary(tree)
    first = trees[0].leaves()
    genes = [leaf.name for leaf in first]
    if any(not name for name in genes):
        raise SummaryError("every gene of the gene tree needs a name")
    if len(set(genes)) != len(genes):
        raise SummaryError("the genes of a gene tree must have unique names")
    for name in genes:
        if any(c in name for c in "\t\n\r"):
            raise SummaryError(f"the gene name {name!r} holds a tab or a line break, which a clades file cannot keep")
    quoted_names = {leaf.name for tree in trees for leaf in tree.leaves() if leaf.quoted}
    number = {name: k for k, name in enumerate(genes)}
    n = len(genes)
    if len(trees) == 1 and n > 1:
        sets, counts, shown = _of_one_tree(trees[0], number)
        return Summary(
            genes=genes, quoted=[name in quoted_names for name in genes], trees=1, effective=1.0,
            rooted=False, widest_node=0, sets=sets, counts=counts, shown=shown, spread_known=True,
        )
    seen: dict[int, _Seen] = {}
    splits_seen: dict[int, dict] = {}
    full = (1 << n) - 1
    for tree in trees:
        names = tree.leaf_names()
        if len(names) != n or set(names) != set(genes):
            raise SummaryError("every gene tree of a family holds the same genes")
        if n == 1:
            entry = seen.setdefault(1, _Seen())
            entry.trees += 1.0
            continue
        clades, rootings = _unrooted_clades(tree, number)
        for mask, length, split in clades:
            entry = seen.get(mask)
            if entry is None:
                entry = seen[mask] = _Seen()
            entry.trees += 1.0
            entry.add_length(length, 1.0)
            if split is not None:
                if split[0] > split[1]:
                    split = (split[1], split[0])
                pairs = splits_seen.setdefault(mask, {})
                pairs[split] = pairs.get(split, 0.0) + 1.0
        entry = seen.get(full)
        if entry is None:
            entry = seen[full] = _Seen()
        entry.trees += 1.0
        pairs = splits_seen.setdefault(full, {})
        for split in rootings:
            if split[0] > split[1]:
                split = (split[1], split[0])
            pairs[split] = pairs.get(split, 0.0) + 1.0

    members_of = {mask: tuple(g for g in range(n) if mask >> g & 1) for mask in seen}
    for pairs in splits_seen.values():
        for a, b in pairs:
            for mask in (a, b):
                if mask not in members_of:
                    members_of[mask] = tuple(g for g in range(n) if mask >> g & 1)
    masks = sorted(seen, key=lambda mask: _sort_key(members_of[mask]))
    place = {mask: k for k, mask in enumerate(masks)}
    sets = [members_of[mask] for mask in masks]
    counts, shown = [], []
    for mask in masks:
        counts.append(seen[mask].count())
        listed = []
        for (a, b), times in splits_seen.get(mask, {}).items():
            # the two sides in one order, the one with the smaller gene numbers first
            if members_of[a] > members_of[b]:
                a, b = b, a
            listed.append(((place[a], place[b]), times))
        listed.sort(key=lambda split: split[0])
        shown.append(listed)
    if n == 1:
        # one gene is the whole tree, with no branch above it
        counts = [Count(float(len(trees)), 0.0, 0.0, 0.0)]
        shown = [[]]
    return Summary(
        genes=genes, quoted=[name in quoted_names for name in genes], trees=len(trees),
        effective=float(len(trees)), rooted=False, widest_node=0, sets=sets, counts=counts,
        shown=shown, spread_known=True,
    )
