"""Bundles: many families in one file.

A tree bundle holds the gene trees of many families, one tree per line: the family's name, a tab,
and the tree in Newick. The trees of a family come on consecutive lines. A clades bundle holds
the clades blocks of many families, one after the other; each block starts with its own first line
and its line #family, so one block cut out of a bundle is the clades file of one family. A clades
file of one family and a clades bundle share the ending .clades (.clades.gz when compressed).

Either may be compressed with gzip, as one stream or as several members one after the other. A
file is gzip when its first two bytes are 1f 8b, whatever its name. A bundle is read as a stream,
one family at a time.
"""

from __future__ import annotations

import gzip
import os
import unicodedata
import zlib
from pathlib import Path

from .summary import ENDING, FORMAT, GENES_COLUMNS, MARK, mark_at_start, mark_in

GZIP_START = b"\x1f\x8b"
BOM = b"\xef\xbb\xbf"
# the endings that name a tree bundle; a gzip file of any name is one too
TREE_ENDINGS = (".tsv", ".tsv.gz")
INDEX = "index.tsv"
# the endings the earlier HAMMOND used before the clades file; index passes over these files and says so
OLD_ENDINGS = (".summary", ".summaries", ".summaries.gz")
INDEX_COLUMNS = "family\tbundle\tgenes"


class BundleError(ValueError):
    pass


def is_gzip(path) -> bool:
    with open(path, "rb") as handle:
        return handle.read(2) == GZIP_START


def is_tree_bundle(path) -> bool:
    return Path(path).name.endswith(TREE_ENDINGS) or is_gzip(path)


def clades_name(path) -> str:
    """The clades bundle a tree bundle gives: chunk_001.tsv.gz gives chunk_001.clades.gz,
    chunk_001.tsv gives chunk_001.clades. A gzip bundle gives a gzip bundle."""
    name = Path(path).name
    gzipped = is_gzip(path)
    if name.endswith(".gz"):
        name = name[:-3]
    return Path(name).stem + ENDING + (".gz" if gzipped else "")


def _raw_lines(path):
    """The lines of a file as bytes, through gzip when it is gzip, each broken at a line feed only."""
    if is_gzip(path):
        # GzipFile reads several members one after the other as one stream
        return gzip.open(path, "rb")
    return open(path, "rb")


def _numbered_lines(path):
    """(line number, line as bytes) for each line of a file, from 1. A gzip file that is broken, cut
    short or followed by bytes that are not gzip gives a BundleError that names the file."""
    with _raw_lines(path) as handle:
        number = 0
        lines = iter(handle)
        while True:
            try:
                raw = next(lines)
            except StopIteration:
                return
            except (gzip.BadGzipFile, EOFError, zlib.error) as error:
                raise BundleError(f"{path}, after line {number}: the gzip file is broken or cut short, or other "
                                  f"bytes follow it ({error})") from None
            number += 1
            yield number, raw


def folded(name: str) -> str:
    """A name with case and Unicode form set aside: two names with the same folded form differ only
    in case (famX, FAMX) or in how an accented letter is coded. A disk that ignores case, such as a
    Mac's, holds one file for both, so phylogyver takes them for one family name everywhere."""
    return unicodedata.normalize("NFD", unicodedata.normalize("NFD", name).casefold())


def families(path):
    """The families of a tree bundle in order: (name, first line number, trees as Newick text, one
    tree per line). One family is held at a time.

    A line ends at a line feed; a carriage return before it is dropped. A blank line is skipped.
    A UTF-8 byte order mark at the start of the file is dropped, as a family file's is. A
    BundleError names the line of a line with no tab, a family with no name, a name that holds a
    carriage return or a byte order mark, a line that is not UTF-8, a family that comes again
    after other families, and a line that holds the mark of a clades file, or an older mark,
    anywhere in it: a clades file given as a tree bundle, or joined to one.
    """
    seen: set[str] = set()
    current = None
    start = 0
    trees: list[str] = []
    for number, raw in _numbered_lines(path):
        if number == 1 and raw.startswith(BOM):
            raw = raw[len(BOM):]
        line = _decoded(raw, path, number)
        if not line.strip(" \t\x0c\r"):
            continue
        mark = mark_in(line)
        if mark is not None:
            raise BundleError(f"{path}, line {number}: this is a clades file, or one under an older mark, not a "
                              f"tree bundle: the line holds the mark {mark}. Give the gene trees")
        name, tab, tree = line.partition("\t")
        if not tab:
            raise BundleError(f"{path}, line {number}: a line of a tree bundle holds a family's name, a tab and a tree")
        if not name:
            raise BundleError(f"{path}, line {number}: the family has no name")
        if "\r" in name:
            raise BundleError(f"{path}, line {number}: the family name {name!r} holds a carriage return")
        if "\ufeff" in name:
            raise BundleError(
                f"{path}, line {number}: the family name {name!r} holds a byte order mark, which only "
                "the start of a file may hold; were two files joined?")
        if name != current:
            if name in seen:
                raise BundleError(
                    f"{path}, line {number}: family {name} comes again after other families; "
                    "the trees of a family come on consecutive lines")
            if current is not None:
                yield current, start, "\n".join(trees) + "\n"
            seen.add(name)
            current, start, trees = name, number, []
        trees.append(tree)
    if current is not None:
        yield current, start, "\n".join(trees) + "\n"


def _decoded(raw: bytes, path, number: int) -> str:
    """A line as text, without its line feed and a carriage return before it."""
    try:
        line = raw.decode("utf-8")
    except UnicodeDecodeError:
        raise BundleError(f"{path}, line {number}: the line is not UTF-8 text") from None
    if line.endswith("\n"):
        line = line[:-1]
    if line.endswith("\r"):
        line = line[:-1]
    return line


def family_names(path) -> list[str]:
    """The names of a tree bundle's families, in order, with every check of `families`."""
    return [name for name, _, _ in families(path)]


class CladesWriter:
    """Writes the clades blocks of a bundle one after the other, to a file made at the first one and
    renamed into place at the end, so a stopped command leaves no half bundle. The gzip header
    carries no name and no time, so the same blocks give the same bytes."""

    def __init__(self, path, gzipped: bool):
        self.path = Path(path)
        self.gzipped = gzipped
        self.part = Path(str(path) + ".part")
        self.handle = None
        self.raw = None

    def add(self, text: str) -> None:
        if self.handle is None:
            if self.gzipped:
                self.raw = open(self.part, "wb")
                self.handle = gzip.GzipFile(filename="", mode="wb", fileobj=self.raw, compresslevel=6, mtime=0)
            else:
                self.handle = open(self.part, "wb")
        self.handle.write(text.encode("utf-8"))

    def close(self) -> bool:
        """True when a bundle was written; a bundle with no block is not written."""
        if self.handle is None:
            return False
        self.handle.close()
        if self.raw is not None:
            self.raw.close()
        self.part.replace(self.path)
        return True


# ---------------------------------------------------------------------------------------------
# clades files read back, for the index

def is_clades_file(name: str) -> bool:
    return name.endswith((ENDING, ENDING + ".gz"))


def clades_files(folder) -> list[Path]:
    """The clades files of a folder, of one family or a bundle, in the byte order of their names;
    other files are passed over."""
    found = [p for p in Path(folder).iterdir() if p.is_file() and is_clades_file(p.name)]
    return sorted(found, key=lambda p: p.name.encode("utf-8"))


def old_files(folder) -> list[Path]:
    """The files of a folder under the endings used before the clades file, which index does not read."""
    return [p for p in Path(folder).iterdir() if p.is_file() and p.name.endswith(OLD_ENDINGS)]


def clades_families(path):
    """(family, genes) for each block of a clades file, in order, one block at a time: the family
    from its line #family, the genes from the rows of its section genes. A block under one of the
    older marks, or of another format version, is refused.

    A mark starts its line, with nothing before it, and a line that holds a mark anywhere else is
    refused; so is a line that starts with a byte order mark, at the start of the file or after
    it. Each block is read in its order: the mark, #family, the header lines, then the sections. A
    line #family anywhere but second in its block, a header line after the first #section, and a
    section that comes twice in one block are refused. Without these, a block that had lost its
    first line, as two joined files or a cut header can do, would be read as lines of the block
    before it, and its family would vanish from the index.

    A block says in its header how many rows its sections clades and splits hold, in the lines
    #clades and #splits; a block without either line, or whose rows differ from them, is refused.
    A block cut short at the end, as a copy that stopped can leave, has fewer rows; a block that
    took the rows of a next block that lost its first lines has more. A file with no block, such
    as a file of 0 bytes, is refused.

    Every block has a section genes, and its first line is the line of column names
    gene, name, quoted; a block without the section, or a section without that line, is refused.
    Without this, a lost column line would take the first gene row's place, one gene too few, and
    a lost section would count 0 genes: no header line counts the genes.

    The last line of the file ends with a line feed, as phylogyver and HAMMOND write it; a file
    whose last line has none is refused. A file cut inside its last line, as a copy that stopped
    can leave, ends so, even when the cut leaves a row that reads, such as a split row whose count
    of trees lost its last digits. In a gzip file the rule is on the text inside."""
    for block in _blocks(path, keep=False):
        yield block.family, block.genes


class CladesBlock:
    """One block of a clades file, read whole by clades_blocks: its family, its genes, its header
    lines (each line's first field to the fields after it), the line of column names of its section
    clades, and the rows of that section, each as its fields."""

    __slots__ = ("family", "genes", "header", "clade_columns", "clades")

    def __init__(self, family, genes, header, clade_columns, clades):
        self.family: str = family
        self.genes: int = genes
        self.header: dict[str, list[str]] = header
        self.clade_columns: str | None = clade_columns
        self.clades: list[list[str]] = clades


def clades_blocks(path):
    """The blocks of a clades file, in order, one block at a time, with their header lines and the
    rows of their section clades, after every check of clades_families."""
    return _blocks(path, keep=True)


def _blocks(path, keep: bool):
    """The blocks of a clades file, read as clades_families says. With keep, each block also keeps
    its header lines and its section clades; without, it keeps only its family and genes."""
    family = None
    start = 0
    expect_family = column_line = False
    # the sections of the block so far, each with its rows; none until its first #section line
    sections: dict[str, int] = {}
    section = None
    # the sections whose line of column names was read
    columns: set[str] = set()
    # the counts the header says: #clades and #splits
    said: dict[str, int] = {}
    # with keep: the header lines, the column line and the rows of the section clades
    header: dict[str, list[str]] = {}
    clade_columns = None
    clades: list[list[str]] = []
    last = (0, b"\n")
    for number, raw in _numbered_lines(path):
        last = (number, raw)
        line = _decoded(raw, path, number)
        if line.startswith("\ufeff"):
            if number == 1:
                raise BundleError(f"{path}, line 1: the file starts with a byte order mark; a clades file starts "
                                  f"with the line {MARK}, with nothing before it")
            raise BundleError(f"{path}, line {number}: the line starts with a byte order mark, which only the start "
                              "of a file may hold; were two files joined?")
        mark = mark_in(line, 1)
        if mark is not None:
            raise BundleError(f"{path}, line {number}: the line holds the mark {mark} after its start; a mark "
                              "starts its line, with nothing before it. Were two files joined?")
        mark = mark_at_start(line)
        if not line.strip():
            continue
        fields = line.split("\t")
        if mark is not None and mark != MARK:
            raise BundleError(f"{path}, line {number}: the mark {mark} is older than the clades file; "
                              f"phylogyver reads only {MARK} version {FORMAT}, so summarise the gene trees again")
        if mark == MARK:
            if fields[0] != MARK:
                raise BundleError(f"{path}, line {number}: the first line of a block is {MARK}, a tab and the "
                                  "format version")
            if len(fields) < 2 or fields[1] != str(FORMAT):
                raise BundleError(f"{path}, line {number}: a block of a clades file is of format version {FORMAT}")
            if family is not None:
                yield CladesBlock(family, _counted(path, start, family, said, sections, columns),
                                  header, clade_columns, clades)
            family, start, expect_family, section = None, number, True, None
            sections, said, columns = {}, {}, set()
            header, clade_columns, clades = {}, None, []
            continue
        if expect_family:
            if fields[0] != "#family" or len(fields) != 2 or not fields[1]:
                raise BundleError(f"{path}, line {number}: the second line of a block is #family and the family's name")
            family, expect_family = fields[1], False
            continue
        if family is None:
            raise BundleError(f"{path}, line {number}: a clades file starts with the line {MARK}")
        if fields[0] == "#family":
            raise BundleError(f"{path}, line {number}: a line #family comes only second in its block, after the line "
                              f"{MARK}; has a block lost its first line?")
        if fields[0] == "#section":
            section = "\t".join(fields[1:])
            if section in sections:
                raise BundleError(f"{path}, line {number}: the section {section} comes twice in the block of family "
                                  f"{family}; has the next block lost its first lines?")
            sections[section] = 0
            column_line = True
            continue
        if sections and line.startswith("#"):
            raise BundleError(f"{path}, line {number}: the header line {fields[0]} comes after the sections of the "
                              f"block of family {family} have begun; has the next block lost its first lines?")
        if section is None:
            if fields[0] in COUNTED:
                if fields[0] in said:
                    raise BundleError(f"{path}, line {number}: the line {fields[0]} comes twice in the block of family "
                                      f"{family}")
                if len(fields) != 2 or not (fields[1].isascii() and fields[1].isdigit()):
                    raise BundleError(f"{path}, line {number}: the line {fields[0]} of family {family} holds a tab and "
                                      "a whole number")
                said[fields[0]] = int(fields[1])
            if keep:
                header.setdefault(fields[0], fields[1:])
            continue
        if column_line:
            if section == "genes" and line != GENES_COLUMNS:
                raise BundleError(f"{path}, line {number}: the section genes of family {family} starts with the line "
                                  f"of column names {GENES_COLUMNS!r}; has the section lost it?")
            columns.add(section)
            column_line = False
            if keep and section == "clades":
                clade_columns = line
        else:
            sections[section] += 1
            if keep and section == "clades":
                clades.append(fields)
    if not last[1].endswith(b"\n"):
        raise BundleError(f"{path}, line {last[0]}: the last line of the file has no line feed. phylogyver and "
                          "HAMMOND end every line of a clades file with one, so the file was likely cut short, as a "
                          "copy that stopped can leave: copy it again from its source. If the file is whole, add "
                          "the line feed")
    if expect_family:
        raise BundleError(f"{path}: the last block has no line #family")
    if family is None:
        raise BundleError(f"{path}: the file holds no block; a clades file holds one block or more, each starting "
                          f"with the line {MARK}. Is the file empty?")
    yield CladesBlock(family, _counted(path, start, family, said, sections, columns), header, clade_columns, clades)


# the header lines that count the rows of a section: line, section, what a row is
COUNTED = {"#clades": ("clades", "clade rows"), "#splits": ("splits", "split rows")}


def _counted(path, start: int, family: str, said: dict[str, int], sections: dict[str, int], columns: set[str]) -> int:
    """The genes of a block that is whole: its rows of the sections clades and splits are as many
    as its lines #clades and #splits say. Refuses a block with fewer rows, cut short, or more, and
    then a block without a section genes or whose section genes has no line of column names, as
    when the section held only its line #section."""
    for line, (section, rows) in COUNTED.items():
        if line not in said:
            raise BundleError(f"{path}, the block of family {family} from line {start}: the block has no line {line}, "
                              f"which says how many {rows} it holds")
        held = sections.get(section, 0)
        if held != said[line]:
            why = ("was the block cut short?" if held < said[line]
                   else "has the next block lost its first lines?")
            raise BundleError(f"{path}, the block of family {family} from line {start}: {line} says {said[line]} "
                              f"{rows} and the block holds {held}; {why}")
    if "genes" not in sections:
        raise BundleError(f"{path}, the block of family {family} from line {start}: the block has no section genes, "
                          "which every block holds; has it lost the section?")
    if "genes" not in columns:
        raise BundleError(f"{path}, the block of family {family} from line {start}: the section genes has no line of "
                          f"column names {GENES_COLUMNS!r}; has the section lost it?")
    return sections["genes"]


def write_index(folder) -> tuple[int, int]:
    """Writes FOLDER/index.tsv from the clades files of the folder, read one family at a time.
    Refuses an index that exists, a folder with no clades file, and a family in two blocks (also
    two names that differ only in case), before writing anything. Returns the families and the clades files."""
    folder = Path(folder)
    target = folder / INDEX
    for there in (target, folder / (INDEX + ".gz")):
        if there.exists():
            raise BundleError(f"{there} exists; phylogyver writes no index over another, so move it away first")
    found = clades_files(folder)
    if not found:
        raise BundleError(f"{folder} holds no clades file (*{ENDING} or *{ENDING}.gz)")
    # the rows are small; every check passes before the index is written
    # each family by its folded name: famX and FAMX are one family name to phylogyver
    where: dict[str, tuple[str, str]] = {}
    rows = []
    for path in found:
        for family, genes in clades_families(path):
            key = folded(family)
            if key in where:
                there, other = where[key]
                if other == family:
                    raise BundleError(f"family {family} is in both {there} and {path.name}; each family comes once in a folder")
                raise BundleError(f"family {other} in {there} and family {family} in {path.name} have names that differ "
                                  "only in case or Unicode form, which phylogyver takes for one family name; rename one")
            where[key] = (path.name, family)
            rows.append(f"{family}\t{path.name}\t{genes}\n")
    part = Path(str(target) + ".part")
    with open(part, "w", encoding="utf-8", newline="") as handle:
        handle.write(INDEX_COLUMNS + "\n")
        handle.writelines(rows)
    os.replace(part, target)
    return len(where), len(found)
