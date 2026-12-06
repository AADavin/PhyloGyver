"""phylogyver uncertainty: one row per family, the same from an .ale file, a sample of gene trees
and a clades file."""

import gzip
import importlib.util
import os
import shutil
from pathlib import Path

import pytest

from helpers import ale_text
from phylogyver import bundle, uncertainty
from phylogyver.cli import main

DATA = Path(__file__).parent / "data"
# the folder of the .ale files of Coleman et al. 2021 (a public dataset, not in the repository), named
# by the variable COLEMAN_2021_ALE; the test skips without it
COLEMAN = Path(os.environ["COLEMAN_2021_ALE"]) if os.environ.get("COLEMAN_2021_ALE") else None
HEADER = "family\tgenes\ttrees\tsupport\tresolved95\tcheck\n"

# three_trees.ale counts the trees of three_trees.nwk, with g1_1 named g1_2 and g8_1 named g5_1
FAM_TREES = (DATA / "three_trees.nwk").read_text().replace("g1_1", "g1_2").replace("g8_1", "g5_1")
# 8 genes, 3 trees, 5 internal splits a tree. Counts over the trees: g9|g10 3; g1g2, g6g5 and
# g1g2g3g4 2; g3g4, g1g2g4, g3g6, g3g6g5, g1g3, g2g4 1. Sum 15 = 5 x 3, squares 27.
# support 27 / (9 x 5), resolved95 1 / 5 (only g9|g10 is in 3 of 3 trees), check 15 / 15
FAM_ROW = "fam\t8\t3\t0.60000\t0.20000\t1.0000\n"

# 6 genes, 5 trees, 3 internal splits a tree. Counts: ab 4, ef 4, cd 2, ac, bd, ce, df, abc 1.
# Sum 15 = 3 x 5, squares 41: support 41 / (25 x 3); no split is in 5 of 5 trees
FAMB_TREES = """((a,b),(c,d),(e,f));
((a,b),(c,d),(e,f));
((a,c),(b,d),(e,f));
((a,b),(c,e),(d,f));
(((a,b),c),d,(e,f));
"""
FAMB_ROW = "famB\t6\t5\t0.54667\t0.00000\t1.0000\n"


def run(capsys, *args):
    code = main(["uncertainty", *map(str, args), "--threads", "1"])
    out, err = capsys.readouterr()
    return code, out, err


@pytest.fixture
def forms(tmp_path):
    """Each family in every form: .ale, trees, clades file, gzip clades file, and in clades bundles."""
    made = {}
    for name, trees, ale in (("fam", FAM_TREES, (DATA / "three_trees.ale").read_text()),
                             ("famB", FAMB_TREES, ale_text(FAMB_TREES))):
        folder = tmp_path / name
        folder.mkdir()
        (folder / f"{name}.nwk").write_text(trees)
        (folder / "ale").mkdir()
        (folder / "ale" / f"{name}.ale").write_text(ale)
        for source, out in ((folder / f"{name}.nwk", "from_trees"), (folder / "ale" / f"{name}.ale", "from_ale")):
            assert main(["summarise", str(source), "--out-dir", str(folder / out), "--threads", "1"]) == 0
        with open(folder / "from_trees" / f"{name}.clades", "rb") as handle, \
                gzip.open(folder / f"{name}.clades.gz", "wb") as out:
            shutil.copyfileobj(handle, out)
        made[name] = [folder / f"{name}.nwk", folder / "ale" / f"{name}.ale", folder / "from_trees" / f"{name}.clades",
                      folder / "from_ale" / f"{name}.clades", folder / f"{name}.clades.gz"]
    # a tree bundle of both families, summarised into a clades bundle, plain and gzip
    lines = "".join(f"{name}\t{tree}\n" for name, trees in (("fam", FAM_TREES), ("famB", FAMB_TREES))
                    for tree in trees.splitlines())
    (tmp_path / "trees").mkdir()
    (tmp_path / "trees" / "chunk.tsv").write_text(lines)
    with gzip.open(tmp_path / "chunk_gz.tsv.gz", "wt") as handle:
        handle.write(lines)
    for source, out in ((tmp_path / "trees", "bundle"), (tmp_path / "chunk_gz.tsv.gz", "bundle_gz")):
        assert main(["summarise", str(source), "--out-dir", str(tmp_path / out), "--threads", "1"]) == 0
    made["bundles"] = [tmp_path / "bundle" / "chunk.clades", tmp_path / "bundle_gz" / "chunk_gz.clades.gz"]
    return made


@pytest.mark.parametrize("form", range(5), ids=["ale", "trees", "clades of the trees", "clades of the ale", "clades.gz"])
@pytest.mark.parametrize("family,expected", [("fam", FAM_ROW), ("famB", FAMB_ROW)])
def test_one_family_gives_the_same_row_in_every_form(forms, capsys, family, expected, form):
    code, out, err = run(capsys, forms[family][[1, 0, 2, 3, 4][form]])
    assert code == 0
    assert out == HEADER + expected
    assert "1 family written, 0 left out with fewer than 4 genes, 0 left out with one tree, 0 failed" in err
    assert "warning" not in err


@pytest.mark.parametrize("which", [0, 1], ids=["clades bundle", "gzip clades bundle"])
def test_a_clades_bundle_gives_a_row_per_family(forms, capsys, which):
    assert run(capsys, forms["bundles"][which])[:2] == (0, HEADER + FAM_ROW + FAMB_ROW)


def _sides_of_ale(text):
    """Every side counted in an .ale file with 2 to n - 2 genes, as gene names and count, read
    straight from #Bip_counts, #set-id and #leaf-id as the definition says."""
    section, counts, sets, leaves = None, {}, {}, {}
    for line in text.splitlines():
        if line.startswith("#"):
            section = line
        elif section == "#Bip_counts":
            key, count = line.split()
            counts[key] = float(count)
        elif section == "#leaf-id":
            name, leaf = line.split()
            leaves[leaf] = name
        elif section == "#set-id":
            key, rest = line.split(":")
            sets[key.strip()] = rest.split()
    n = len(leaves)
    return sorted((frozenset(leaves[g] for g in sets[key]), count) for key, count in counts.items()
                  if 2 <= len(sets[key]) <= n - 2), n, None


def _sides_of_clades(path):
    """Every side of a clades file's section clades with 2 to n - 2 genes, as gene names and count."""
    [block] = list(bundle.clades_blocks(path))
    lines = Path(path).read_text().split("#section\tgenes\n")[1].split("#section")[0].splitlines()[1:]
    names = {line.split("\t")[0]: line.split("\t")[1] for line in lines}
    n = block.genes
    return sorted((frozenset(names[g] for g in fields[1].split(",")), float(fields[2])) for fields in block.clades
                  if 2 <= len(fields[1].split(",")) <= n - 2), n, block.header["#trees"]


@pytest.mark.parametrize("family", ["fam", "famB"])
def test_an_ale_file_and_its_clades_file_count_the_same_sides(forms, family):
    """The proof that the counts agree: the sides of 2 to n - 2 genes of #Bip_counts are the rows of
    the section clades of the clades file of the same trees, with the same counts, and of both
    clades files; each internal split comes as its two sides, with one count."""
    ale, n, _ = _sides_of_ale(forms[family][1].read_text())
    of_trees, n_trees, trees = _sides_of_clades(forms[family][2])
    of_ale, _, _ = _sides_of_clades(forms[family][3])
    assert ale == of_trees == of_ale
    assert n == n_trees and trees == [{"fam": "3", "famB": "5"}[family]]
    count = {side: c for side, c in ale}
    everyone = frozenset().union(*count)
    assert all(count[everyone - side] == c for side, c in count.items())


def test_the_numbers_follow_the_definitions():
    # 6 genes, 4 trees: one split in every tree, one in 3 of 4, two in 1 of 4, one in 2 of 4
    # (each as its two sides; c sum 4 + 3 + 1 + 1 + 2 = 11, c^2 sum 16 + 9 + 1 + 1 + 4 = 31)
    sides = [(2, 4.0), (4, 4.0), (3, 3.0), (3, 3.0), (2, 1.0), (4, 1.0), (2, 1.0), (4, 1.0), (2, 2.0), (4, 2.0),
             (1, 4.0), (5, 4.0), (6, 4.0)]
    support, resolved, check = uncertainty.measure(6, 4, sides)
    assert support == pytest.approx(31 / (16 * 3))
    assert resolved == pytest.approx(1 / 3)
    assert check == pytest.approx(11 / 12)
    # 95% of 20 trees is 19, with no rounding of 0.95
    assert uncertainty.measure(4, 20, [(2, 19.0), (2, 19.0)])[1] == 1.0
    assert uncertainty.measure(4, 20, [(2, 18.0), (2, 18.0)])[1] == 0.0


def test_families_of_fewer_than_4_genes_or_one_tree_are_left_out_and_counted(tmp_path, capsys):
    three = "((a,b),c);\n((a,c),b);\n"
    one = (DATA / "one_tree.nwk").read_text()
    for name, text in (("three", three), ("one", one), ("famB", FAMB_TREES)):
        (tmp_path / f"{name}.nwk").write_text(text)
    (tmp_path / "ale").mkdir()
    (tmp_path / "ale" / "three_ale.ale").write_text(ale_text(three))
    (tmp_path / "ale" / "one_ale.ale").write_text(ale_text(one))
    assert main(["summarise", str(tmp_path / "one.nwk"), "--out-dir", str(tmp_path / "c"), "--threads", "1"]) == 0
    assert main(["summarise", str(tmp_path / "three.nwk"), "--out-dir", str(tmp_path / "c3"), "--min-genes", "1",
                 "--threads", "1"]) == 0
    code, out, err = run(capsys, tmp_path / "three.nwk", tmp_path / "one.nwk", tmp_path / "famB.nwk",
                         tmp_path / "ale", tmp_path / "c" / "one.clades", tmp_path / "c3" / "three.clades")
    assert code == 0
    assert out == HEADER + FAMB_ROW
    assert "1 family written, 3 left out with fewer than 4 genes, 3 left out with one tree, 0 failed" in err
    # only left-out families: the column names alone
    assert run(capsys, tmp_path / "three.nwk")[:2] == (0, HEADER)


def _edited(path, old, new, to):
    text = Path(path).read_text()
    assert old in text
    Path(to).write_text(text.replace(old, new))
    return to


def test_a_check_that_is_not_1_writes_the_row_and_warns_naming_the_family(forms, tmp_path, capsys):
    # g9_1 and g10_1 are genes 6 and 7: their split, and its other side, now held by 2 trees and not 3
    clades = forms["fam"][2]
    text = clades.read_text()
    assert "\t6,7\t3\t" in text and "\t0,1,2,3,4,5\t3\t" in text
    (tmp_path / "off").mkdir()
    (tmp_path / "off" / "fam.clades").write_text(text.replace("\t6,7\t3\t", "\t6,7\t2\t")
                                                 .replace("\t0,1,2,3,4,5\t3\t", "\t0,1,2,3,4,5\t2\t"))
    code, out, err = run(capsys, tmp_path / "off" / "fam.clades", forms["famB"][0])
    assert code == 0
    # squares 27 - 9 + 4 = 22, sum 14
    assert out == HEADER + "fam\t8\t3\t0.48889\t0.00000\t0.9333\n" + FAMB_ROW
    assert "warning: check is not 1 in 1 family" in err and err.rstrip().endswith(": fam")


def test_refusals(forms, tmp_path, capsys):
    clades = forms["fam"][2]
    # a family twice: no table
    code, out, err = run(capsys, forms["fam"][0], forms["fam"][1])
    assert (code, out) == (2, "") and "family fam comes twice" in err
    # rooted, weighted, a tree bundle: that input fails, the others are written, status 1
    (tmp_path / "r").mkdir()
    rooted = _edited(clades, "#rooted\tfalse", "#rooted\ttrue", tmp_path / "r" / "rooted.clades")
    weighted = _edited(clades, "#trees\t3\n", "#trees\t3\n#effective_trees\t2.5\n", tmp_path / "r" / "weighted.clades")
    code, out, err = run(capsys, rooted, weighted, tmp_path / "trees" / "chunk.tsv", forms["famB"][0])
    assert (code, out) == (1, HEADER + FAMB_ROW)
    assert "1 family written, 0 left out with fewer than 4 genes, 0 left out with one tree, 3 failed" in err
    assert "rooted trees" in err and "weights" in err and "tree bundle" in err
    # a clades file the reader refuses, as index does
    (tmp_path / "r" / "cut.clades").write_text(clades.read_text()[:-1])
    code, out, err = run(capsys, tmp_path / "r" / "cut.clades")
    assert (code, out) == (1, HEADER) and "no line feed" in err


def test_folders_and_the_output_file(forms, tmp_path, capsys):
    folder = forms["bundles"][0].parent
    assert sorted(p.name for p in folder.iterdir()) == ["chunk.clades", "index.tsv"]
    code, out, err = run(capsys, folder, "-o", tmp_path / "out.tsv")
    assert (code, out) == (0, "")
    assert (tmp_path / "out.tsv").read_text() == HEADER + FAM_ROW + FAMB_ROW
    assert "passed over 1 file ending in .tsv or .tsv.gz" in err


def test_an_unresolved_gene_tree_is_refused(tmp_path, capsys):
    (tmp_path / "poly.nwk").write_text("(a,b,c,(d,e));\n((a,b),(c,d),e);\n")
    code, out, err = run(capsys, tmp_path / "poly.nwk")
    assert (code, out) == (1, HEADER) and "binary gene trees only" in err


def test_an_empty_folder_is_named(tmp_path, capsys):
    (tmp_path / "empty").mkdir()
    (tmp_path / "tables").mkdir()
    (tmp_path / "tables" / "index.tsv").write_text("")
    with pytest.raises(SystemExit) as error:
        run(capsys, tmp_path / "empty")
    assert str(error.value) == f"error: no input file in the folder {tmp_path / 'empty'}"
    with pytest.raises(SystemExit) as error:
        run(capsys, tmp_path / "empty", tmp_path / "tables")
    assert str(error.value) == f"error: no input file in the folders {tmp_path / 'empty'}, {tmp_path / 'tables'}"


@pytest.mark.parametrize("case", ["no folder", "a file as folder", "a folder", "read only"])
def test_an_output_that_cannot_be_written_fails_before_any_input_is_read(forms, tmp_path, capsys, monkeypatch, case):
    read = []
    real = uncertainty.of_file
    monkeypatch.setattr(uncertainty, "of_file", lambda path: read.append(path) or real(path))
    (tmp_path / "file").write_text("")
    (tmp_path / "locked").mkdir()
    output = {"no folder": tmp_path / "absent" / "out.tsv", "a file as folder": tmp_path / "file" / "out.tsv",
              "a folder": tmp_path, "read only": tmp_path / "locked" / "out.tsv"}[case]
    if case == "read only":
        if os.geteuid() == 0:
            pytest.skip("root writes anywhere")
        (tmp_path / "locked").chmod(0o500)
    try:
        code, out, err = run(capsys, forms["famB"][0], "-o", output)
    finally:
        (tmp_path / "locked").chmod(0o700)
    assert (code, out, read) == (2, "", [])
    assert err.startswith(f"phylogyver uncertainty: error: -o {output}: ")
    assert not (tmp_path / "absent").exists() and not (tmp_path / "locked" / "out.tsv").exists()


def test_an_existing_output_file_is_written_over(forms, tmp_path, capsys):
    (tmp_path / "out.tsv").write_text("old\n")
    assert run(capsys, forms["famB"][0], "-o", tmp_path / "out.tsv")[:2] == (0, "")
    assert (tmp_path / "out.tsv").read_text() == HEADER + FAMB_ROW


def test_the_coleman_test_needs_its_variable_and_no_home_folder(monkeypatch):
    # this module read afresh, with COLEMAN_2021_ALE unset and no home folder to fall back on
    def no_home(cls):
        raise AssertionError("the tests look in the home folder")
    monkeypatch.setattr(Path, "home", classmethod(no_home))
    monkeypatch.delenv("COLEMAN_2021_ALE", raising=False)
    spec = importlib.util.spec_from_file_location("fresh_test_uncertainty", __file__)
    fresh = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(fresh)
    assert fresh.COLEMAN is None
    skip = fresh.test_two_families_of_coleman_2021.pytestmark[0]
    assert (skip.name, skip.args) == ("skipif", (True,))


@pytest.mark.skipif(COLEMAN is None or not (COLEMAN / "COG0002.ufboot.ale").exists(),
                    reason="COLEMAN_2021_ALE does not name the folder of the Coleman et al. 2021 .ale files")
def test_two_families_of_coleman_2021(capsys):
    code, out, err = run(capsys, COLEMAN / "COG0001.ufboot.ale", COLEMAN / "COG0002.ufboot.ale")
    assert code == 0
    assert out == (HEADER + "COG0001.ufboot\t328\t10000\t0.68033\t0.34154\t1.0000\n"
                   "COG0002.ufboot\t215\t10000\t0.73225\t0.38679\t1.0000\n")
