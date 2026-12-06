"""The rules the earlier HAMMOND reads its inputs by, which phylogyver follows: numbers, whitespace, line
breaks, species trees, Nexus files, and checks made before a dataset is written."""

from pathlib import Path

import pytest

from helpers import written
from phylogyver import cut, newick, species, summary
from phylogyver.cli import main

DATA = Path(__file__).parent / "data"
TREES = "((g1_1:0.1,g2_1:0.2):0.1,(g3_1:0.1,g4_1:0.2):0.2,g5_1:0.3);\n"
GENOMES = {"g1", "g2", "g3", "g4", "g5"}

ALE = (DATA / "three_trees.ale").read_text()


# 1. lengths follow Rust's number grammar


@pytest.mark.parametrize("length", ["1_0", "١.5", " 0.1", "0x1p3", "1e", ".", "1.5f"])
def test_a_length_rust_does_not_read_is_refused(length, tmp_path):
    family = tmp_path / "fam.nwk"
    family.write_text(TREES.replace("g1_1:0.1", f"g1_1:{length}"), encoding="utf-8")
    [(path, status, _, detail)] = cut.cut_families([family], GENOMES, tmp_path / "out", threads=1)
    assert status == "failed"
    assert "could not read the branch length" in detail and length.strip(" ") in detail


@pytest.mark.parametrize("length, value", [(".5", 0.5), ("5.", 5.0), ("+2", 2.0), ("1E-3", 0.001), ("-0.25", -0.25)])
def test_every_length_rust_reads_is_read(length, value):
    tree = newick.parse(f"(A:{length},B:1);")
    assert tree.leaves()[0].length == value


def test_infinite_lengths_are_refused():
    for word in ["inf", "Infinity", "NaN"]:
        with pytest.raises(newick.NewickError, match="finite"):
            newick.parse(f"(A:{word},B:1);")


def test_an_ale_number_rust_does_not_read_is_refused():
    with pytest.raises(summary.SummaryError, match="whole number, not '1_0'"):
        summary.parse_ale(ALE.replace("#set-id\n1\t:\t1\n", "#set-id\n1_0\t:\t1\n"))
    with pytest.raises(summary.SummaryError, match="whole number"):
        summary.parse_ale(ALE.replace("#set-id\n1\t:\t1\n", "#set-id\n1\t:\t\u0661\n"))
    with pytest.raises(summary.SummaryError, match="is a number, not"):
        summary.parse_ale(ALE.replace("#observations\n3\n", "#observations\n3_0\n"))


# 2. whitespace and line breaks are ASCII, as in Rust


def test_a_non_breaking_space_before_a_gene_is_part_of_its_name():
    found, inside, _ = cut.cut_text(TREES.replace("(g1_1", "( g1_1"), GENOMES, "_@", 1)
    assert inside == 4
    assert found.cut == (1, [" g1"])


def test_a_vertical_tab_is_part_of_a_name():
    tree = newick.parse("((g1_1\x0bb:0.1,g2_1:0.2):0.1,g3_1:0.3);")
    assert tree.leaves()[0].name == "g1_1\x0bb"


def test_an_ale_file_with_lone_carriage_returns_is_refused(tmp_path):
    family = tmp_path / "fam.ale"
    family.write_bytes(ALE.replace("\n", "\r").encode())
    [(_, status, _, detail)] = cut.cut_families([family], GENOMES | {"g6", "g8", "g9"}, tmp_path / "out", threads=1, min_genes=1)
    assert status == "failed" and "heading" in detail


def test_an_ale_file_with_crlf_line_breaks_reads_as_with_lf(tmp_path):
    family = tmp_path / "fam.ale"
    family.write_bytes(ALE.replace("\n", "\r\n").encode())
    genomes = set(newick.read(DATA / "species_5.nwk").leaf_names())
    [(_, status, _, _)] = cut.cut_families([family], genomes, tmp_path / "out", threads=1, min_genes=1)
    assert status == "kept"
    ours = (tmp_path / "out" / "fam.clades").read_text().split("\n", 3)[3]
    assert ours == (DATA / "three_trees_ale.v2.summary").read_text().split("\n", 1)[1]


# 3. species trees that a reconciliation refuses


@pytest.mark.parametrize("tree, said", [
    ("(g1,g2,g3);", "the root has 3 children"),
    ("(g1,g2,g3,(g4,g5));", "the root has 4 children"),
    ("((g1,g2,g3),g4);", "rooted and binary"),
    ("((g1,g2),(g1,g3));", "the tree names g1 twice"),
    ("((g1,g2),(,g3));", "every genome of the species tree needs a name"),
    ("((g1,g2),(5,g3));", "the genome '5' is named like the number of an internal branch"),
])
def test_cut_refuses_a_species_tree_hammond_refuses(tree, said, tmp_path, capsys):
    (tmp_path / "species.nwk").write_text(tree + "\n")
    (tmp_path / "fam.nwk").write_text(TREES)
    code = main(["cut", str(tmp_path / "fam.nwk"), "--species-tree", str(tmp_path / "species.nwk"),
                 "--out-dir", str(tmp_path / "out"), "--threads", "1"])
    assert code == 2 and said in capsys.readouterr().err
    assert not (tmp_path / "out").exists()


@pytest.mark.parametrize("tree", ["((g1,g2)x,(g3,g4)x);", "(((g1)),g2);", "((g1,g2)g3,(g3x,g4));"])
def test_cut_takes_a_species_tree_hammond_takes(tree):
    species.check_species_tree(newick.parse(tree))


# 4. dataset checks every input before it writes


def _dataset(tmp_path, *extra):
    (tmp_path / "tree.nwk").write_text("((((A:1,B:1):1,(C:1,D:1):1):1,(E:1,F:1):1):0.5,G:2);\n")
    families = tmp_path / "families"
    families.mkdir(exist_ok=True)
    (families / "fam.nwk").write_text("((A_1,B_1),(D_1,F_1),G_1);\n")
    return main(["dataset", str(families), "--tree", str(tmp_path / "tree.nwk"), "--genomes", "4",
                 "--threads", "1", "--min-genes", "1", "--out", str(tmp_path / "out"), *extra])


def test_dataset_writes_nothing_for_an_unknown_root(tmp_path, capsys):
    assert _dataset(tmp_path, "--roots", "b999") == 2
    assert "b999" in capsys.readouterr().err
    assert not (tmp_path / "out").exists()


def test_dataset_writes_nothing_for_a_bad_missing_fraction_file(tmp_path, capsys):
    (tmp_path / "missing.txt").write_text("A:0.1\nB:1.5\n")
    assert _dataset(tmp_path, "--fraction-missing", str(tmp_path / "missing.txt")) == 2
    assert "between 0 and 1" in capsys.readouterr().err
    assert not (tmp_path / "out").exists()


def test_dataset_writes_nothing_for_a_species_tree_it_cannot_use(tmp_path, capsys):
    (tmp_path / "tree.nwk").write_text("(A,B,C,D,E);\n")
    families = tmp_path / "families"
    families.mkdir()
    (families / "fam.nwk").write_text("((A_1,B_1),C_1);\n")
    code = main(["dataset", str(families), "--tree", str(tmp_path / "tree.nwk"), "--genomes", "3",
                 "--out", str(tmp_path / "out")])
    assert code == 2 and "rooted and binary" in capsys.readouterr().err
    assert not (tmp_path / "out").exists()


def test_dataset_writes_nothing_into_a_file_or_a_full_folder(tmp_path, capsys):
    (tmp_path / "out").write_text("a file\n")
    assert _dataset(tmp_path) == 2
    assert (tmp_path / "out").read_text() == "a file\n"


def test_dataset_writes_nothing_for_a_missing_family_file(tmp_path, capsys):
    (tmp_path / "tree.nwk").write_text("((((A:1,B:1):1,(C:1,D:1):1):1,(E:1,F:1):1):0.5,G:2);\n")
    code = main(["dataset", str(tmp_path / "no_such.nwk"), "--tree", str(tmp_path / "tree.nwk"),
                 "--genomes", "4", "--out", str(tmp_path / "out")])
    assert code == 2 and "no_such.nwk" in capsys.readouterr().err
    assert not (tmp_path / "out").exists()


def test_the_generated_readme_says_one_genome_and_one_family(tmp_path):
    assert _dataset(tmp_path) == 0
    readme = (tmp_path / "out" / "README.md").read_text()
    assert "G (1 genome)" in readme and "1 genomes" not in readme
    assert "It keeps 1 of 1 family" in readme
    assert "1 family cut to them" in (tmp_path / "out" / "hammond.toml").read_text()


# 5. Nexus files are read as the earlier HAMMOND reads them


def test_a_nexus_sample_gives_the_summary_hammond_writes():
    genomes = set(newick.read(DATA / "species_5.nwk").leaf_names())
    found, _, _ = cut.cut_text((DATA / "nexus_sample.nex").read_text(), genomes, "_@", 1)
    ours = written(found).split("\n", 3)[3]
    assert ours == (DATA / "nexus_sample.v2.summary").read_text().split("\n", 1)[1]


def test_a_nexus_species_tree_is_read(tmp_path):
    path = tmp_path / "species.nex"
    path.write_text("#NEXUS\nbegin trees;\ntranslate 1 A, 2 B, 3 'C D';\ntree t = ((1:1,2:1):1,3:2);\nend;\n")
    assert species.read_species_tree(path).leaf_names() == ["A", "B", "C D"]
    with pytest.raises(newick.NewickError, match="no trees block"):
        newick.parse_tree("#NEXUS\nbegin data;\nend;\n")


# 6. deliberate difference: a genome outside holding a tab is refused


def test_a_dropped_gene_whose_genome_holds_a_tab_is_refused():
    with pytest.raises(summary.SummaryError, match="tab or a line break"):
        cut.cut_text("((g1_1,'g9\tx'),(g3_1,g4_1),g5_1);\n", GENOMES, "_@", 1)


def test_an_ale_file_with_length_points_is_refused_by_name():
    with pytest.raises(summary.SummaryError, match="length points"):
        summary.parse_ale(ALE.replace("#Dip_counts", "#Bip_length_points\n#Dip_counts"))
