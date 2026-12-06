"""Format version 3: the first line, the header line #genomes, and the refusal to summarise a
clades file or a file under an older mark."""

import gzip

import pytest

from helpers import ale_text, written
from phylogyver import cut, newick, summary
from phylogyver.cli import main

# genomes whose names sort differently by byte and by natural order, one of them twice
SAMPLE = """((((b_1:0.1,a_2:0.2):0.3,(B_1:0.4,a_1:0.5):0.6):0.7,(Z@3:0.8,b10_1:0.9):1.0),x_9:1.1);
((((b_1:0.2,B_1:0.1):0.2,a_2:0.3):0.4,((a_1:0.5,Z@3:0.6):0.7,b10_1:0.8):0.9),x_9:1.0);
"""


def _header(text):
    lines = text.split("\n")
    return lines[: lines.index("#section\tgenes")]


def test_the_first_line_names_the_format_version_3_and_the_writer():
    s = summary.of_trees(newick.parse_many("((A:1,B:2):0.5,(C:3,D:4):0.25);"))
    assert written(s).split("\n", 1)[0] == "#hammond-clades\t3\tphylogyver 0.2.0"


def test_genomes_come_first_in_the_header_sorted_by_byte_each_once():
    found, inside, _ = cut.cut_text(SAMPLE, {"B", "Z", "a", "b", "b10"}, "_@", 1)
    assert inside == 6
    header = _header(written(found))
    # uppercase before lowercase, b before b10, a once for a_1 and a_2; x_9 was cut away
    assert header[1] == "#family\tfam"
    assert header[2] == "#genomes\tB\tZ\ta\tb\tb10"
    assert header[3].startswith("#trees\t")
    assert "#genomes_outside\tx" in header
    assert [line.split("\t")[0] for line in header] == [
        "#hammond-clades", "#family", "#genomes", "#trees", "#rooted", "#reroot", "#one_root",
        "#widest_node", "#genes_outside", "#genomes_outside", "#clades", "#splits"]


def test_byte_order_puts_accented_names_after_plain_ones():
    s = summary.of_trees(newick.parse_many("((é_1,z_1),(Z_1,e_1));"))
    assert _header(written(s))[2] == "#genomes\tZ\te\tz\té"


def test_an_ale_file_cut_or_not_has_its_genomes():
    ale = ale_text(SAMPLE)
    whole, _, kind = cut.cut_text(ale, {"B", "Z", "a", "b", "b10", "x"}, "_@", 1)
    assert kind == "ale" and whole.cut[0] == 0
    assert _header(written(whole))[2] == "#genomes\tB\tZ\ta\tb\tb10\tx"
    found, _, _ = cut.cut_text(ale, {"a", "x"}, "_@", 1)
    assert _header(written(found))[2] == "#genomes\ta\tx"
    assert "#spread_known\tno" in _header(written(found))


def test_the_genome_of_a_gene_follows_the_separator_and_the_quotes():
    trees = "(('A_1',B@1),(C_1,'D@E'));"
    found, _, _ = cut.cut_text(trees, {"A_1", "B", "C", "D@E"}, "_@", 1)
    # a quoted name is a genome whole; the others end at the first separator
    assert _header(written(found))[2] == "#genomes\tA_1\tB\tC\tD@E"
    found, _, _ = cut.cut_text("((A_1@x,B@1_y),(C_1,D_2));", {"A", "B@1", "C", "D"}, "_", 1)
    assert _header(written(found))[2] == "#genomes\tA\tB@1\tC\tD"
    found, _, _ = cut.cut_text("((A_1@x,B@1_y),(C_1,D_2));", {"A_1", "B", "C_1", "D_2"}, "@", 1)
    assert _header(written(found))[2] == "#genomes\tA_1\tB\tC_1\tD_2"


@pytest.mark.parametrize("genome", ["g\t1", "g\n1", "g\r1", ""])
def test_a_genome_the_line_cannot_keep_is_refused(genome):
    s = summary.of_trees(newick.parse_many("((A_1,B_1),(C_1,D_1));"))
    s.genes[0] = genome + "_1"
    with pytest.raises(summary.SummaryError, match="#genomes"):
        written(s)
    s.quoted[0] = True
    s.genes[0] = genome
    with pytest.raises(summary.SummaryError, match="#genomes"):
        written(s)


def test_a_refused_genome_fails_its_family_and_writes_no_file(tmp_path, monkeypatch):
    families = tmp_path / "families"
    families.mkdir()
    (families / "fam1.nwk").write_text("((A_1,B_1),(C_1,D_1));\n")
    tree = tmp_path / "species.nwk"
    tree.write_text("((A,B),(C,D));\n")
    out = tmp_path / "out"
    real = summary.Summary.genomes

    def broken(self):
        self.genes[0] = "A\t1"
        self.quoted[0] = True
        return real(self)

    monkeypatch.setattr(summary.Summary, "genomes", broken)
    code = main(["cut", str(families), "--species-tree", str(tree), "--out-dir", str(out),
                 "--min-genes", "2", "--threads", "1"])
    assert code == 1
    assert sorted(p.name for p in out.iterdir()) == ["families.tsv"]


# the mark of the clades file, and older marks: '#NAME-gene-tree-summary', NAME in lowercase letters
FIRST_LINES = [
    "#hammond-clades\t3\tphylogyver 0.2.0",
    "#hammond-gene-tree-summary\t3\tHAMMOND 0.1.0",
    "#hammond-gene-tree-summary\t2\tHAMMOND 0.1.0",
    "#example-gene-tree-summary\t2\tanother tool 1.0",
]


def test_an_older_mark_is_a_lowercase_name_and_the_older_ending():
    for mark in ["#hammond-gene-tree-summary", "#example-gene-tree-summary"]:
        assert summary.mark_at_start(mark + "\t2") == mark and summary.is_summary(mark + "\t2\n")
        assert summary.mark_in("fam" + mark + ".x") == mark
    for word in ["#-gene-tree-summary", "#Example-gene-tree-summary", "#example1-gene-tree-summary",
                 "example-gene-tree-summary", "#example-gene-tree"]:
        assert summary.mark_at_start(word + "\t2") is None and not summary.is_summary(word + "\t2\n")
        assert summary.mark_in("fam" + word) is None
    assert summary.mark_in("fam#hammond-clades") == "#hammond-clades" and summary.mark_in("fam#x") is None


def test_the_first_line_is_the_mark_of_the_clades_file_and_no_older_one():
    assert summary.MARK == "#hammond-clades" and summary.ENDING == ".clades"
    s = summary.of_trees(newick.parse_many("((A_1,B_1),(C_1,D_1));"))
    first, second, rest = written(s).split("\n", 2)
    assert first.split("\t") == ["#hammond-clades", "3", "phylogyver 0.2.0"]
    assert second == "#family\tfam" and rest.startswith("#genomes\tA\tB\tC\tD\n")
    assert "gene-tree-summary" not in written(s)


@pytest.mark.parametrize("first_line", FIRST_LINES)
def test_a_file_of_any_mark_is_not_cut_or_summarised(first_line):
    s = summary.of_trees(newick.parse_many("((A_1,B_1),(C_1,D_1));"))
    text = first_line + "\n" + written(s).split("\n", 1)[1]
    assert summary.is_summary(text) and summary.is_summary(" \n" + text)
    with pytest.raises(summary.SummaryError, match="already a clades file, or one under an older mark"):
        cut.cut_text(text, {"A", "B", "C", "D"}, "_@", 1)
    with pytest.raises(summary.SummaryError, match="already a clades file, or one under an older mark"):
        cut.summarise_text(text, "_@", 1)


@pytest.mark.parametrize("command", ["cut", "summarise"])
def test_the_commands_fail_a_family_file_of_each_mark_and_refuse_it_as_a_bundle(tmp_path, capsys, command):
    s = summary.of_trees(newick.parse_many("((A_1,B_1),(C_1,D_1));"))
    rest = written(s).split("\n", 1)[1]
    families = tmp_path / "families"
    families.mkdir()
    for k, first_line in enumerate(FIRST_LINES):
        (families / f"f{k}.clades").write_text(first_line + "\n" + rest)
    tree = tmp_path / "species.nwk"
    tree.write_text("((A,B),(C,D));\n")
    extra = ["--species-tree", str(tree)] if command == "cut" else []
    out = tmp_path / "out"
    assert main([command, str(families), "--out-dir", str(out), "--threads", "1", "--min-genes", "1", *extra]) == 1
    assert f"phylogyver {command}: 0 families kept" in capsys.readouterr().err
    assert sorted(p.name for p in out.iterdir()) == ["families.tsv"]
    # a clades file compressed is taken as a tree bundle, and refused as a clades file
    bundles = tmp_path / "bundles"
    bundles.mkdir()
    for k, first_line in enumerate(FIRST_LINES):
        (bundles / f"b{k}.clades.gz").write_bytes(gzip.compress((first_line + "\n" + rest).encode()))
        code = main([command, str(bundles / f"b{k}.clades.gz"), "--out-dir", str(tmp_path / "o2"), "--threads", "1", *extra])
        assert code == 2
        assert "line 1: this is a clades file, or one under an older mark, not a tree bundle" in capsys.readouterr().err
    assert not (tmp_path / "o2").exists()


def test_a_written_summary_given_back_to_cut_is_refused(tmp_path):
    families = tmp_path / "families"
    families.mkdir()
    (families / "fam1.nwk").write_text(SAMPLE)
    tree = tmp_path / "species.nwk"
    tree.write_text("((B,Z),(a,(b,b10)));\n")
    out = tmp_path / "out"
    assert main(["cut", str(families), "--species-tree", str(tree), "--out-dir", str(out), "--threads", "1"]) == 0
    again = tmp_path / "again"
    (out / "families.tsv").rename(tmp_path / "families.tsv")
    assert main(["cut", str(out), "--species-tree", str(tree), "--out-dir", str(again), "--threads", "1"]) == 1
    assert sorted(p.name for p in again.iterdir()) == ["families.tsv"]


@pytest.mark.parametrize("kind", ["trees", "ale"])
def test_a_dropped_gene_with_an_empty_genome_is_refused_by_name(kind):
    trees = "((A_1,_1),(B_1,C_1));\n((A_1,B_1),(_1,C_1));\n"
    text = trees if kind == "trees" else ale_text(trees)
    with pytest.raises(summary.SummaryError, match="the dropped gene '_1' names the genome '', which is empty"):
        cut.cut_text(text, {"A", "B", "C"}, "_@", 1)
    # with another separator the same gene names a genome, and the cut goes through
    found, _, _ = cut.cut_text(text, {"A_1", "B_1", "C_1"}, "@", 1)
    assert found.cut == (1, ["_1"])


def test_a_dropped_genome_with_a_tab_is_refused_by_name():
    with pytest.raises(summary.SummaryError, match="the dropped gene 'x\\\\ty_1' names the genome 'x\\\\ty_1'"):
        cut.cut_text("(('x\ty_1',A_1),(B_1,C_1));", {"A", "B", "C"}, "_@", 1)


def test_a_kept_gene_with_an_empty_genome_is_refused_by_name():
    s = summary.of_trees(newick.parse_many("((A_1,_2),(C_1,D_1));"))
    with pytest.raises(summary.SummaryError, match="the gene '_2' names the genome '', which is empty"):
        written(s)


def test_cut_fails_a_family_with_an_empty_dropped_genome_and_writes_no_summary(tmp_path, capsys):
    families = tmp_path / "families"
    families.mkdir()
    (families / "fam1.nwk").write_text("((A_1,_1),(B_1,C_1));\n")
    (families / "fam2.nwk").write_text("((A_1,D_1),(B_1,C_1));\n")
    tree = tmp_path / "species.nwk"
    tree.write_text("((A,B),C);\n")
    out = tmp_path / "out"
    code = main(["cut", str(families), "--species-tree", str(tree), "--out-dir", str(out),
                 "--min-genes", "2", "--threads", "1"])
    err = capsys.readouterr().err
    assert code == 1
    assert "1 family kept, 0 left out with too few genes inside, 1 failed" in err
    assert "fam1.nwk: the dropped gene '_1' names the genome ''" in err
    assert sorted(p.name for p in out.iterdir()) == ["fam2.clades", "families.tsv"]
    assert "#genomes_outside\tD\n" in (out / "fam2.clades").read_text()
