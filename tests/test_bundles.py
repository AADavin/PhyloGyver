"""Tree bundles in, summary bundles out; the line #family; the command summarise."""

import gzip
from pathlib import Path

import pytest

from helpers import ale_text, written
from phylogyver import bundle, cut, newick, summary
from phylogyver.cli import main

# three families: fam1 of two trees, fam2 of one tree, fam3 of three trees
FAMILIES = {
    "fam1": ["((A_1:0.1,B_1:0.2):0.3,(C_1:0.4,D_1:0.5):0.6);", "((A_1:0.2,C_1:0.1):0.2,(B_1:0.3,D_1:0.4):0.1);"],
    "fam2": ["((A_2:1,B_2:2):0.5,(C_2:3,(D_2:1,Z_2:4):1):0.25);"],
    "fam3": ["((A_3,B_3),(C_3,Z_3));", "((A_3,C_3),(B_3,Z_3));", "((A_3,Z_3),(B_3,C_3));"],
}


def bundle_text(families=FAMILIES):
    return "".join(f"{name}\t{tree}\n" for name, trees in families.items() for tree in trees)


def write_gzip(path, text, members=1):
    """A gzip file of `text`, in `members` members one after the other."""
    data = text.encode()
    cuts = [len(data) * k // members for k in range(members + 1)]
    with open(path, "wb") as handle:
        for a, b in zip(cuts, cuts[1:]):
            handle.write(gzip.compress(data[a:b]))


def blocks(path):
    """The blocks of a clades file, each from its first line on."""
    text = gzip.decompress(path.read_bytes()).decode() if bundle.is_gzip(path) else path.read_text()
    found = []
    for line in text.splitlines(keepends=True):
        if line.startswith(summary.MARK + "\t"):
            found.append("")
        found[-1] += line
    return found


def run(command, *args):
    return main([command, *map(str, args), "--threads", "1"])


@pytest.fixture
def made(tmp_path):
    """The bundle, gzip of two members, and each family as a Newick file of its own."""
    inputs = tmp_path / "in"
    inputs.mkdir()
    write_gzip(inputs / "chunk_001.tsv.gz", bundle_text(), members=2)
    singles = tmp_path / "singles"
    singles.mkdir()
    for name, trees in FAMILIES.items():
        (singles / f"{name}.nwk").write_text("\n".join(trees) + "\n")
    tree = tmp_path / "species.nwk"
    tree.write_text("((A,B),(C,D));\n")
    return tmp_path, inputs, singles, tree


@pytest.mark.parametrize("command", ["summarise", "cut"])
def test_each_block_is_the_summary_of_the_same_trees_as_a_newick_file(made, command):
    tmp_path, inputs, singles, tree = made
    extra = ["--species-tree", tree] if command == "cut" else []
    assert run(command, inputs, "--out-dir", tmp_path / "b", "--min-genes", "1", *extra) == 0
    assert run(command, singles, "--out-dir", tmp_path / "s", "--min-genes", "1", *extra) == 0
    out = tmp_path / "b"
    assert sorted(p.name for p in out.iterdir()) == ["chunk_001.clades.gz", "index.tsv"]
    found = blocks(out / "chunk_001.clades.gz")
    assert len(found) == 3
    for name, block in zip(FAMILIES, found):
        # a block cut out of the bundle is, byte for byte, the file of one family
        assert block == (tmp_path / "s" / f"{name}.clades").read_text()
        assert block.split("\n")[1] == f"#family\t{name}"
        assert ("#genes_outside" in block) == (command == "cut")
    genes = {"summarise": [4, 5, 4], "cut": [4, 4, 3]}[command]
    assert (out / "index.tsv").read_text() == "family\tbundle\tgenes\n" + "".join(
        f"{name}\tchunk_001.clades.gz\t{g}\n" for name, g in zip(FAMILIES, genes))


def test_one_gzip_member_or_several_or_none_give_the_same_summaries(made):
    tmp_path, inputs, _, _ = made
    plain = tmp_path / "plain"
    plain.mkdir()
    (plain / "chunk_001.tsv").write_text(bundle_text())
    one = tmp_path / "one"
    one.mkdir()
    write_gzip(one / "chunk_001.tsv.gz", bundle_text(), members=1)
    for folder in (plain, one, inputs):
        assert run("summarise", folder, "--out-dir", tmp_path / f"out_{folder.name}") == 0
    # a plain bundle gives a plain bundle
    assert (tmp_path / "out_plain" / "chunk_001.clades").read_text() == \
        gzip.decompress((tmp_path / "out_one" / "chunk_001.clades.gz").read_bytes()).decode()
    # the gzip header holds no name and no time, so two runs give the same bytes
    assert (tmp_path / "out_one" / "chunk_001.clades.gz").read_bytes() == \
        (tmp_path / "out_in" / "chunk_001.clades.gz").read_bytes()


def test_a_bundle_is_read_one_family_at_a_time_with_line_feeds_only(tmp_path):
    path = tmp_path / "b.tsv"
    path.write_bytes(b"f1\t((A,B),C);\r\n\nf1\t((A,C),B);\n  \nf2\t('a\rb',C,D);")
    found = list(bundle.families(path))
    assert [(name, line) for name, line, _ in found] == [("f1", 1), ("f2", 5)]
    assert found[0][2] == "((A,B),C);\n((A,C),B);\n"
    # a lone carriage return ends no line
    assert found[1][2] == "('a\rb',C,D);\n"


@pytest.mark.parametrize("text, message", [
    ("f1\t(A,B);\nf2\t(A,B);\nf1\t(A,B);\n", "family f1 comes again after other families"),
    ("f1\t(A,B);\nf1 (A,B);\n", "line 2: a line of a tree bundle holds a family's name, a tab and a tree"),
    ("\t(A,B);\n", "line 1: the family has no name"),
    ("f\r1\t(A,B);\n", "line 1: the family name 'f\\r1' holds a carriage return"),
])
def test_a_broken_bundle_is_refused_before_anything_is_written(tmp_path, capsys, text, message):
    (tmp_path / "in").mkdir()
    (tmp_path / "in" / "a.tsv").write_text("g1\t((A_1,B_1),(C_1,D_1));\n")
    (tmp_path / "in" / "b.tsv").write_text(text, newline="")
    assert run("summarise", tmp_path / "in", "--out-dir", tmp_path / "out") == 2
    assert message in capsys.readouterr().err
    assert not (tmp_path / "out").exists()


def test_a_family_in_two_bundles_is_refused(tmp_path, capsys):
    (tmp_path / "a.tsv").write_text("f1\t((A_1,B_1),(C_1,D_1));\n")
    write_gzip(tmp_path / "b.tsv.gz", "f2\t((A_1,B_1),(C_1,D_1));\nf1\t((A_1,B_1),(C_1,D_1));\n")
    assert run("summarise", tmp_path / "a.tsv", tmp_path / "b.tsv.gz", "--out-dir", tmp_path / "out") == 2
    assert "family f1 is in both" in capsys.readouterr().err
    assert not (tmp_path / "out").exists()


def test_two_bundles_that_would_write_one_file_are_refused(tmp_path, capsys):
    (tmp_path / "a.tsv").write_text("f1\t((A_1,B_1),(C_1,D_1));\n")
    (tmp_path / "a.tsv.gz").write_bytes(gzip.compress(b"f2\t((A_1,B_1),(C_1,D_1));\n"))
    (tmp_path / "x").mkdir()
    (tmp_path / "x" / "a.gz").write_bytes(gzip.compress(b"f3\t((A_1,B_1),(C_1,D_1));\n"))
    assert run("summarise", tmp_path / "a.tsv.gz", tmp_path / "x" / "a.gz", "--out-dir", tmp_path / "out") == 2
    assert "would both write a.clades.gz" in capsys.readouterr().err


def test_a_bad_bundle_is_not_read_as_utf8(tmp_path, capsys):
    (tmp_path / "a.tsv").write_bytes(b"f1\t((A_1,B_1),(C_1,D_\xff1));\n")
    assert run("summarise", tmp_path / "a.tsv", "--out-dir", tmp_path / "out") == 2
    assert "line 1: the line is not UTF-8 text" in capsys.readouterr().err


def test_bundles_and_family_files_are_not_mixed_and_dataset_takes_no_bundle(made, capsys):
    tmp_path, inputs, singles, tree = made
    assert run("summarise", inputs, singles, "--out-dir", tmp_path / "out") == 2
    assert "not both in one run" in capsys.readouterr().err
    assert run("summarise", inputs, "--out-dir", tmp_path / "out", "--table", tmp_path / "t.tsv") == 2
    assert "--table is for family files" in capsys.readouterr().err
    assert main(["dataset", str(inputs), "--tree", str(tree), "--genomes", "3", "--out", str(tmp_path / "d")]) == 2
    assert "dataset reads family files, not tree bundles" in capsys.readouterr().err
    assert not (tmp_path / "d").exists()


def test_a_failed_family_leaves_the_others_and_a_bundle_with_none_is_not_written(tmp_path, capsys):
    (tmp_path / "a.tsv").write_text(
        "f1\t((A_1,B_1),(C_1,D_1));\nbad\t((A_1,B_1,C_1),D_1,E_1);\nf3\t((A_1,B_1),(C_1,E_1));\n")
    (tmp_path / "b.tsv").write_text("small\t(A_1,B_1,C_1);\n")
    assert run("summarise", tmp_path / "a.tsv", tmp_path / "b.tsv", "--out-dir", tmp_path / "out") == 1
    err = capsys.readouterr().err
    assert "2 families kept, 1 left out with too few genes, 1 failed" in err
    assert "a.tsv: bad: family from line 2:" in err
    assert sorted(p.name for p in (tmp_path / "out").iterdir()) == ["a.clades", "index.tsv"]
    assert (tmp_path / "out" / "index.tsv").read_text() == \
        "family\tbundle\tgenes\nf1\ta.clades\t4\nf3\ta.clades\t4\n"


def test_two_processes_write_the_same_bundles_as_one(made):
    tmp_path, inputs, _, _ = made
    write_gzip(inputs / "chunk_002.tsv.gz", bundle_text({f"x{k}": FAMILIES["fam3"] for k in range(5)}))
    assert run("summarise", inputs, "--out-dir", tmp_path / "one") == 0
    assert main(["summarise", str(inputs), "--out-dir", str(tmp_path / "two"), "--threads", "2"]) == 0
    for name in ["chunk_001.clades.gz", "chunk_002.clades.gz", "index.tsv"]:
        assert (tmp_path / "one" / name).read_bytes() == (tmp_path / "two" / name).read_bytes()


@pytest.mark.parametrize("kind", ["trees", "ale"])
def test_summarise_is_cut_keeping_every_genome_without_the_outside_lines(kind):
    trees = "\n".join(FAMILIES["fam1"] + FAMILIES["fam1"][::-1]) + "\n"
    text = trees if kind == "trees" else ale_text(trees)
    whole, genes, found_kind = cut.summarise_text(text, "_@", 4)
    kept, _, _ = cut.cut_text(text, {"A", "B", "C", "D"}, "_@", 4)
    assert (genes, found_kind) == (4, kind)
    lines = [line for line in written(kept).split("\n") if not line.startswith(("#genes_outside", "#genomes_outside"))]
    assert written(whole) == "\n".join(lines)
    assert cut.summarise_text(text, "_@", 5)[0] is None


def test_the_family_of_a_file_is_its_name_and_a_name_the_line_cannot_keep_is_refused(tmp_path, capsys):
    families = tmp_path / "families"
    families.mkdir()
    (families / "COG1.ufboot.nwk").write_text("((A_1,B_1),(C_1,D_1));\n")
    (families / "a\tb.nwk").write_text("((A_1,B_1),(C_1,D_1));\n")
    assert run("summarise", families, "--out-dir", tmp_path / "out") == 1
    assert "the family name 'a\\tb' is empty or holds a tab" in capsys.readouterr().err
    assert (tmp_path / "out" / "COG1.ufboot.clades").read_text().split("\n")[1] == "#family\tCOG1.ufboot"
    assert (tmp_path / "out" / "families.tsv").read_text() == "family\tgenes\nCOG1.ufboot.nwk\t4\n"
    s = summary.of_trees(newick.parse_many("((A_1,B_1),(C_1,D_1));"))
    with pytest.raises(summary.SummaryError, match="with the name of its family"):
        s.to_text()
    for name in ["", "a\nb", "a\rb"]:
        s.family = name
        with pytest.raises(summary.SummaryError, match="#family"):
            s.to_text()


def test_the_name_of_a_clades_bundle(tmp_path):
    for name in ["chunk_001.tsv", "x.y.tsv", "z.tsv.gz", "w"]:
        (tmp_path / name).write_text("f\t(A,B);\n")
    (tmp_path / "g.trees").write_bytes(gzip.compress(b"f\t(A,B);\n"))
    names = ["chunk_001.tsv", "x.y.tsv", "z.tsv.gz", "g.trees", "w"]
    assert [bundle.clades_name(tmp_path / name) for name in names] == \
        ["chunk_001.clades", "x.y.clades", "z.clades", "g.clades.gz", "w.clades"]
    assert [bundle.is_tree_bundle(tmp_path / name) for name in names] == [True, True, True, True, False]


@pytest.mark.parametrize("gzipped", [False, True])
def test_a_byte_order_mark_at_the_start_of_a_bundle_is_dropped(tmp_path, gzipped):
    data = bundle_text().encode()
    name = "chunk_001.tsv.gz" if gzipped else "chunk_001.tsv"
    for folder, prefix in (("plain", b""), ("bom", b"\xef\xbb\xbf")):
        (tmp_path / folder).mkdir()
        raw = prefix + data.replace(b"\n", b"\r\n")
        (tmp_path / folder / name).write_bytes(gzip.compress(raw) if gzipped else raw)
        assert [n for n, _, _ in bundle.families(tmp_path / folder / name)] == list(FAMILIES)
        assert run("summarise", tmp_path / folder, "--out-dir", tmp_path / f"out_{folder}") == 0
    for out in [bundle.clades_name(tmp_path / "plain" / name), "index.tsv"]:
        assert (tmp_path / "out_bom" / out).read_bytes() == (tmp_path / "out_plain" / out).read_bytes()


def test_a_byte_order_mark_inside_a_bundle_is_refused(tmp_path, capsys):
    joined = b"\xef\xbb\xbf" + bundle_text().encode() + b"\xef\xbb\xbfx1\t((A_1,B_1),(C_1,D_1));\n"
    (tmp_path / "a.tsv").write_bytes(joined)
    assert run("summarise", tmp_path / "a.tsv", "--out-dir", tmp_path / "out") == 2
    assert "line 7: the family name '\\ufeffx1' holds a byte order mark" in capsys.readouterr().err
    assert not (tmp_path / "out").exists()


def _chunks(tmp_path):
    """Two tree bundles of different families, and their families in one folder."""
    one = tmp_path / "chunks"
    one.mkdir()
    write_gzip(one / "chunk_001.tsv.gz", bundle_text())
    write_gzip(one / "chunk_002.tsv.gz", bundle_text({f"x{k}": FAMILIES["fam3"] for k in range(3)}))
    return one


def test_a_run_writes_over_no_clades_bundle_and_no_index(tmp_path, capsys):
    chunks = _chunks(tmp_path)
    out = tmp_path / "out"
    assert run("summarise", chunks / "chunk_001.tsv.gz", "--out-dir", out) == 0
    before = {p.name: p.read_bytes() for p in out.iterdir()}
    # the same chunk again: its clades bundle exists
    assert run("summarise", chunks / "chunk_001.tsv.gz", "--out-dir", out, "--no-index") == 2
    assert "chunk_001.clades.gz exists; phylogyver writes no clades bundle over another file" in capsys.readouterr().err
    # another chunk: the index exists
    assert run("summarise", chunks / "chunk_002.tsv.gz", "--out-dir", out) == 2
    assert "index.tsv exists; phylogyver writes no index over another" in capsys.readouterr().err
    # the plain form of a bundle that exists gzipped
    (tmp_path / "plain").mkdir()
    (tmp_path / "plain" / "chunk_001.tsv").write_text(bundle_text())
    assert run("summarise", tmp_path / "plain", "--out-dir", out, "--no-index") == 2
    assert "chunk_001.clades.gz exists" in capsys.readouterr().err
    assert {p.name: p.read_bytes() for p in out.iterdir()} == before


@pytest.mark.parametrize("command", ["summarise", "cut"])
def test_runs_per_chunk_with_no_index_then_index_give_the_index_of_one_run(tmp_path, command, capsys):
    chunks = _chunks(tmp_path)
    tree = tmp_path / "species.nwk"
    tree.write_text("((A,B),(C,D));\n")
    extra = ["--species-tree", tree] if command == "cut" else []
    assert run(command, chunks, "--out-dir", tmp_path / "whole", "--min-genes", "1", *extra) == 0
    shared = tmp_path / "shared"
    for chunk in ["chunk_002.tsv.gz", "chunk_001.tsv.gz"]:
        assert run(command, chunks / chunk, "--out-dir", shared, "--no-index", "--min-genes", "1", *extra) == 0
    assert sorted(p.name for p in shared.iterdir()) == ["chunk_001.clades.gz", "chunk_002.clades.gz"]
    capsys.readouterr()
    assert main(["index", str(shared)]) == 0
    assert "phylogyver index: 6 families in 2 clades files" in capsys.readouterr().err
    assert (shared / "index.tsv").read_text() == (tmp_path / "whole" / "index.tsv").read_text()
    # an index is not written over
    assert main(["index", str(shared)]) == 2
    assert "index.tsv exists" in capsys.readouterr().err


def test_index_refuses_a_family_twice_an_empty_folder_and_a_block_without_family(tmp_path, capsys):
    shared = tmp_path / "shared"
    (tmp_path / "a").mkdir()
    (tmp_path / "a" / "a.tsv").write_text(bundle_text())
    (tmp_path / "b").mkdir()
    (tmp_path / "b" / "b.tsv").write_text(bundle_text({"x1": FAMILIES["fam3"], "fam2": FAMILIES["fam2"]}))
    for folder in ("a", "b"):
        assert run("summarise", tmp_path / folder, "--out-dir", shared, "--no-index", "--min-genes", "1") == 0
    (shared / "notes.txt").write_text("passed over\n")
    assert main(["index", str(shared)]) == 2
    assert "family fam2 is in both a.clades and b.clades" in capsys.readouterr().err
    assert not (shared / "index.tsv").exists()
    (tmp_path / "empty").mkdir()
    assert main(["index", str(tmp_path / "empty")]) == 2
    assert "holds no clades file" in capsys.readouterr().err
    (tmp_path / "old").mkdir()
    s = summary.of_trees(newick.parse_many("((A_1,B_1),(C_1,D_1));"))
    lines = written(s).split("\n")
    (tmp_path / "old" / "o.clades").write_text("\n".join(lines[:1] + lines[2:]))
    assert main(["index", str(tmp_path / "old")]) == 2
    assert "line 2: the second line of a block is #family" in capsys.readouterr().err


def test_index_counts_the_genes_of_each_block(tmp_path):
    texts = []
    for name, trees in FAMILIES.items():
        s = summary.of_trees(newick.parse_many("\n".join(trees)))
        texts.append(written(s, family=name))
    # line ends of a carriage return and a line feed, and blank lines, read as a reader reads them
    (tmp_path / "b.clades").write_bytes(("\n\n".join(texts)).replace("\n", "\r\n").encode())
    assert list(bundle.clades_families(tmp_path / "b.clades")) == [("fam1", 4), ("fam2", 5), ("fam3", 4)]
    (tmp_path / "c.clades.gz").write_bytes(gzip.compress(texts[0].encode()) + gzip.compress(texts[2].encode()))
    assert list(bundle.clades_families(tmp_path / "c.clades.gz")) == [("fam1", 4), ("fam3", 4)]


def test_no_index_is_for_tree_bundles(made, capsys):
    tmp_path, _, singles, _ = made
    assert run("summarise", singles, "--out-dir", tmp_path / "out", "--no-index") == 2
    assert "--no-index is for tree bundles" in capsys.readouterr().err


# the ending .clades, for one family or many


@pytest.mark.parametrize("name, written_name", [("chunk_001.tsv", "chunk_001.clades"),
                                                ("chunk_001.tsv.gz", "chunk_001.clades.gz")])
def test_a_tree_bundle_gives_a_clades_bundle(tmp_path, name, written_name):
    (tmp_path / "in").mkdir()
    if name.endswith(".gz"):
        write_gzip(tmp_path / "in" / name, bundle_text())
    else:
        (tmp_path / "in" / name).write_text(bundle_text())
    assert run("summarise", tmp_path / "in", "--out-dir", tmp_path / "out", "--min-genes", "1") == 0
    assert sorted(p.name for p in (tmp_path / "out").iterdir()) == [written_name, "index.tsv"]
    found = blocks(tmp_path / "out" / written_name)
    assert [b.split("\n")[:2] for b in found] == [
        ["#hammond-clades\t3\tphylogyver 0.2.0", f"#family\t{family}"] for family in FAMILIES]
    assert bundle.is_gzip(tmp_path / "out" / written_name) == name.endswith(".gz")


def test_index_reads_a_folder_of_single_files_and_a_folder_of_bundles_alike(made, capsys):
    tmp_path, inputs, singles, _ = made
    assert run("summarise", singles, "--out-dir", tmp_path / "one", "--min-genes", "1") == 0
    assert sorted(p.name for p in (tmp_path / "one").iterdir()) == \
        ["fam1.clades", "fam2.clades", "fam3.clades", "families.tsv"]
    assert run("summarise", inputs, "--out-dir", tmp_path / "many", "--min-genes", "1", "--no-index") == 0
    capsys.readouterr()
    assert main(["index", str(tmp_path / "one")]) == 0
    assert "phylogyver index: 3 families in 3 clades files" in capsys.readouterr().err
    assert main(["index", str(tmp_path / "many")]) == 0
    assert "phylogyver index: 3 families in 1 clades file" in capsys.readouterr().err
    single = (tmp_path / "one" / "index.tsv").read_text().splitlines()
    bundled = (tmp_path / "many" / "index.tsv").read_text().splitlines()
    assert single == ["family\tbundle\tgenes", "fam1\tfam1.clades\t4", "fam2\tfam2.clades\t5", "fam3\tfam3.clades\t4"]
    assert [row.replace("chunk_001.clades.gz", "x") for row in bundled] == \
        [row.replace(f"{row.split()[0]}.clades", "x") for row in single]
    # one family in a single file and in a bundle of the same folder is refused
    (tmp_path / "one" / "index.tsv").rename(tmp_path / "index_one.tsv")
    (tmp_path / "many" / "chunk_001.clades.gz").rename(tmp_path / "one" / "chunk_001.clades.gz")
    assert main(["index", str(tmp_path / "one")]) == 2
    assert "family fam1 is in both chunk_001.clades.gz and fam1.clades" in capsys.readouterr().err
    assert not (tmp_path / "one" / "index.tsv").exists()


@pytest.mark.parametrize("first_line", [
    "#hammond-gene-tree-summary\t3\tHAMMOND 0.1.0",
    "#hammond-gene-tree-summary\t2\tHAMMOND 0.1.0",
    "#example-gene-tree-summary\t2\tanother tool 1.0",
    "#hammond-clades\t2\tphylogyver 0.2.0",
])
@pytest.mark.parametrize("where", ["first", "second"])
def test_index_refuses_a_block_of_an_older_mark_or_version(tmp_path, capsys, first_line, where):
    texts = [written(summary.of_trees(newick.parse_many("\n".join(trees))), family=name)
             for name, trees in FAMILIES.items()]
    old = first_line + "\n" + texts[1].split("\n", 1)[1]
    text = old + texts[0] if where == "first" else texts[0] + old
    folder = tmp_path / "f"
    folder.mkdir()
    (folder / "b.clades").write_text(text)
    assert main(["index", str(folder)]) == 2
    line = 1 if where == "first" else texts[0].count("\n") + 1
    message = "is of format version 3" if first_line.startswith("#hammond-clades") else "is older than the clades file"
    assert f"b.clades, line {line}: " in (err := capsys.readouterr().err) and message in err
    assert sorted(p.name for p in folder.iterdir()) == ["b.clades"]


# a mark that does not start its line, and a byte order mark after the start of a file


def _texts():
    return [written(summary.of_trees(newick.parse_many("\n".join(trees))), family=name)
            for name, trees in FAMILIES.items()]


@pytest.mark.parametrize("before", ["﻿", "  ", "\t", "﻿  "])
@pytest.mark.parametrize("mark", ["#hammond-clades\t3", "#hammond-gene-tree-summary\t3", "#example-gene-tree-summary\t2"])
@pytest.mark.parametrize("gzipped", [False, True])
def test_index_refuses_a_block_whose_mark_does_not_start_its_line(tmp_path, capsys, before, mark, gzipped):
    # before: the block was read as lines of the block before it, and its genes counted into that family
    texts = _texts()
    block = before + mark + "\tphylogyver 0.2.0\n" + texts[1].split("\n", 1)[1]
    data = (texts[0] + block + texts[2]).encode()
    name = "b.clades.gz" if gzipped else "b.clades"
    folder = tmp_path / "f"
    folder.mkdir()
    (folder / name).write_bytes(gzip.compress(data) if gzipped else data)
    assert main(["index", str(folder)]) == 2
    err = capsys.readouterr().err
    line = texts[0].count("\n") + 1
    assert f"{name}, line {line}: " in err
    if before.startswith("﻿"):
        assert "starts with a byte order mark, which only the start of a file may hold" in err
    else:
        assert f"holds the mark {mark.split()[0]} after its start" in err
    assert sorted(p.name for p in folder.iterdir()) == [name]


def test_index_refuses_a_mark_glued_to_the_end_of_a_line(tmp_path, capsys):
    texts = _texts()
    (tmp_path / "b.clades").write_text(texts[0][:-1] + texts[1])
    assert main(["index", str(tmp_path)]) == 2
    assert f"b.clades, line {texts[0].count(chr(10))}: the line holds the mark #hammond-clades after its start" \
        in capsys.readouterr().err
    assert not (tmp_path / "index.tsv").exists()


def test_index_refuses_a_mark_line_without_its_tab_and_a_file_that_starts_with_a_byte_order_mark(tmp_path, capsys):
    texts = _texts()
    (tmp_path / "a").mkdir()
    (tmp_path / "a" / "b.clades").write_text(texts[0] + texts[1].replace("#hammond-clades\t3", "#hammond-clades 3", 1))
    assert main(["index", str(tmp_path / "a")]) == 2
    assert "the first line of a block is #hammond-clades, a tab and the format version" in capsys.readouterr().err
    (tmp_path / "b").mkdir()
    (tmp_path / "b" / "b.clades").write_text("﻿" + texts[0])
    assert main(["index", str(tmp_path / "b")]) == 2
    assert "b.clades, line 1: the file starts with a byte order mark" in capsys.readouterr().err


def test_index_reads_a_gene_name_that_holds_a_byte_order_mark_inside_it(tmp_path, capsys):
    # phylogyver writes such a name, so its index reads it; only a line's start may not hold one
    (tmp_path / "in").mkdir()
    (tmp_path / "in" / "fam1.nwk").write_text("((A﻿x_1,B_1),(C_1,D_1));\n")
    assert run("summarise", tmp_path / "in", "--out-dir", tmp_path / "out", "--min-genes", "1") == 0
    assert main(["index", str(tmp_path / "out")]) == 0
    assert (tmp_path / "out" / "index.tsv").read_text() == "family\tbundle\tgenes\nfam1\tfam1.clades\t4\n"


@pytest.mark.parametrize("before", ["  ", "\t", "﻿", "x"])
def test_a_tree_bundle_with_a_mark_anywhere_in_a_line_is_refused(tmp_path, capsys, before):
    texts = _texts()
    (tmp_path / "a.tsv").write_text(bundle_text() + before + texts[0])
    assert run("summarise", tmp_path / "a.tsv", "--out-dir", tmp_path / "out") == 2
    assert "a.tsv, line 7: this is a clades file, or one under an older mark, not a tree bundle: the line holds " \
           "the mark #hammond-clades" in capsys.readouterr().err
    assert not (tmp_path / "out").exists()


# a family file's run writes over no clades bundle, no other family's file and no other file


@pytest.mark.parametrize("command", ["summarise", "cut"])
@pytest.mark.parametrize("gzipped", [False, True])
def test_a_family_file_named_like_a_bundle_does_not_write_over_it(made, capsys, command, gzipped):
    tmp_path, _, singles, tree = made
    extra = ["--species-tree", tree] if command == "cut" else []
    (tmp_path / "chunks").mkdir()
    if gzipped:
        write_gzip(tmp_path / "chunks" / "chunk_01.tsv.gz", bundle_text())
    else:
        (tmp_path / "chunks" / "chunk_01.tsv").write_text(bundle_text())
    out = tmp_path / "out"
    assert run(command, tmp_path / "chunks", "--out-dir", out, "--min-genes", "1", *extra) == 0
    if gzipped:
        # the bundle is chunk_01.clades.gz; a gzip file named chunk_01.clades is a bundle too
        (out / "chunk_01.clades.gz").rename(out / "chunk_01.clades")
    before = {p.name: p.read_bytes() for p in out.iterdir()}
    (tmp_path / "fam").mkdir()
    (tmp_path / "fam" / "chunk_01.nwk").write_text("\n".join(FAMILIES["fam1"]) + "\n")
    (tmp_path / "fam" / "aaa.nwk").write_text("\n".join(FAMILIES["fam3"]) + "\n")
    capsys.readouterr()
    assert run(command, tmp_path / "fam", "--out-dir", out, "--min-genes", "1", *extra) == 2
    assert "chunk_01.clades exists and holds more than one family, a clades bundle; phylogyver writes family " \
           "chunk_01 over no bundle" in capsys.readouterr().err
    # nothing written: not the other family's file, not the table
    assert {p.name: p.read_bytes() for p in out.iterdir()} == before


def test_a_family_file_writes_only_over_the_clades_file_of_the_same_family(made, capsys):
    tmp_path, _, singles, _ = made
    out = tmp_path / "out"
    assert run("summarise", singles, "--out-dir", out, "--min-genes", "1") == 0
    first = {p.name: p.read_bytes() for p in out.iterdir()}
    # a rerun writes over its own output, the same bytes
    assert run("summarise", singles, "--out-dir", out, "--min-genes", "1") == 0
    assert {p.name: p.read_bytes() for p in out.iterdir()} == first
    # another family's file, a file that is no clades file, an empty file
    cases = [
        ((out / "fam2.clades").read_bytes(), "exists and holds family fam2, not fam1"),
        (b"some notes\n", "exists and is not a clades file that phylogyver reads"),
        (b"", "exists and is not a clades file that phylogyver reads"),
        (b"\x1f\x8b\x08broken", "exists and is not a clades file that phylogyver reads"),
    ]
    for data, message in cases:
        (out / "fam1.clades").write_bytes(data)
        before = {p.name: p.read_bytes() for p in out.iterdir()}
        assert run("summarise", singles, "--out-dir", out, "--min-genes", "1") == 2
        assert f"fam1.clades {message}" in capsys.readouterr().err
        assert {p.name: p.read_bytes() for p in out.iterdir()} == before


# small points: the files index passes over, a byte order mark before a mark in a family file


def test_index_says_how_many_files_of_the_older_endings_it_skipped(tmp_path, capsys):
    texts = _texts()
    (tmp_path / "a.clades").write_text(texts[0])
    for name in ("b.summary", "c.summaries", "d.summaries.gz", "notes.txt"):
        (tmp_path / name).write_text(texts[1])
    assert main(["index", str(tmp_path)]) == 0
    err = capsys.readouterr().err
    assert "phylogyver index: skipped 3 files ending in .summary, .summaries or .summaries.gz; " \
           "phylogyver indexes only .clades files" in err
    assert "1 family in 1 clades file" in err
    (tmp_path / "only").mkdir()
    (tmp_path / "only" / "b.summary").write_text(texts[1])
    assert main(["index", str(tmp_path / "only")]) == 2
    err = capsys.readouterr().err
    assert "skipped 1 file ending in .summary" in err and "holds no clades file" in err
    # no line when there is no such file
    (tmp_path / "plain").mkdir()
    (tmp_path / "plain" / "a.clades").write_text(texts[0])
    assert main(["index", str(tmp_path / "plain")]) == 0
    assert "skipped" not in capsys.readouterr().err


@pytest.mark.parametrize("mark", ["#hammond-clades\t3", "#hammond-gene-tree-summary\t3", "#example-gene-tree-summary\t2"])
def test_a_family_file_with_a_byte_order_mark_before_a_mark_gets_the_clades_message(tmp_path, capsys, mark):
    text = _texts()[0]
    (tmp_path / "in").mkdir()
    (tmp_path / "in" / "x.nwk").write_text("﻿" + mark + "\tphylogyver 0.2.0\n" + text.split("\n", 1)[1])
    assert run("summarise", tmp_path / "in", "--out-dir", tmp_path / "out") == 1
    assert "x.nwk: this file is already a clades file, or one under an older mark" in capsys.readouterr().err
    assert not (tmp_path / "out" / "x.clades").exists()
    assert summary.is_summary("﻿" + mark) and not summary.is_summary("﻿((A,B),C);")


def test_the_messages_call_the_file_a_clades_file(tmp_path):
    with pytest.raises(summary.SummaryError, match="a clades file is written with the name of its family"):
        summary.family_line(None)
    with pytest.raises(summary.SummaryError, match="the line #family of a clades file cannot keep"):
        summary.family_line("a\tb")
    with pytest.raises(summary.SummaryError, match="the #genomes_outside line of a clades file cannot keep it"):
        cut._writable({"": "_1"})


# a block that lost its first lines: index reads each block in its order


def _folder_with(tmp_path, name, data):
    folder = tmp_path / "f"
    folder.mkdir()
    (folder / name).write_bytes(data)
    return folder


@pytest.mark.parametrize("case, message", [
    ("no mark line", "a line #family comes only second in its block, after the line #hammond-clades"),
    ("mark in capitals", "the header line #HAMMOND-CLADES comes after the sections of the block of family fam1"),
    ("no mark and no #family", "the header line #genomes comes after the sections of the block of family fam1"),
])
@pytest.mark.parametrize("gzipped", [False, True])
def test_index_refuses_a_block_that_lost_its_first_lines(tmp_path, capsys, case, message, gzipped):
    # before: the block was read as lines of the block before it; its family vanished, exit 0
    texts = _texts()
    if case == "no mark line":
        lost = texts[1].split("\n", 1)[1]
    elif case == "mark in capitals":
        lost = texts[1].replace("#hammond-clades", "#HAMMOND-CLADES", 1)
    else:
        lost = texts[1].split("\n", 2)[2]
    data = (texts[0] + lost + texts[2]).encode()
    name = "b.clades.gz" if gzipped else "b.clades"
    folder = _folder_with(tmp_path, name, gzip.compress(data) if gzipped else data)
    assert main(["index", str(folder)]) == 2
    assert f"{name}, line {texts[0].count(chr(10)) + 1}: {message}" in capsys.readouterr().err
    assert sorted(p.name for p in folder.iterdir()) == [name]


def test_index_refuses_a_second_line_family_in_one_block(tmp_path, capsys):
    text = _texts()[0]
    first, second, rest = text.split("\n", 2)
    folder = _folder_with(tmp_path, "b.clades", f"{first}\n{second}\n#family\tfam9\n{rest}".encode())
    assert main(["index", str(folder)]) == 2
    assert "b.clades, line 3: a line #family comes only second in its block" in capsys.readouterr().err
    assert not (folder / "index.tsv").exists()


def test_index_refuses_a_section_twice_in_one_block(tmp_path, capsys):
    # the gene rows of a block that lost its header, inside the block before it, were counted into it
    texts = _texts()
    genes = texts[1][texts[1].index("#section\tgenes"):texts[1].index("#section\tclades")]
    line = texts[0].count("\n") + 1
    folder = _folder_with(tmp_path, "b.clades", (texts[0] + genes).encode())
    assert main(["index", str(folder)]) == 2
    assert f"b.clades, line {line}: the section genes comes twice in the block of family fam1" in capsys.readouterr().err
    assert not (folder / "index.tsv").exists()


def test_a_family_file_does_not_write_over_a_clades_file_with_a_block_that_lost_its_first_line(made, capsys):
    tmp_path, _, singles, _ = made
    out = tmp_path / "out"
    assert run("summarise", singles, "--out-dir", out, "--min-genes", "1") == 0
    texts = _texts()
    (out / "fam1.clades").write_bytes((out / "fam1.clades").read_bytes() + texts[1].split("\n", 1)[1].encode())
    before = {p.name: p.read_bytes() for p in out.iterdir()}
    capsys.readouterr()
    assert run("summarise", singles, "--out-dir", out, "--min-genes", "1") == 2
    assert "fam1.clades exists and is not a clades file that phylogyver reads" in (err := capsys.readouterr().err)
    assert "a line #family comes only second in its block" in err
    assert {p.name: p.read_bytes() for p in out.iterdir()} == before


# two family names that differ only in case (or in Unicode form) are one family name, on every disk


@pytest.mark.parametrize("command", ["summarise", "cut"])
@pytest.mark.parametrize("threads", ["1", "2"])
@pytest.mark.parametrize("names", [("famX", "FAMX"), ("famé", "famé"), ("straße", "STRASSE")])
def test_family_files_whose_names_differ_only_in_case_are_refused(made, capsys, command, threads, names):
    # before: on a disk that ignores case, one FAMX.clades holding one of them, and both in families.tsv
    tmp_path, _, _, tree = made
    extra = ["--species-tree", tree] if command == "cut" else []
    for folder, name, family in (("a", names[0], "fam1"), ("b", names[1], "fam3")):
        (tmp_path / folder).mkdir()
        (tmp_path / folder / f"{name}.nwk").write_text("\n".join(FAMILIES[family]) + "\n")
    out = tmp_path / "out"
    code = main([command, str(tmp_path / "a" / f"{names[0]}.nwk"), str(tmp_path / "b" / f"{names[1]}.nwk"),
                 "--out-dir", str(out), "--min-genes", "1", "--threads", threads, *map(str, extra)])
    assert code == 2
    assert f"give the family names {names[0]} and {names[1]}, which differ only in case or Unicode form" \
        in capsys.readouterr().err
    assert not out.exists()


def test_the_same_family_name_twice_keeps_its_message(made, capsys):
    tmp_path, _, singles, _ = made
    (tmp_path / "b").mkdir()
    (tmp_path / "b" / "fam1.nwk").write_text("\n".join(FAMILIES["fam1"]) + "\n")
    assert run("summarise", singles / "fam1.nwk", tmp_path / "b" / "fam1.nwk", "--out-dir", tmp_path / "out") == 2
    assert "give the same family name, fam1; each family needs its own name" in capsys.readouterr().err


def test_writing_over_a_clades_file_whose_family_differs_only_in_case_is_refused(made, capsys):
    tmp_path, _, singles, _ = made
    out = tmp_path / "out"
    assert run("summarise", singles / "fam1.nwk", "--out-dir", out, "--min-genes", "1") == 0
    text = (out / "fam1.clades").read_text().replace("#family\tfam1\n", "#family\tFAM1\n")
    (out / "fam1.clades").write_text(text)
    before = {p.name: p.read_bytes() for p in out.iterdir()}
    capsys.readouterr()
    assert run("summarise", singles / "fam1.nwk", "--out-dir", out, "--min-genes", "1") == 2
    assert "fam1.clades exists and holds family FAM1, not fam1 (the names differ only in case or Unicode form; " \
           "a disk that ignores case holds one file for both)" in capsys.readouterr().err
    assert {p.name: p.read_bytes() for p in out.iterdir()} == before


def test_tree_bundles_whose_family_or_file_names_differ_only_in_case_are_refused(tmp_path, capsys):
    for folder, name, family in (("a", "one.tsv", "famX"), ("b", "two.tsv", "FAMX"),
                                 ("c", "chunk.tsv", "fam1"), ("d", "CHUNK.tsv", "fam2")):
        (tmp_path / folder).mkdir()
        (tmp_path / folder / name).write_text(f"{family}\t{FAMILIES['fam1'][0]}\n")
    assert run("summarise", tmp_path / "a" / "one.tsv", tmp_path / "b" / "two.tsv", "--out-dir", tmp_path / "o1") == 2
    assert "family famX in " in (err := capsys.readouterr().err) and \
        "and family FAMX in " in err and "differ only in case or Unicode form" in err
    assert not (tmp_path / "o1").exists()
    # one bundle holding both
    (tmp_path / "e.tsv").write_text(f"famX\t{FAMILIES['fam1'][0]}\nFAMX\t{FAMILIES['fam1'][0]}\n")
    assert run("summarise", tmp_path / "e.tsv", "--out-dir", tmp_path / "o2") == 2
    assert "differ only in case or Unicode form" in capsys.readouterr().err
    assert not (tmp_path / "o2").exists()
    # two clades bundles chunk.clades and CHUNK.clades, one file on a disk that ignores case
    assert run("summarise", tmp_path / "c" / "chunk.tsv", tmp_path / "d" / "CHUNK.tsv", "--out-dir", tmp_path / "o3") == 2
    assert "would write chunk.clades and CHUNK.clades, names that differ only in case" in capsys.readouterr().err
    assert not (tmp_path / "o3").exists()


def test_index_refuses_family_names_that_differ_only_in_case(tmp_path, capsys):
    texts = _texts()
    (tmp_path / "a.clades").write_text(texts[0])
    (tmp_path / "b.clades").write_text(texts[1].replace("#family\tfam2\n", "#family\tFAM1\n"))
    assert main(["index", str(tmp_path)]) == 2
    assert "family fam1 in a.clades and family FAM1 in b.clades have names that differ only in case" \
        in capsys.readouterr().err
    assert not (tmp_path / "index.tsv").exists()
    assert bundle.folded("famX") == bundle.folded("FAMX") and bundle.folded("famé") == bundle.folded("FAMÉ")
    assert bundle.folded("famX") != bundle.folded("famY")


# a name that holds a mark's text: cut and summarise refuse it, as index refuses the file


@pytest.mark.parametrize("mark", ["#hammond-clades", "#hammond-gene-tree-summary", "#example-gene-tree-summary"])
@pytest.mark.parametrize("where", ["gene", "ale gene", "family", "dropped genome"])
def test_cut_and_summarise_refuse_a_name_that_holds_a_mark(made, capsys, mark, where):
    # before: the clades file was written, and 'phylogyver index' refused it
    tmp_path, _, _, tree = made
    (tmp_path / "m").mkdir()
    trees = "\n".join(FAMILIES["fam1"]) + "\n"
    family, gene, command, extra = "famM", f"A{mark}_1", "summarise", []
    if where == "gene":
        (tmp_path / "m" / "famM.nwk").write_text(trees.replace("A_1", f"'{gene}'"))
    elif where == "ale gene":
        (tmp_path / "m" / "famM.ale").write_text(ale_text(trees).replace("A_1", gene))
    elif where == "family":
        family = f"x{mark}"
        (tmp_path / "m" / f"{family}.nwk").write_text(trees)
    else:
        gene, command, extra = f"Z{mark}", "cut", ["--species-tree", tree]
        (tmp_path / "m" / "famM.nwk").write_text(trees.replace("A_1", f"'{gene}'"))
    assert run(command, tmp_path / "m", "--out-dir", tmp_path / "out", "--min-genes", "1", *extra) == 1
    err = capsys.readouterr().err
    if where == "family":
        assert f"the family name '{family}' holds the text {mark}, a mark of a clades file" in err
    elif where == "dropped genome":
        assert f"family famM: the genome '{gene}' of a dropped gene holds the text {mark}" in err
    else:
        assert f"family famM: the gene name '{gene}' holds the text {mark}, a mark of a clades file" in err
    assert "'phylogyver index' refuses a line that holds a mark after its start" in err
    assert not list((tmp_path / "out").glob("*.clades"))


def test_a_gene_whose_genome_is_dropped_may_hold_a_mark_after_its_genome(made):
    # only what the clades file holds is checked: the genome Z, not the dropped gene's whole name
    tmp_path, _, _, tree = made
    (tmp_path / "m").mkdir()
    (tmp_path / "m" / "famM.nwk").write_text("\n".join(FAMILIES["fam1"]).replace("A_1", "Z_#hammond-clades") + "\n")
    assert run("cut", tmp_path / "m", "--out-dir", tmp_path / "out", "--min-genes", "1", "--species-tree", tree) == 0
    assert "#genomes_outside\tZ\n" in (tmp_path / "out" / "famM.clades").read_text()


# a broken gzip file: the message names it


def test_a_broken_gzip_file_is_named(tmp_path, capsys):
    texts = _texts()
    whole = gzip.compress(texts[0].encode())
    cases = {
        "followed": ("index", "x.clades.gz", whole + texts[1].encode(), "Not a gzipped file"),
        "short": ("index", "x.clades.gz", whole[:len(whole) // 2], "Compressed file ended before"),
        "followed tree": ("summarise", "chunk.tsv.gz", gzip.compress(bundle_text().encode()) + b"famZ\t(a,b);\n",
                          "Not a gzipped file"),
        "short tree": ("summarise", "chunk.tsv.gz", gzip.compress(bundle_text().encode())[:60],
                       "Compressed file ended before"),
    }
    for case, (command, name, data, reason) in cases.items():
        folder = tmp_path / case.replace(" ", "_")
        folder.mkdir()
        (folder / name).write_bytes(data)
        args = [folder] if command == "index" else [folder / name, "--out-dir", folder / "out"]
        assert main([command, *map(str, args)]) == 2, case
        err = capsys.readouterr().err
        assert f"{folder / name}, after line " in err and "the gzip file is broken or cut short, or other bytes " \
            "follow it" in err and reason in err, (case, err)
        assert sorted(p.name for p in folder.iterdir()) == [name]


# a block cut short at the end: its rows against the counts of its header


def _lines(text):
    return text.splitlines(keepends=True)


def _at(lines, start):
    return next(i for i, line in enumerate(lines) if line.startswith(start))


@pytest.mark.parametrize("case, said", [
    ("in the gene rows", "#clades says 15 clade rows and the block holds 0"),
    ("after the header", "#clades says 15 clade rows and the block holds 0"),
    ("in the clade rows", "#clades says 15 clade rows and the block holds 4"),
    ("before the section splits", "#splits says 25 split rows and the block holds 0"),
    ("in the split rows", "#splits says 25 split rows and the block holds 22"),
])
@pytest.mark.parametrize("gzipped", [False, True])
def test_index_refuses_a_block_cut_short_at_the_end(tmp_path, capsys, case, said, gzipped):
    # before: fam3 got the genes it had kept (2, or 0 for the header alone), exit 0
    lines = _lines(_texts()[2])
    keep = {"in the gene rows": _at(lines, "#section\tgenes") + 4, "after the header": _at(lines, "#section\tgenes"),
            "in the clade rows": _at(lines, "#section\tclades") + 6, "before the section splits": _at(lines, "#section\tsplits"),
            "in the split rows": len(lines) - 3}[case]
    data = "".join(lines[:keep]).encode()
    name = "fam3.clades.gz" if gzipped else "fam3.clades"
    folder = _folder_with(tmp_path, name, gzip.compress(data) if gzipped else data)
    assert main(["index", str(folder)]) == 2
    assert f"{folder / name}, the block of family fam3 from line 1: {said}; was the block cut short?" in \
        capsys.readouterr().err
    assert sorted(p.name for p in folder.iterdir()) == [name]


def test_index_refuses_a_bundle_whose_last_or_middle_block_is_cut_short(tmp_path, capsys):
    texts = _texts()
    cut_short = "".join(_lines(texts[1])[:-2])
    start = texts[0].count("\n") + 1
    for name, data in (("last.clades", texts[0] + cut_short), ("middle.clades", texts[0] + cut_short + texts[2])):
        folder = tmp_path / name
        folder.mkdir()
        (folder / name).write_text(data)
        assert main(["index", str(folder)]) == 2
        assert f"{name}, the block of family fam2 from line {start}: #splits says 16 split rows and the block " \
               "holds 14; was the block cut short?" in capsys.readouterr().err
        assert sorted(p.name for p in folder.iterdir()) == [name]


def test_index_refuses_a_block_that_holds_rows_of_the_next_block(tmp_path, capsys):
    # the next block lost its lines before its third split row: they were read as rows of fam1, fam2 vanished
    texts = _texts()
    lines = _lines(texts[1])
    rest = "".join(lines[_at(lines, "#section\tsplits") + 4:])
    folder = _folder_with(tmp_path, "b.clades", (texts[0] + rest + texts[2]).encode())
    assert main(["index", str(folder)]) == 2
    assert "b.clades, the block of family fam1 from line 1: #splits says 18 split rows and the block holds 32; " \
           "has the next block lost its first lines?" in capsys.readouterr().err
    assert not (folder / "index.tsv").exists()


@pytest.mark.parametrize("change, message", [
    (lambda t: t.replace("#clades\t15\n", ""), "the block of family fam3 from line 1: the block has no line #clades, "
                                               "which says how many clade rows it holds"),
    (lambda t: t.replace("#splits\t25\n", ""), "the block of family fam3 from line 1: the block has no line #splits, "
                                               "which says how many split rows it holds"),
    (lambda t: t.replace("#clades\t15\n", "#clades\tx\n"), "line 9: the line #clades of family fam3 holds a tab and a whole number"),
    (lambda t: t.replace("#clades\t15\n", "#clades\t-15\n"), "line 9: the line #clades of family fam3 holds a tab and a whole number"),
    (lambda t: t.replace("#clades\t15\n", "#clades\t15\t15\n"), "line 9: the line #clades of family fam3 holds a tab and a whole number"),
    (lambda t: t.replace("#splits\t25\n", "#splits\t２５\n"), "line 10: the line #splits of family fam3 holds a tab and a whole number"),
    (lambda t: t.replace("#splits\t25\n", "#splits\t25\n#clades\t15\n"), "line 11: the line #clades comes twice in the block of family fam3"),
])
def test_index_refuses_a_block_whose_count_lines_are_missing_or_wrong(tmp_path, capsys, change, message):
    folder = _folder_with(tmp_path, "fam3.clades", change(_texts()[2]).encode())
    assert main(["index", str(folder)]) == 2
    assert f"fam3.clades, {message}" in capsys.readouterr().err
    assert not (folder / "index.tsv").exists()


def test_index_reads_a_block_whose_rows_match_its_counts(tmp_path, capsys):
    # blank lines are no rows; a block of one gene has no split rows, and may lack the section splits
    texts = _texts()
    lines = _lines(texts[2])
    spaced = "".join(lines[:-2] + ["\n", "  \n"] + lines[-2:] + ["\n"])
    one = ("#hammond-clades\t3\tphylogyver 0.2.0\n#family\tsolo\n#genomes\tA\n#trees\t1\n#clades\t1\n#splits\t0\n"
           "#section\tgenes\ngene\tname\tquoted\n0\tA_1\tno\n#section\tclades\n"
           "clade\tgenes\ttrees\tmean_length\tlength_spread\tlengths_missing\n0\t0\t1\t0\t0\t1\n")
    folder = _folder_with(tmp_path, "b.clades", (texts[0] + spaced + one + one.replace("solo", "solo2") +
                                                 "#section\tsplits\nclade\tchild_a\tchild_b\ttrees\n").encode())
    assert main(["index", str(folder)]) == 0
    assert (folder / "index.tsv").read_text() == ("family\tbundle\tgenes\nfam1\tb.clades\t4\nfam3\tb.clades\t4\n"
                                                  "solo\tb.clades\t1\nsolo2\tb.clades\t1\n")


@pytest.mark.parametrize("name, data", [
    ("x.clades.gz", b""),
    ("x.clades", b""),
    ("x.clades.gz", gzip.compress(b"", mtime=0)),
    ("x.clades", b"\n  \n\r\n"),
    ("x.clades.gz", gzip.compress(b"\n\n", mtime=0)),
], ids=["0-byte gzip name", "0-byte plain", "gzip of nothing", "blank lines", "gzip of blank lines"])
def test_index_refuses_a_clades_file_with_no_block(tmp_path, capsys, name, data):
    # before: "0 families in 1 clades file", an index of no row, exit 0
    folder = _folder_with(tmp_path, name, data)
    (folder / "a.clades").write_text(_texts()[0])
    assert main(["index", str(folder)]) == 2
    assert f"{folder / name}: the file holds no block; a clades file holds one block or more, each starting with " \
           "the line #hammond-clades. Is the file empty?" in capsys.readouterr().err
    assert sorted(p.name for p in folder.iterdir()) == sorted(["a.clades", name])


def test_a_family_file_does_not_write_over_its_own_clades_file_cut_short(made, capsys):
    tmp_path, _, singles, _ = made
    out = tmp_path / "out"
    assert run("summarise", singles, "--out-dir", out, "--min-genes", "1") == 0
    whole = (out / "fam3.clades").read_bytes()
    for data, said in ((b"".join(whole.splitlines(keepends=True)[:-1]), "#splits says 25 split rows and the block holds 24"),
                       (whole.split(b"#section\tgenes")[0], "#clades says 15 clade rows and the block holds 0")):
        (out / "fam3.clades").write_bytes(data)
        before = {p.name: p.read_bytes() for p in out.iterdir()}
        capsys.readouterr()
        assert run("summarise", singles, "--out-dir", out, "--min-genes", "1") == 2
        err = capsys.readouterr().err
        assert "fam3.clades exists and is not a clades file that phylogyver reads" in err
        assert f"the block of family fam3 from line 1: {said}; was the block cut short?" in err
        assert {p.name: p.read_bytes() for p in out.iterdir()} == before


# the last line of a clades file ends with a line feed; a cut inside it can leave a row that reads

LINE_FEED = ("the last line of the file has no line feed. phylogyver and HAMMOND end every line of a clades file "
             "with one, so the file was likely cut short, as a copy that stopped can leave: copy it again from its "
             "source. If the file is whole, add the line feed")


def _twelve():
    """A family of 12 trees: its last split row is 10, 8, 1, 12, so a cut inside the 12 leaves 1 tree."""
    return written(summary.of_trees(newick.parse_many("\n".join(["((A_1,B_1),(C_1,D_1));"] * 12))), family="many")


@pytest.mark.parametrize("case", ["count cut to its first digit", "row cut after its last tab", "whole, no line feed",
                                  "CRLF cut between CR and LF", "bundle, last block cut", "a last line of spaces"])
@pytest.mark.parametrize("gzipped", [False, True])
def test_index_refuses_a_clades_file_whose_last_line_has_no_line_feed(tmp_path, capsys, case, gzipped):
    # before: each was read, exit 0; the first gave a split of 'many' held by 1 tree of 12
    text = _twelve()
    assert text.endswith("\n10\t8\t1\t12\n")
    data = {"count cut to its first digit": text[:-2],
            "row cut after its last tab": text[:-3],
            "whole, no line feed": text[:-1],
            "CRLF cut between CR and LF": text.replace("\n", "\r\n")[:-1],
            "bundle, last block cut": _texts()[0] + text[:-2],
            "a last line of spaces": text + "  "}[case].encode()
    lines = data.count(b"\n") + 1
    name = "many.clades.gz" if gzipped else "many.clades"
    folder = _folder_with(tmp_path, name, gzip.compress(data, mtime=0) if gzipped else data)
    assert main(["index", str(folder)]) == 2
    assert f"{folder / name}, line {lines}: {LINE_FEED}" in capsys.readouterr().err
    assert sorted(p.name for p in folder.iterdir()) == [name]


def test_index_takes_the_line_feed_of_the_text_inside_a_gzip_file(tmp_path, capsys):
    # the rule is on the text: a member that ends without a line feed, followed by one that gives it, is whole
    text = _twelve()
    folder = _folder_with(tmp_path, "x.clades.gz", gzip.compress(text[:-1].encode(), mtime=0) +
                          gzip.compress(b"\n", mtime=0))
    (folder / "y.clades").write_text(_texts()[0] + "\n\n")
    assert main(["index", str(folder)]) == 0
    assert (folder / "index.tsv").read_text() == "family\tbundle\tgenes\nmany\tx.clades.gz\t4\nfam1\ty.clades\t4\n"


def test_a_family_file_does_not_write_over_its_own_clades_file_without_a_final_line_feed(made, capsys):
    tmp_path, _, singles, _ = made
    out = tmp_path / "out"
    assert run("summarise", singles, "--out-dir", out, "--min-genes", "1") == 0
    whole = (out / "fam3.clades").read_bytes()
    last = whole.count(b"\n")
    for data in (whole[:-1], whole[:-2]):
        (out / "fam3.clades").write_bytes(data)
        before = {p.name: p.read_bytes() for p in out.iterdir()}
        capsys.readouterr()
        assert run("summarise", singles, "--out-dir", out, "--min-genes", "1") == 2
        err = capsys.readouterr().err
        assert f"fam3.clades exists and is not a clades file that phylogyver reads ({out / 'fam3.clades'}, line " \
               f"{last}: {LINE_FEED})" in err
        assert {p.name: p.read_bytes() for p in out.iterdir()} == before


# the section genes and its line of column names: no header line counts the genes

def _genes_lost(text, how):
    lines = _lines(text)
    at = _at(lines, "#section\tgenes")
    clades = _at(lines, "#section\tclades")
    assert lines[at + 1] == "gene\tname\tquoted\n"
    return "".join({"column line": lines[:at + 1] + lines[at + 2:],
                    "column line changed": lines[:at + 1] + ["gene\tname\n"] + lines[at + 2:],
                    "column line and rows": lines[:at + 1] + lines[clades:],
                    "section": lines[:at] + lines[clades:],
                    "#section line": lines[:at] + lines[at + 1:]}[how])


@pytest.mark.parametrize("gzipped", [False, True])
@pytest.mark.parametrize("where", ["alone", "middle of a bundle"])
@pytest.mark.parametrize("how", ["column line", "column line changed"])
def test_index_refuses_a_section_genes_whose_first_line_is_not_its_column_line(tmp_path, capsys, gzipped, where, how):
    # before: a lost column line gave one gene too few (fam2: 4 for 5), exit 0
    texts = _texts()
    data = (_genes_lost(texts[1], how) if where == "alone" else texts[0] + _genes_lost(texts[1], how) + texts[2]).encode()
    first = 1 if where == "alone" else texts[0].count("\n") + 1
    name = "b.clades.gz" if gzipped else "b.clades"
    folder = _folder_with(tmp_path, name, gzip.compress(data, mtime=0) if gzipped else data)
    assert main(["index", str(folder)]) == 2
    assert f"{folder / name}, line {first + 11}: the section genes of family fam2 starts with the line of column names " \
           "'gene\\tname\\tquoted'; has the section lost it?" in capsys.readouterr().err
    assert sorted(p.name for p in folder.iterdir()) == [name]


@pytest.mark.parametrize("gzipped", [False, True])
@pytest.mark.parametrize("where", ["alone", "middle of a bundle"])
@pytest.mark.parametrize("how, message", [
    ("section", "the block has no section genes, which every block holds; has it lost the section?"),
    ("#section line", "the block has no section genes, which every block holds; has it lost the section?"),
    ("column line and rows", "the section genes has no line of column names 'gene\\tname\\tquoted'; has the section "
                             "lost it?"),
])
def test_index_refuses_a_block_without_its_section_genes(tmp_path, capsys, gzipped, where, how, message):
    # before: the family was read with 0 genes, exit 0
    texts = _texts()
    data = (_genes_lost(texts[1], how) if where == "alone" else texts[0] + _genes_lost(texts[1], how) + texts[2]).encode()
    first = 1 if where == "alone" else texts[0].count("\n") + 1
    name = "b.clades.gz" if gzipped else "b.clades"
    folder = _folder_with(tmp_path, name, gzip.compress(data, mtime=0) if gzipped else data)
    assert main(["index", str(folder)]) == 2
    assert f"{folder / name}, the block of family fam2 from line {first}: {message}" in capsys.readouterr().err
    assert sorted(p.name for p in folder.iterdir()) == [name]


def test_index_reads_a_section_genes_with_blank_lines_and_carriage_returns(tmp_path, capsys):
    # a blank line before the column line, and CRLF line ends, leave the section whole
    texts = _texts()
    spaced = texts[1].replace("#section\tgenes\n", "#section\tgenes\n\n  \n")
    folder = _folder_with(tmp_path, "b.clades", (texts[0].replace("\n", "\r\n") + spaced).encode())
    assert main(["index", str(folder)]) == 0
    assert (folder / "index.tsv").read_text() == "family\tbundle\tgenes\nfam1\tb.clades\t4\nfam2\tb.clades\t5\n"


def test_a_family_file_does_not_write_over_its_own_clades_file_without_its_genes(made, capsys):
    tmp_path, _, singles, _ = made
    out = tmp_path / "out"
    assert run("summarise", singles, "--out-dir", out, "--min-genes", "1") == 0
    whole = (out / "fam3.clades").read_text()
    for how, said in (("column line", "line 12: the section genes of family fam3 starts with the line of column names"),
                      ("section", "the block of family fam3 from line 1: the block has no section genes")):
        (out / "fam3.clades").write_text(_genes_lost(whole, how))
        before = {p.name: p.read_bytes() for p in out.iterdir()}
        capsys.readouterr()
        assert run("summarise", singles, "--out-dir", out, "--min-genes", "1") == 2
        err = capsys.readouterr().err
        assert "fam3.clades exists and is not a clades file that phylogyver reads" in err and said in err, err
        assert {p.name: p.read_bytes() for p in out.iterdir()} == before


def test_the_writer_writes_the_column_line_the_reader_asks_for():
    # every block phylogyver writes has its section genes, with that line, and ends with a line feed
    for text in _texts() + [_twelve()]:
        lines = text.split("\n")
        assert lines[lines.index("#section\tgenes") + 1] == summary.GENES_COLUMNS == "gene\tname\tquoted"
        assert text.endswith("\n")
