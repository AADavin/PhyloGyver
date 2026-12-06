"""cut and completeness: summaries of Newick samples and of .ale files, cut to a species tree."""

import math
from pathlib import Path

import pytest

from helpers import ale_text, written
from phylogyver import cut, newick, summary
from phylogyver.cli import main
from phylogyver.numbers import natural_sorted, shortest

SAMPLE = """(((A_1:0.1,Z_1:0.2):0.3,(C_1:0.4,Y_2:0.5):0.6):0.7,(B_1:0.8,Z_2:0.9):1.0);
(((A_1:0.2,B_1:0.1):0.2,Z_1:0.3):0.4,((C_1:0.5,Y_2:0.6):0.7,Z_2:0.8):0.9);
((A_1:0.15,(Z_1:0.25,Z_2:0.35):0.45):0.55,((B_1:0.65,C_1:0.75):0.85,Y_2:0.95):1.05);
(((A_1:0.1,Z_1:0.2):0.3,(C_1:0.4,Y_2:0.5):0.6):0.7,(B_1:0.8,Z_2:0.9):1.0);
"""

# by hand: the trees above with the genes of Z and Y removed, each node left with one child joined
CUT_BY_HAND = """((A_1:0.4,C_1:1.0):0.7,B_1:1.8);
((A_1:0.2,B_1:0.1):0.6,C_1:2.1);
(A_1:0.7,(B_1:0.65,C_1:0.75):1.9);
((A_1:0.4,C_1:1.0):0.7,B_1:1.8);
"""

# a hand-written .ale file of one tree of three genes, ((A_1,B_1),C_1), seen 10 times
ALE_THREE = """#constructor_string
((A_1:1,B_1:2):0.5,C_1:3);
#observations
10
#Bip_counts
4\t10
5\t10
6\t10
#Bip_bls
1\t10
2\t20
3\t35
4\t35
5\t20
6\t10
#Dip_counts
4\t1\t2\t10
5\t1\t3\t10
6\t2\t3\t10
#last_leafset_id
6
#leaf-id
A_1\t1
B_1\t2
C_1\t3
#set-id
1\t:\t1
2\t:\t2
3\t:\t3
4\t:\t1\t2
5\t:\t1\t3
6\t:\t2\t3
#END
"""


def test_numbers_are_written_with_the_fewest_digits_and_no_exponent():
    assert shortest(10000.0) == "10000"
    assert shortest(0.0) == "0"
    assert shortest(1e-05) == "0.00001"
    assert shortest(2.3356283345239004) == "2.3356283345239004"
    assert shortest(1.5e16) == "15000000000000000"
    assert shortest(0.1 + 0.2) == "0.30000000000000004"
    assert natural_sorted(["n10", "n2", "a", "n1"]) == ["a", "n1", "n2", "n10"]


def test_a_sample_of_trees_gives_every_side_of_every_edge():
    s = summary.of_trees(newick.parse_many("((A:1,B:2):0.5,(C:3,D:4):0.25);\n((A:1,C:2):1,(B:3,D:4):1);\n"))
    assert s.genes == ["A", "B", "C", "D"]
    # 4 genes, 2 sides for each of the 4 + 3 other sides of pairs, and the whole tree
    assert [m for m in s.sets if len(m) == 2] == [(0, 1), (0, 2), (1, 3), (2, 3)]
    assert s.sets[-1] == (0, 1, 2, 3)
    pair = s.sets.index((0, 1))
    assert s.counts[pair].trees == 1.0 and s.counts[pair].mean == 0.75
    gene_a = s.sets.index((0,))
    assert s.counts[gene_a].trees == 2.0 and s.counts[gene_a].mean == 1.0 and s.counts[gene_a].spread == 0.0
    # each tree of 4 genes has 5 edges, each a rooting of the whole tree
    assert sum(times for _, times in s.shown[-1]) == 10.0
    text = written(s)
    assert text.startswith("#hammond-clades\t3\tphylogyver 0.2.0\n#family\tfam\n#genomes\tA\tB\tC\tD\n")
    assert "#trees\t2\n#rooted\tfalse\n#reroot\tnone\n#one_root\tfalse\n#widest_node\t0\n#clades\t" in text


def test_polytomies_and_weights_are_refused():
    with pytest.raises(summary.SummaryError):
        summary.of_trees(newick.parse_many("((A,B,C),D,E);"))
    with pytest.raises(summary.SummaryError):
        summary.of_trees(newick.parse_many("(A,B,C,D);"))
    with pytest.raises(summary.SummaryError):
        summary.of_trees(newick.parse_many("[&W 0.5] ((A,B),C);"))


def _same_but_the_lengths(a, b):
    assert a.genes == b.genes
    assert a.trees == b.trees
    assert a.sets == b.sets
    assert a.shown == b.shown
    for x, y in zip(a.counts, b.counts):
        assert x.trees == y.trees and x.with_length == y.with_length
        assert math.isclose(x.mean, y.mean, rel_tol=1e-12, abs_tol=1e-12)


def test_a_cut_sample_is_the_sample_of_the_trees_cut_by_hand():
    found, inside, kind = cut.cut_text(SAMPLE, {"A", "B", "C"}, "_@", 1)
    by_hand = summary.of_trees(newick.parse_many(CUT_BY_HAND))
    assert (inside, kind) == (3, "trees")
    _same_but_the_lengths(found, by_hand)
    assert found.cut == (3, ["Y", "Z"])
    text = written(found)
    assert "#genes_outside\t3\n#genomes_outside\tY\tZ\n" in text
    assert "#spread_known" not in text


def test_an_ale_file_reads_as_the_summary_of_its_trees():
    s = summary.parse_ale(ALE_THREE)
    assert s.genes == ["A_1", "B_1", "C_1"] and s.trees == 10
    assert s.sets == [(0,), (1,), (2,), (0, 1), (0, 2), (1, 2), (0, 1, 2)]
    assert [c.mean for c in s.counts] == [1.0, 2.0, 3.5, 3.5, 2.0, 1.0, 0.0]
    # the whole tree splits once per edge: three edges, each seen 10 times
    assert s.shown[-1] == [((0, 5), 10.0), ((3, 2), 10.0), ((4, 1), 10.0)]
    assert not s.spread_known and "#spread_known\tno\n" in written(s)
    # the same file, made from the trees, gives the same summary
    trees = "((A_1:1,B_1:2):0.5,C_1:3);\n" * 10
    _same_but_the_lengths(summary.parse_ale(ale_text(trees)), summary.of_trees(newick.parse_many(trees)))


def test_an_ale_file_cut_on_its_counts_is_the_sample_of_the_cut_trees():
    ale = ale_text(SAMPLE)
    whole = summary.parse_ale(ale)
    _same_but_the_lengths(whole, summary.of_trees(newick.parse_many(SAMPLE)))
    found, inside, kind = cut.cut_text(ale, {"A", "B", "C"}, "_@", 1)
    assert (inside, kind) == (3, "ale")
    _same_but_the_lengths(found, summary.of_trees(newick.parse_many(CUT_BY_HAND)))
    assert found.cut == (3, ["Y", "Z"])
    # a joined branch has the summed length of its parts, and its spread is not known
    assert not found.spread_known


def test_a_broken_ale_file_is_refused():
    with pytest.raises(summary.SummaryError):
        summary.parse_ale(ALE_THREE.replace("#END\n", ""))
    with pytest.raises(summary.SummaryError):
        summary.parse_ale(ALE_THREE.replace("6\t2\t3\t10", "6\t2\t3\t9"))
    with pytest.raises(summary.SummaryError):
        summary.parse_ale(ALE_THREE.replace("6\t:\t2\t3", "6\t:\t2\t2"))


def test_cut_keeps_the_families_with_enough_genes_inside(tmp_path):
    tree = tmp_path / "species.nwk"
    tree.write_text("((A,B),C);\n")
    families = tmp_path / "families"
    families.mkdir()
    (families / "fam1.nwk").write_text(SAMPLE)
    (families / "fam2.ale").write_text(ALE_THREE)
    (families / "fam3.nwk").write_text("((Z_1,Y_1),(A_1,X_1));\n")
    out = tmp_path / "clades"
    code = main(["cut", str(families), "--species-tree", str(tree), "--out-dir", str(out),
                 "--min-genes", "2", "--threads", "1"])
    assert code == 0
    assert sorted(p.name for p in out.iterdir()) == ["fam1.clades", "fam2.clades", "families.tsv"]
    assert (out / "families.tsv").read_text() == "family\tgenes_in_the_3\nfam1.nwk\t3\nfam2.ale\t3\n"
    # nothing was dropped from fam2, and the summary says so
    assert "#genes_outside\t0\n#genomes_outside\n" in (out / "fam2.clades").read_text()
    # the same command on two threads writes the same files
    again = tmp_path / "again"
    assert main(["cut", str(families), "--species-tree", str(tree), "--out-dir", str(again),
                 "--min-genes", "2", "--threads", "2"]) == 0
    for name in ["fam1.clades", "fam2.clades", "families.tsv"]:
        assert (again / name).read_text() == (out / name).read_text()


def test_completeness_is_one_minus_the_missing_fraction(tmp_path):
    missing = tmp_path / "fraction_missing.txt"
    missing.write_text("n10:0.0714\nn2:0.125\nn3:0\n")
    genomes = tmp_path / "genomes.txt"
    genomes.write_text("n10\nn2\nn7\n")
    out = tmp_path / "completeness.tsv"
    assert main(["completeness", str(missing), "--genomes", str(genomes), "-o", str(out)]) == 0
    assert out.read_text() == "genome\tcompleteness\nn2\t0.875000\nn10\t0.928600\n"
    assert main(["completeness", str(missing), "-o", str(out)]) == 0
    assert out.read_text() == "genome\tcompleteness\nn10\t0.928600\nn2\t0.875000\nn3\t1.000000\n"


DATA = Path(__file__).parent / "data"


@pytest.mark.parametrize("family, written_by_hammond", [
    ("one_tree.nwk", "one_tree.v2.summary"),
    ("three_trees.nwk", "three_trees.v2.summary"),
    ("three_trees.ale", "three_trees_ale.v2.summary"),
])
def test_the_summaries_are_those_hammond_writes(family, written_by_hammond):
    """The files of the earlier HAMMOND's observe with the species tree species_5.nwk,
    byte for byte but for the first line and the line #genomes, which format version 3 adds."""
    genomes = set(newick.read(DATA / "species_5.nwk").leaf_names())
    found, _, _ = cut.cut_text((DATA / family).read_text(), genomes, "_@", 1)
    ours = written(found, family=Path(family).stem).split("\n", 3)
    theirs = (DATA / written_by_hammond).read_text().split("\n", 1)
    assert ours[0] == "#hammond-clades\t3\tphylogyver 0.2.0"
    assert ours[1] == "#family\t" + Path(family).stem
    assert ours[2] == "\t".join(["#genomes", *sorted({cut.genome_part(g) for g in found.genes})])
    assert theirs[0] == "#hammond-gene-tree-summary\t2\tHAMMOND 0.1.0"
    assert ours[3] == theirs[1]
