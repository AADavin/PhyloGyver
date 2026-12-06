"""pick, prune, name and roots on small species trees."""

import pytest

from phylogyver import newick, species
from phylogyver.cli import main

EIGHT = "((((A:1,B:1):1,(C:1,D:1):1):1,((E:1,F:1):1,(G:1,H:1):1):1));"


def test_the_reader_takes_quotes_comments_supports_and_lengths():
    tree = newick.parse("[a comment]('gene one':1.5e-1,(B_2:2,C_3:3)95:0.5[&&NHX:x=1]);")
    leaves = tree.leaves()
    assert [leaf.name for leaf in leaves] == ["gene one", "B_2", "C_3"]
    assert leaves[0].quoted and leaves[0].length == 0.15
    inner = tree.root.children[1]
    assert inner.support == "95" and inner.name == "" and inner.length == 0.5
    assert newick.write(tree, decimals=None) == "('gene one':1.5e-1,(B_2:2,C_3:3):0.5);"


def test_the_reader_refuses_broken_trees():
    for text in ["((A,B);", "(A,B)", "(A:x,B);", "(A,B);(C"]:
        with pytest.raises(newick.NewickError):
            newick.parse_many(text)


def test_pick_spreads_the_genomes_evenly():
    tree = newick.parse(EIGHT)
    # step 2: leaves 1, 3, 5, 7 counted from 0
    assert species.pick(tree, 4) == ["B", "D", "F", "H"]
    # with A and C forced, the other two come from B, D, E, F, G, H: step 3, leaves 1 and 4
    assert species.pick(tree, 4, ["A", "C"]) == ["A", "C", "D", "G"]
    with pytest.raises(species.SpeciesError):
        species.pick(tree, 4, ["Z"])
    with pytest.raises(species.SpeciesError):
        species.pick(tree, 9)


def test_prune_joins_a_node_left_with_one_child_into_its_parents_edge():
    tree = newick.parse("(((A:1,B:2)x:3,(C:4,D:5)y:6)z:0.5,E:7);")
    pruned = species.prune(tree, {"A", "C", "D", "E"})
    # B goes, so A takes the place of its parent: 1 + 3
    assert newick.write(pruned, decimals=6, internal_names=False) == \
        "((A:4.000000,(C:4.000000,D:5.000000):6.000000):0.500000,E:7.000000);"
    assert newick.write(pruned, decimals=2) == "((A:4.00,(C:4.00,D:5.00)y:6.00)z:0.50,E:7.00);"
    # a chain of nodes left with one child adds every length on the way
    pruned = species.prune(tree, {"A", "E"})
    assert newick.write(pruned, decimals=1, internal_names=False) == "(A:4.5,E:7.0);"
    # a root left with one child gives its place, and its length, to that child
    pruned = species.prune(newick.parse("((A:1,B:2):3);"), {"A", "B"})
    assert newick.write(pruned, decimals=0, internal_names=False) == "(A:1,B:2):3;"


def test_name_numbers_the_internal_nodes_in_postorder_and_leaves_the_root():
    tree = species.name_internal(newick.parse("(((A:1,B:1):1,C:1):1,(D:1,E:1):1);"), prefix="b", start=100)
    assert newick.write(tree, decimals=None) == "(((A:1,B:1)b100:1,C:1)b101:1,(D:1,E:1)b102:1);"
    species.name_internal(tree, prefix="n", start=0, root_name="root")
    assert newick.write(tree, decimals=None) == "(((A:1,B:1)n0:1,C:1)n1:1,(D:1,E:1)n2:1)root;"


def test_roots_lists_every_branch_with_its_clade(tmp_path):
    tree = species.name_internal(newick.parse("(((A,B),C),(D,E));"))
    taxonomy = tmp_path / "taxa.tsv"
    taxonomy.write_text("id\tlineage\nA\td__X;p__One\nB\td__X;p__One\nC\td__X;p__Two\nD\td__X;p__Two\nE\td__X;p__Two\n")
    taxa = species.read_taxonomy(taxonomy, lineage_column="lineage")
    rows = {row["branch"]: row for row in species.root_positions(tree, examples=2, taxa=taxa)}
    assert rows["b100"]["genomes_below"] == 2 and rows["b100"]["examples"] == "A,B"
    assert rows["b100"]["groups_below"] == "One (2)"
    assert rows["b101"]["given_root"] == "yes" and rows["b102"]["given_root"] == "yes"
    assert rows["b101"]["groups_below"] == "One (2), Two (1)"
    assert rows["A"]["genomes_above"] == 4 and rows["A"]["given_root"] == "no"
    assert len(rows) == 8


def test_the_commands_write_their_files(tmp_path):
    tree = tmp_path / "tree.nwk"
    tree.write_text("(((A:1,B:2):3,(C:4,D:5):6):0.5,E:7);\n")
    forced = tmp_path / "forced.txt"
    forced.write_text("E\n")
    picked = tmp_path / "picked.txt"
    assert main(["pick", str(tree), "3", "--forced", str(forced), "-o", str(picked)]) == 0
    assert picked.read_text().split() == ["B", "D", "E"]
    pruned = tmp_path / "pruned.nwk"
    assert main(["prune", str(tree), str(picked), "-o", str(pruned)]) == 0
    assert pruned.read_text() == "((B:5.000000,D:11.000000):0.500000,E:7.000000);\n"
    named = tmp_path / "named.nwk"
    assert main(["name", str(pruned), "--prefix", "s", "--start", "1", "-o", str(named)]) == 0
    assert named.read_text() == "((B:5.000000,D:11.000000)s1:0.500000,E:7.000000);\n"
    roots = tmp_path / "roots.tsv"
    assert main(["roots", str(named), "-o", str(roots)]) == 0
    lines = roots.read_text().splitlines()
    assert lines[0] == "branch\tgenomes_below\tgenomes_above\texamples\tgiven_root"
    assert lines[1] == "s1\t2\t1\tB,D\tyes"
