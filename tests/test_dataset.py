"""dataset: every step into one folder."""

import re

import pytest

from helpers import ale_text
from phylogyver import dataset
from phylogyver.cli import main

try:
    import tomllib
except ModuleNotFoundError:  # Python 3.10
    tomllib = None

# the keys of HAMMOND's input file; it refuses any other
HAMMOND_KEYS = {"species", "families", "model", "out", "missing-gene-fractions", "clock-sites",
                "cross-validation", "compare-with", "batch", "batch-wait", "held"}


def read_toml(path) -> dict:
    """The keys of a hammond.toml. Python 3.10 has no tomllib; there the lines `key = "text"`
    are read by hand, which is all that phylogyver writes."""
    text = path.read_text()
    if tomllib is not None:
        return tomllib.loads(text)
    found = {}
    for line in text.splitlines():
        if line.strip() and not line.startswith("#"):
            key, value = re.fullmatch(r'([A-Za-z0-9_-]+) = "([^"\\]*)"', line).groups()
            found[key] = value
    return found

TREE = "((((A:1,B:1)x:1,(C:1,D:1)y:1)z:1,(E:1,F:1)w:1)v:0.5,G:2);\n"
TREES = """((A_1:1,(B_1:1,F_1:1):1):1,(C_1:1,(D_1:1,G_1:2):1):1);
((A_1:1,B_1:2):1,((C_1:1,D_1:1):1,(F_1:1,G_1:1):1):1);
"""


def test_dataset_writes_a_folder_that_hammond_reads(tmp_path):
    (tmp_path / "tree.nwk").write_text(TREE)
    (tmp_path / "forced.txt").write_text("G\n")
    families = tmp_path / "families"
    families.mkdir()
    (families / "famA.ale").write_text(ale_text(TREES))
    (families / "famB.nwk").write_text(TREES)
    (families / "famC.nwk").write_text("((E_1,A_1),(G_1,C_1));\n")
    (tmp_path / "missing.txt").write_text("A:0.1\nB:0.2\nC:0\nD:0.5\nE:0\nF:0\nG:0.25\n")
    out = tmp_path / "small"
    code = main([
        "dataset", str(families), "--tree", str(tmp_path / "tree.nwk"), "--genomes", "4",
        "--forced", str(tmp_path / "forced.txt"), "--fraction-missing", str(tmp_path / "missing.txt"),
        "--roots", "b101", "--min-genes", "3", "--threads", "1", "--out", str(out),
    ])
    assert code == 0
    # G forced; the other 3 from A..F, step 2: B, D, F
    assert (out / "genomes.txt").read_text() == "B\nD\nF\nG\n"
    assert (out / "species_trees/species_4.nwk").read_text() == \
        "(((B:2.000000,D:2.000000):1.000000,F:2.000000):0.500000,G:2.000000);\n"
    assert (out / "species_trees/species_4.named.nwk").read_text() == \
        "(((B:2.000000,D:2.000000)b100:1.000000,F:2.000000)b101:0.500000,G:2.000000);\n"
    assert (out / "families.tsv").read_text() == "family\tgenes_in_the_4\nfamA.ale\t4\nfamB.nwk\t4\n"
    assert sorted(p.name for p in (out / "clades").iterdir()) == ["famA.clades", "famB.clades"]
    assert (out / "completeness.tsv").read_text() == \
        "genome\tcompleteness\nB\t0.800000\nD\t0.500000\nF\t1.000000\nG\t0.750000\n"
    assert (out / "fraction_missing.txt").read_text() == "B:0.2\nD:0.5\nF:0\nG:0.25\n"
    assert read_toml(out / "hammond.toml") == {
        "species": "species_trees/species_4.named.nwk", "families": "clades", "out": "results",
        "missing-gene-fractions": "fraction_missing.txt"}
    assert "b101" not in (out / "hammond.toml").read_text()
    roots = (out / "roots.tsv").read_text().splitlines()
    assert roots[1].startswith("b101\t3\t1\tB,D,F\tyes")
    readme = (out / "README.md").read_text()
    assert "It keeps 2 of 3 families" in readme and "| b101 | 3 | B,D,F |" in readme
    # a folder that holds files already is not written over
    assert main(["dataset", str(families), "--tree", str(tmp_path / "tree.nwk"), "--genomes", "4",
                 "--out", str(out)]) == 2


def _small(tmp_path, missing=None, n=4):
    (tmp_path / "tree.nwk").write_text(TREE)
    families = tmp_path / "families"
    families.mkdir(exist_ok=True)
    (families / "famB.nwk").write_text(TREES)
    args = ["dataset", str(families), "--tree", str(tmp_path / "tree.nwk"), "--genomes", str(n),
            "--min-genes", "3", "--threads", "1", "--out", str(tmp_path / "out")]
    if missing is not None:
        (tmp_path / "missing.txt").write_text(missing)
        args += ["--fraction-missing", str(tmp_path / "missing.txt")]
    return main(args)


@pytest.mark.parametrize("with_missing", [False, True])
def test_hammond_toml_holds_only_keys_hammond_reads_and_no_model(tmp_path, with_missing):
    assert _small(tmp_path, "A:0.1\nB:0.2\nG:0.25\n" if with_missing else None) == 0  # picks A, C, E, G
    out = tmp_path / "out"
    text = (out / "hammond.toml").read_text()
    keys = read_toml(out / "hammond.toml")
    assert set(keys) <= HAMMOND_KEYS
    assert "model" not in keys
    assert '# model = "..."  # without this line, hammond fits its default model, topology+time\n' in text
    # the paths are read from the folder of the file
    assert (out / keys["species"]).is_file()
    assert [p.suffix for p in (out / keys["families"]).iterdir()] == [".clades"]
    assert (out / keys["families"] / "famB.clades").read_text().startswith("#hammond-clades\t3\t")
    assert keys["out"] == "results" and not (out / "results").exists()
    if with_missing:
        # HAMMOND's form: one line genome:fraction per genome
        assert (out / keys["missing-gene-fractions"]).read_text() == "A:0.1\nG:0.25\n"
    else:
        assert "missing-gene-fractions" not in keys and not (out / "fraction_missing.txt").exists()


def test_hammond_toml_of_the_function():
    assert dataset.hammond_toml("d", "t.nwk", False, "two\nlines") == (
        "# d: two lines\nspecies = \"t.nwk\"\nfamilies = \"clades\"\n"
        "# model = \"...\"  # without this line, hammond fits its default model, topology+time\nout = \"results\"\n")


@pytest.mark.parametrize("missing, message", [
    ("C:1\n", "genome C has a missing fraction of 1"),
    ("E:0.0_5\n", "HAMMOND does not read the missing fraction of genome E"),
])
def test_dataset_refuses_a_missing_fraction_hammond_refuses_and_writes_nothing(tmp_path, capsys, missing, message):
    assert _small(tmp_path, missing) == 2
    assert message in capsys.readouterr().err
    assert not (tmp_path / "out").exists()


def test_a_fraction_of_1_for_a_genome_not_chosen_is_left_out(tmp_path):
    assert _small(tmp_path, "B:1\nC:0.5\n") == 0
    assert (tmp_path / "out" / "fraction_missing.txt").read_text() == "C:0.5\n"


def test_dataset_refuses_family_names_that_differ_only_in_case_and_writes_nothing(tmp_path, capsys):
    # before: the folder was made and its species trees written, then the run stopped or one file held both
    (tmp_path / "tree.nwk").write_text(TREE)
    for folder, name in (("a", "famX"), ("b", "FAMX")):
        (tmp_path / folder).mkdir()
        (tmp_path / folder / f"{name}.nwk").write_text(TREES)
    assert main(["dataset", str(tmp_path / "a" / "famX.nwk"), str(tmp_path / "b" / "FAMX.nwk"), "--tree",
                 str(tmp_path / "tree.nwk"), "--genomes", "4", "--min-genes", "3", "--threads", "1",
                 "--out", str(tmp_path / "out")]) == 2
    assert "give the family names famX and FAMX, which differ only in case" in capsys.readouterr().err
    assert not (tmp_path / "out").exists()
