"""A whole dataset in one folder: genomes, species trees, clades files, families, completeness, the
candidate roots, a README and a hammond.toml."""

from __future__ import annotations

import shutil
from pathlib import Path

from . import __version__
from . import completeness as completeness_
from . import cut as cut_
from . import bundle, newick, species
from .numbers import natural_sorted

# the folder of clades files, and the missing fractions in the form HAMMOND reads (genome:fraction)
CLADES = "clades"
MISSING = "fraction_missing.txt"


def hammond_toml(name: str, tree: str, with_missing: bool, description: str = "") -> str:
    """HAMMOND's input file for the dataset. It names no model: phylogyver chooses none, and HAMMOND
    then fits its default model, topology+time. The model line is left as a comment to fill in."""
    lines = []
    if description:
        lines.append("# " + " ".join(f"{name}: {description}".splitlines()))
    lines += [
        f'species = "{tree}"',
        f'families = "{CLADES}"',
        '# model = "..."  # without this line, hammond fits its default model, topology+time',
        'out = "results"',
    ]
    if with_missing:
        lines.append(f'missing-gene-fractions = "{MISSING}"')
    return "\n".join(lines) + "\n"


def _table(header, rows) -> str:
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    out += ["| " + " | ".join(str(cell) for cell in row) + " |" for row in rows]
    return "\n".join(out)


def readme(name, command, n_genomes, groups, kept, total, sizes, root_rows, given_root, files, source_tree) -> str:
    sizes = sorted(sizes)
    median = sizes[len(sizes) // 2] if sizes else 0
    biggest = sizes[-1] if sizes else 0
    parts = [
        f"# {name}",
        "",
        f"{counted(n_genomes, 'genome', 'genomes')} chosen along the species tree `{source_tree}`, and the gene families cut to them.",
        f"It keeps {kept:,} of {counted(total, 'family', 'families')}: those with enough genes among the "
        f"{counted(n_genomes, 'genome', 'genomes')} (median {counted(median, 'gene', 'genes')}, at most {biggest}).",
    ]
    if groups:
        parts.append(f"It covers {counted(groups, 'group', 'groups')} of the taxonomy table.")
    parts += [
        f"phylogyver {__version__} made it with this command:",
        "",
        "```",
        command,
        "```",
        "",
        "## Files",
        "",
        _table(["Path", "What"], files),
        "",
        "## Candidate roots",
        "",
        f"The tree keeps the root it was given, between {given_root}.",
    ]
    if root_rows:
        parts += [
            "Each other candidate root is a branch: the clade below it is on one side of the root.",
            "HAMMOND's input file has no key for them, so `hammond.toml` does not list them.",
            "",
            _table(["Branch", "Genomes below", "Examples", "Groups below"],
                   [(r["branch"], r["genomes_below"], r["examples"], r.get("groups_below", "")) for r in root_rows]),
        ]
    parts.append("")
    return "\n".join(parts)


def counted(number: int, one: str, many: str) -> str:
    """'1 genome', '2 genomes', '3,159 families'."""
    return f"{number:,} {one if number == 1 else many}"


def build(tree_path, n, out, families, forced_path=None, fraction_missing=None, taxonomy=None,
          lineage_column="GTDB Taxonomy", id_column=None, level=1, roots=(), prefix="b", start=100,
          min_genes=4, separators="_@", threads=None, name=None, command="", progress=None):
    """Checks every input, then writes the folder. Nothing is written when an input is wrong."""
    out = Path(out)
    # 1. every check, before the folder is made
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        raise FileExistsError(f"{out} exists and is not an empty folder; choose a new folder")
    name = name or out.name
    full = newick.read(tree_path)
    forced = species.read_names(forced_path) if forced_path else []
    picked = natural_sorted(species.pick(full, n, forced))
    pruned = species.prune(full, set(picked))
    plain_text = newick.write(pruned, decimals=6, internal_names=False) + "\n"
    # name the tree as it is written, so the named tree keeps the written lengths
    named_tree = species.name_internal(newick.parse(plain_text), prefix=prefix, start=start)
    named_text = newick.write(named_tree, decimals=None) + "\n"
    try:
        species.check_species_tree(newick.parse(named_text))
    except species.SpeciesError as error:
        raise species.SpeciesError(f"the species tree pruned to the {counted(n, 'genome', 'genomes')}: {error}") from None
    source_name = Path(tree_path).name
    if source_name in (f"species_{n}.nwk", f"species_{n}.named.nwk"):
        raise ValueError(f"the species tree's file name {source_name} is the name of a tree the dataset writes; rename it")
    taxa = species.read_taxonomy(taxonomy, id_column, lineage_column, level) if taxonomy else None
    rows = species.root_positions(named_tree, taxa=taxa)
    by_name = {row["branch"]: row for row in rows}
    unknown = [root for root in roots if root not in by_name]
    if unknown:
        raise ValueError(f"candidate roots not in the named tree: {', '.join(unknown)}")
    if fraction_missing:
        missing = completeness_.read_missing(fraction_missing)
        texts = completeness_.read_missing_texts(fraction_missing)
        table, absent = completeness_.table(missing, picked)
        completeness_.check_for_hammond(missing, texts, picked)
    else:
        absent = []
    unreadable = [str(path) for path in families if not Path(path).is_file()]
    if unreadable:
        raise FileNotFoundError(f"family files not found: {', '.join(unreadable[:5])}")
    bundled = [str(path) for path in families if bundle.is_tree_bundle(path)]
    if bundled:
        raise ValueError(f"dataset reads family files, not tree bundles ({', '.join(bundled[:3])}); "
                         "give tree bundles to cut or summarise")
    # two family names that differ only in case would be one clades file on a Mac's disk
    cut_.check_family_names([str(path) for path in families])
    given = [row for row in rows if row["given_root"] == "yes"]
    given_root = " and ".join(
        f"{row['branch']} ({counted(row['genomes_below'], 'genome', 'genomes')})" for row in given) or "its children"

    # 2. the folder
    (out / "species_trees").mkdir(parents=True, exist_ok=True)
    (out / "genomes.txt").write_text("\n".join(picked) + "\n", encoding="utf-8")
    shutil.copyfile(tree_path, out / "species_trees" / source_name)
    with open(out / "species_trees" / f"species_{n}.nwk", "w", encoding="utf-8", newline="") as handle:
        handle.write(plain_text)
    with open(out / "species_trees" / f"species_{n}.named.nwk", "w", encoding="utf-8", newline="") as handle:
        handle.write(named_text)
    with open(out / "roots.tsv", "w", encoding="utf-8", newline="") as handle:
        header = list(rows[0].keys()) if rows else ["branch", "genomes_below", "genomes_above", "examples", "given_root"]
        handle.write("\t".join(header) + "\n")
        for row in rows:
            handle.write("\t".join(str(row[k]) for k in header) + "\n")
    if fraction_missing:
        completeness_.write_missing(missing, picked, out / MISSING, texts)
        completeness_.write(table, out / "completeness.tsv")

    results = cut_.cut_families(families, set(picked), out / CLADES, separators=separators,
                                min_genes=min_genes, threads=threads, table=out / "families.tsv",
                                genomes_label=str(n), progress=progress)
    kept_sizes = [inside for _, status, inside, _ in results if status == "kept"]

    described = (f"{counted(n, 'genome', 'genomes')}, "
                 f"{counted(len(kept_sizes), 'family', 'families')} cut to them")
    (out / "hammond.toml").write_text(
        hammond_toml(name, f"species_trees/species_{n}.named.nwk", bool(fraction_missing), described),
        encoding="utf-8")

    files = [
        ("`genomes.txt`", f"the {counted(n, 'genome', 'genomes')}, one per line"),
        (f"`species_trees/{source_name}`", "the species tree the genomes were chosen from"),
        (f"`species_trees/species_{n}.nwk`", "that tree pruned to the genomes, lengths added along the removed nodes"),
        (f"`species_trees/species_{n}.named.nwk`", f"the same, internal nodes named {prefix}{start} onwards in postorder"),
        (f"`{CLADES}/`", "one clades file per family, cut to the genomes"),
        ("`families.tsv`", "each family kept, with its genes among the genomes"),
        ("`roots.tsv`", "every branch of the named tree, with the clade below it"),
        ("`hammond.toml`", "HAMMOND's input file; it names no model, so HAMMOND fits its default"),
    ]
    if fraction_missing:
        files[5:5] = [(f"`{MISSING}`, `completeness.tsv`", "the missing fraction of each genome, and its completeness (1 - missing)")]
    groups = len({taxa.get(g, "unknown") for g in picked}) if taxa else 0
    (out / "README.md").write_text(
        readme(name, command, n, groups, len(kept_sizes), len(results), kept_sizes,
               [by_name[root] for root in roots], given_root, files, source_name),
        encoding="utf-8")
    return results, absent
