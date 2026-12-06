"""The command line: phylogyver pick | prune | name | roots | cut | summarise | index | completeness | dataset | uncertainty."""

from __future__ import annotations

import argparse
import os
import shlex
import sys
from pathlib import Path

from . import __version__
from . import bundle as bundle_
from . import completeness as completeness_
from . import cut as cut_
from . import dataset as dataset_
from . import uncertainty as uncertainty_
from . import newick, species
from .dataset import counted
from .numbers import natural_sorted


def _write_lines(lines, output):
    text = "".join(line + "\n" for line in lines)
    if output in (None, "-"):
        sys.stdout.write(text)
    else:
        Path(output).write_text(text, encoding="utf-8")


def _check_output(output):
    """Refuses, before any input is read, an output file that cannot be written: a folder, a file in
    a folder that does not exist, or a path without write permission. An existing file is written
    over, as the other commands do."""
    if output in (None, "-"):
        return
    path = Path(output)
    folder = path.parent
    if path.is_dir():
        raise ValueError(f"-o {output}: a folder, not a file")
    if not folder.is_dir():
        raise ValueError(f"-o {output}: {folder} is not a folder" if folder.exists()
                         else f"-o {output}: the folder {folder} does not exist")
    if not os.access(path if path.exists() else folder, os.W_OK):
        raise ValueError(f"-o {output}: no permission to write it")


def _family_paths(paths, listed):
    """The family files: each path given (a folder gives its files, sorted), then the files the
    list names, one per line, relative to the list's folder."""
    found = []
    for path in paths or []:
        path = Path(path)
        if path.is_dir():
            found += sorted(str(p) for p in path.iterdir() if p.is_file() and not p.name.startswith("."))
        else:
            found.append(str(path))
    if listed:
        lines = sys.stdin.read().splitlines() if listed == "-" else Path(listed).read_text(encoding="utf-8").splitlines()
        base = Path.cwd() if listed == "-" else Path(listed).parent
        for line in lines:
            line = line.strip()
            if not line:
                continue
            path = Path(line)
            found.append(str(path if path.is_absolute() else base / path))
    if not found:
        raise SystemExit("error: no family file given")
    return found


def _progress(done, total, unit="families"):
    if done == total or unit != "families" or done % 100 == 0:
        print(f"\r  {done} of {total} {unit}", end="\n" if done == total else "", file=sys.stderr, flush=True)


def cmd_pick(args):
    tree = newick.read(args.tree)
    forced = species.read_names(args.forced) if args.forced else []
    _write_lines(natural_sorted(species.pick(tree, args.n, forced)), args.output)


def cmd_prune(args):
    tree = newick.read(args.tree)
    keep = set(species.read_names(args.genomes))
    pruned = species.prune(tree, keep)
    _write_lines([newick.write(pruned, decimals=args.decimals, internal_names=args.keep_names)], args.output)


def cmd_name(args):
    tree = species.name_internal(newick.read(args.tree), prefix=args.prefix, start=args.start, root_name=args.root_name)
    _write_lines([newick.write(tree, decimals=args.decimals)], args.output)


def cmd_roots(args):
    tree = newick.read(args.tree)
    taxa = species.read_taxonomy(args.taxonomy, args.id_column, args.lineage_column, args.level) if args.taxonomy else None
    rows = species.root_positions(tree, examples=args.examples, taxa=taxa)
    header = list(rows[0].keys()) if rows else ["branch"]
    _write_lines(["\t".join(header)] + ["\t".join(str(row[k]) for k in header) for row in rows], args.output)


def cmd_cut(args):
    genomes = species.genomes_of(species.read_species_tree(args.species_tree))
    paths = _family_paths(args.families, args.families_from)
    results = cut_.cut_families(paths, set(genomes), args.out_dir, separators=args.separator,
                                min_genes=args.min_genes, threads=args.threads, table=args.table,
                                progress=_progress, index=not args.no_index)
    return 1 if cut_.report(results) else 0


def cmd_summarise(args):
    paths = _family_paths(args.families, args.families_from)
    results = cut_.cut_families(paths, None, args.out_dir, separators=args.separator,
                                min_genes=args.min_genes, threads=args.threads, table=args.table,
                                progress=_progress, index=not args.no_index)
    return 1 if cut_.report(results, command="summarise") else 0


def cmd_index(args):
    if Path(args.folder).is_dir():
        skipped = len(bundle_.old_files(args.folder))
        if skipped:
            print(f"phylogyver index: skipped {counted(skipped, 'file', 'files')} ending in .summary, .summaries or "
                  ".summaries.gz; phylogyver indexes only .clades files", file=sys.stderr)
    families, bundles = bundle_.write_index(args.folder)
    print(f"phylogyver index: {counted(families, 'family', 'families')} in {counted(bundles, 'clades file', 'clades files')}, "
          f"written to {Path(args.folder) / bundle_.INDEX}", file=sys.stderr)


def cmd_completeness(args):
    missing = completeness_.read_missing(args.fraction_missing)
    genomes = None
    if args.genomes:
        genomes = species.read_names(args.genomes)
    elif args.species_tree:
        genomes = species.genomes_of(newick.read(args.species_tree))
    rows, absent = completeness_.table(missing, genomes)
    if absent:
        print(f"phylogyver completeness: no missing fraction for {counted(len(absent), 'genome', 'genomes')}, left out: {', '.join(absent[:10])}", file=sys.stderr)
    if args.output in (None, "-"):
        sys.stdout.write("genome\tcompleteness\n" + "".join(f"{g}\t{v:.{args.decimals}f}\n" for g, v in rows))
    else:
        completeness_.write(rows, args.output, args.decimals)


def cmd_dataset(args):
    paths = _family_paths(args.families, args.families_from)
    command = "phylogyver " + " ".join(shlex.quote(word) for word in sys.argv[1:])
    results, absent = dataset_.build(
        args.tree, args.n, args.out, paths, forced_path=args.forced, fraction_missing=args.fraction_missing,
        taxonomy=args.taxonomy, lineage_column=args.lineage_column, id_column=args.id_column, level=args.level,
        roots=args.roots or [], prefix=args.prefix, start=args.start, min_genes=args.min_genes,
        separators=args.separator, threads=args.threads, name=args.name, command=command, progress=_progress)
    if absent:
        print(f"phylogyver dataset: no missing fraction for {counted(len(absent), 'genome', 'genomes')}: {', '.join(absent[:10])}", file=sys.stderr)
    failed = cut_.report(results)
    print(f"phylogyver dataset: written to {args.out}", file=sys.stderr)
    return 1 if failed else 0


def cmd_uncertainty(args):
    _check_output(args.output)
    paths, passed = uncertainty_.input_files(args.inputs)
    if passed:
        print(f"phylogyver uncertainty: passed over {counted(passed, 'file', 'files')} ending in .tsv or .tsv.gz "
              "in the folders given: tables, or tree bundles, which uncertainty reads once summarised", file=sys.stderr)
    if not paths:
        # every input is a folder, since a file is always read
        raise SystemExit(f"error: no input file in {'the folder' if len(args.inputs) == 1 else 'the folders'} "
                         f"{', '.join(str(p) for p in args.inputs)}")

    def progress(done, total, unit):
        if done == total or done % 100 == 0:
            print(f"\r  {done} of {total} files", end="\n" if done == total else "", file=sys.stderr, flush=True)

    found = [result for results in cut_._run(uncertainty_.of_file, paths, args.threads, progress, "files")
             for result in results]
    lines = uncertainty_.table(found)
    _write_lines(lines, args.output)
    few = sum(1 for result in found if result[0] == "few genes")
    one = sum(1 for result in found if result[0] == "one tree")
    failed = [result for result in found if result[0] == "failed"]
    print(f"phylogyver uncertainty: {counted(len(lines) - 1, 'family', 'families')} written, {few:,} left out with "
          f"fewer than {uncertainty_.MIN_GENES} genes, {one:,} left out with one tree, {len(failed):,} failed",
          file=sys.stderr)
    for _, where, detail in failed[:10]:
        print(f"  {where}: {detail}", file=sys.stderr)
    off = sorted(result[1] for result in found if result[0] == "row" and not uncertainty_.check_is_one(result[4]))
    if off:
        print(f"phylogyver uncertainty: warning: check is not 1 in {counted(len(off), 'family', 'families')}: some counts "
              f"of trees were lost or changed in their files: {', '.join(off)}",
              file=sys.stderr)
    return 1 if failed else 0


def _taxonomy_options(p):
    p.add_argument("--taxonomy", metavar="TSV", help="a table of genomes and their lineages, to name the groups below each branch")
    p.add_argument("--id-column", metavar="NAME", help="the column of genome names in --taxonomy (default: the first column)")
    p.add_argument("--lineage-column", metavar="NAME", default="GTDB Taxonomy", help="the column of lineages, ranks separated by ';' (default: %(default)s)")
    p.add_argument("--level", type=int, default=1, help="the rank to report, counted from 0 (default: 1, the phylum of a GTDB lineage)")


def _out_options(p):
    p.add_argument("--out-dir", required=True, metavar="FOLDER", help="where the clades files go: one FAMILY.clades per family file, one clades bundle per tree bundle")
    p.add_argument("--table", metavar="FILE", help="for family files, the table of families kept (default: OUT_DIR/families.tsv); tree bundles get OUT_DIR/index.tsv")
    p.add_argument("--no-index", action="store_true", help="for tree bundles, write no index.tsv: for runs that share one --out-dir, followed by one 'phylogyver index'")


def _cut_options(p, verb="cut", inside=" inside"):
    p.add_argument("--families-from", metavar="FILE", help="a file listing family files, one per line, relative to its folder; - reads standard input")
    p.add_argument("--min-genes", type=int, default=4, metavar="K", help=f"keep families with at least K genes{inside} (default: %(default)s)")
    p.add_argument("--separator", default="_@", metavar="CHARACTERS", help="the characters that end the genome part of a gene name (default: %(default)s)")
    p.add_argument("--threads", type=int, metavar="N", help=f"families (or tree bundles) {verb} at the same time (default: all cores)")


def parser() -> argparse.ArgumentParser:
    top = argparse.ArgumentParser(prog="phylogyver", description="Prepare genome-evolution datasets for reconciliation software.")
    top.add_argument("--version", action="version", version=f"phylogyver {__version__}")
    sub = top.add_subparsers(dest="command", required=True, metavar="COMMAND")

    p = sub.add_parser("pick", help="choose N genomes spread evenly along a species tree")
    p.add_argument("tree", help="the species tree (Newick)")
    p.add_argument("n", type=int, metavar="N", help="how many genomes")
    p.add_argument("--forced", metavar="FILE", help="genomes that must be in, separated by whitespace")
    p.add_argument("-o", "--output", metavar="FILE", help="where to write the genomes, one per line (default: standard output)")
    p.set_defaults(run=cmd_pick)

    p = sub.add_parser("prune", help="prune a species tree to some genomes")
    p.add_argument("tree", help="the species tree (Newick)")
    p.add_argument("genomes", help="the genomes to keep, separated by whitespace")
    p.add_argument("--decimals", type=int, default=6, help="decimals of the branch lengths written (default: %(default)s)")
    p.add_argument("--keep-names", action="store_true", help="keep the names of the internal nodes that stay")
    p.add_argument("-o", "--output", metavar="FILE", help="the pruned tree (default: standard output)")
    p.set_defaults(run=cmd_prune)

    p = sub.add_parser("name", help="name the internal nodes of a tree")
    p.add_argument("tree", help="the species tree (Newick)")
    p.add_argument("--prefix", default="b", help="the prefix of the names (default: %(default)s)")
    p.add_argument("--start", type=int, default=100, help="the first number (default: %(default)s)")
    p.add_argument("--root-name", metavar="NAME", help="a name for the root (default: none)")
    p.add_argument("--decimals", type=int, default=None, help="rewrite the lengths with this many decimals (default: as given)")
    p.add_argument("-o", "--output", metavar="FILE", help="the named tree (default: standard output)")
    p.set_defaults(run=cmd_name)

    p = sub.add_parser("roots", help="list the branches a root can go on, with the clade below each")
    p.add_argument("tree", help="a species tree with named internal nodes")
    p.add_argument("--examples", type=int, default=3, help="genomes shown per clade (default: %(default)s)")
    _taxonomy_options(p)
    p.add_argument("-o", "--output", metavar="FILE", help="the table (default: standard output)")
    p.set_defaults(run=cmd_roots)

    p = sub.add_parser("cut", help="cut gene families to the genomes of a species tree, as clades files")
    p.add_argument("families", nargs="*", help="family files (.ale, or Newick samples), tree bundles (.tsv, .tsv.gz), or folders of them")
    p.add_argument("--species-tree", required=True, metavar="FILE", help="the species tree whose genomes are kept")
    _out_options(p)
    _cut_options(p)
    p.set_defaults(run=cmd_cut)

    p = sub.add_parser("summarise", help="summarise gene families whole, with no species tree")
    p.add_argument("families", nargs="*", help="family files (.ale, or Newick samples), tree bundles (.tsv, .tsv.gz), or folders of them")
    _out_options(p)
    _cut_options(p, verb="summarised", inside="")
    p.set_defaults(run=cmd_summarise)

    p = sub.add_parser("index", help="write index.tsv for a folder of clades files")
    p.add_argument("folder", help="the folder of clades files, of one family or bundles (*.clades, *.clades.gz)")
    p.set_defaults(run=cmd_index)

    p = sub.add_parser("completeness", help="the completeness table from missing fractions")
    p.add_argument("fraction_missing", help="lines genome:fraction")
    group = p.add_mutually_exclusive_group()
    group.add_argument("--genomes", metavar="FILE", help="only these genomes, in natural order")
    group.add_argument("--species-tree", metavar="FILE", help="only the genomes of this tree, in natural order")
    p.add_argument("--decimals", type=int, default=6, help="decimals written (default: %(default)s)")
    p.add_argument("-o", "--output", metavar="FILE", help="the table (default: standard output)")
    p.set_defaults(run=cmd_completeness)

    p = sub.add_parser("dataset", help="all of the above, into one folder")
    p.add_argument("families", nargs="*", help="family files or folders of them")
    p.add_argument("--tree", required=True, metavar="FILE", help="the species tree to choose from")
    p.add_argument("--genomes", dest="n", type=int, required=True, metavar="N", help="how many genomes")
    p.add_argument("--forced", metavar="FILE", help="genomes that must be in")
    p.add_argument("--fraction-missing", metavar="FILE", help="lines genome:fraction, for the completeness table and hammond.toml")
    _taxonomy_options(p)
    p.add_argument("--roots", nargs="*", metavar="BRANCH", help="candidate roots for the README, by branch name")
    p.add_argument("--prefix", default="b", help="prefix of the internal names (default: %(default)s)")
    p.add_argument("--start", type=int, default=100, help="first number of the internal names (default: %(default)s)")
    p.add_argument("--name", help="the dataset's name in its README (default: the folder's name)")
    p.add_argument("--out", required=True, metavar="FOLDER", help="the new folder")
    _cut_options(p)
    p.set_defaults(run=cmd_dataset)

    p = sub.add_parser("uncertainty", help="how uncertain each family's gene trees are, one row per family")
    p.add_argument("inputs", nargs="+", metavar="INPUT",
                   help=".ale files, samples of gene trees, clades files (.clades, .clades.gz), or folders of them")
    p.add_argument("--threads", type=int, metavar="N", help="files read at the same time (default: all cores)")
    p.add_argument("-o", "--output", metavar="FILE", help="the table (default: standard output)")
    p.set_defaults(run=cmd_uncertainty)
    return top


def main(argv=None) -> int:
    args = parser().parse_args(argv)
    try:
        return args.run(args) or 0
    except (ValueError, OSError) as error:
        print(f"phylogyver {args.command}: error: {error}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
