"""Cutting gene families to the genomes of a species tree, and writing their clades files.

This does what the earlier HAMMOND's observe does with a species tree: every gene of a genome the
tree does not hold is dropped, and the clades file records how many genes went and the genomes they
named. An `.ale` file is read as the summary of its sample and cut on its counts; a file of Newick
trees is cut tree by tree and then summarised. Without a species tree, a family is summarised
whole, with no cut.

A family comes in a file of its own (Newick, Nexus or .ale), which gives a clades file
FAMILY.clades, or in a tree bundle of many families, which gives a clades bundle and a line of
index.tsv per family.
"""

from __future__ import annotations

import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from . import bundle as bundles
from . import newick
from . import summary as summaries
from .summary import genome_of, genome_part

NO_GENE = "every gene of the family is outside the species tree"
ALREADY = "this file is already a clades file, or one under an older mark; give the gene trees or the .ale file"


def family_name(path) -> str:
    """The family's name: the file name without its last extension."""
    return Path(path).stem


def _read(path) -> str:
    with open(path, encoding="utf-8", newline="") as handle:
        return handle.read()


def _writable(outside: dict[str, str]) -> list[str]:
    """The genomes outside, sorted, from a dict of each genome to a gene that names it. A genome
    that is empty or holds a tab or a line break is refused: the #genomes_outside line of a clades
    file separates them with tabs, and a reader refuses an empty name. (The earlier HAMMOND writes such
    a name; phylogyver refuses it on purpose.)"""
    for genome in sorted(outside):
        if not genome or any(c in genome for c in "\t\n\r"):
            raise summaries.SummaryError(
                f"the dropped gene {outside[genome]!r} names the genome {genome!r}, which is empty or holds "
                "a tab or a line break; the #genomes_outside line of a clades file cannot keep it, so rename that gene")
    return sorted(outside)


def cut_text(text: str, genomes: set[str], separators: str = "_@", min_genes: int = 1):
    """The summary of one family cut to `genomes`, and the genes it keeps.

    Returns (summary, genes_inside, kind), with summary None when fewer than `min_genes` genes are
    inside. kind is "ale" or "trees".
    """
    if summaries.is_summary(text):
        raise summaries.SummaryError(ALREADY)
    if summaries.is_ale(text):
        names = summaries.ale_genes(text)
        whole = None
        if names is None:
            # no #leaf-id section: the whole read says what is wrong
            whole = summaries.parse_ale(text)
            names = whole.genes
        inside = sum(1 for name in names if genome_part(name, separators) in genomes)
        if inside < max(min_genes, 1):
            return None, inside, "ale"
        if whole is None:
            whole = summaries.parse_ale(text)
        outside: dict[str, str] = {}

        def keep(name, quoted):
            genome = genome_of(name, quoted, separators)
            if genome in genomes:
                return True
            outside.setdefault(genome, name)
            return False

        before = len(whole.genes)
        kept = summaries.keep_genes(whole, keep)
        if kept is None:
            return None, 0, "ale"
        kept.cut = (before - len(kept.genes), _writable(outside))
        kept.separators = separators
        return kept, len(kept.genes), "ale"
    trees = newick.parse_sample(text)
    first = trees[0].leaves()
    inside = sum(1 for leaf in first if genome_of(leaf.name, leaf.quoted, separators) in genomes)
    if inside < max(min_genes, 1):
        return None, inside, "trees"
    before = len(first)
    outside: dict[str, str] = {}

    def keep_leaf(leaf):
        genome = genome_of(leaf.name, leaf.quoted, separators)
        if genome in genomes:
            return True
        outside.setdefault(genome, leaf.name)
        return False

    cut_trees = []
    for tree in trees:
        pruned = tree.keep_leaves(keep_leaf)
        if pruned is None:
            raise summaries.SummaryError(NO_GENE)
        cut_trees.append(pruned)
    result = summaries.of_trees(cut_trees)
    result.cut = (before - len(cut_trees[0].leaves()), _writable(outside))
    result.separators = separators
    return result, len(result.genes), "trees"


def summarise_text(text: str, separators: str = "_@", min_genes: int = 1):
    """The summary of one family whole, with no cut, and its genes.

    Returns (summary, genes, kind), with summary None when the family has fewer than `min_genes`
    genes. kind is "ale" or "trees".
    """
    if summaries.is_summary(text):
        raise summaries.SummaryError(ALREADY)
    if summaries.is_ale(text):
        names = summaries.ale_genes(text)
        if names is not None and len(names) < max(min_genes, 1):
            return None, len(names), "ale"
        result = summaries.parse_ale(text)
        kind = "ale"
    else:
        trees = newick.parse_sample(text)
        genes = len(trees[0].leaves())
        if genes < max(min_genes, 1):
            return None, genes, "trees"
        result = summaries.of_trees(trees)
        kind = "trees"
    result.separators = separators
    return result, len(result.genes), kind


def _summary(text, genomes, separators, min_genes):
    """The summary of one family: cut to `genomes`, or whole when `genomes` is None."""
    if genomes is None:
        return summarise_text(text, separators, min_genes)
    return cut_text(text, genomes, separators, min_genes)


_FAMILY_ERRORS = (summaries.SummaryError, newick.NewickError)


def _one(job):
    path, out_dir, genomes, separators, min_genes = job
    try:
        result, inside, kind = _summary(_read(path), genomes, separators, min_genes)
        if result is None:
            return path, "left out", inside, ""
        result.family = family_name(path)
        result.write(Path(out_dir) / f"{result.family}{summaries.ENDING}")
    except (*_FAMILY_ERRORS, OSError, UnicodeDecodeError) as error:
        return path, "failed", 0, str(error)
    return path, "kept", inside, kind


def _names(path):
    return bundles.family_names(path)


def _bundle(job):
    """Summarises the families of one tree bundle into one clades bundle, one family at a time.
    Returns the bundle written (None when no family was kept) and one row per family."""
    path, out_dir, genomes, separators, min_genes = job
    writer = bundles.CladesWriter(Path(out_dir) / bundles.clades_name(path), bundles.is_gzip(path))
    rows = []
    for name, line, text in bundles.families(path):
        try:
            result, inside, kind = _summary(text, genomes, separators, min_genes)
            if result is None:
                rows.append((name, "left out", inside, ""))
                continue
            result.family = name
            writer.add(result.to_text())
        except _FAMILY_ERRORS as error:
            rows.append((name, "failed", 0, f"family from line {line}: {error}"))
            continue
        rows.append((name, "kept", inside, kind))
    written = writer.close()
    return (writer.path.name if written else None), rows


def _run(work, jobs, threads, progress, unit):
    """`work` on every job, several at a time, in the order of the jobs."""
    threads = min(threads or os.cpu_count() or 1, max(len(jobs), 1))
    results = []
    if threads == 1:
        for k, job in enumerate(jobs):
            results.append(work(job))
            if progress:
                progress(k + 1, len(jobs), unit)
    else:
        with ProcessPoolExecutor(max_workers=threads) as pool:
            for k, found in enumerate(pool.map(work, jobs, chunksize=1)):
                results.append(found)
                if progress:
                    progress(k + 1, len(jobs), unit)
    return results


def cut_families(paths, genomes: set[str] | None, out_dir, separators: str = "_@", min_genes: int = 4,
                 threads: int | None = None, table=None, genomes_label: str | None = None,
                 progress=None, index: bool = True) -> list[tuple]:
    """Cuts every family to `genomes` (or summarises it whole when `genomes` is None) and writes
    its clades file into `out_dir`, several families at a time.

    Family files give one FAMILY.clades each and `table` (default out_dir/families.tsv): each
    family kept, by its file name, with its genes. Tree bundles give one clades bundle each, made
    by one process per bundle, and out_dir/index.tsv unless `index` is False. A run writes over no
    clades bundle and no index; a run of family files writes FAMILY.clades only over the clades
    file of that same family, and refuses before writing anything. Returns one (where, status,
    genes, detail) per family, in input order.
    """
    out_dir = Path(out_dir)
    paths = [str(path) for path in paths]
    is_bundle = [bundles.is_tree_bundle(path) for path in paths]
    if any(is_bundle) and not all(is_bundle):
        raise ValueError("give tree bundles (.tsv or .tsv.gz) or family files, not both in one run")
    genomes = set(genomes) if genomes is not None else None
    if paths and all(is_bundle):
        return _cut_bundles(paths, genomes, out_dir, separators, min_genes, threads, table, progress, index)
    if not index:
        raise ValueError("--no-index is for tree bundles; family files are listed in the table of families")
    check_family_names(paths)
    names = [family_name(path) for path in paths]
    for name in names:
        _check_written_over(out_dir / f"{name}{summaries.ENDING}", name)
    out_dir.mkdir(parents=True, exist_ok=True)
    jobs = [(path, str(out_dir), genomes, separators, min_genes) for path in paths]
    results = _run(_one, jobs, threads, progress, "families")
    if genomes is None:
        column = "genes"
    else:
        column = f"genes_in_the_{genomes_label or len(genomes)}"
    table = Path(table) if table else out_dir / "families.tsv"
    with open(table, "w", encoding="utf-8", newline="") as handle:
        handle.write(f"family\t{column}\n")
        for path, status, inside, _ in results:
            if status == "kept":
                handle.write(f"{Path(path).name}\t{inside}\n")
    return results


def check_family_names(paths) -> None:
    """Refuses two family files that give the same family name, or names that differ only in case
    or Unicode form (famX.nwk, FAMX.nwk): on a disk that ignores case, as a Mac's does, their
    clades files would be one file. The rule holds on every disk, so a run gives the same result
    on a Mac and on Linux."""
    seen: dict[str, str] = {}
    for path in paths:
        key = bundles.folded(family_name(path))
        if key in seen:
            first = seen[key]
            if family_name(first) == family_name(path):
                raise ValueError(f"{first} and {path} give the same family name, {family_name(path)}; each family "
                                 "needs its own name")
            raise ValueError(f"{first} and {path} give the family names {family_name(first)} and {family_name(path)}, "
                             "which differ only in case or Unicode form; their clades files would be one file on a "
                             "disk that ignores case, so rename one")
        seen[key] = path


def _check_written_over(there: Path, family: str) -> None:
    """Refuses to write the clades file of `family` over `there` unless `there` is absent or is the
    clades file of that same family, one block: a rerun writes over its own output, but not over a
    clades bundle of the same name, another family's file, or a file that is no clades file."""
    if not there.exists():
        return
    found = []
    try:
        for name, _ in bundles.clades_families(there):
            found.append(name)
            if len(found) > 1:
                break
    except (bundles.BundleError, OSError, EOFError) as error:
        raise ValueError(f"{there} exists and is not a clades file that phylogyver reads ({error}); phylogyver "
                         f"writes family {family} over no such file, so choose another --out-dir or move it away") from None
    # the reader refuses a file with no block, so one family at least was found
    if len(found) > 1:
        raise ValueError(f"{there} exists and holds more than one family, a clades bundle; phylogyver writes family "
                         f"{family} over no bundle, so choose another --out-dir or move it away")
    if found[0] != family:
        # a name that differs only in case is another family: on a disk that ignores case, it is this file
        case = (" (the names differ only in case or Unicode form; a disk that ignores case holds one file for both)"
                if bundles.folded(found[0]) == bundles.folded(family) else "")
        raise ValueError(f"{there} exists and holds family {found[0]}, not {family}{case}; phylogyver writes a family "
                         "over no other family's file, so choose another --out-dir or move it away")


def _cut_bundles(paths, genomes, out_dir, separators, min_genes, threads, table, progress, index):
    if table:
        raise ValueError(f"--table is for family files; tree bundles are listed in OUT_DIR/{bundles.INDEX}")
    # nothing written over: a clades file of either form, or an index
    for path in paths:
        stem = bundles.clades_name(path).removesuffix(".gz")
        for there in (out_dir / stem, out_dir / (stem + ".gz")):
            if there.exists():
                raise ValueError(f"{there} exists; phylogyver writes no clades bundle over another file, so choose "
                                 "another --out-dir or move it away")
    if index:
        for there in (out_dir / bundles.INDEX, out_dir / (bundles.INDEX + ".gz")):
            if there.exists():
                raise ValueError(f"{there} exists; phylogyver writes no index over another. Runs that share a "
                                 "folder take --no-index, then 'phylogyver index' lists the folder once")
    # every check before any file is written: each bundle's lines, and each family once
    # names compared folded: two that differ only in case are one file on a disk that ignores case
    outputs = [bundles.clades_name(path) for path in paths]
    keys = [bundles.folded(name) for name in outputs]
    for k, key in enumerate(keys):
        if key in keys[:k]:
            first = keys.index(key)
            if outputs[first] == outputs[k]:
                raise ValueError(f"{paths[first]} and {paths[k]} would both write {outputs[k]}; rename one")
            raise ValueError(f"{paths[first]} and {paths[k]} would write {outputs[first]} and {outputs[k]}, names that "
                             "differ only in case or Unicode form, so one file on a disk that ignores case; rename one")
    where: dict[str, tuple[str, str]] = {}
    for path, names in zip(paths, _run(_names, paths, threads, None, "bundles")):
        for name in names:
            key = bundles.folded(name)
            if key in where:
                there, other = where[key]
                if other == name:
                    raise ValueError(f"family {name} is in both {there} and {path}; each family comes once")
                raise ValueError(f"family {other} in {there} and family {name} in {path} have names that differ only "
                                 "in case or Unicode form, which phylogyver takes for one family name; rename one")
            where[key] = (path, name)
    out_dir.mkdir(parents=True, exist_ok=True)
    jobs = [(path, str(out_dir), genomes, separators, min_genes) for path in paths]
    results, lines = [], []
    for path, (written, rows) in zip(paths, _run(_bundle, jobs, threads, progress, "bundles")):
        for name, status, inside, detail in rows:
            if status == "kept":
                lines.append(f"{name}\t{written}\t{inside}\n")
            results.append((f"{Path(path).name}: {name}", status, inside, detail))
    if index:
        part = out_dir / (bundles.INDEX + ".part")
        with open(part, "w", encoding="utf-8", newline="") as handle:
            handle.write(bundles.INDEX_COLUMNS + "\n")
            handle.writelines(lines)
        os.replace(part, out_dir / bundles.INDEX)
    return results


def report(results, command="cut", out=None) -> int:
    out = out or sys.stderr
    kept = sum(1 for r in results if r[1] == "kept")
    left = sum(1 for r in results if r[1] == "left out")
    failed = [r for r in results if r[1] == "failed"]
    def counted(number, one, many):
        return f"{number:,} {one if number == 1 else many}"

    print(f"phylogyver {command}: {counted(kept, 'family', 'families')} kept, {left:,} left out with too few genes{' inside' if command != 'summarise' else ''}, "
          f"{len(failed):,} failed", file=out)
    for path, _, _, detail in failed[:10]:
        print(f"  {path}: {detail}", file=out)
    return len(failed)
