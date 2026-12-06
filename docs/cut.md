# phylogyver cut

Cuts each family to the genomes of a species tree. The command writes one clades file per family kept, which HAMMOND reads instead of gene trees. [summarise](summarise.md) does the same with no species tree.

## Usage

```text
phylogyver cut FAMILY... --species-tree FILE --out-dir FOLDER [--table FILE] [--families-from FILE] [--min-genes K] [--separator CHARACTERS] [--threads N]
```

## Inputs

- `FAMILY...`: family files, tree bundles, or folders of either; the command reads a folder's files sorted by name.
- Each family file: an .ale file from ALEobserve, a Newick file containing gene trees separated by `;`, or a Nexus file.
- Each tree bundle: the gene trees of many families in one file (see [Tree bundles](#tree-bundles)).
- `--species-tree FILE`: the species tree defining the genomes to keep, in Newick or Nexus format.
- `--families-from FILE`: more family files, one per line, relative to the list's folder; `-` reads standard input.

A Nexus file begins with `#NEXUS`, in any case. The command reads only its trees block. A `translate` statement gives the name of each number. Each `tree` or `utree` statement contains one Newick tree.

The family name removes the file name's last extension. For example, COG0001.ufboot.ale gives COG0001.ufboot.

Before writing anything, the command refuses two family files that give the same family name, or names that differ only in case, such as famX and FAMX. A Mac's disk ignores case, so their clades files would be one file. The command refuses them on every disk, so a run gives the same result on a Mac and on Linux. Names that differ only in how an accented letter is coded count as the same name too. The exit status is 2.

## Options

| Option | Default | What it does |
| --- | --- | --- |
| `--species-tree FILE` | required | Keeps genes from its genomes. |
| `--out-dir FOLDER` | required | Receives one FAMILY.clades per family kept, or one clades bundle per tree bundle. |
| `--table FILE` | OUT_DIR/families.tsv | Sets the table's destination, for family files only. |
| `--families-from FILE` | none | Supplies more family files. |
| `--min-genes K` | 4 | Keeps a family with at least K genes inside. |
| `--separator CHARACTERS` | `_@` | Ends the genome part at the first listed character. A single-quoted gene name names a genome whole. |
| `--threads N` | all cores | Sets how many families, or tree bundles, the command cuts simultaneously. |
| `--no-index` | off | For tree bundles, writes no `index.tsv`. For runs that share one `--out-dir`. |

## Output

For family files, the command writes the clades file `OUT_DIR/FAMILY.clades` for each family kept. Its first line contains `#hammond-clades`, format version `3`, then `phylogyver 0.2.0`, separated by tabs.

The second line is `#family` and the family name. The header then gives `#genomes`: the genomes of the genes kept, sorted by byte, each once. A gene's genome follows `--separator`, and a quoted gene name is a genome whole.

The header then records `#trees`, `#rooted false`, `#reroot none`, `#one_root false`, `#widest_node 0`, `#clades` and `#splits`. For an .ale file, it includes `#spread_known no`.

The header's `#genes_outside` counts dropped genes. Its `#genomes_outside` lists their genome names in sorted order.

Three sections follow:

| Section | Contents |
| --- | --- |
| `genes` | Number, name, quoted. |
| `clades` | Number, gene numbers, trees containing the clade, mean branch length above it, length spread, trees supplying no length. |
| `splits` | A clade, its two child clades, trees showing that split. |

Clades appear smallest first, with the whole gene tree last. The whole gene tree's splits represent its rootings.

The tab-separated family table contains `family`, the file name, plus `genes_in_the_N`, the number of genes inside. N counts genomes in the species tree.

Standard error reports families kept, families left out for too few genes inside, then failures. It includes reasons for the first failures. A family failure gives exit status 1.

## Tree bundles

A tree bundle holds the gene trees of many families in one file, one gene tree per line: the family name, a tab, then the tree in Newick. It has no header line. The gene trees of a family come on consecutive lines. The command skips blank lines. A line ends at a line feed, and a carriage return just before it is dropped. A UTF-8 byte order mark at the start of the file is dropped, as in a family file.

A file is a tree bundle when its name ends in `.tsv` or `.tsv.gz`, or when its first two bytes are gzip's, `1f 8b`. A gzip file may hold one stream or several members one after the other. The command reads a tree bundle as a stream and holds one family in memory at a time.

One run takes tree bundles or family files, not both. `--table` is for family files only. A FAMILY folder gives all its files, so keep other tables, such as a list of chunks, out of a folder of tree bundles.

Before writing anything, the command reads every tree bundle once and refuses:

- a line with no tab;
- a family with no name, or a name holding a carriage return or a byte order mark;
- a line that is not UTF-8;
- a family that comes again after other families, or in two tree bundles;
- two families whose names differ only in case, in one tree bundle or in two;
- a clades file, compressed and so taken for a tree bundle, or a line holding a mark of clades files (`#hammond-clades` or an older mark, `#NAME-gene-tree-summary`), anywhere in it, as when a clades file was joined to a tree bundle;
- a gzip tree bundle that is broken, cut short, or followed by bytes that are not gzip;
- two tree bundles that would write the same clades bundle, or clades bundles whose names differ only in case.

The message names the file and the line. Nothing is written, and the exit status is 2.

Each tree bundle gives one clades bundle in OUT_DIR: `chunk_001.tsv.gz` gives `chunk_001.clades.gz`, and `chunk_001.tsv` gives `chunk_001.clades`. A gzip tree bundle gives a gzip clades bundle. A clades bundle has the same ending as the clades file of one family.

A clades bundle holds one block per family kept, in the order of the tree bundle. Each block starts with its own first line and its `#family` line. A block cut out of the bundle is, byte for byte, the clades file of that family.

OUT_DIR also gets the tab-separated `index.tsv`, with the columns `family`, `bundle` (the clades bundle's file name) and `genes` (the genes of the family's block). It has one row per family kept, in input order.

A clades bundle in which no family is kept is not written. The gzip header holds no file name and no time, so a second run gives the same bytes.

One process summarises one tree bundle. `--threads N` sets how many tree bundles run at the same time.

### Several runs into one folder

A run writes over no clades bundle, in either form, and over no `index.tsv`. A run of family files writes FAMILY.clades over an existing file only when that file is the clades file of the same family, one block, as an earlier run leaves it. It reads that file as `index` does. So a file cut short, a file with no block, a block without its section `genes`, or a file whose last line has no line feed is no such file. It refuses a clades bundle of that name, the file of another family, or a file that is no clades file. A family whose name differs only in case is another family: famX does not write over a file holding FAMX. Each refusal comes before anything is written, and names the file.

To summarise many chunks as separate jobs into one folder, give each job `--no-index`. Then run `phylogyver index FOLDER` once: it writes `index.tsv` from the clades files of the folder (see [index](index.md)).

```sh
phylogyver cut chunks/chunk_001.tsv.gz --species-tree species.nwk --out-dir clades --no-index
phylogyver cut chunks/chunk_002.tsv.gz --species-tree species.nwk --out-dir clades --no-index
phylogyver index clades
```

A family that fails, such as one with a polytomy, is reported with its tree bundle, its name and its first line. The other families go on, and the exit status is 1. A family with fewer than K genes (`--min-genes`, default 4) is left out.

## Example

Run this example from `examples/small/`.

```text
$ phylogyver cut families --species-tree species_5.named.nwk --out-dir clades
  4 of 4 families
phylogyver cut: 2 families kept, 2 left out with too few genes inside, 0 failed
$ cat clades/families.tsv
family	genes_in_the_5
famA.nwk	5
famD.ale	4
$ head -12 clades/famA.clades
#hammond-clades	3	phylogyver 0.2.0
#family	famA
#genomes	g2	g4	g6	g8	g9
#trees	3
#rooted	false
#reroot	none
#one_root	false
#widest_node	0
#genes_outside	3
#genomes_outside	g1	g10	g3
#clades	15
#splits	16
```

The clades section of famA.clades includes:

```text
clade	genes	trees	mean_length	length_spread	lengths_missing
0	0	3	0.30000000000000004	0.006666666666666668	0
```

famA had 8 genes. The command drops the 3 genes from g1, g3 and g10, leaving 5.

## Notes

For an .ale file, the command cuts sample counts without rebuilding gene trees. Each resulting clade gathers the original clades that produce it. Joined branches receive summed lengths across the gene trees containing them. An .ale file provides no length spread, so its clades file records `#spread_known no`.

For Newick or Nexus input, the command cuts each gene tree separately. It removes outside genes. It replaces each node having one child with that child, adding branch lengths. It then counts the gene trees with every rooting.

Clades files match the summaries that the earlier HAMMOND's observe writes with a species tree, except for the first line and the lines `#family` and `#genomes`. Those summaries are format version 2; version 3 adds `#family` and `#genomes`. The command refuses as input a file that starts with `#hammond-clades` or with an older mark, `#NAME-gene-tree-summary` with NAME in lowercase letters, such as `#hammond-gene-tree-summary`, also after a byte order mark at the start of the file. Numbers use the fewest digits that read back to the same value.

The command accepts binary gene trees only. It refuses polytomies or a gene tree carrying a weight `[&W ...]`. An unrooted gene tree with three children at its root counts as binary.

A family with fewer than K genes inside gets no clades file or table row.

The command refuses an .ale file containing a `#Bip_length_points` section. The message names the section. Give the gene trees instead, or an .ale file from ALE's ALEobserve.

Before reading any family, the command refuses a species tree that the earlier HAMMOND refuses. It merges nodes with one child before checking that every node has 0 or 2 children. It refuses a root with 3 or more children. Every genome needs a name. No genome may be named twice. When internal names clash, no genome may have an internal branch's number as its name, such as `5`. The message names the file.

phylogyver follows the text rules of the earlier HAMMOND, which are stricter than Python's. Branch lengths use ASCII digits, with an optional sign, point and exponent. The command refuses `1_0`, digits of other scripts and a non-breaking space after `:` in a branch length. The message names the file and the word.

In Newick, only ASCII space, tab, line feed, form feed and carriage return count as whitespace. A non-breaking space or vertical tab forms part of a name. The command splits .ale files into lines at line feeds only. It refuses an .ale file with lone carriage returns.

### A difference from the earlier HAMMOND

When a gene name, or the genome of a dropped gene, holds the text of a mark (`#hammond-clades`, or an older mark such as `#hammond-gene-tree-summary`), `cut` refuses the family with a message naming the family and the name. So does a family name holding one. [index](index.md) refuses a clades file with such a line, so `cut` writes none.

When a dropped gene names a genome that is empty or contains a tab or a line break, `cut` refuses the family with a message naming the gene. A gene name that starts with a separator, such as `_1`, gives an empty genome. Only a quoted gene name can give a tab or a line break. The earlier HAMMOND writes such a name, which breaks the clades file's `#genomes_outside` line or leaves an empty name in it.
