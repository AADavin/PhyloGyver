# phylogyver summarise

Summarises each family whole, without a species tree. The command drops no gene and writes clades files, which HAMMOND reads instead of gene trees.

## Usage

```text
phylogyver summarise FAMILY... --out-dir FOLDER [--table FILE] [--families-from FILE] [--min-genes K] [--separator CHARACTERS] [--threads N]
```

## Inputs

- `FAMILY...`: family files, tree bundles, or folders of either.
- Each family file: an .ale file from ALE's ALEobserve, a Newick file containing gene trees separated by `;`, or a Nexus file.
- Each tree bundle: gene trees from many families in one text file.
- `--families-from FILE`: more input paths, one per line, relative to the list's folder; `-` reads standard input.

One run accepts tree bundles or family files, not both. See [cut](cut.md) for the tree-bundle format and its refusals.

The command reads every file in a FAMILY folder. Keep tables outside folders of tree bundles: a file ending in `.tsv` counts as a tree bundle.

## Options

| Option | Default | What it does |
| --- | --- | --- |
| `--out-dir FOLDER` | required | Receives one FAMILY.clades per family file kept, or one clades bundle per tree bundle. |
| `--table FILE` | OUT_DIR/families.tsv | Sets the table's destination for family files only. |
| `--families-from FILE` | none | Supplies more input paths. |
| `--min-genes K` | 4 | Keeps a family with at least K genes. |
| `--separator CHARACTERS` | `_@` | Ends the genome part at the first listed character. A quoted gene name names a genome whole. This sets `#genomes`. |
| `--threads N` | all cores | Sets how many families, or tree bundles, the command summarises at the same time. |
| `--no-index` | off | For tree bundles, writes no `index.tsv`. For runs that share one `--out-dir`. |

## Output

For family files, the command writes the clades file `OUT_DIR/FAMILY.clades` for each family kept. The family name removes the file name's last extension. For example, COG0001.ufboot.ale gives COG0001.ufboot. Two family files whose names differ only in case, such as famX and FAMX, are refused before anything is written, as in [cut](cut.md#inputs).

Every clades file starts with `#hammond-clades<TAB>3<TAB>phylogyver 0.2.0`. Its second line contains `#family` and the family name, separated by a tab. The family name agrees with the file name FAMILY.clades.

For family files, the tab-separated table `families.tsv` contains `family` (the file name) and `genes`.

Each tree bundle gives one clades bundle in OUT_DIR. `chunk_001.tsv.gz` gives `chunk_001.clades.gz`; `chunk_001.tsv` gives `chunk_001.clades`. A gzip tree bundle gives a gzip clades bundle; a plain tree bundle gives a plain clades bundle. A clades bundle has the same ending as the clades file of one family.

A clades bundle holds one block per family, one after the other, in input order. Each block starts with its own first line and `#family` line. The family name comes from the first field of the tree bundle's lines. Each block matches its family's clades file byte for byte.

OUT_DIR also receives tab-separated `index.tsv`:

| Column | Contents |
| --- | --- |
| `family` | Family name. |
| `bundle` | Clades bundle's file name. |
| `genes` | Genes of the family's block. |

The index has one row per family kept, in input order.

One process summarises one tree bundle. `--threads N` sets how many tree bundles run at the same time.

A run writes over no clades bundle and no `index.tsv`. A run of family files writes FAMILY.clades only over the clades file of the same family, one block, whole, as `index` reads it; a name that differs only in case is another family. For several runs into one folder, see [cut](cut.md#several-runs-into-one-folder).

Standard error reports families kept, families left out with too few genes, then failures. It includes reasons for the first failures. In a tree bundle, a failure names the tree bundle, the family and the family's first line. Other families continue.

A family failure gives exit status 1. A refused input gives exit status 2.

## Example

Run this example from `examples/small/`.

The folder `bundles/` holds `chunk_01.tsv`, a tree bundle of famA (3 gene trees), famB (2) and famC (1), the same trees as `families/`.

```text
$ phylogyver summarise bundles --out-dir bundle_clades
  1 of 1 bundles
phylogyver summarise: 3 families kept, 0 left out with too few genes, 0 failed
$ cat bundle_clades/index.tsv
family	bundle	genes
famA	chunk_01.clades	8
famB	chunk_01.clades	7
famC	chunk_01.clades	4
$ head -12 bundle_clades/chunk_01.clades
#hammond-clades	3	phylogyver 0.2.0
#family	famA
#genomes	g1	g10	g2	g3	g4	g6	g8	g9
#trees	3
#rooted	false
#reroot	none
#one_root	false
#widest_node	0
#clades	37
#splits	57
#section	genes
gene	name	quoted
```

A tree bundle line looks like this (shortened here with "..."):
```text
famA	((((g1_1:0.2,g2_1:0.3):0.1,(g3_1:0.2,g4_1:0.2):0.2):0.1,...);
```

## Notes

A clades file equals the one from `cut` with every genome kept, except that it omits `#genes_outside` and `#genomes_outside`.

The command accepts binary gene trees only, as `cut` does. It refuses as input a file that starts with `#hammond-clades` or with an older mark, `#NAME-gene-tree-summary` with NAME in lowercase letters, such as `#hammond-gene-tree-summary`, also after a byte order mark at the start of the file.

The command refuses an empty family name or a family name containing a tab or line break. That family fails with a message.

The command refuses a family name or a gene name holding the text of a mark: `#hammond-clades`, or an older mark such as `#hammond-gene-tree-summary`. That family fails with a message naming the family and the name. [index](index.md) refuses a clades file with such a line, so `summarise` writes none.

The command writes no clades bundle when it keeps no family from that tree bundle.

The gzip header carries no file name or time. Running the command again gives the same bytes.

On a laptop, one process summarised a tree bundle of 30 families in 1.5 seconds. Each family had 4 to 18 genes and 1,000 gene trees. One family with 251 genes and 1,000 gene trees took 3.7 seconds and 223 MB of memory. Time grew about in proportion to genes, from 24 to 251 genes.
