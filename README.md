<picture>
  <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/AADavin/PhyloGyver/main/docs/logo/phylogyver-logo-dark.svg">
  <img alt="phylogyver" src="https://raw.githubusercontent.com/AADavin/PhyloGyver/main/docs/logo/phylogyver-logo.svg" width="420">
</picture>

phylogyver is a Python toolkit that prepares genome-evolution datasets for reconciliation software such as [HAMMOND](https://github.com/AADavin/HAMMOND). It builds a folder HAMMOND reads from a species tree, families, optional missing fractions, and an optional taxonomy table.

## What it does

- [`pick`](https://github.com/AADavin/PhyloGyver/blob/main/docs/pick.md): choose N genomes spread evenly along a species tree, including forced genomes first.
- [`prune`](https://github.com/AADavin/PhyloGyver/blob/main/docs/prune.md): prune a species tree to the chosen genomes.
- [`name`](https://github.com/AADavin/PhyloGyver/blob/main/docs/name.md): name internal nodes of a species tree.
- [`roots`](https://github.com/AADavin/PhyloGyver/blob/main/docs/roots.md): list every branch that can hold a candidate root.
- [`cut`](https://github.com/AADavin/PhyloGyver/blob/main/docs/cut.md): cut families to the genomes of a species tree, writing one clades file per retained family.
- [`summarise`](https://github.com/AADavin/PhyloGyver/blob/main/docs/summarise.md): summarise families whole, with no species tree.
- [`index`](https://github.com/AADavin/PhyloGyver/blob/main/docs/index.md): write `index.tsv` for a folder of clades files.
- [`completeness`](https://github.com/AADavin/PhyloGyver/blob/main/docs/completeness.md): convert missing fractions into a completeness table.
- [`dataset`](https://github.com/AADavin/PhyloGyver/blob/main/docs/dataset.md): run pick, prune, name, roots, cut and completeness into a new folder.
- [`uncertainty`](https://github.com/AADavin/PhyloGyver/blob/main/docs/uncertainty.md): report how uncertain each family's gene trees are, one row per family, from .ale files, gene trees or clades files.

## Install

phylogyver needs Python 3.10 or later. It uses the standard library only. Installation provides one command, `phylogyver`, with ten subcommands.

```sh
pip install git+https://github.com/AADavin/PhyloGyver
```

To change the code or run the tests, clone the repository and install it in editable mode:

```sh
git clone https://github.com/AADavin/PhyloGyver.git
cd PhyloGyver
pip install -e .
```

## A worked example

The repository includes `examples/small/`. Its species tree, `species.nwk`, contains 10 genomes, g1 to g10. The file `forced.txt` contains g9. The folder also contains `fraction_missing.txt` and `taxonomy.tsv`. The taxonomy table assigns genomes to three phyla: Alpha, Beta, Gamma.

The `families/` folder contains four families: famA.nwk (3 gene trees), famB.nwk (2 gene trees), famC.nwk (1 gene tree), famD.ale (an .ale file).

Run the following commands from `examples/small/`.

### `pick`

```text
$ phylogyver pick species.nwk 5 --forced forced.txt -o genomes.txt
$ cat genomes.txt
g2
g4
g6
g8
g9
```

`pick` included g9 first, then chose the other genomes from the species tree's remaining leaves. It wrote genomes in natural order, which places n2 before n10.

Without forced genomes, `pick` visits leaves from left to right with step = leaves / N. It takes leaf int(i × step + step / 2) for i = 0 to N − 1. With F forced genomes, the same rule chooses the other N − F genomes among leaves that are not forced.

### `prune`

```text
$ phylogyver prune species.nwk genomes.txt -o species_5.nwk
$ cat species_5.nwk
(((g2:0.400000,g4:0.350000):0.100000,(g6:0.250000,g8:0.450000):0.200000):0.050000,g9:0.800000);
```

`prune` retained the chosen genomes, joining each node left with one child into its parent's branch. For g2, removing g1 combined branch lengths of 0.3 + 0.1 = 0.4.

`prune` adds branch lengths when it joins branches. It writes lengths with 6 decimals by default; `--decimals` controls this precision. It drops internal names unless you give `--keep-names`.

### `name`

```text
$ phylogyver name species_5.nwk --prefix b --start 100 -o species_5.named.nwk
$ cat species_5.named.nwk
(((g2:0.400000,g4:0.350000)b100:0.100000,(g6:0.250000,g8:0.450000)b101:0.200000)b102:0.050000,g9:0.800000);
```

`name` named internal nodes in postorder, producing b100, b101, then b102. The root stayed unnamed.

The default prefix is `b`; the default start number is 100. Use `--root-name` to name the root.

### `roots`

```text
$ phylogyver roots species_5.named.nwk --taxonomy taxonomy.tsv --lineage-column lineage
branch	genomes_below	genomes_above	examples	given_root	groups_below
b102	4	1	g2,g4,g6	yes	Alpha (2), Beta (2)
b100	2	3	g2,g4	no	Alpha (2)
g2	1	4	g2	no	Alpha (1)
g4	1	4	g4	no	Alpha (1)
b101	2	3	g6,g8	no	Beta (2)
g6	1	4	g6	no	Beta (1)
g8	1	4	g8	no	Beta (1)
g9	1	4	g9	yes	Gamma (1)
```

`roots` listed every branch by the node below it, with genome counts, example genomes, root contact, and taxonomy groups. The branches above b102 and g9 form one edge, so either candidate root represents the species tree's own root.

The table is tab-separated. Each row counts genomes below the branch and above the branch. The `--taxonomy` option adds groups below each branch. With a GTDB lineage column, level 1 is the phylum.

### `cut`

```text
$ phylogyver cut families --species-tree species_5.named.nwk --out-dir clades
  4 of 4 families
phylogyver cut: 2 families kept, 2 left out with too few genes inside, 0 failed
$ cat clades/families.tsv
family	genes_in_the_5
famA.nwk	5
famD.ale	4
```

`cut` retained famA.nwk and famD.ale after removing genes belonging to genomes outside the species tree. The other families had too few genes inside.

The first lines of the clades file `clades/famA.clades` are:

```text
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

The clades file lists the genomes of the genes it keeps. It also records the number of dropped genes and their genomes. `families.tsv` records each retained family with its number of genes inside.

`cut` reads .ale files from ALE's ALEobserve. It also reads Newick files and Nexus files containing one or many gene trees. It retains families with at least K genes inside, controlled by `--min-genes`, whose default is 4.

The `--threads` option controls concurrent family processing; the default uses all cores. A gene's genome is the name before the first `_` or `@`; `--separator` controls this rule.

### `summarise`

`summarise` summarises each family whole, without a species tree. Each tree bundle gives a clades bundle and `index.tsv`. Run this example from `examples/small/`; see [docs/summarise.md](https://github.com/AADavin/PhyloGyver/blob/main/docs/summarise.md).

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

### `completeness`

```text
$ phylogyver completeness fraction_missing.txt --species-tree species_5.named.nwk -o completeness.tsv
$ cat completeness.tsv
genome	completeness
g2	0.900000
g4	0.800000
g6	0.920000
g8	1.000000
g9	0.700000
```

`completeness` converted missing fractions into completeness = 1 − the missing fraction for the chosen genomes. The table has the columns `genome` and `completeness`.

The input contains lines in `genome:fraction` form, such as CheckM's missing fractions.

### `dataset`

```sh
$ phylogyver dataset families --tree species.nwk --genomes 5 --forced forced.txt \
    --fraction-missing fraction_missing.txt --taxonomy taxonomy.tsv --lineage-column lineage \
    --roots b100 --out small_5
```

`dataset` ran pick, prune, name, roots, cut and completeness in `small_5/`. It wrote `hammond.toml`, HAMMOND's input file, with the missing fractions and no model. It listed b100 as a candidate root in its README.md.

The folder contains:

```text
small_5/
├── genomes.txt
├── species_trees/
│   ├── species.nwk
│   ├── species_5.nwk
│   └── species_5.named.nwk
├── clades/
│   ├── famA.clades
│   └── famD.clades
├── families.tsv
├── fraction_missing.txt
├── completeness.tsv
├── roots.tsv
├── README.md
└── hammond.toml
```

`species_trees/species.nwk` is a copy of the input species tree. The generated `hammond.toml` contains:

```toml
# small_5: 5 genomes, 2 families cut to them
species = "species_trees/species_5.named.nwk"
families = "clades"
# model = "..."  # without this line, hammond fits its default model, topology+time
out = "results"
missing-gene-fractions = "fraction_missing.txt"
```

The file names no model: phylogyver chooses none. Without a model line, HAMMOND fits its default model, topology+time. To fit another model, write the model line. Then run `hammond hammond.toml` from `small_5/`. HAMMOND's input file has no key for candidate roots, so README.md lists them.

## A real dataset

phylogyver rebuilt a 100-genome dataset from the 265 bacterial genomes of Coleman et al. 2021 (Science). Forced genomes comprised 60 genomes from an earlier dataset plus one more. Inputs included the 265-genome species tree, 3,595 families as .ale files, CheckM2 missing fractions, and the GTDB taxonomy table.

phylogyver retained 3,159 families with at least 4 genes among the 100 genomes. Processing took 2 minutes 20 seconds on a laptop, using all cores. The clades files matched the earlier tool's summaries byte for byte, except for the first line and the lines `#family` and `#genomes`, which format version 3 adds. On 20 of these families, in format version 2, HAMMOND returned the same log-likelihoods for phylogyver's files and the earlier tool's. That comparison was not repeated on version 3 files.

The command used shortened paths:

```sh
phylogyver dataset coleman/ale --tree ALETree_265.named.nwk --genomes 100 --forced base_61.txt \
    --fraction-missing fraction_missing.txt --taxonomy SpeciesTable.tsv \
    --roots b149 b148 --out coleman_100
```

## What phylogyver does not do

- phylogyver fits no model. HAMMOND computes likelihoods.
- phylogyver performs no simulation. ZOMBI2 performs simulation.
- phylogyver builds no gene trees or species trees. Tools such as IQ-TREE build gene trees; ALE's ALEobserve produces .ale files.
- phylogyver reads binary gene trees only. It refuses polytomies. It also refuses gene trees with a weight `[&W ...]`.
- phylogyver reads gene trees with every rooting (unrooted), as HAMMOND does by default. It provides no option for rooted gene trees.
- phylogyver does not tell apart two family names that differ only in case, such as famX and FAMX. A Mac's disk would hold one file for both. `cut`, `summarise` and `index` refuse such a pair on every disk, so one run gives the same result on a Mac and on Linux. Two runs of family files into one folder do not. Suppose the first run writes famX.clades and the second run summarises FAMX. On a Mac, phylogyver refuses the second run. On Linux, the second run writes FAMX.clades beside famX.clades, and `index` then refuses the folder.
- `cut` refuses an .ale file containing a `#Bip_length_points` section. The message names the section. Give the gene trees instead, or an .ale file from ALE's ALEobserve.

## The clades file

A clades file records counts from a family's sample of gene trees. For each clade, it records the gene trees containing that clade. It also records the mean length of the branch above that clade. For each split of each clade, it records the gene trees showing that split.

HAMMOND reads a clades file in place of gene trees. The first line contains `#hammond-clades`, format version 3, then the program that wrote it. Version 3 is version 2 with two more header lines. `#family` names the family. `#genomes` lists the genomes of the file's genes, sorted by byte, each once.

phylogyver writes only `#hammond-clades` and `.clades`. `cut` and `summarise` refuse as input a file that starts with `#hammond-clades` or with an older mark, `#NAME-gene-tree-summary` with NAME in lowercase letters, such as `#hammond-gene-tree-summary`. They also refuse a family name or a gene name holding a mark's text, since `phylogyver index` refuses a clades file with such a line.

A family file gives the clades file `FAMILY.clades`. `cut` and `summarise` write one clades bundle per tree bundle in OUT_DIR, with the same ending. `chunk_001.tsv.gz` gives `chunk_001.clades.gz`; `chunk_001.tsv` gives `chunk_001.clades`. Each clades bundle holds blocks in input order, each starting with its own first line and `#family` line. Each block matches its family's clades file byte for byte. Tab-separated `index.tsv` lists `family`, `bundle` (clades bundle file name) and `genes`, with one row per family kept, in input order.

For an .ale file, phylogyver cuts counts directly. When cutting joins branches, phylogyver sums their lengths. An .ale file holds no spread of a length, so its clades file says `#spread_known no`.

For Newick gene trees, phylogyver cuts each gene tree before counting. Both methods write numbers with the fewest digits that read back to the same value.

## Tests

Install pytest, then run the tests from the repository folder:

```sh
pip install pytest
python -m pytest
```

The tests run every command on small hand-made inputs. They compare clades files with files written by the earlier HAMMOND, from the line after `#genomes`. They check that each block of a clades bundle equals the file of the same family.

## Licence

phylogyver is released under the MIT licence. See [LICENSE](https://github.com/AADavin/PhyloGyver/blob/main/LICENSE).

## Cite

To cite phylogyver, see [CITATION.cff](https://github.com/AADavin/PhyloGyver/blob/main/CITATION.cff).
