# phylogyver roots

Lists every branch where a candidate root can go. Each row describes the clade below that branch.

## Usage

```text
phylogyver roots TREE [--examples N] [--taxonomy TSV] [--id-column NAME] [--lineage-column NAME] [--level N] [-o FILE]
```

## Inputs

- `TREE`: a species tree with named internal nodes.
- `TSV` for `--taxonomy`: an optional tab-separated table containing genome names with their lineages.

Run `phylogyver name` before this command. The command refuses an unnamed internal node.

Taxonomy lineages contain ranks separated by `;`. For example, `d__Bacteria;p__Alpha` places Alpha at level 1.

## Options

| Option | Default | What it does |
| --- | --- | --- |
| `--examples N` | 3 | Sets the number of genomes shown per clade. |
| `--taxonomy TSV` | none | Supplies genome lineages for group counts. |
| `--id-column NAME` | the first column | Selects the column containing genome names. |
| `--lineage-column NAME` | `GTDB Taxonomy` | Selects the column containing lineages. |
| `--level N` | 1 | Selects the rank, counting from 0. Level 1 of a GTDB lineage is the phylum. |
| `-o FILE` | standard output | Sets where the command writes the table. |

The command removes the `x__` prefix from the reported rank.

## Output

The command writes a tab-separated table with one row per branch. Rows follow preorder through every node except the root.

| Column | Meaning |
| --- | --- |
| `branch` | Name of the node below the branch. |
| `genomes_below` | Number of genomes in the clade below the branch. |
| `genomes_above` | Number of all other genomes. |
| `examples` | First genomes in the clade, following left-to-right order. |
| `given_root` | `yes` for both branches immediately below a root with two children; otherwise `no`. |
| `groups_below` | With `--taxonomy`, each group's genome count, largest first. |

The two branches marked `yes` represent one branch of the unrooted species tree. A candidate root there matches the species tree's own root.

## Example

Run this example from `examples/small/`.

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

A candidate root on b100 places g2 and g4 on one side. It places g6, g8 and g9 on the other side.
