# phylogyver prune

Prunes a species tree to the requested genomes. When a node has one child left, the command replaces that node with its child, adding the two branch lengths.

## Usage

```text
phylogyver prune TREE GENOMES [--decimals N] [--keep-names] [-o FILE]
```

## Inputs

- `TREE`: the species tree in Newick format.
- `GENOMES`: a file containing genome names separated by whitespace.

The genome file defines which genomes remain in the species tree. The command refuses any requested genome absent from the species tree.

A genome list from `phylogyver pick` supplies this input directly. In the example, `genomes.txt` contains g2, g4, g6, g8 and g9.

## Options

| Option | Default | What it does |
| --- | --- | --- |
| `--decimals N` | 6 | Sets the decimal places for every branch length written. |
| `--keep-names` | off | Keeps existing names of internal nodes that remain. Without this option, the command drops internal names. |
| `-o FILE` | standard output | Sets where the command writes the pruned species tree. |

## Output

The command writes the pruned species tree as one line of Newick.

When pruning joins two branches, the command adds their lengths. A missing length contributes 0 to that sum. The command writes the root's length only when that length differs from 0.

By default, the output has no internal names. Use `--keep-names` to preserve names on internal nodes that remain.

## Example

Run this example from `examples/small/`.

```text
$ phylogyver prune species.nwk genomes.txt -o species_5.nwk
$ cat species_5.nwk
(((g2:0.400000,g4:0.350000):0.100000,(g6:0.250000,g8:0.450000):0.200000):0.050000,g9:0.800000);
```

Removing g1 makes g2 replace its parent, with length 0.3 + 0.1 = 0.4. Removing g10 makes g9 replace its parent, with length 0.5 + 0.3 = 0.8.
