# phylogyver name

Names the internal nodes of a species tree in postorder. The command combines a prefix with successive numbers, visiting children before parents from left to right.

## Usage

```text
phylogyver name TREE [--prefix P] [--start N] [--root-name NAME] [--decimals N] [-o FILE]
```

## Inputs

- `TREE`: the species tree in Newick format.

The command replaces any existing internal node names. Genomes keep their names.

Postorder determines which internal node receives each number. The command visits an internal node's children before naming that node. Within each visit, it follows the left-to-right order of the species tree.

## Options

| Option | Default | What it does |
| --- | --- | --- |
| `--prefix P` | `b` | Sets the prefix for internal node names. |
| `--start N` | 100 | Sets the starting number for internal node names. |
| `--root-name NAME` | none | Sets the root's name. Without this option, the root stays unnamed. |
| `--decimals N` | lengths as the input file gave them | Sets the decimal places for branch lengths. |
| `-o FILE` | standard output | Sets where the command writes the named species tree. |

## Output

The command writes the species tree in Newick format with its new internal node names.

The default prefix produces names beginning with `b`. The default starting number makes the first internal node name b100. Without `--decimals N`, the command writes branch lengths as the input file gave them.

## Example

Run this example from `examples/small/`.

```text
$ phylogyver name species_5.nwk --prefix b --start 100 -o species_5.named.nwk
$ cat species_5.named.nwk
(((g2:0.400000,g4:0.350000)b100:0.100000,(g6:0.250000,g8:0.450000)b101:0.200000)b102:0.050000,g9:0.800000);
```

The command names the internal nodes b100, b101 and b102 in postorder. The root stays unnamed because the command supplies no `--root-name NAME`.

## Notes

HAMMOND identifies a candidate root through the branch above a named node. The `roots` command needs these names. The candidate roots that `dataset` lists in its README.md also use these names.
