# phylogyver pick

Chooses N genomes spread evenly along a species tree. The command always includes forced genomes.

## Usage

```text
phylogyver pick TREE N [--forced FILE] [-o FILE]
```

## Inputs

- `TREE`: the species tree in Newick format.
- `N`: the number of genomes to choose.
- `FILE` for `--forced`: genome names separated by whitespace; one per line works.

The command reads genomes from left to right, following their order in the Newick file. This order determines which genomes the selection rule chooses.

Without forced genomes, the command calculates `step = leaves / N`. It chooses the genome at position `int(i × step + step / 2)`. Positions start at 0, with `i` running from 0 to N − 1.

With F forced genomes, the command chooses the other N − F genomes from genomes outside the forced list. It applies the same rule with `step = (leaves − F) / (N − F)`.

The command refuses a forced genome absent from the species tree. It also refuses more forced genomes than N. It refuses N above the number of genomes in the species tree.

## Options

| Option | Default | What it does |
| --- | --- | --- |
| `--forced FILE` | none | Includes the listed genomes in the selection. |
| `-o FILE` / `--output FILE` | standard output | Sets where the command writes the chosen genomes. |

## Output

The command writes genome names as text, one per line. It sorts the output in natural order, placing n2 before n10.

Output order therefore differs from the Newick order that drives selection.

## Example

Run this example from `examples/small/`.

```text
$ phylogyver pick species.nwk 5 --forced forced.txt -o genomes.txt
$ cat genomes.txt
g2
g4
g6
g8
g9
```

The command includes forced genome g9. Among the 9 other genomes, step 9 / 4 = 2.25 selects positions 1, 3, 5 and 7: g2, g4, g6 and g8.
