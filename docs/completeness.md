# phylogyver completeness

Writes a completeness table from a file of missing fractions. The command calculates completeness as 1 − missing fraction.

## Usage

```text
phylogyver completeness FRACTION_MISSING [--genomes FILE | --species-tree FILE] [--decimals N] [-o FILE]
```

## Inputs

- `FRACTION_MISSING`: lines containing `genome:fraction`, with a missing fraction from 0 to 1 for each genome.
- `FILE` for `--genomes`: an optional genome list.
- `FILE` for `--species-tree`: an optional species tree.

The missing fractions can come from a source such as CheckM. Example lines include `g1:0.05`, `g2:0.10`, `g4:0.20` and `g9:0.30`.

The command skips blank lines. It refuses a genome appearing twice. It also refuses a fraction outside 0 to 1.

## Options

| Option | Default | What it does |
| --- | --- | --- |
| `--genomes FILE` | none | Selects only the listed genomes, in natural order. |
| `--species-tree FILE` | none | Selects only genomes from this species tree, in natural order. |
| `--decimals N` | 6 | Sets the decimal places for completeness values. |
| `-o FILE` | standard output | Sets where the command writes the completeness table. |

Use either `--genomes FILE` or `--species-tree FILE`. Without either option, the command includes every genome from the missing-fraction file in that file's order.

## Output

The command writes a tab-separated table with columns `genome` and `completeness`.

A requested genome needs an entry in the missing-fraction file. When that entry is absent, the command omits the genome. Standard error names each omitted genome.

HAMMOND's input file reads missing fractions, `genome:fraction`, through the key `missing-gene-fractions`, not this table. `dataset` points that key at its `fraction_missing.txt`.

## Example

Run this example from `examples/small/`.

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

The species tree selects the genomes for this table. For g2, the missing fraction 0.10 gives completeness 0.900000.
