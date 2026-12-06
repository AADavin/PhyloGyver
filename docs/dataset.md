# phylogyver dataset

Runs pick, prune, name, roots, cut and completeness into one new folder. The command also writes README.md plus hammond.toml for HAMMOND.

## Usage

```text
phylogyver dataset FAMILY... --tree FILE --genomes N --out FOLDER [--forced FILE] [--fraction-missing FILE] [--taxonomy TSV] [--id-column NAME] [--lineage-column NAME] [--level N] [--roots BRANCH ...] [--prefix P] [--start N] [--name NAME] [--families-from FILE] [--min-genes K] [--separator CHARACTERS] [--threads N]
```

## Inputs

- `FAMILY...`: family files or folders, as for `cut`. `dataset` refuses tree bundles; give them to `cut` or `summarise`.
- `--tree FILE`: the species tree to choose genomes from.
- Optional files: forced genomes, missing fractions, taxonomy, or more family paths.

Before writing anything, `dataset` checks every input, including the output folder, which must be absent or empty. It reads the species tree, checks the pruned tree as a species tree, and checks the forced genomes, the taxonomy table, the `--fraction-missing` file, every family file's existence, and that no two family names are the same or differ only in case. It refuses a chosen genome's missing fraction that HAMMOND refuses: a fraction of 1, a number written in a form HAMMOND does not read, such as `0.0_5`, and a genome name holding a colon. Every `--roots` name must identify a branch of the named tree. Any wrong input stops the command with nothing written.

## Options

| Option | Default | What it does |
| --- | --- | --- |
| `--tree FILE` | required | Supplies the species tree. |
| `--genomes N` | required | Sets how many genomes to choose. |
| `--out FOLDER` | required | Sets the new folder; refuses a folder already containing files. |
| `--forced FILE` | none | Forces the listed genomes into the selection. |
| `--fraction-missing FILE` | none | Supplies missing fractions, for completeness and for HAMMOND. |
| `--taxonomy TSV` | none | Supplies genome lineages. |
| `--id-column NAME` | the first column | Selects the genome-name column. |
| `--lineage-column NAME` | `GTDB Taxonomy` | Selects the lineage column. |
| `--level N` | 1 | Selects the taxonomy rank, counting from 0. |
| `--roots BRANCH ...` | none | Lists candidate roots in README.md, by named-tree branch; refuses absent names. |
| `--prefix P` | `b` | Sets the internal-node prefix. |
| `--start N` | 100 | Sets the starting internal-node number. |
| `--name NAME` | the folder's name | Names the dataset in README.md. |
| `--families-from FILE` | none | Adds family paths as in `cut`. |
| `--min-genes K` | 4 | Sets the minimum genes inside for a family kept. |
| `--separator CHARACTERS` | `_@` | Defines genome-name separators as in `cut`. |
| `--threads N` | all cores | Sets simultaneous family processing as in `cut`. |

## Output

The command writes these files in FOLDER:

- `genomes.txt`: chosen genomes in natural order.
- `species_trees/TREE`: a copy of the input species tree.
- `species_trees/species_N.nwk`: the pruned species tree, with 6 decimals, without internal names.
- `species_trees/species_N.named.nwk`: internal nodes named in postorder, with the root unnamed.
- `clades/`: one clades file per family kept, FAMILY.clades.
- `families.tsv`: families kept with their genes inside.
- `fraction_missing.txt`: chosen genomes' missing-fraction lines, `genome:fraction`, with `--fraction-missing`. HAMMOND reads this file.
- `completeness.tsv`: completeness values, with `--fraction-missing`.
- `roots.tsv`: candidate-root table for the named species tree.
- `hammond.toml`: HAMMOND's input file. It names the named species tree, the folder `clades`, the output folder `results`, and `fraction_missing.txt` when given. It names no model, so HAMMOND fits its default model, topology+time.
- `README.md`: genome counts, family counts, generating command, file table, candidate-root table.

Without `--fraction-missing FILE`, the command writes no `fraction_missing.txt` and no completeness table. It also omits `missing-gene-fractions` from hammond.toml.

hammond.toml holds no model line, only a comment in its place: phylogyver chooses no model. Without a model line, HAMMOND fits its default model, topology+time. HAMMOND's input file has no key for candidate roots, so the `--roots` names appear in README.md only.

## Example

Run this example from `examples/small/`.

```text
$ phylogyver dataset families --tree species.nwk --genomes 5 --forced forced.txt \
    --fraction-missing fraction_missing.txt --taxonomy taxonomy.tsv --lineage-column lineage \
    --roots b100 --out small_5
  4 of 4 families
phylogyver cut: 2 families kept, 2 left out with too few genes inside, 0 failed
phylogyver dataset: written to small_5
$ cat small_5/hammond.toml
# small_5: 5 genomes, 2 families cut to them
species = "species_trees/species_5.named.nwk"
families = "clades"
# model = "..."  # without this line, hammond fits its default model, topology+time
out = "results"
missing-gene-fractions = "fraction_missing.txt"
```

To fit another model, write a model line in place of the comment. Then, from `small_5/`, run `hammond hammond.toml`. HAMMOND reads the paths from the folder of the file.

## Notes

On 100 of the 265 genomes of Coleman et al. 2021, the command processed 3,595 families as .ale files. It kept 3,159 families. The run took 2 minutes 20 seconds on a laptop.
