# phylogyver uncertainty

Reports how uncertain each family's gene trees are. The command writes one row per family. It reads a family's .ale file, its sample of gene trees, or its clades file, and gives the same row for each.

## Usage

```text
phylogyver uncertainty INPUT... [-o FILE] [--threads N]
```

## Inputs

- `INPUT...`: files, folders, or a mix of both.
- An .ale file from ALE's ALEobserve.
- A sample of gene trees: a Newick file of binary gene trees separated by `;`, such as a set of UFBoot trees, or a Nexus file.
- A clades file, of one family or a bundle of many, plain or gzip: a file ending in `.clades` or `.clades.gz`.

The command reads .ale files and samples of gene trees with the code `summarise` uses. So a family's row is the same as the row of the clades file `summarise` would write for it. It reads clades files with the reader `index` uses, so it refuses what `index` refuses.

A folder gives its files, sorted, except hidden files and files ending in `.tsv` or `.tsv.gz`. Those are tables, such as `index.tsv` and `families.tsv`, or tree bundles. Standard error says how many it passed over. The command does not read tree bundles. Summarise them first, then give the clades bundles.

A family's name is the line `#family` of its clades block. For other files, it is the file name without its last extension, as `summarise` names it. For example, COG0001.ufboot.ale gives COG0001.ufboot.

## Options

| Option | Default | What it does |
| --- | --- | --- |
| `-o FILE` | standard output | Sets where the command writes the table. The command refuses a path it cannot write before it reads any input. It writes over an existing file. |
| `--threads N` | all cores | Sets how many files the command reads at the same time. |

## What it computes

Every input counts, over the N trees of a family's sample, every side of every edge of the unrooted tree. A side holding 2 to n − 2 of the family's n genes is one side of an internal split. Both sides of a split carry the split's count c: the trees that hold it. A binary tree of n genes has n − 3 internal splits. The sums below take each internal split once.

- `support` is the sum of c² / (N² (n − 3)). It is the mean, over the trees, of the mean frequency of their internal splits. It is 1 when all N trees agree, and lower when they disagree.
- `resolved95` is the number of internal splits with c ≥ 0.95 N, divided by n − 3. These are the splits a UFBoot support of 95 would keep. The command tests 20 c ≥ 19 N, so 0.95 is not rounded.
- `check` is the sum of c / ((n − 3) N). Each tree holds n − 3 internal splits, so `check` is 1 when the counts add up to that total. It catches counts lost from a file, or added to it, for example in a hand-edited clades file. It does not catch a count moved from one split to another, which leaves the total unchanged. It does not measure how resolved the trees are: the command refuses unresolved gene trees, as `summarise` refuses them.

In an .ale file, N is `#observations`. The counts come from `#Bip_counts`, the genes of each set from `#set-id`, and n from the lines of `#leaf-id`. `#Bip_counts` leaves out sets of one gene. It holds the sets of n − 1 genes, which the size rule leaves out.

In a clades file, N is `#trees` and n is the number of rows of the section `genes`. Each row of the section `clades` is one side of an edge, with its genes and its trees. It holds the same sides as the .ale file's `#Bip_counts`, with the same counts, plus the single genes and the whole tree, which the size rule leaves out.

## Output

The command writes a tab-separated table, one row per family, sorted by family:

| Column | Contents |
| --- | --- |
| `family` | Family name. |
| `genes` | n, the genes of the family. |
| `trees` | N, the trees of the sample. |
| `support` | Mean frequency of the internal splits, 5 decimals. |
| `resolved95` | Share of internal splits held by at least 95% of the trees, 5 decimals. |
| `check` | 1 when the counts add up to their total, 4 decimals. |

The command leaves out a family with fewer than 4 genes, since it has no internal split. It also leaves out a family of one tree, since its support would be 1 by construction. Standard error gives the families written, the families left out for each reason, and the failures. It names the first ten failures. Other families continue.

A row whose `check` is not 1.0000 is still written. Standard error then warns, and names every such family.

A family failure gives exit status 1. A family that comes twice in the input gives exit status 2, and no table.

## Refusals

A family fails, with a message, when:

- its clades file is refused by the reader of `index`: see [index](index.md#refusals);
- its clades block counts rooted trees (`#rooted true`) or a sample with weights (`#effective_trees`). phylogyver writes neither;
- its .ale file or its gene trees are refused by `summarise`, such as an unresolved gene tree: see [summarise](summarise.md#notes);
- it is a tree bundle, or a gzip file whose name does not end in `.clades.gz`.

## Example

Run this example from `examples/small/`. famC has one gene tree, so the command leaves it out. famD.ale counts the same trees as famA.nwk, with two genes renamed, so both give the same row.

```text
$ phylogyver uncertainty families
  4 of 4 files
phylogyver uncertainty: 3 families written, 0 left out with fewer than 4 genes, 1 left out with one tree, 0 failed
family	genes	trees	support	resolved95	check
famA	8	3	0.60000	0.20000	1.0000
famB	7	2	0.75000	0.50000	1.0000
famD	8	3	0.60000	0.20000	1.0000
```

famA has 8 genes, so each tree has 5 internal splits. Over its 3 trees, the split of g9 and g10 from the rest is in all 3. Three splits are in 2 trees, and six are in 1. The counts sum to 15, which is 5 × 3, so `check` is 1. Their squares sum to 9 + 3 × 4 + 6 × 1 = 27, and 27 / (9 × 5) = 0.6. Only the first split is in at least 95% of the trees, so `resolved95` is 1 / 5.

The clades files `summarise` writes give the same rows:

```sh
phylogyver summarise families --out-dir clades_all
phylogyver uncertainty clades_all
```

## Notes

On the 3,595 .ale files of Coleman et al. 2021, the command took 1 minute 59 seconds on a laptop with 10 cores. The median `support` was 0.620 and the median `resolved95` 0.217. `check` was 1.0000 for every family.
