# phylogyver index

Writes `index.tsv` for a folder of clades files. Use it after several runs of `cut` or `summarise` with `--no-index` into one folder.

## Usage

```text
phylogyver index FOLDER
```

## What it does

The command reads every clades file of FOLDER: the files ending in `.clades` or `.clades.gz`, in the byte order of their names. A clades file may hold one family or many, so the folder may hold the output of family files, of tree bundles, or of both. It passes over other files. For files ending in `.summary`, `.summaries` or `.summaries.gz`, the endings used before the clades file, it prints one line with their number. It reads one family at a time.

It writes `FOLDER/index.tsv`, with the columns `family`, `bundle` and `genes`. A family's name comes from its line `#family`. Its genes are the rows of its section `genes`. The rows follow the clades files, then the blocks of each file.

The index equals the one a single run over all the tree bundles writes, when the tree bundles' names sort as their clades bundles' names do.

## Refusals

The command writes nothing, and exits with status 2, when:

- `index.tsv` exists in FOLDER;
- FOLDER holds no clades file;
- a clades file holds no block, such as a file of 0 bytes, a gzip file holding nothing, or a file of blank lines;
- a family is in two blocks, of one file or of two, or two families' names differ only in case;
- a block starts with an older mark, `#NAME-gene-tree-summary` with NAME in lowercase letters, such as `#hammond-gene-tree-summary`;
- a line holds `#hammond-clades` or an older mark anywhere but at its start, or a line starts with a byte order mark, even the first line of the file. Two files joined into one leave such a line;
- a block is not of format version 3, or its second line is not `#family` and a name;
- a block's lines are out of order: a line `#family` anywhere but second, a header line after the first `#section`, or a section twice in one block. A block that lost its first line, as when a header was cut with `tail -n +2`, leaves such a line. Without this refusal, the block would be read as part of the block before it, and its family would vanish from the index;
- a block lacks the line `#clades` or `#splits`, holds either line twice, or gives a value that is not a whole number;
- a block's rows differ from its header. `#clades` gives the rows of the section `clades`, and `#splits` the rows of the section `splits`. A missing section holds 0 rows. A block cut short at the end has fewer rows, as when a copy stopped. Without this refusal, its family would get fewer genes, or none. A block has more rows when the next block lost its first lines and its rows joined this block;
- a block has no section `genes`, or its section `genes` does not start with the line of column names `gene`, `name`, `quoted`. No header line counts the genes. Without this refusal, a section that lost that line would count one gene too few, and a lost section would count none;
- the last line of a clades file has no line feed. phylogyver and HAMMOND end every line with one. A file cut inside its last line ends this way, even when the cut row still reads. A split row whose count of trees lost its last digits is one such row. For a gzip file, the rule applies to the text inside. If the file is whole, add the line feed; if it was cut, copy it again from its source;
- a gzip clades file is broken, cut short, or followed by bytes that are not gzip.

The message names the file and, for a line at fault, the line. For rows that differ from the header, it names the family, the line where its block starts, and both counts. For a block without its section `genes`, it names the family and the line where its block starts.

## Example

```sh
phylogyver summarise chunks/chunk_001.tsv.gz --out-dir clades --no-index
phylogyver summarise chunks/chunk_002.tsv.gz --out-dir clades --no-index
phylogyver index clades
```

The last command reports the families, the clades files and the index it wrote.
