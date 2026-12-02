# rename-and-orient

Rename and orient chromosomes in a FASTA file based on alignment to a reference genome (PAF format).

Developed for genome curation workflows in the [Darwin Tree of Life](https://www.darwintreeoflife.org/) project (GRIT team, Wellcome Sanger Institute).

## Features

- Renames scaffolds (`SUPER_N`) to chromosome names based on best PAF alignment to reference
- Reverse-complements chromosomes to match reference orientation (Pearson correlation method)
- Handles sex chromosomes (W, Z, X, Y, Z1/Z2, etc.), unlocalized contigs (`_unloc_`), and HAP-suffixed scaffolds
- Resolves assignment conflicts (multiple query chromosomes mapping to the same target)
- Non-numeric reference names (`chr_1A`, `chr_7A`, ...): the scaffold with the longest alignment gets the reference name (`SUPER_1A`); other scaffolds on the same target keep their own names, with a warning
- Refuses to write output when two sequences would get the same name (see [Name collisions](#name-collisions))
- `--mapping-table` mode: rename a second haplotype using the mapping produced from the first (no re-alignment needed)
- Optional alignment scatter plots (`--plot-alignments`, requires matplotlib); `--plot-only` draws them from a PAF alone

## Installation

```bash
pip install rename-and-orient
# or with uv:
uv tool install rename-and-orient
```

## Usage

### PAF mode (standard)

```bash
rename-and-orient \
  --fasta hap1.primary.curated.fa \
  --paf hap1_vs_reference.paf \
  --output-dir results/ \
  --output-prefix ilMysSpe1.hap1.1
```

### Mapping-table mode (second haplotype)

```bash
rename-and-orient \
  --fasta hap2.primary.curated.fa \
  --mapping-table results/ilMysSpe1.hap1.1.mapping.tsv \
  --output-dir results_hap2/ \
  --output-prefix ilMysSpe1.hap2.1
```

#### Mapping table format

The table is a TSV; only three columns are read — `query`, `renamed_to` and
`needs_reverse_complement` (`yes`/`no`). Any other columns (as produced by
`<prefix>.mapping.tsv`) are ignored, so a hand-written table can be this short:

```
query	renamed_to	needs_reverse_complement
SUPER_25	SUPER_21	yes
SUPER_23	SUPER_22	yes
SUPER_21	SUPER_23	no
SUPER_22	SUPER_24	no
SUPER_24	SUPER_25	no
```

**Only list the scaffolds you actually want renamed or flipped.** Everything
else in the FASTA (including sex chromosomes and scaffolds outside the
chromosome prefix) keeps its original name and orientation; a warning is
printed for each one. This makes the mode convenient for fixing just a handful
of micro-chromosomes after curation.

Haplotype-tagged names are supported: `SUPER_25_HAP1 -> SUPER_21_HAP1` works,
and the `_HAPn` tag is preserved in the output even for scaffolds that are not
in the table (`SUPER_1_HAP1` stays `SUPER_1_HAP1`, its unlocs become
`SUPER_21_unloc_1_HAP1`).

### Plot-only mode

```bash
rename-and-orient --plot-only --paf hap1_vs_reference.paf --min-coverage 0.1 \
  --output-dir results/ --output-prefix ilMysSpe1_FastGA
```

Writes only `<prefix>.alignments_overview.pdf` (default prefix: the PAF file name) and prints the
mapping summary; `--fasta` is not needed and no FASTA/CSV/TSV is written. Exits 1 when no PDF could
be written (matplotlib missing or nothing to plot).

### Name collisions

If two sequences would end up with the same output name (e.g. a scaffold that keeps
its name `SUPER_9` while another one is renamed to `SUPER_9`, an unmapped `SUPER_1A`
next to a scaffold assigned to `chr_1A`, or two equal `renamed_to` values in a mapping
table), the run stops with exit code 1 and lists each name with the sequences
claiming it; no FASTA or chromosome list is written. In PAF mode `<prefix>.mapping.tsv`
is already written with the proposed names: fix `renamed_to` there and rerun with
`--mapping-table <prefix>.mapping.tsv` on the same FASTA (orientation is taken from the table).

## Options

| Option | Short | Default | Description |
|--------|-------|---------|-------------|
| `--fasta` | `-f` | required** | Input FASTA (gzip supported; a `.gz` input is decompressed once to a temporary file in `$TMPDIR`, removed on exit) |
| `--paf` | `-p` | required* | PAF alignment file |
| `--mapping-table` | `-mt` | required* | Pre-built mapping TSV (mutually exclusive with `--paf`) |
| `--output-dir` | `-d` | `./rename_and_orient` | Output directory |
| `--output-prefix` | `-o` | FASTA stem | Output file prefix |
| `--min-coverage` | `-c` | `0.5` | Minimum alignment coverage to rename (0.0-1.0) |
| `--query-chromosome-prefix` | `-q` | `SUPER_` | Prefix for query scaffolds |
| `--output-chromosome-prefix` | `-x` | `SUPER_` | Prefix for output chromosome names |
| `--reference-chromosome-prefix` | `-r` | auto | Reference chromosome prefix in PAF |
| `--plot-alignments` | `-P` | off | Write `<prefix>.alignments_overview.pdf`: before/after grids of all alignments (requires matplotlib) |
| `--plot-only` | | off | Only write the overview PDF from `--paf`; no `--fasta` needed |
| `--verbose` | | off | Show debug messages on stderr |
| `--quiet` | | off | Show only warnings and errors on stderr (mutually exclusive with `--verbose`) |
| `--log-file` | | none | Also write all messages (debug level, timestamped) to this file |

\* exactly one of `--paf` / `--mapping-table`. \*\* not needed with `--plot-only`.

Progress messages and warnings are logged to stderr; the result tables (mapping summary and final chromosome assignments) are printed to stdout and are not affected by `--quiet`.

## Output files

| File | Description |
|------|-------------|
| `<prefix>.fa` | Renamed and oriented FASTA |
| `<prefix>.chromosome.list.csv` | Chromosome list CSV (`name,suffix,yes/no`) |
| `<prefix>.mapping.tsv` | Mapping summary TSV (PAF mode only) |
| `<prefix>.alignments_overview.pdf` | Two-page PDF: all alignments as aligned / after orientation (if `--plot-alignments`) |

## Development

```bash
git clone https://github.com/zilov/rename-and-orient
cd rename-and-orient
uv sync
uv run pytest tests/
```
