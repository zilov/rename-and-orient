# CLAUDE.md

CLI `rename-and-orient` for Darwin Tree of Life / GRIT genome curation: takes a curated FASTA and a
PAF alignment to a reference, renames `SUPER_N` scaffolds after the reference chromosomes they match
and reverse-complements the ones lying the wrong way. Used on the Sanger farm by curators and called
from the `grit` pipeline (`../grit`, `rename_and_orient.py` step, via `shutil.which`, pins
`rename-and-orient[plots]`) — CLI flags and output formats are a contract with grit.

## Commands

```bash
uv run --extra plots pytest          # what CI runs
uv run ruff check src tests
UV_CACHE_DIR=$TMPDIR/uv uv run --extra plots pytest -q  # in the Claude sandbox (uv cache is read-only)
```

No runtime dependencies (stdlib only); `matplotlib` is the optional `plots` extra and is imported lazily.

## Flow

Two modes, both end in `cli._write_and_validate` (`assignments.check_unique_names`, then FASTA +
chromosome list + genome-length check):

- **PAF mode:** `paf.load_paf` (parse, detect reference prefix, filter) →
  `alignment.build_chromosome_mappings` (best target by merged aligned length, orientation by
  `orientation.needs_reverse_complement_by_correlation`) → `assignments.resolve_chromosome_assignments`
  (conflicts, sex chromosomes, reserved numbers) → `report.save_mapping_tsv` (written before the FASTA).
- **`--mapping-table` mode:** `mapping_table.load_mapping_table_assignments` reads `query`,
  `renamed_to`, `needs_reverse_complement` from a TSV (the PAF-mode `mapping.tsv` or a curator's
  hand-written one). Names in `renamed_to` are taken as written; only listed scaffolds change.

`--plot-only` (for grit's fastga step) stops after `build_chromosome_mappings`: no FASTA is read,
only `plotting.plot_alignments_overview` writes the PDF (`cli._plot_only`).

Two models, easy to confuse (`models.py`): `ChromosomeMapping` is the raw alignment result,
`FinalChromosomeAssignment` is the naming decision used for writing. `new_suffix` always holds the bare
suffix (no prefix, no `_HAPn`); the `_HAPn` tag lives only in `new_name`.

## Naming rules (`names.py`)

- Query chromosomes: names starting with `--query-chromosome-prefix` (default `SUPER_`); everything else
  (`SCAFFOLD_*`) passes through unchanged, in input order, after the chromosomes.
- Unlocs `SUPER_N_unloc_M` follow their parent's new name and are never RC'd on their own.
- `_HAPn` tag (from pretext-to-asm) trails everything, including the unloc number:
  `SUPER_1_unloc_2_HAP1`. Use `strip_hap_suffix` / `_HAP_SUFFIX_RE`, don't re-parse.
- Sex chromosomes: suffix starting with W/X/Y/Z/B, optionally followed by digits (`Z1`, `B2`).
- Reference names are not always numeric (`chr_1A` in polyploid grasses) — don't add `int(suffix)`
  without an `isdigit()` guard. See `TODO/done/01_non_numeric_reference_names.md`.

## Conventions

- Logging via `logging` to stderr; result tables are `print`ed to stdout. The library never configures
  logging. `main()` turns any `ValueError` into a one-line error with exit 1 — raise `ValueError` with a
  message a curator can act on instead of adding custom exceptions.
- FASTA is indexed (`fasta.FastaIndex`), never loaded whole: genomes are several GB. Read records one at a
  time; name-only functions take any collection of names.
- Ruff: line length 100, Google docstrings (not required in tests).

## Planning / design docs

Design docs for non-trivial changes live in `TODO/<number>_<slug>.md` (next number = highest
existing + 1), with `## Problem` / `## Design` sections. Small one-off fixes go in `TODO/tiny.md`
(closed ones move to `TODO/done/tiny_done.md`). Move a file to `TODO/done/` once implemented.

Before every commit: add a `CHANGELOG.md` entry under `[Unreleased]` and a test for the change,
and make sure the task is written down in `TODO/`. When a change makes this file outdated (new
module, helper or convention), update it in the same change.

## Release

Version lives only in `pyproject.toml`. Every push to `main` runs tests (`release.yml`); if the version
has no GitHub release yet, it creates one with that version's `CHANGELOG.md` section as notes (the
section `## [X.Y.Z]` must exist) and publishes to PyPI via trusted publishing. PRs run tests (`ci.yml`).
To release: bump the version, rename `[Unreleased]` to `[X.Y.Z] - <date>`, merge to `main`.
