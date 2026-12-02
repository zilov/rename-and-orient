# TODO 01: non-numeric reference chromosome names (`chr_1A`, `chr_7A`, ...)

## Problem

Example: lpAveNuda1 (hexaploid oat, reference GCA_051175495 with `chr_1A..7A`, `1C..`, `1D..`),
runs in `/lustre/scratch124/tol/teams/grit/data/pan_pooideae/Avena_nuda/working/jcc_curation/lpAveNuda1/rename_and_orient/`.

`--mapping-table` handles such names since 1.3.0 (names in `renamed_to` are taken as written — keep it).
PAF mode drops them silently: `assignments.py:114-121` sorts targets into "sex" or "numeric", `7A` is
neither and there is no `else`. Exit 0, but `chromosome.list.csv` is empty, `mapping.tsv` says
`renamed_to = SUPER_1`, and RC is never applied.

## Design

1. **Named targets in `resolve_chromosome_assignments`.** A target suffix that is neither numeric nor sex
   → group by suffix string; the winner by `total_alignment_length` gets
   `<output_prefix><target_suffix><hap>`. Numeric logic (reserved / skipped / `max+1`) stays numeric-only
   and untouched. Losers of a named target keep their original name + warning (`max+1` is meaningless
   here: for oat it would give `SUPER_1`). Losers come from a fission vs the reference or a chromosome
   left in two scaffolds.
2. **Fail on duplicate output names, both modes.** Before writing FASTA/CSV, count `new_name` over the
   assignments (`collections.Counter`; unloc names follow their parents, pass-through names are unique
   in the input). On a duplicate raise `ValueError` listing each name and the sequences claiming it;
   write no FASTA/CSV. Catches a kept loser name vs an assigned name (`SUPER_9` keeps its name while
   `SUPER_10 -> SUPER_9`), unmapped `SUPER_1A` vs assigned `1A`, two equal `renamed_to` in a table.
   In PAF mode `mapping.tsv` is already saved before writing (`cli.py:383`) with the proposed names in
   `renamed_to`; the error points to it: fix `renamed_to` and rerun with `--mapping-table` on the same
   FASTA (RC is taken from the table).
3. **Natural sort.** Move `_natural_key` from `plotting.py:121` to `names.py`, use it in
   `sort_assignments_for_output` (`10A` before `1A` today) and replace `natural_sort_key` with it.
4. **Test.** Synthetic FASTA/PAF with targets `chr_1A`/`chr_2A`: rename + RC applied, chromosome list
   filled. One scenario for losers: two queries on one named target → loser keeps its name; add a
   scaffold already holding that name → `ValueError`, `mapping.tsv` written, no `.fa`.
5. README: non-numeric reference names are supported; what happens on a name collision.

Out of scope: references with NCBI accession names (`CM012345.1`) — prefix auto-detect gives `CM`.
