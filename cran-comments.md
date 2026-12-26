## Release submission: ggchord 0.49.9002

This is a major update from CRAN 0.28.2 (commit `3197a53e`). Existing GitHub
release tags and assets are unchanged.

## Version and DESCRIPTION

The version jump from CRAN 0.28.2 to 0.49.9002 is intentional and reflects
cumulative architectural refactoring and documentation overhaul across the
package. Intermediate development snapshots were not submitted to CRAN. See
`NEWS.md` for the full list of changes and breaking API updates.

`DESCRIPTION` notes:
- "Synteny" is an intentional scientific term for conserved order and
  relationships of genomic regions, not a spelling mistake.
- The `0.49.9002` numbering is intentional for this submission; we understand
  `R CMD check --as-cran` reports:
  - `Version contains large components (0.49.9002)`
  - `Version jumps in minor (submitted: 0.49.9002, existing: 0.28.2)`
  If CRAN prefers a standard three-component release version (e.g. `0.49.0` or
  `0.50.0`), we are happy to resubmit with an adjusted version number.

## R CMD check results

### Local check

- macOS 27.2 (aarch64-apple-darwin23), R 4.6.0 (2026-04-24),
  `R CMD build --no-manual --resave-data=best` followed by
  `R CMD check --run-donttest --as-cran`:
  - **0 ERRORs | 0 WARNINGs | 2 NOTEs**
  - NOTE 1: `Version contains large components (0.49.9002)` /
    `Version jumps in minor (submitted: 0.49.9002, existing: 0.28.2)`
  - NOTE 2: `Skipping checking HTML validation: 'tidy' doesn't look like recent enough HTML Tidy.` (local macOS system `tidy` is outdated; HTML validation passed on Ubuntu CI below).
  - Examples (including `--run-donttest`), `testthat` tests, vignette
    rebuilding, Rd line widths, and PDF manual checks all passed.

### GitHub Actions (commit `3197a53e`)

Workflow run: https://github.com/DangJem/ggchord/actions/runs/51839091904

- `ubuntu-latest` (R release): `Status: OK` (0 ERRORs | 0 WARNINGs | 0 NOTEs)
- `ubuntu-latest` (R devel): `Status: OK` (0 ERRORs | 0 WARNINGs | 0 NOTEs)
- `macos-15-intel` (R release): `Status: OK` (0 ERRORs | 0 WARNINGs | 0 NOTEs)
- `windows-latest` (R release): `Status: OK` (0 ERRORs | 0 WARNINGs | 0 NOTEs)

## Recent fix included in this revision

- Wrapped one example line exceeding 100 characters in `R/track-grammar.R` and
  `man/geom_track_area.Rd` to eliminate the `checking Rd line widths ... NOTE`
  reported across platforms.

## Downstream dependencies

There are no reverse dependencies to check on CRAN.
