# Maintainer tools

Run commands from the repository root. This directory holds only active documentation, build, cache, and release scripts; historical audit snapshots remain recoverable from Git history.

| Task | Entry point | Notes |
| --- | --- | --- |
| Check documentation sources and bilingual sync | `python3 tools/check-documentation.py --source-only` | Runs `sync-website-languages.py --check`, verifies canonical pages, links, anchors, examples, and Rd coverage. |
| Sync bilingual website sources | `python3 tools/sync-website-languages.py` | Generates `website/zh/*.md` and paired JSON outputs from `website/en/` and `website/content-en/`. |
| Sync public READMEs and check offline tutorials | `python3 tools/sync-tutorials.py` (`--check`) | Keeps `README.md` / `README-Hans.md` in sync with `website/readme-template.md` and verifies vignette digests. |
| Build local website preview | `python3 tools/build-website.py --render-jobs 2` | Writes `.site/` using `site_cache.py`, `render-website.R`, `finalize-website.R`, and `tools/website/*`. Prefer scoped updates over full rebuilds; see [website/README.md](../website/README.md). |
| Verify built site and incremental cache | `python3 tools/site-audit/check-built.py`, `python3 tools/site-audit/verify-incremental.py` | CI verification gates against `.site/` and `tools/site-audit/baseline.json`. |
| Render README / home / vignette figures | `tools/make-readme-plots.R`, `tools/website/render-handbook-art.R`, `tools/prepare-vignette-figures.py` | Regenerates live assets under `man/figures/` and `vignettes/tutorial-assets/`. |
| Local cache & temporary directory | `python3 tools/local_paths.py` (`tools/clean-local-artifacts.py`) | Keeps caches, scratch outputs, and R temp dirs outside the repository checkout; see [LOCAL-STORAGE.md](LOCAL-STORAGE.md). |
| Release & CRAN checks (authorized only) | `tools/validate-release.R`, `tools/check-vignette-resources.py`, `tools/check-spelling.R`, `tools/cran-audit/` | Run only when explicitly authorized for a release or CRAN submission. |

## Optional reader dependencies for website API examples

API reference examples read local MAF, GenBank, UCSC chain, and MUMmer delta inputs. Verify `python3 -c 'import Bio; print(Bio.__version__)'` and `command -v show-coords` in the same shell before building API reference examples. These are optional decoders for file-reader examples, not runtime dependencies for core ggchord plotting.
