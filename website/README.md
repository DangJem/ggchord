# Maintaining the ggchord documentation

The website documents the public API in this checkout. Check the package version and documentation channel when comparing a local build with the deployed site. [Package metadata](../DESCRIPTION) · [Documentation channel](version.json)

## Update an article or a navigation label

Edit article prose in `website/en/`. Edit English titles, navigation labels, captions and other structured text in `website/content-en/`. A localizable field looks like `{"en": "Get started"}`. The content policy lists the English source, the saved Han translation in `website/translations/zh/` and the generated output for each item. The renderer reads Han Markdown from `website/zh/` and uses the paired JSON for structured text. [Content policy](content-policy.json)

After changing the English, prepare translation drafts from the repository root.

```sh
python3 tools/sync-website-languages.py --prepare
```

Review each `needs_review` entry against the current English. The draft records the English text and its SHA-256 digest. Update the Han text, set its status to `reviewed`, then generate and verify the outputs.

```sh
python3 tools/sync-website-languages.py
python3 tools/sync-website-languages.py --check
```

The check reports missing translations, stale reviews and direct edits to generated outputs. Both editions share code, directives, figure identifiers, navigation identifiers, link destinations and explicit section anchors. Match heading levels and table columns when translating.

Write the few rows a reader needs directly into each drawing example, using the columns that the layer accepts. State the units and identify teaching values. Keep a file read or calculation when it is the lesson. For excerpts from real records, link the source and preserve its coordinates, strands and characters. Link the complete case for its full selection and publication styling.

Write R comments in English. Add each comment and its reviewed Han translation to `website/r-comments-zh.json`. The renderer substitutes comments only. To explain a stage of a complete case, put a `# @section inputs` line in its script and insert `{{snippet:case-chord:inputs}}` in the article. Finish with `{{example:case-chord}}` to show the full runnable code and its output.

The thirteen plasmid-map examples share plotting layers in `website/examples/plasmid/`. Include the layers used by a reference with `source("plasmid/features.R")` and the corresponding calls for cuts, primers or exterior labels. Both the website renderer and the copyable example expand those calls into the same complete R code.

## Import complete reviewed drafts

For an existing article, use the English source path from the policy and the path to the reviewed Han Markdown. To add several pages, place the reviewed Han drafts in one directory with the same filenames as their English sources. The directory command validates every supplied pair before registering new pages and writing their outputs.

```sh
python3 tools/sync-website-languages.py --reviewed-page en/installation.md /tmp/installation-reviewed.md
python3 tools/sync-website-languages.py --reviewed-directory /tmp/reviewed-han
```

For structured content, edit the English JSON first. The reviewed draft must have the same structure, English strings and shared metadata, with both `en` and `zh` in each localized field. Register new structured files in the content policy before importing them. Run the following command to record a reviewed homepage draft.

```sh
python3 tools/sync-website-languages.py --reviewed-content home.json /tmp/home-reviewed.json
```

Article links point to actual repository files, such as a sibling `.md` page, a help topic in `../../man/` or an image in `../../man/figures/`. The renderer converts these links to website URLs. When retiring an article, remove its policy entry, source, translation and generated file together. Update incoming links and record destinations for its old URL and section anchors.

## Update the API reference

The API reference documents the public inventory and categories for the package source in this checkout. Edit English page prose in `website/reference-manual/en.json`, then review the corresponding Han text in `website/reference-manual/zh.json`. Record the SHA-256 of the reviewed English source in the Han file. The shared `structure.json` holds the invocation, parameter and role keys, examples and cross-links. Both language editions expose the same code and anchors. Native facet pages link to the upstream ggplot2 documentation.

Give each multi-function family one article with shared usage and argument sections. Explain when to choose each function. In `structure.json`, `featured_examples` selects the examples shown first. Other member scripts remain directly linkable in the same example section. Declare shared data blocks in setup order in `example_fixtures` and any additional package imports in `example_packages`. The page shows each result directly after the code that produced it. Readers can copy the complete example, including its input data.

Run these commands to check and build the API reference independently.

```sh
python3 tools/check-documentation.py --reference-only
python3 tools/build-website.py --reference-only
```

The local entry is `.site/en/reference/index.html`, with the matching Han entry under `.site/zh/reference/`. The API reference uses the same pkgdown template, navigation and appearance controls as the handbook. The builder runs the displayed examples and places the same plots and console output in both language editions. The example runner uses downlit, ragg, png and the optional reader dependencies rtracklayer, VariantAnnotation, Biopython and MUMmer’s `show-coords`. Set `GGCHORD_PYTHON` or `GGCHORD_SHOW_COORDS` if those tools are installed outside the default search path.

## Update function help, package READMEs or offline tutorials

- **Native R help.** Edit the English roxygen source and regenerate its Rd. Review the corresponding API reference topic when the public contract changes.
- **Package READMEs.** Both editions share layout and code in `website/readme-template.md`. Edit `website/content-en/readme-text.json`, review the Han translation and regenerate the paired JSON. Run `python3 tools/sync-tutorials.py` to update the two READMEs, then run it with `--check` to verify them.
- **Offline tutorials.** Edit `vignettes/ggchord_vignette.Rmd` and update the Han edition in `vignettes/ggchord_guide_hans.Rmd`. After review, record the SHA-256 of the English file in the Han header. The README sync command also checks the tutorial digest, R chunks, section anchors and local asset references.
- **Offline figures.** Run `python3 tools/prepare-vignette-figures.py` to prepare the images embedded in the standalone tutorial HTML distributed by CRAN. This maintenance step uses Pillow. During release checks, `tools/check-vignette-resources.py` verifies the local resources referenced by the tutorial HTML in the source archive.

## Build and inspect the local site

Design the website for desktop computers. On article and reference pages, the chapter list and the outline sit together on the left. Keep tables and code within the article and allow wide values to scroll inside their own block. Use source, build and static HTML checks for website validation. Check the generated navigation, stylesheets, fragment links and example inputs from the build output.

### Build the affected parts during routine maintenance

Start with `python3 tools/check-documentation.py --source-only` from the repository root. It includes the bilingual source and translation check. Scope the local build to the changed inputs and the outputs that depend on them. **Avoid full-site rebuilds whenever possible:** a full build still replays many R examples and pkgdown HTML batches, so limit rebuilds to affected pages, figures, or static assets unless shared runtime changes require a full pass.

- **Prose or captions.** Regenerate the affected English and Han pages and their search records. Reuse verified figures and example outputs when their code, data and rendering dependencies are unchanged.
- **Example code or data.** Replay only the affected examples and regenerate the pages that display their results, including any related figures, downloads and search records. To render selected handbook examples, pass their IDs after the output directory to [`tools/website/draw-handbook.R`](../tools/website/draw-handbook.R).
- **Styles or static assets.** Copy updated assets (such as `site.css` or `site.js`) and refresh asset-version tags with `tools/finalize-website.R --refresh-existing` rather than rerendering articles or replaying examples.
- **New, removed, moved or renamed pages.** Update affected pages, shared navigation, chapter numbers, search records, incoming links and redirects. Refresh shared navigation wherever it is embedded. This can change HTML across the site while still reusing unrelated example outputs.

For page-level rendering, pass a prepared bilingual page payload with `--payload` to [`tools/render-website.R`](../tools/render-website.R) and [`tools/finalize-website.R`](../tools/finalize-website.R). Render into a staging directory and give the finalizer the verified local baseline with `--navigation-site`. Verify the affected HTML, navigation, search, redirects and example assets before updating the local preview at `.site/`. If verification fails, retain the last verified preview.

### Run a full build when the scope calls for it

Use a full build when changes to shared tooling, the package runtime or dependencies have effects that cannot be verified within a smaller scope, or when full-site verification is requested. The full build renders both languages, replays the handbook and API examples, and checks the output before updating the local preview. These commands run from the repository root. Website deployment and package release follow their separate authorization rules.

The core build requires Python 3.9 or newer, R, Pandoc, the package dependencies and the dependencies of the examples. The site uses `pkgdown`, Bootstrap 5, `pkgload`, `rmarkdown` and `jsonlite`.

```sh
python3 tools/build-website.py --render-jobs 2 --render-batch-size 12
python3 tools/site_cache.py --verify-and-publish
python3 tools/check-documentation.py
```

Follow four rules to avoid redundant full rebuilds:

- **Single build when deploying:** During development and before merging, run only source checks (`check-documentation.py --source-only`, `sync-tutorials.py --check`) and targeted example verification. Commit, merge, and `git push origin main` first, then run `python3 tools/build-website.py --publication --render-jobs 2 --render-batch-size 12` once instead of building twice (before and after pushing).
- **Promote the cache immediately after a passing build:** `build-website.py` stages rendered intermediates under `pending-website/` inside the local cache, and the next build clears `pending-website/` at startup. Always run `python3 tools/site_cache.py --verify-and-publish` right after a passing build so subsequent incremental or `--publication` builds reuse verified entries.
- **Set optional decoders before starting:** Export `GGCHORD_PYTHON` (with Biopython) and `GGCHORD_SHOW_COORDS` (`show-coords`), or put `~/Library/Caches/ggchord/decoders/venv/bin` and `~/Library/Caches/ggchord/decoders/mummer-env/bin` on `PATH`, before launching a full build so reader examples do not fail late in the run.
- **Do not edit tracked files during a build:** `build-website.py` verifies `assert_render_source_snapshot()` across `R/`, `website/`, and root `*.md` files; modifying any tracked file mid-build aborts finalization.

To serve `.site/` for local reading, run `python3 -m http.server 8765 --directory .site --bind 127.0.0.1` and visit `http://127.0.0.1:8765/`. Maintainers verify the generated files and links statically.

Build staging, reusable render intermediates, diagnostics and temporary worker files use the [local development cache](../tools/LOCAL-STORAGE.md#external-cache). On macOS it defaults to `~/Library/Caches/ggchord/`. Run `python3 tools/local_paths.py` to display the cache location. An absolute `GGCHORD_CACHE_DIR` can select another local directory outside the checkout. Keep that setting consistent when building and running `tools/site_cache.py --verify-and-publish`.

Both editions use the same images for the homepage previews. The case scripts under `website/examples/` supply the linked full figures, and homepage previews are regenerated with `Rscript tools/website/render-handbook-art.R`. For changes to a figure in the website, package README or offline tutorial, keep a record of the input data, filtering rules, plotting code and image source. [Artwork, third-party assets and licenses](ASSET-SOURCES.md)

## CI and deployment

Pushes and pull requests that affect documentation inputs run source checks. A manual GitHub Actions run can produce a preview artifact. Deployment requires explicit authorization. The `--publication` flag controls the build label. The build reads historical page addresses from `website/historical-pages.json`. The [archived site](https://github.com/DangJem/ggchord/tree/5b35ebab8c590ec47effdf7a8e5c55ac62a9bce0/docs) contains the original pages and their bundled third-party notices. To extract a local copy, run `git archive --format=zip --output=/tmp/ggchord-historical-site.zip 5b35ebab docs`. GitHub Releases records package releases and GitHub Actions records website deployments.

## Anti-redundancy rules for `website/`

- **Internal docs stay English-only and unlocked**: Keep `website/README.md` English-only and never register internal maintainer docs in `website/content-policy.json`. Only public user-facing pages and structured site content follow the English-source to reviewed-Han workflow.
- **Retired pages keep redirects only**: When retiring a page slug, remove its `website/en/<slug>.md`, `website/zh/<slug>.md`, `website/translations/zh/<slug>.json`, and `content-policy.json` entry in the same commit. Keep only its redirect mapping in `page-migrations.json` (and `pages.json` alias entry if needed for redirect generation).
- **Judge liveness by renderers, not manifests**: Do not keep dead JSONs, CSVs, or static images under `website/` or `man/figures/` simply because a manifest or validator references them. Delete unused assets and remove their manifest entries together.
- **Keep vignette assets minimal**: Run `python3 tools/prepare-vignette-figures.py` after editing vignettes so `vignettes/tutorial-assets/` contains only images actually referenced by `vignettes/*.Rmd`.
