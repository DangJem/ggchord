How do you combine a genome-wide structural variation overview (classifying syntenic blocks, inverted translocations, translocations, and terminal repeats alongside mobile-element insertions and breakpoint ticks) with a magnified local breakpoint panel showing individual gene-arrow orientation flips? This **R1** practice case uses `ggchord_fusion()` and `fusion_magnify_manual()` on three real endogenous virophage assemblies (`BVI_069`, `BVI_008A`, and `E4-10_112`, `gggenomes` MIT; Hackl et al. 2021).

{{figure:practice-sv-rearrangement}}

## Structural rearrangement classification and breakpoint sites {#inputs}

Aligning `E4-10_112` in reverse display orientation (`orientation = c("E4-10_112" = -1)`) restores the collinear viral core across all three `26.8 kb` assemblies while exposing two mobile `6 kb` Ngaro retrotransposon insertions (`BVI_069` `7.9`-`14.3 kb`; `BVI_008A` `11.0`-`17.1 kb`)—with the `BVI_008A` Ngaro element undergoing an inverted translocation into `E4-10_112` (`2.9`-`8.9 kb`) flanked by four exact alignment breakpoints.

{{step:practice-sv-rearrangement:inputs}}

## Multi-scale Fusion magnification from overview to gene breakpoints {#plot}

Panel A pairs `geom_seq_region()` Ngaro highlights, `geom_link_ribbon()` colored by explicit structural event (`Syntenic block`, `Inverted translocation (Ngaro)`, `Translocated block`, `Terminal repeat (TIR)`), and `geom_site(shape = "tick")` breakpoint ticks. Panel B zooms into `BVI_008A` (`7.5`-`22.5 kb`) vs `E4-10_112` (`2.5`-`19.5 kb`) via `layout_sequences(windows = ...)` to reveal individual `ATPase`, `MCP`, `MV12`, and `pri-hel` gene arrows, linked to Panel A by `fusion_magnify_manual()` with shared collected legends.

## Reproduction statement {#reproduction}

- **Reproduction grade**: `R1` (original pairwise alignments, gene annotations, and Ngaro retrotransposon intervals from `gggenomes` `emale` MIT dataset; Hackl et al. 2021 *eLife* 10:e62622).
- **Coordinate domain**: 1-based closed genomic intervals (`domain_type = "cell"`, `26.8 kb` viral assemblies and `15`-`17 kb` windowed zoom).
- **Related guides**: [Six endogenous virophage genomes](practice-virophage-microsynteny.md), [Fusion layouts](fusion.md), and [Collinear layouts](collinear.md).

## Complete code and figure {#complete}

{{example:practice-sv-rearrangement}}
