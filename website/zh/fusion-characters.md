如何把一条 57 kb 病毒基因组上的少数几个碱基清晰展示出来，或在放大催化基序时完整保留多序列比对里的内部缺口？仅凭序列名与起止坐标永远无法凭空变出字母——`ggchord` 绝不会在缺少真实观测时伪造字符。相反，`fusion_magnify_auto(..., level = "residue")` **只读取已注册的源映射观测**：既可以是序列路径图上唯一准备好的骨架残基层（`geom_residue_tile()` / `geom_residue()`），也可以是携带来源元数据的 `coord_grid()` 比对面板。

## 流程一：将整条参考基因组放大到单个碱基 {#register}

随包数据 `genome_comparison_example$sequences` 保存了 `OQ646790.1` 完整的 57,367 bp DNA 字符串。提取目标残基时请保留 `sequence` 列并显式声明 `"DNA"`；打印摘要会自动省略过长的碱基串以保持输出整洁。

{{step:fusion-character-window:source}}

读取自己的 FASTA 文件时，给 `read_fasta_lengths()` 传入 `keep_sequence = TRUE` 与 `alphabet = "DNA"`。接着用 `as_ggchord_residues(reference, "DNA")` 提取 `11,014–11,021` 这八个碱基，并通过 `geom_residue_tile(data = observations, alphabet = "DNA")` 注册到全基因组总览图上。在全基因组尺度下，这八个碱基在标尺上只是一条极细的刻度线，但显式注册后 `fusion_magnify_auto()` 就知道已核验的碱基证据在哪里。

{{step:fusion-character-window:overview}}

定义精确的一基闭区间窗口 `11,014–11,021`（位于 `11,006 bp` 起始的 CDS `WGH15551.1` 前端）：

{{step:fusion-character-window:window}}

搭配单列布局（`ncol = 1`）调用 `fusion_magnify_auto(..., level = "residue")`，系统会在 `10,000 bp` 刻度线右旁定位这段区域，并把八个已注册碱基展开为清晰可读的方格瓦片，从左向右读出 **ATCCAAGG**。传入 `detail = function(plot) plot + guides(x = guide_axis(n.dodge = 2))`，可将相邻坐标刻度错落排成两行，方便每个碱基与自身精确的源位置一一对应。

{{example:fusion-character-window}}

切记字符放大中的 `detail` 编辑回调必须原样保留已注册的源单元格数据框（`identical(view$data, registered)`）。调整坐标轴、图例引导、标题或主题都是安全的；替换数据框或撤掉 `coord_grid()` 则会立即报错。

## 流程二：放大带缺口比对并完整保留缺口列 {#alignment}

当起点是一张多序列比对图（`coord_grid()`）而非未比对参考序列时，内部缺口（`-`）承载着至关重要的列对齐语义。要让 `coord_grid()` 支持源坐标放大，必须通过 `as_ggchord_alignment(..., source_data = src_meta)` 注册真实来源元数据。如果不提供 `source_data`，`as_ggchord_alignment()` 会把行标记为 `source_scope = "fragment"`，而 `fusion_magnify_auto()` 会刻意拒绝把片段局部序号当成已核验基因组坐标来放大。

下例中，`RefA` 在源碱基 `6`（`C`）与 `7`（`A`）之间包含一段双碱基缺失（`--`）。请求放大 `RefA` 的 `4–11` 碱基并设置 `expand = 1` 时，Fusion 会自动派生 `3–12 bp` 窗口，在细节条带中完整保留两列内部缺口，并将非缺口格子的下方刻度精确映射回真实源位置（`3, 4, 6, 7, 8, 10, 12`）——两个 `--` 格子则如实不带任何源位置编号！

{{example:fusion-character-alignment}}

留意 `ggchord_magnify_residue_alignment()` 对两张面板的清晰分工：上方总览展示三行（`RefA`、`RefB`、`RefC`）共有的比对列号（`1..41`），下方特写则改为展示 `RefA` 每个实占格对应的真实 `Source position (bp)`，并在底层数据表中保留 `parent_alignment_row` 溯源列。只要所请求的 `start` 与 `end` 位于同一个连续观察块内，两者之间的所有内部缺口都会被原样保留。

## 物理格宽上限与可读性门槛 {#sizing}

`R/magnify-residue.R` 对自动字符细节视图施加了明确的物理尺寸规则，防止短基序在大画布上膨胀成夸张的大色块：
- **10 mm 上限**：默认字符细节会设置 `ggchord_max_cell_mm = 10`，即便在超大画布上，单个方格瓦片的宽度也不会超过 10 mm。
- **`level = "auto"` 字形容纳检查**：在自动升级为字符视图之前，`ggchord_magnify_residue_fit()` 会按当前字母表的真实字体度量（并预留 15% 安全余量）核对目标面板物理毫米矩形能否完整放下所有字符；若放不下，Fusion 会停留在 Feature 级别并记录 `level_reason = "glyphs_do_not_fit"`。
- **单一字母表规则**：同一张字符细节面板不得混用 `DNA`、`RNA` 与 `AA` 行（提示 `split mixed alphabets across residue views`）。需要同时放大核苷酸与翻译蛋白基序时，请拆分为两张独立面板。

## 构建字符放大前的检查清单 {#checklist}

若 `level = "residue"` 拒绝了输入，请逐项核对以下四条前提：
1. 序列路径总览图上**恰有唯一**准备好的骨架残基层（`geom_residue()` 或 `geom_residue_tile()`），或者总览图本身就是已注册的 `coord_grid()` 图。
2. 对于 `coord_grid()` 总览图，目标行必须携带 `source_data` 来源证明（`source_scope = "source"`，而非 `"fragment"`）。
3. 请求范围 `[start, end]`（含外扩边距）内的每个碱基都必须在已注册观测中完整存在且无重复。
4. 使用 `level = "residue"` 时不要同时传入显式 `detail_coord`，因为字符特写固定使用 `coord_grid()` 渲染。


## 总览与细节字符格宽的自动协调比例 {#auto-ratio}

当总览图与派生细节图都是采用默认 `coord_grid()` 参数的字符图（`inherits(view, "ggchord_grid_plot")`，未手工锁定 `ratio`、`xlim`、`ylim` 或 `panel.widths`）时，`ggchord_build_fusion_core()` 会**先**测量细节面板，算出细节单元格的物理毫米宽度（`abs(panel_mm[1] / diff(x_range))`），再把总览图的格宽上限锁定为细节格宽的 **75%**（`limit <- min(widths) * 0.75`）。这项巧妙约束避免了一个反直觉的尴尬场景：当上方总览只有短短十几列且占满整行宽度时，如果不加限制，总览里的字母反而会画得比下方放大细节还要大！只要显式设置了 `coord_grid()` 比例、自定义字号或 `panel.widths`，人工排版设定就会立即接管并覆盖这项自动上限。

## 负链行与反向显示方向的处理语义 {#strand-reversal}

显示翻转绝不会篡改真实观测字母。当某个参考窗口以反向显示（`layout_sequences()` 中 `orientation = -1`）时，`ggchord_magnify_residue_reference()` 会按 `pos` 降序把观测排列到从左到右的展示列中，同时原样保留 `letter` 字符并记录 `strand = "-"`。同样，对于通过 `source_data$strand = "-"` 创建的源坐标 `coord_grid()` 比对，`as_ggchord_alignment()` 会按负链反向互补规则核验 DNA/RNA 碱基，并在 `cells` 中直接写入递减的 `pos` 坐标，使放大后的每一处刻度依然精确指向真实基因组位置。

## `level = "residue"` 常见报错与精确修复 {#residue-errors}

| 报错信息 | `R/magnify-residue.R` 中的具体原因 | 精确修复方式 |
| --- | --- | --- |
| `need_one_prepared_residue_layer` | 总览图上没有或存在两个及以上骨架残基层（`geom_residue()` / `geom_residue_tile()`） | 仅保留唯一一个携带真实数据框（非未执行回调）的残基层 |
| `incomplete_residue_window` | 注册图层中缺少 `[start, end]` 范围内的部分碱基，或存在重复位置 | 在传入 `geom_residue_tile()` 前用 `as_ggchord_residues()` 补齐完整连续区间 |
| `residue interval must match one source-backed character row` | 如果 `coord_grid()` 来自未传 `source_data` 的纯字符串，`source_scope` 为 `"fragment"` | 在 `as_ggchord_alignment()` 中补充 `source_data = data.frame(row_id, seq_id, start, strand, source_length)` |
| `detail_coord applies to Feature detail` | 在 `level = "residue"` 下同时传入了 `detail_coord` | 移除 `detail_coord`；字符放大固定使用 `coord_grid()` 渲染 |
| `split mixed alphabets across residue views` | 同一个细节视图中混入了 `"DNA"`、`"RNA"` 或 `"AA"` | 将核酸与氨基酸特写拆分为各自独立的 Fusion 面板 |

只要需要在下游脚本或图注审核中核对最终导出的每个字符坐标、`source_pos` 与缺口标记，直接读取 `export_ggchord_layout(comp, stages = "geometry")$geometry$residue_cells` 即可。


## 字符级特写图形的可读性实战准则 {#readability}

字符级放大是单位像素信息密度最高的视图类型，因此细微的排版取舍就决定了成图是清爽耐读的期刊条带还是挤成一团的条形码：
- **控制特写长度（建议约 `8–60` 列）**：在标准的 `180 mm` 双栏期刊页面上，`60` 列能让每个格子分到约 `2.5–3 mm` 宽度，足够舒展容纳大写等宽字母；若强行塞进 `120` 列，字母就会缩到低于印刷可读下限。
- **错落排布密集刻度**：需要逐碱基标注时，使用 `guides(x = guide_axis(n.dodge = 2))` 将相邻编号排成两行；对于较长的 `40–60 bp` 编码片段，则可在 `scale_seq_discrete()` 上仅保留稀疏关键刻度（如 `start`、每 `10 bp` 与 `end` 处）。
- **在图注中写明刻度语义**：明确告诉读者横轴下方数字究竟代表**比对列号**还是**真实源坐标（`bp` / `aa`）**，并指出内部缺口（`-`）按科学事实不对应任何源位置。

遵守这三条习惯，读者就能从 50 kb 全基因组弧段一路顺畅下钻到精确的催化三联体或起始密码子（`ATG`），全程不会有一瞬间迷失位置坐标。在六面板旗舰研究（`case-fusion`）中，面板 **F** 正是运用这套完全一致的契约，在面板 **E** 基因簇背景正下方清晰呈现了 CDS `WGH15551.1` 的前 60 个核苷酸（`11,006–11,065 bp`）。


同时记得把原始 FASTA 或多序列比对文件与绘图脚本一并归档：由于 `ggchord` 绝不会仅凭起止坐标凭空推演缺失的碱基或氨基酸字母，日后复现字符级特写视图时必须依赖完全一致的原始已核验序列字符串。
