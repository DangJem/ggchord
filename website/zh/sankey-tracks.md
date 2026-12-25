由于 `coord_sankey()` 与 `coord_collinear()`、`coord_spokes()` 共享完全同一套 `(along, across)` 轨带坐标框架，凡是用 **`layout_track()`** 声明的定量轨带都能原封不动地贴合在镜像双列旁。无论是 GC% 组成曲线、离散状态色块带（`Core` / `Island` / `Mobile`），还是直接从 GFF3 区间实时计算的 CDS 覆盖度，轨带都会以**物理毫米（`mm`）**沿着竖排或横排桑基骨架笔直展开。

## 在双列两侧并排挂载 GC% 面积轨带与裁剪色块条带 {#dual-tracks}

下面这张双序列桑基图在 `side = "negative"` 侧挂载连续 **GC% 面积轨带**（`baseline = 50`、`thickness = 5.5 mm`），并在 `side = "positive"` 侧并排铺设紧凑的**分类色块条带**（`Core`、`Island`、`Mobile`）：

{{example:sankey-track-area-tile}}

逐一核对保障双侧轨带清爽零撞车的五项细节：

1. **务必留出充裕的纵向 `layout_sequences(gap = ...)`：** 本例显式将 `gap = 20`（`mm`）。因为 `"GC%"` 迷你轴（`axis_position = "start"`）挂在每条序列 `pos = 1` 顶端，若 `gap` 偏小（如 `10–12 mm`）就会直接触发 **`Tracks on different display rows overlap`**——调高 `gap` 至 `18–22 mm` 或略减轨带 `thickness` 即可立刻解决。
2. **`axis_position` 只接受 `"start"`、`"end"` 或 `"both"`：** `layout_track()` **不接受 `axis_position = "none"`**。如需隐藏离散色块轨带（`class`）的数字刻度，保留 `axis_position = "start"` 再在作用域 Y 标度内收起：`scale_for(scale_y_continuous(limits = c(0, 1), guide = "none"), tracks = "class")`。
3. **用 `bounds = "clip"` 把边界色块齐头裁净：** 在 `geom_track_tile()` 中加上 `bounds = "clip"`，防止靠近 `pos = 1` 与 `pos = L` 的色块溢出标尺端点。
4. **用 `layers = NULL, tracks = "class"` 彻底隔离轨带填充配色：** 确保 `fill` 调色板 `Core`/`Island`/`Mobile` *仅*作用于色块轨带，绝不覆盖流带或 CDS 箭头。
5. **让主刻度主动躲开 `"positive"` 色块带：** 本例为保持代码精简仍保留 `"positive"` 默认刻度位置（落在色块背后）；正式投稿时只需加上 `guide_seq_axis(side = "negative")`（或用 `guide = "none"` 收起重复数字），就能让色块与数字各自清晰分明！

## 在两条真实噬菌体上实时计算 5 kb CDS 覆盖度 {#real-tracks}

你完全不必提前用 `dplyr` 手工分箱统计特征密度——`geom_track_area()` 支持直接传入区间列（`start`、`end`）并启用 **`stat = "coverage"`**。下面为 **MT108731.1**（`64,323 bp`）与 **MT118296.1**（`32,090 bp`）实时绘出 `5 kb` 分箱 CDS 覆盖度曲线：

{{example:sankey-real-multitrack}}

直接把 `genes`（`seq_id`、`start`、`end`）交给 `geom_track_area(..., stat = "coverage", binwidth = 5000)`，`ggchord` 就会在两列镜像骨架上同步算出落在 `[0, 1]` 内的精确碱基覆盖率。设置 `layout_track(id = "gene_cov", side = "negative", thickness = 7, gap = 3)` 可将蓝灰色覆盖度曲线安全留在两列左侧，让亮黄色 `Identity (%)` 同源流带在中央走廊毫无遮挡地舒展滑落。

## 轨带几何与分箱宽度 `binwidth` 选型表 {#track-table}

| 轨带几何 | 映射列 | 关键参数 | 桑基图最佳用途 |
| --- | --- | --- | --- |
| `geom_track_area()` | `pos + y`（或 `start + end`） | `baseline`、`stat = "coverage"`、`binwidth` | GC% 偏移、基因密度、覆盖度曲线 |
| `geom_track_bar()` | `pos + y` | `baseline`、双色 `fill` | 围绕均值的正负偏差 |
| `geom_track_col()` | `pos + y` | `fill`、`limits = c(0, max)` | 测序深度直方图、计数、评分 |
| `geom_track_tile()` | `pos + y`、分类 `fill` | `bounds = "clip"`、`guide = "none"` | 状态色带（`Core`、`Island`、`Mobile`） |

使用 `stat = "coverage"` 时，建议将 `binwidth` 设为**典型序列长度的约 `1/10` 至 `1/30`**（`32–64 kb` 噬菌体取 `5000`、`3 Mb` 细菌染色体取 `100000`），并把 Y 轴范围固定在 `limits = c(0, 1)`，确保不同长度基因组之间具备公平的可比性。

## 避免轨带镜像双份渲染后挤爆外翼 {#track-budget}

记住一条桑基图独有特性：凡未按 `instance_id` 过滤的轨带，在 `coord_sankey()` 上都会**同时渲染两份**（查询列一份、目标列一份）！在 `160 mm` 宽、`column_gap = 52 mm` 的画布上，保持单轨纤细（`thickness = 5–7 mm`、`gap = 2.0–3.0 mm`）才能守住两翼余量。如果某条信号只属于**查询端**（例如查询株自身的测序深度），直接给轨带表加上 `instance_id = paste0("left:", seq_id)`，目标列就能保持清爽留白！

## 轨带碰撞与空白异常排查 {#tracks-troubleshoot}

- **报错 `Tracks on different display rows overlap`：** 调大 `layout_sequences(gap = ...)`（如 `18–22 mm`），或减小 `layout_track()` 中的 `thickness` 与 `gap`。
- **传 `axis_position = "none"` 报错：** 改为 `axis_position = "start"`（或 `"end"`/`"both"`），再用 `scale_for(scale_y_continuous(..., guide = "none"), tracks = "<id>")` 隐藏刻度。
- **色块溢出 `pos = 1` 或 `pos = L` 端点：** 在 `geom_track_tile()` 中添加 `bounds = "clip"`。
- **轨带 `fill` 配色意外改变了流带或基因颜色：** 在 `scale_for()` 内显式加上 **`layers = NULL, tracks = "<id>"`** 彻底隔离。
- **覆盖度曲线贴地全为零：** 确认 `geom_track_area()` 映射了区间列 `start` 与 `end`（而非 `pos`），并检查 `binwidth` 是否匹配基因组尺度。

## 理解 `geom_track_area()` 与 `bar()` 上的 `baseline` 基准线 {#track-baseline}

绘制 GC% 或偏移曲线（含 `baseline = 50`）时，显式设置 **`baseline = 50`** 会把填充面积或柱条锚定在 `50%` 而非 `0%`。这样一来，富 AT 移动元件（`< 50%`，向骨架内侧凹陷）与高 GC 水平转移岛（`> 50%`，向骨架外侧隆起）就会立刻泾渭分明。如果省略 `baseline`，噬菌体在 `42%` 到 `62%` 之间的关键波动只会趴在一堵厚重实心色墙顶端，最值得看的组成断层反被淹没！搭配简短轴标题（`"GC%"`、`breaks = c(40, 60)`），哪怕在紧凑的多序列列上也能一秒读出准确百分比。

## 让主刻度主动避开外挂轨带以消除墨迹打架 {#ticks-vs-tracks}

当你在竖向骨架的 **`side = "negative"`**（左翼）挂载定量轨带时，请把主序列刻度放到相反一侧（`guide_seq_axis(side = "positive")`）；反之若在 **`side = "positive"`** 挂了分类色块条带，就把刻度移到 `negative` 侧。而在像 `sankey-track-area-tile` 这样左右双翼同时挂满 `gc` 与 `class`（`positive` 侧）的紧凑布局里，适当用 `scale_seq_continuous(guide = "none")` 隐藏重复刻度或精简 `breaks`，能让两条轨带从 `pos = 1` 到 `pos = L` 清爽通透、毫无叠字！

## 诚实区分 `geom_track_area()`、`bar()`、`col()` 与 `tile()` {#geom-track-choices}

- **平滑连续信号（`GC%`、`coverage`、保守度评分）：** `geom_track_area()` 以清晰基准线绘出连续轮廓，最适合在 `30–200 kb` 噬菌体上捕捉宏观区段波动。
- **有符号偏差（`GC - 50%`、对数倍数变化）：** `geom_track_bar()` 强调分箱相对 `baseline` 上下跃动的幅度。
- **非负计数（`read depth`、`SNP count per bin`）：** `geom_track_col()` 始终从 0 起步，不会误导读者以为存在负值。
- **离散基因组状态（`Core`、`Island`、`Mobile`、甲基化标签）：** `geom_track_tile()` 搭配 `bounds = "clip"` 与 Y 轴 `guide = "none"`，画出平直利落的色带而无多余数字刻度。

## 在同一侧外翼整齐堆叠两条定量轨带 {#stacking-tracks}

如果想把 **`GC%`** 与 **`CDS coverage`** 同时堆放在外侧左翼（`side = "negative"`），把右翼彻底留空给同源流带，只需连续声明两个共享 `side = "negative"` 的 `layout_track()`（先 `id = "gc"`、后 `id = "gene_cov"`），每条保持纤细（`thickness = 4.5–5.5 mm`、`gap = 2.0–2.5 mm`）。`ggchord` 会自动把第二条轨带稳稳外推到第一条之外且零重叠——只需适当加宽 `ggsave()` 并把 `layout_sequences(gap = 20–24)` 调宽松一点，上下两条序列的轨带小轴就会各自保持充裕留白！

## 定稿前的轨带标度隔离与 `instance_id` 三项核查 {#track-audit}

定稿任意多轨桑基图前，顺手完成三步快检：确认每条轨带的 `id` 与对应 `geom_track_*()` 的 `track = "..."` 完全一致；确认所有含离散 `fill` 映射的轨带都用 `scale_for(..., layers = NULL, tracks = "<id>")` 彻底隔离，防止波及流带或基因箭头；最后再问自己一次“这条信号是否真的需要左右镜像两份？”——如果数据只描述查询株自身的测序深度，加上 `instance_id = paste0("left:", seq_id)` 即可让右侧目标列保持格外清爽！

## 诚实处理缺失分箱与不等长序列上的定量轨带 {#missing-bins}

往镜像桑基图挂载外部 GC% 或测序深度表时，真实数据难免存在**未测序缺口（`N` 区段）或零覆盖缺失**。务必把缺失值诚实保留为 **`NA`**，切忌在 `geom_track_area()` 或 `geom_track_tile()` 前盲目填零：把缺失填成 `0` 会向读者发出 `"zero depth"` 或 `"0% GC"` 的错误信号！并锁死 `limits` 同时在 `scale_for(scale_y_continuous(..., limits = ...), tracks = ...)` 中显式锁死统一上下限，确保 **A** 与 **B** 两条骨架上的相同波峰高度严格代表相同的真实数值。

## 把定量轨带与 `geom_seq_region()`、`geom_site()` 井然有序地组合 {#track-plus-anno}

制作多证据整合图时，建议按“各归其道”原则安排物理车道：先将半透明 `geom_seq_region()` 区段底带铺在骨架背后；把定量 `layout_track()` 轨带安放在 `"negative"` 外翼（把 `"positive"` 侧清爽让给中央同源流带）；最后再把关键 `geom_site()` 位点叠加在最上层（按需加 `instance_id` 过滤）。这样即便在单张 `160 mm` 画布上同时整合三张独立证据表，画面也依然疏密有致、毫不含糊！

## 在紧凑导出画布上检查轨带迷你小轴的可读性 {#track-axis-check}

由于 `axis_position = "start"` 会在每条序列顶端的 `pos = 1` 位置重复画出轨带小轴，务必把轴标题写得简短凝练（例如 `"GC%"`、`"CDS cov"`、`"Depth"`，切勿塞进一整句说明文字）。在横向 `axis = "x"` 横幅图中，只需把这一检查旋转 `90°`：小轴会竖立在每条横向轨带的左端，记得检查 `gap` 是否为相邻两段横向序列之间留足了清爽空隙！

最后检查一遍轨带迷你小轴文字与双列主刻度字号是否和谐匹配：定量轨带永远作为辅助证据服务于中央走廊里的核心同源比较，保持两者的字体大小协调克制，能让整张多组学桑基图显得更加专业统一、主次分明。

多花这十秒钟权衡一下轨带厚度与骨架线宽的对比关系，就能保证每一条定量数据带都在稳稳衬托而非抢夺你最核心的共线性证据。
