# 本地生成物与空间维护

包运行使用源码与随包数据。旧安装副本、检查目录、网站预览和临时工具依赖不应
长期堆在 checkout；`.Rbuildignore` 已将这些开发目录排除出发布包。

```sh
# 只盘点，不删除
python3 tools/clean-local-artifacts.py

# 明确清理已核实的忽略生成物
python3 tools/clean-local-artifacts.py --clean
```

工具仅处理本地 `.site`、带检查日志的根级 `*.Rcheck`、旧 OCR 临时依赖，以及
`.codex-tmp/release-v*` / `cran-v*` 中已知的构建、安装、下载和设备输出子目录。
目标必须被 Git 忽略、没有跟踪文件且不是符号链接。清理前后核对所有原跟踪文件
内容与 Git refs；保留精简检查日志和网站来源快照到 `.codex-tmp/cleanup-records`。
恢复本地网站预览需显式重建 `.site`，清理不会部署或删除远端网站。

以下内容保留：`R/`、`data/`、原始 `examples/`、`man/` 及正式引用图像、冻结
`docs/`、设计文档、审计脚本与既有验证材料、个人备份和 Git 分支/标签/历史。
工具不清理整个 `.codex-tmp`，不执行 `git clean`、历史重写或自动垃圾回收。

日常诊断图、失败候选和大布局缓存应输出到系统临时目录或 `.codex-tmp`；需要
保留证据时，优先记录精简指标、来源和生成命令，只提交必要最终图。相同图像
按校验和复用已有文件。文档图仍在原位更新，避免为每次重跑另存整套图片。
旧发布日志、输入和来源记录不应为节省少量空间而一并清空。

本次实际清理与校验见
[v0.27.0-storage-cleanup-results.json](long-term-audit/v0.27.0-storage-cleanup-results.json)。
该记录是清理事实，不是包级发布认证。

## 2026-11-18 的目录与忽略规则审计

盘点基线为本地 `v0.50.0` 的 `c08cf2af`。用 `git ls-files` 分开统计索引、已忽略和其余未跟踪文件，再按工作区文件逻辑字节数汇总。索引有 **2,315 个文件、131.2 MiB**。项目与本地规则已忽略 **3,533 个文件、202.1 MiB**。当时普通未跟踪文件为零，已跟踪且命中现行忽略规则的文件也为零。以下容量以 1 MiB = 1,048,576 字节计算。

| 路径 | 当前状态 | 建议 |
| --- | --- | --- |
| `.site/`、`.codex-tmp/`、`ggchord.Rcheck/` | 已忽略，分别为 115.0、34.0、16.0 MiB | 临时绘图、构建及检查结果继续写到既有临时位置。只读清理工具此次实际列出 `.site/` 和 `ggchord.Rcheck/`，两者文件系统分配合计 134.84 MiB。 |
| `AGENTS.md`、`design-roadmap/` | 由本 checkout 的 `.git/info/exclude` 排除。路线图目录 213 个文件、22.2 MiB | 作为当前工作区的开发规则和设计资料保留。共享版的 v0.50.0 实施记录在 `tools/long-term-audit/`。 |
| `tools/long-term-audit/`、`tools/teaching-audit/` | 已跟踪，分别为 535 个文件、75.7 MiB 和 62 个文件、8.3 MiB | 保留归档基线、配方、指标及被引用的图。新一轮试画和中间快照进入临时目录，选定证据后再提交。 |
| `man/`、`data/`、`data-raw/`、`examples/` | 帮助、文档图、随包数据、重建配方和原始示例均有跟踪文件。特定本地目录或第三方比较文件已有单独规则 | 按路径保留可追溯的输入和输出。按 PNG、CSV、JSON、RDS 或日志后缀统一忽略，会掩盖这些目录里应当提交的新文件。 |
| `docs/`、`website/` | 已跟踪，分别为 278 个文件、6.8 MiB 和 487 个文件、6.0 MiB。前者是冻结归档，后者含正文源、翻译及配套资源 | 按当前网站暂停决定保留，后续网站重构时统一审定生成物的归属。 |

**建议下次调整的规则，按优先级排列。** 已用 `git check-ignore -v --no-index` 校验现状。本次审计保留了现行规则与索引。

1. **补齐 R 会话文件。** 将限定根目录和个别子目录的规则统一为按文件名匹配的 `.Rhistory`、`Rplots.pdf`，再加 `.RData`、`.Ruserdata` 和根目录本机配置 `/.Renviron`。当前 `examples/.Rhistory`、`examples/Rplots.pdf` 及后三种根级文件都未命中。这些是规则探针，此次未发现这五个路径有待提交文件。
2. **收窄通配范围。** 根规则 `.*/` 会连 `.devcontainer/devcontainer.json` 一起隐藏。可明确列出 `/.codex-tmp/`、`/.cache/`、`/.site/`、`.Rproj.user/` 和实际使用的编辑器缓存目录。`vignettes/.gitignore` 的 `*.R` 也会隐藏新的教学辅助脚本。可只列两个教程生成的根级 `/ggchord_vignette.R`、`/ggchord_guide_hans.R` 及对应 HTML，让 `tutorial-assets/` 下的新源码正常可见。[根规则](../.gitignore) · [教程规则](../vignettes/.gitignore)
3. **归档体积优先按内容核对。** 以 `HEAD` 的 Git blob ID 和文件大小比较，`tools/long-term-audit/` 内有 25 组内容完全相同的文件，多出的路径合计占工作区逻辑大小 11.55 MiB。Git 已复用这些相同 blob。若以后归并，应先核对历史报告、脚本和文档对各路径的引用，再决定用哪一处作为来源。[现有渲染报告及证据引用](long-term-audit/v0.50.0-render.md)

**Git 对象库另计。** `du -sh .git` 约为 319 MiB。`git count-objects -vH` 报告三项配套文件不完整，合计 19.63 MiB。一组 `.pack`、`.rev` 缺对应 `.idx`，另一个 `.rev` 缺对应的 `.idx` 和 `.pack`。`git fsck --connectivity-only --no-dangling` 通过。这些文件属于本地对象库，忽略规则只作用于工作区路径。本次只读盘点保留了文件和历史。

## 2026-12-04 工作目录与示例脚本

以本地版本分支的 `c3dbc801` 为盘点基线。使用 Git 索引区分仓库文件和机器生成物，检查脚本正文、动态拼接路径、维护模板及调用方。下表中的缓存是本机当时的磁盘用量，随构建变化。

| 位置 | 盘点发现 | 处理意见 |
| --- | --- | --- |
| `.cache/build-site-*/` | 本轮构建前已有 22 个暂存目录，合计约 585 MiB。成功构建通常会移走成品并清除暂存目录，失败或中断时会保留现场。 | 这是最有收益的清理项。核实没有运行中的构建，再按时间逐批清除不再排错的目录。保留正在查看的 `.site/`。 |
| `ggchord.Rcheck/`、`doc/`、`Rplots.pdf` | 旧本地包检查目录约 17 MiB，其余是中间文件或默认图形设备输出。 | 需要保留的旧检查日志另存后可清理。清理不需要重新跑包级检查。 |
| `.codex-tmp/`、`.Rhistory` | 前者约 50 MiB，包含工作记录和局部产物。后者是本地 R 会话历史。 | 只能按子目录用途和保留需要选择；不宜与网站缓存一起清空。 |
| `docs/`、`.site/`、`website/` | 分别是 278 个已跟踪的历史网站文件、当前本地成品和当前维护源码。 | 日常修改落在 `website/`；冻结归档保留原样。本地预览可重新生成。 |
| `website/en/`、`translations/zh/`、`zh/`、顶层双语 JSON | 原文、带源摘要的审定翻译、生成译文和渲染器读取的双语结构。116 个登记条目包含 52 个现行入口及 64 个旧网址。 | 三种语言资料分别承担维护、审定和构建校验。旧页的正文、书签及映射要逐项对照重定向后才适合退出维护清单。 |
| `R/`、`man/`、`data/`、`data-raw/`、`inst/` | 分属实现、原生帮助与文档图、随包数据、数据重建流程和安装资源。根目录 `examples/` 已被 `.Rbuildignore` 排除。 | 保持 R 包约定。不要把安装后需要的输入迁到根目录 `examples/`，也不要按扩展名批量删除文件。 |
| `tools/`、`design-roadmap/` | 前者包含 1,016 个已跟踪文件，约 92 MiB，覆盖网站构建、验证与历史审计。后者由本机排除规则保护，是项目协作用的版本设计资料。 | 新的长期证据以文字、索引、指标为主。历史证据按版本和调用关系整理，不能仅以“未参与运行”判定过时。 |

### 根目录 examples/ 的 22 个 R 文件

仓库跟踪了此目录内 99 个文件，其中 21 个 R 文件在根层，另有 1 个在 `gff3/`。当前网站构建从 `website/examples/` 读取手册代码，API 的代码另从 `website/reference-manual/structure.json` 展开。读者在网站上复制示例之后，网站仍需要这些源来生成与核对结果。

当前保留全部 22 个脚本和原始输入。下表逐项列出将来迁移时的去向和撤去根目录文件的条件。表中的“README 出图”指 `examples/make_readme_plots.R`，“性能测量”指 `tools/profile-showcase-render.R`。两者都会根据图形名称拼出 `examples/flagship-<名称>.R`。在基线提交，四个多序列旗舰脚本及 Fusion 脚本与各自的网站配方逐字节相同；12 月 4 日的网站改写已改变这些配方的代码，因此归并前需要比较实际成图。Dotplot 已直接读取网站配方。历史教学执行记录中的 `source_sha256` 是当时的输入指纹，不能据此推断该脚本今天仍被执行。[README 出图入口](../examples/make_readme_plots.R) · [性能测量入口](profile-showcase-render.R) · [历史教学执行记录](teaching-audit/lesson-execution.json)

| 文件（相对 `examples/`） | 当前用途或历史使用者 | 拟迁去向与撤去根目录文件的条件 |
| --- | --- | --- |
| `flagship-chord.R` | README 出图和性能测量按 `chord` 读取，README 生成 `showcasechord.png`。 | 统一读取 `website/examples/case-chord.R`。切换两处调用，按登记尺寸核对弦图、CDS 名称与既有 README 图，再撤副本。 |
| `flagship-collinear.R` | 两个入口均按 `collinear` 读取，README 生成 `showcasecollinear.png`。 | 统一读取 `website/examples/case-collinear.R`。确认跨行连接、标签及导出比例保持后撤副本。 |
| `flagship-radial.R` | 两个入口均按 `radial` 读取，README 生成 `flagradial.png`。 | 统一读取 `website/examples/case-radial.R`。核对辐条方向、外侧连接与标签，再撤副本。 |
| `flagship-sankey.R` | 两个入口均按 `sankey` 读取，README 生成 `flagsankey.png`。 | 统一读取 `website/examples/case-sankey.R`。两列序列、标签和连接在登记画布上的结果一致后撤副本。 |
| `flagship-fusion.R` | 两个入口均按 `fusion` 读取，README 生成 `flagfusion.png`，性能测量在最终设备绘制组合图。 | 统一读取 `website/examples/case-fusion.R`。核对各面板、跨面板连接与总图例，同时确认测量入口仍取得组合对象，再撤副本。 |
| `flagship-circular.R` | 载入包内质粒配方并提供 `draw_reference_map()`。README 与图谱直接载入它。性能测量的 `puc19` 和 `circular` 分别取普通 pUC19 与密集记录；2026-11-29 的质粒对照脚本也直接载入它。 | 保留 `inst/examples/plasmid-map.R` 为绘图源，把记录拆表交给 `tools/` 的出图入口。四类调用改好后，分别核对普通 pUC19 和 README 密集 pETDuet-1 的 139 条酶记录，历史对照仍可按固定提交复现，再撤包装脚本。 |
| `make_readme_plots.R` | 英汉 README、共用模板和网站图源清单所列的重绘入口，负责六种比较图和一张独立的密集质粒图。 | 迁至 `tools/make-readme-plots.R`。先更新 `website/readme-template.md`、双语 README、图源清单及配方调用，核对七个既有输出文件后撤旧路径。保留历史图源记录对应的提交。 |
| `plasmid-catalogue.R` | 从 13 份普通质粒记录建立具名图集，把 pTRIPZ 的 tet operator 标签放在圈外；2026-11-29 的质粒报告及其源摘要登记此文件。 | 将整册出图入口移到 `tools/`，复用包内配方和网站图谱登记尺寸。核对 13 个名称、pTRIPZ 标签规则和各图结果，保留归档的原摘要，再撤旧路径。 |
| `collinear-workflow.R` | `tools/validate-collinear-workflow.R` 与 `tools/validate-collinear-output.R` 通过 `file.path()` 载入它，使用对齐图、局部窗口和源坐标对象。 | 迁到 `tools/` 作为两项核验的共用输入。两处改读新路径，核对用到的对象及输出，再撤旧路径。 |
| `gff3/gff2gene_track.R` | 在当前目录读四份 GFF3，只取 CDS，并将五列写至当前目录的 `gene_track.tsv`。`data-raw/generate_example_data.R` 实际读取的是上一级的 `examples/gene_track.tsv`。 | 拟迁到 `data-raw/` 并明确输入、输出路径。在临时目录实跑得到 266 行，顺序、标识、区间和链均相同，第 90 行的注释在两份表中相差字面值 `%2C`。查清处理规则、核对五列后再撤脚本，保留现有原始文件与教学表。 |
| `bioc-inputs.R` | 第一轮 API 的可选 Bioconductor 示例，演示 `GRanges` 与 `GInteractions` 的转换，旧版 NEWS 点名该路径。 | 由历史索引指向 `ddc3b809` 的同路径。保留可选依赖及该版转换行为的出处，核对旧版 NEWS 的示例可定位后再撤根目录副本。 |
| `collinear.R` | 第一轮共线构图，旧版 NEWS 指名；`tools/validate-collinear.R` 与 `tools/validate-collinear-output.R` 还会用 `file.path()` 载入，后者使用 `collinear_example`。 | 历史配方留在 `8d77f26f`。两项工具若继续服务现版，先改用 `tools/` 下的现版共用输入；若仅复现旧测量，应标明对应历史检出。两项调用均有去向后才撤根路径。 |
| `data-workflow.R` | 第一轮从仓库 FASTA、GFF3 和 BLAST 记录整理输入，输出验证及成对统计。旧教学清单记录其摘要。 | 历史索引定位到 `ddc3b809`，并保留当时的三个输入目录。确认旧工作流可按该提交追溯后，可撤根目录脚本。 |
| `m2-detail.R` | v0.26.0 开发记录点名该示例，当前文件头标明第一轮版本。它用原始核酸、注释和对应蛋白核对局部字符图。 | 将第一轮重现说明指向 `ddc3b809` 的脚本及同提交输入；v0.26.0 的记录继续对应其自身版本。两段历史可区分后撤副本。 |
| `m3-nested.R` | v0.27.0 开发记录提到嵌套放大示例；第一轮脚本导出逐层的来源窗口，旧教学清单收录其摘要。 | 将第一轮脚本及相配输入固定在 `ddc3b809`，保留 v0.27.0 自身记录。确认两级放大的原始配方仍可定位后撤副本。 |
| `migrate-v0.50.0.R` | 英汉迁移说明和第一轮 API 核验报告链接到这里，内容涵盖双样本覆盖、标签跟随和数值轨道。 | 第一轮行为归档到 `d6faf312`。先让两份迁移说明准确标明版本，并为历史报告保留固定提交入口，再撤旧路径。 |
| `segmented.R` | v0.15.0 设计记录点名独立的分段教学例。现存第一轮脚本演示局部反向窗口和回查源坐标，教学清单有其摘要。 | 第一轮配方留在 `8d77f26f`；旧版说明仍可定位当时的文件。核对窗口及回查示例的版本后可撤副本。 |
| `stat-window-count.R` | 第一轮 API 状态与代码审查报告直接链接该第三方 Stat，以柱层及线层核对两组逐窗计数。 | 将报告的示例定位到 `7f80a8c7`。保留两组计数及来源行的历史证据，报告链接均可追溯后撤副本。 |
| `tracks.R` | 第一轮数值轨道示例，旧教学清单及轨道迁移清单记录了它。`tools/validate-tracks.R` 自建测试数据。 | 将带符号数值轨道的旧配方固定在 `ddc3b809`，保留迁移记录引用的原路径与提交，再撤根目录副本。 |
| `fusion-auto.R` | `tools/long-term-audit/check-fusion-auto.R` 直接 `source()`，以同一条 HSP 的 12 个视图复现旧自动布局。 | 与该项历史核验共同定位到 `6d199456` 对应的示例和软件版本。确认核验能从归档取得原配方后撤副本。 |
| `fusion-routing.R` | `tools/long-term-audit/check-fusion-routing.R` 在独立环境载入旧的通道与束化路由案例。 | 保留 `6f47bf49` 的原配方及相应核验数据。调整历史核验入口后，可撤根目录副本。 |
| `origin-detail.R` | `tools/long-term-audit/check-origin-detail.R` 直接载入旧 pUC19 跨原点放大示例，脚本读取原始 `pUC19.fna`。 | 将复现入口固定到 `e933efb3` 的脚本、输入和包版本。确认历史核验仍能取得完整环形记录后撤副本。 |

若采用只存数据的规则，还需单独处理原始输入的说明与来源文件，以及随上游样本提供的 shell 脚本。数据来源和许可说明应与原始记录保持可追溯关系。当前 `AGENTS.md` 将根目录 `examples/` 定义为可以包含输入及脚本，若改变目录职责，应一并更新这项长期约定。
