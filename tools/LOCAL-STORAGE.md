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

以下内容保留：`R/`、`data/`、原始 `examples/`、`man/` 及正式引用图像、设计文档、审计脚本与既有验证材料、个人备份和 Git 分支/标签/历史。
工具不清理整个 `.codex-tmp`，不执行 `git clean`、历史重写或自动垃圾回收。

## 开发缓存

日常审计、诊断图、失败候选和布局实验使用仓库外的本机缓存。在 macOS 上默认是
`~/Library/Caches/ggchord/`，Linux 使用 `${XDG_CACHE_HOME:-$HOME/.cache}/ggchord/`，
Windows 使用 `%LOCALAPPDATA%\ggchord\`。如需改位置，设置绝对路径 `GGCHORD_CACHE_DIR`。
手工审计也可用下面的命令取得缓存位置并在 `audits/` 下创建任务目录。

```sh
python3 tools/local_paths.py
python3 tools/local_paths.py -- Rscript --vanilla tools/audit-api-disposition.R
```

启动器会在 R 启动前把临时目录设为本机缓存下的 `r-tmp/`。缓存路径含空格时，R 临时
文件使用系统临时目录。网站构建也把该设置传给所有子进程。在当前 Mac checkout 中，
普通 R 启动从项目 `.Renviron` 读取本机临时路径。
直接使用 `Rscript --vanilla` 会跳过项目 `.Renviron`，使用系统环境提供的临时路径。
需要保留的精简指标、来源和复现命令继续随对应报告保存。

网站在本机缓存中暂存构建，验收成功后更新 `.site/` 预览。中间渲染缓存保存在
`website/`，诊断在 `website-diagnostics/`，排错时可到 `website-builds/` 查找失败构建。
历史文档中的 `.cache/` 和 `.codex-tmp/` 路径按当时记录解释。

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

## 2026-12-05 的清理结果

上次盘点时，用户选择先保留全部脚本并逐项列出用途。这次按实际调用、对应的软件版本和原图来源执行清理。[上次的 22 项清单](https://github.com/DangJem/ggchord/blob/5b35ebab8c590ec47effdf7a8e5c55ac62a9bce0/tools/LOCAL-STORAGE.md)

| 审计范围 | 处理与复现入口 |
| --- | --- |
| `examples/` | 22 个 R 文件中保留[共线性工作流](../examples/collinear-workflow.R)。这个完整示例可以在当前 API 下直接运行，一起演示三条参考的锚点对齐、局部窗口、源坐标轴及位置回查。其余 21 个原路径已撤下，原始文件、来源说明及许可随数据保留。 |
| 旗舰图与质粒图 | 五个独立的旧版旗舰配方归并到 [website/examples](../website/examples/)。[README 出图](make-readme-plots.R)与[性能测量](profile-showcase-render.R)使用相同的绘图源。比对矩阵和 Fusion 也由相应网站配方提供。两份质粒包装脚本合并到[质粒图册](plasmid-catalogue.R)，复用随包配方，保留 13 个具名参考、pTRIPZ 的圈外标签和 139 条酶记录的密集 pETDuet-1。 |
| `data-raw/`、`data/`、`inst/` | GFF3 的五列 CDS [提取程序](../data-raw/extract-gff3-cds.R)已移到数据制备目录。在新文件中实提 266 行，逐行与现有教学表核对。全部坐标、链向和顺序一致。第 90 个 CDS 的原始产品名含字面值 `%2C`，教学表在同处省略它；提取程序原样保留 GFF3 拼写。其余制备程序、随包对象和安装后示例有各自的消费者。 |
| 根目录、`.github/`、`R/`、`man/`、`tests/`、`vignettes/` | 分别承担包入口、CI、实现、原生帮助、公开行为与离线教程。站点与 README 在登记的用途、尺寸一致时共享图源。离线教程嵌入图和安装时需要的示例文件保留各自的分发路径。 |
| `tools/`、`design-roadmap/` | 删除三份依赖 v0.14.0 API 的共线性核验副本，其原始工具、两份配方与包源码仍在[同一发布提交](https://github.com/DangJem/ggchord/tree/71f104608a508ebc1b598e31b83696a02469372e/tools)。另有三份早期 Fusion 核验依赖已撤下的旧配方，已在历史资产索引中定位到同时包含核验入口、输入与包源码的提交；三份脚本、索引中的字节数和 SHA-256 逐一相符。对照图中存在逐字节相同的文件，多个实验会按自己的配置名、路径和哈希索引它们，保留这些证据及路线图。 |
| `website/`、旧 `docs/`、`.site/` | 维护英语源、审定译文、当前页面与历史路由。早期教学审查记录和 Rd 译段有各自版本的诊断工具。冻结站的 278 个文件（7,089,595 字节）逐个比对 Git 对象后退出当前分支。117 个原 HTML 网址与独立跳转清单完全一致。[旧站原件](https://github.com/DangJem/ggchord/tree/5b35ebab8c590ec47effdf7a8e5c55ac62a9bce0/docs)与依赖资产随附的许可声明均可用 `git archive --format=zip --output=/tmp/ggchord-historical-site.zip 5b35ebab docs` 一起取回。当前双语预览及其可复用构建缓存在原位。 |
| 隐藏目录及忽略文件 | 移除了 30 个旧网站构建暂存目录、3 个旧预览副本、过期的 `ggchord.Rcheck/`、默认绘图输出及目录浏览器元数据。删除前逐项核对活动构建、现行站点的完成时间、跟踪状态和目录内容。共清理 23,479 个忽略文件，逻辑大小 805.34 MiB，原先分配 864.05 MiB；另保存 4 份旧检查日志，共 7,715 字节。`.git/`、用户的 R 会话历史、第三方比较原件和带来源的工作记录保留。 |

### 已退出当前示例目录的历史配方

下表给出可重现历史行为的提交。可以用 `git show 提交:examples/文件名` 查看原配方；实际运行时应使用同一提交中的包代码和输入。归档报告继续使用当时的文件名与摘要。

| 历史配方（相对 `examples/`） | 对应提交 |
| --- | --- |
| `bioc-inputs.R`、`data-workflow.R`、`m2-detail.R`、`m3-nested.R`、`tracks.R` | `ddc3b809` |
| `collinear.R`、`segmented.R` | `8d77f26f` |
| `migrate-v0.50.0.R` | `d6faf312` |
| `stat-window-count.R` | `7f80a8c7` |
| `fusion-auto.R` 与 `tools/long-term-audit/check-fusion-auto.R` | `6d199456` |
| `fusion-routing.R` 与对应的核验脚本 | `6f47bf49` |
| `origin-detail.R` 与对应的核验脚本 | `e933efb3` |
