# 开发工具入口

从仓库根目录运行命令。先按要回答的问题选脚本，再查看脚本开头的输入、依赖和输出位置。

| 任务 | 入口 | 使用时机 |
| --- | --- | --- |
| 检查一处数据或图层修改 | 直接在 R 中加载当前源码，调用受影响的公开函数。优先使用下方现行契约入口；旧 `validate-*.R` 先核对所用字段和适用版本 | 默认使用最小输入。共线性示例见 [collinear-workflow.R](../examples/collinear-workflow.R)。旧版核验按[版本与配方记录](LOCAL-STORAGE.md)运行 |
| 核对当前 API 和参数契约 | `Rscript tools/teaching-inventory.R` 读取现行导出，`Rscript tools/check-teaching-defaults.R` 对照 Rd 与实际形参 | 更新开发清单时按下文执行 |
| 生成开发侧 API 处置清单 | `python3 tools/local_paths.py -- Rscript --vanilla tools/audit-api-disposition.R` | 按定义位置索引内部与公开接口、形参及转发，台账输出到[本机缓存](LOCAL-STORAGE.md#开发缓存)；静态判断不代表运行覆盖 |
| 检查文档来源和链接 | `python3 tools/check-documentation.py --source-only`，仓库链接用 `check-repository-links.py`；未暂存开发预览用 `--working-tree --active-only` | 更新网站源、函数帮助或迁移说明后。输入与生成顺序见[网站维护说明](../website/README.md) |
| 更新双语说明 | `sync-website-languages.py`、`sync-tutorials.py`、`reference-translations.py` | 对照[双语维护说明](BILINGUAL-MAINTENANCE.md)更新英语源和保存的汉语译文。Rd 来自 `R/` 中的 roxygen |
| 复核教学示例或图片 | `check-documentation-lessons.R` 执行示例，`documentation-plots.R` 绘制常规网站 PNG。共享示例、课程与综合案例分别见 `documentation-examples.R`、`site-course-examples.R`、`site-flagships.R` | 教学执行回执在 `teaching-audit/`，图片输入与哈希在 `website/assets/plots.csv`。示例输出与真实图片分别核对 |
| 本地构建网站 | `build-website.py`。它使用 `site_*.py`、`render-website.R`、`finalize-website.R` 和专题渲染器。CI 的本地构建依赖见 `website-dependencies.R` | 网页预览在 `.site/`。下载源码须受 Git 跟踪。运行时及缓存输入明细在本机缓存的 `website-diagnostics/` |
| 查看设备、几何或耗时证据 | [profile-showcase-render.R](profile-showcase-render.R) 分开测量完整出图的构造、build、gtable 和写图时间。`benchmark-layout.R` 和 `profile-foundation-ribbons.R` 用于连接布局 | 选定图、设备与尺寸后再比较。测量结果见[图层接口与性能复审](long-term-audit/v0.29.0-layer-grammar.md)和[二次审计](long-term-audit/v0.29.0-second-review.md)。新过程图和布局先写临时目录，留存规则见[本地存储说明](LOCAL-STORAGE.md) |
| 正式发布 | `validate-release*.R`、`validate-rc*.R`、`render-rc.R`、`benchmark-rc.R`、`check-vignette-resources.py`，以及 `release-audit/`、`cran-audit/` | 按该版本的发布授权与验收清单调用。[默认测试范围](TESTING.md) |
| 复核当前数据与绘图契约 | `Rscript tools/site-audit/check-semantics.R` 和 `Rscript tools/validate-data-project.R` | 检查标准字段、CDS 投影、窗口和位置回查。传入报告路径可留存语义检查结果 |
| 复核装包后的教学入口 | `Rscript --vanilla tools/site-audit/check-installed-teaching.R` | `R_LIBS` 指向临时安装库；实跑帮助、质粒配方、离线教程代码与导出，不生成 vignette 或改变默认 tests |
| 调查历史接口或实验 | `audit-*.R`、`freeze-api.R`、`catalog-api-migrations.R` 和相应时期的 `validate-api*.R`。版本结论、脚本、测量与图像可从[历史资产索引](long-term-audit/archive-index.tsv)按用途检索 | 历史结论适用于记录的提交与输入。当前开发结果见 [v0.29.0 审计整改记录](long-term-audit/v0.29.0-review.md) |

## 历史证据与依赖

历史索引记录 `main@ab415637` 的 918 个原始路径、文件用途、字节数、SHA-256 和恢复路径。`storage` 标示当前 checkout 或历史 Git 提交。路径以 `tools/long-term-audit/` 为基准。检索某次实验时，先找其报告或测量，再沿文件名核对图片。对字节相同的独立实验保留原名映射。需要完整还原旧工作树时，可以从该基线提交提取原文件。从旧提交恢复一份文件到临时目录可运行 `git show 8e805060:tools/long-term-audit/<文件名> > /tmp/<文件名>`。本轮逐个核对 420 个移出文件的 Git 对象，保留了 496 个有引用或承担来源、许可及索引用途的文件。重新运行实验产生的过程输出请使用临时目录。

2026-12-12 的 v3.0 审计又移出了 262 个文件，合计 71,504,229 字节。此次移出的原件可通过
`git show a076a224:<仓库相对路径>` 读取。历史索引中的旧路径按记录时的检出版本解释。
当时的审计清单与临时复现实证生成到 `.cache/v3-review/`。新一轮对应清单在本机缓存的 `audits/v3-review/`。

部分时期的工具依赖维护者本地的 `design-roadmap/`，该目录未随普通 clone 分发。例如 `audit-documentation-coverage.py` 需要 `design-roadmap/audit-generated/candidate-exports-v0.16.4.csv`。需要复现当期结果时，使用与该脚本版本匹配的本地输入。`audit-public-contracts.R` 用于 v0.27.0 专用快照。`check-teaching-defaults.R` 核对现行参数。`validate-tracks.R`、`validate-seq-break.R`、`validate-segments.R` 及 `long-term-audit/check-theme-system.R` 使用较早的内部接口，应在相应历史快照运行，不作为当前 v3.0 验收入口。随包数据的再生成输入见[生成器索引](../data-raw/README.md)。

### 网站读取器示例的本地依赖

双语站点的 API 示例会实际读取 MAF、GenBank、UCSC chain 和 MUMmer delta 文件。
从运行构建的同一个 shell 核对 `python3 -c 'import Bio; print(Bio.__version__)'`
和 `command -v show-coords`。Python 虚拟环境或 `PYTHONPATH` 必须对构建子进程可见，
`show-coords` 需在 `PATH` 上。缺少任何一项时不能把静态源码检查当成参考示例通过。
这些是相关示例的可选解码器，不是 ggchord 基础绘图的运行时依赖。

## 刷新开发侧 API 清单

```sh
Rscript tools/teaching-inventory.R tools/teaching-audit/api-signatures.json
python3 tools/generate-parameter-atlas.py --contracts-only
python3 tools/generate-parameter-atlas.py --contracts-only --check
Rscript tools/check-teaching-defaults.R
```

签名来自本地开发命名空间。`--contracts-only` 使用当前 Rd 和已保存的类型信息，只刷新开发侧 `parameter-contracts.json`。

网站命令保留在 `tools/`。搜索、导航、页面组件和链接转换的共享 Python 实现集中在 `tools/website/`。参数清单用于网站参数目录与开发审计。

包声明 R ≥ 4.1.0、ggplot2 ≥ 4.0.0。现有常规 CI 在 macOS、Windows 的 R release 以及 Linux 的 release 和 devel 上运行。2026-12-13 在 macOS arm64 的隔离库实装候选源码，确认 R 4.1.0 与 ggplot2 4.0.0 的双下限可运行定向绘图与契约检查；另验证 R 4.6.0 搭配 ggplot2 4.0.0 和 4.0.3。详见 v3.0 审计记录；这些结果不等同于完整包级或跨平台发布检查。
