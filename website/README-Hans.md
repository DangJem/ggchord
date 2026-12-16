# 维护 ggchord 文档

[English](README.md) · [现代汉语](README-Hans.md)

网站说明当前检出版本的公开 API。比较本地构建与已部署网站时，先核对包版本和文档通道。[包元数据](../DESCRIPTION) · [文档通道](version.json)

## 更新文章或导航标签

文章正文维护在 `website/en/`。英语标题、导航标签、图注及其他结构化文案维护在 `website/content-en/`。可翻译字段采用 `{"en": "Get started"}` 这样的格式。内容清单为每项列出英语源、保存在 `website/translations/zh/` 的汉语译文及生成文件。渲染器从 `website/zh/` 读取汉语 Markdown，并从双语 JSON 读取结构化文案。[内容清单](content-policy.json)

修改英语原文后，在仓库根目录准备翻译草稿。

```sh
python3 tools/sync-website-languages.py --prepare
```

对照当前英语逐项校对标有 `needs_review` 的条目。草稿记录了英语原文及其 SHA-256 摘要。更新汉语译文，将状态改为 `reviewed`，然后生成并检查输出。

```sh
python3 tools/sync-website-languages.py
python3 tools/sync-website-languages.py --check
```

检查会指出缺译、校对所依据的原文已变，以及直接修改生成文件等问题。两种语言共用代码、指令、图像标识、导航标识、链接目标和显式章节锚点。翻译时应保持标题层级和表格列一致。

在每个绘图简例中，直接用图层接受的列写出所需的几行数据，说明单位，并标明哪些值用于示意。讲读取或计算时，保留相应操作。摘录真实记录时，给出出处并保留其坐标、链向与字符。完整的数据选择和排版样式可链接到完整案例。

R 代码的注释先用英语撰写，再把每条注释及其校对后的汉语译文登记到 `website/r-comments-zh.json`。渲染器只替换注释。要分段说明完整案例，在脚本中用单独一行 `# @section inputs` 标记片段，再在正文中插入 `{{snippet:case-chord:inputs}}`。结尾用 `{{example:case-chord}}` 展示完整可运行代码和结果。

十三个质粒图案例共用的绘图层位于 `website/examples/plasmid/`。在单图脚本中用 `source("plasmid/features.R")` 引入特征图层，并按这条参考的实际记录引入切口、引物或圈外标签。网站绘图和读者复制的示例都会将这些语句展开成同一份完整 R 代码。

## 导入完整的校对稿

更新已有文章时，使用清单中登记的英语源路径，并提供已校对汉语 Markdown 的路径。批量新增页面时，将汉语校对稿放在同一目录，文件名与各自的英语源一致。目录导入命令会先检查所有提交的双语稿，全部通过后再登记新页并写入生成文件。

```sh
python3 tools/sync-website-languages.py --reviewed-page en/installation.md /tmp/installation-reviewed.md
python3 tools/sync-website-languages.py --reviewed-directory /tmp/reviewed-han
```

修改结构化文案时，先编辑英语 JSON。校对稿的结构、英语字符串和共享字段均应与原文一致，每个可翻译字段同时包含 `en` 和 `zh`。新增结构化文件时，先在内容清单中登记，再导入译稿。下列命令用于登记已校对的首页文案。

```sh
python3 tools/sync-website-languages.py --reviewed-content home.json /tmp/home-reviewed.json
```

文章链接指向仓库里实际存在的文件，例如同目录的 `.md` 页面、`../../man/` 下的帮助主题或 `../../man/figures/` 下的图片。渲染时会将这些链接转成网站网址。撤下文章时，一并移除清单条目、英语源、译文记录和生成文件。更新指向该文章的链接，并记录原网址和章节锚点的去向。

## 更新 API 参考

API 参考说明本地源码的公开接口及其分类。先编辑 `website/reference-manual/en.json` 中的英语正文，再校对 `website/reference-manual/zh.json` 中的对应译文，并在汉语文件中登记已校对英语源的 SHA-256。共用的 `structure.json` 保存调用形式、参数与角色名称、示例和关联链接。两种语言共用代码和锚点。原生分面页面链接到 ggplot2 官方文档。

每个多函数族共用一页用法和参数说明，并解释如何选择其中的函数。在 `structure.json` 中用 `featured_examples` 指定优先展示的示例，同节中其他成员的脚本也能直接定位。在 `example_fixtures` 中按准备顺序列出共享数据块，需要额外加载的包写入 `example_packages`。各项结果紧随产生它的代码。读者可以复制完整示例，其中包括输入数据。

运行下列命令可独立核对和构建 API 参考章节。

```sh
python3 tools/check-documentation.py --reference-only
python3 tools/build-website.py --reference-only
```

本地英语入口为 `.site/en/reference/index.html`，对应汉语入口位于 `.site/zh/reference/`。API 参考沿用工具书的 pkgdown 模板、导航和外观设置。构建器运行页面展示的示例，在双语页面显示相同的图形和控制台输出。示例运行器使用 downlit、ragg、png 和读取器的可选依赖 rtracklayer、VariantAnnotation、Biopython 及 MUMmer 的 `show-coords`。如果解码器安装在默认搜索路径之外，可以设置 `GGCHORD_PYTHON` 或 `GGCHORD_SHOW_COORDS` 指定位置。

## 更新函数帮助、包 README 或离线教程

- **原生 R 帮助。** 修改英语 roxygen 源并重新生成 Rd。公开接口行为有变化时，核对相应的 API 参考主题。
- **包 README。** 两种语言共用 `website/readme-template.md` 的版式和代码。修改 `website/content-en/readme-text.json`，校对汉语译文并重新生成双语 JSON。运行 `python3 tools/sync-tutorials.py` 更新两份 README，然后加上 `--check` 验证结果。
- **离线教程。** 修改英语源 `vignettes/ggchord_vignette.Rmd`，同步更新汉语版 `vignettes/ggchord_guide_hans.Rmd`。校对后，将英语文件的 SHA-256 写入汉语文件头。README 同步命令也会检查教程摘要、R 代码块、章节锚点及本地资源引用。
- **离线图片。** 运行 `python3 tools/prepare-vignette-figures.py`，为 CRAN 单独分发的教程 HTML 准备嵌入图片。这一步需要 Pillow。发布验收时，用 `tools/check-vignette-resources.py` 核对源码包中教程 HTML 引用的本地资源。

## 构建和检查本地网站

站点面向电脑设计。文章和参考页的全站章节与本页目录在左侧并排。表格和代码置于正文内，过宽的内容可在各自区块内横向滚动。网站验收使用源码、构建和静态 HTML 检查。从构建结果核对导航、样式表、章节链接和示例输入。

### 日常维护只构建受影响的部分

先在仓库根目录运行 `python3 tools/check-documentation.py --source-only`，核对双语源码和译文。本地构建范围由改动的输入及依赖这些输入的产物决定。

- **正文或图注。** 重新生成受影响的英汉页面和搜索记录。示例代码、数据和渲染依赖均经核对未变时，复用已验证的图片和示例结果。
- **示例代码或数据。** 只重跑受影响的示例，并更新展示这些结果的页面、图片、下载和相关搜索记录。要单独生成指定的工具书示例，在 [`tools/website/draw-handbook.R`](../tools/website/draw-handbook.R) 的输出目录参数后传入示例 ID。
- **新增、删除、移动或改名的页面。** 更新受影响的页面、共享导航、章节编号、搜索记录、指向该页的链接及跳转。凡嵌入旧导航的页面都要同步更新相应 HTML，其余示例产物可复用。

逐页渲染时，用 `--payload` 将准备好的双语页面输入传给 [`tools/render-website.R`](../tools/render-website.R) 和 [`tools/finalize-website.R`](../tools/finalize-website.R)。在暂存目录生成页面，并用 `--navigation-site` 把经过验证的本地站点提供给后处理脚本。核对受影响的 HTML、导航、搜索、跳转和示例资产，通过后再更新用户使用的 `.site/`。检查失败时保留上一次通过验证的预览。

### 按影响范围决定是否完整构建

共享构建工具、包运行时代码或依赖发生变化，且影响无法在更小范围内核对时，或收到整站验收要求时，执行完整构建。完整构建会生成双语页面，回放工具书和 API 示例，并在核对产物后更新本地预览。下列命令从仓库根目录运行。网站部署和包发布沿用各自的授权规则。

基本构建需要 Python 3.9 或更高版本、R、Pandoc、包依赖及示例依赖。网站使用 `pkgdown`、Bootstrap 5、`pkgload`、`rmarkdown` 和 `jsonlite`。

```sh
python3 tools/build-website.py --render-jobs 2
python3 tools/check-documentation.py
```

本地阅读时，可用 `python3 -m http.server 8765 --directory .site --bind 127.0.0.1` 提供 `.site/`，再打开 `http://127.0.0.1:8765/`。维护验收直接静态检查生成文件和链接。

网站暂存文件、可复用的渲染中间产物、诊断和工作进程临时文件均写入[本机开发缓存](../tools/LOCAL-STORAGE.md#开发缓存)。macOS 上默认使用 `~/Library/Caches/ggchord/`。运行 `python3 tools/local_paths.py` 可查看实际路径。可将 `GGCHORD_CACHE_DIR` 设为仓库外其他本机目录的绝对路径，构建和运行 `tools/site_cache.py --verify-and-publish` 时使用同一设置。

两种语言的首页共用四组预览图。点击预览可查看完整图，由 `website/examples/` 下的案例脚本绘制。首页预览沿用同组案例，通过 `Rscript tools/render-site-flagships.R` 重新生成。修改网站、包 README 或离线教程的图像时，保留输入数据、过滤规则、绘图代码及图像来源记录。[原画、第三方资产及许可](ASSET-SOURCES.md)

## 持续集成与部署

推送或拉取请求涉及文档构建输入时，会触发源码检查。手动运行 GitHub Actions 可生成预览产物。部署需要明确授权。`--publication` 控制构建产物的标记。构建器从 `website/historical-pages.json` 读取原网址。[旧站归档](https://github.com/DangJem/ggchord/tree/5b35ebab8c590ec47effdf7a8e5c55ac62a9bce0/docs)保留了原页面和第三方资源随附的许可说明。可运行 `git archive --format=zip --output=/tmp/ggchord-historical-site.zip 5b35ebab docs` 导出本地副本。包的发布记录见 GitHub Releases，网站的部署记录见 GitHub Actions。
