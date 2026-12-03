简短绘图示例将所用的小表直接写在代码中。完整生物学案例则给出序列、注释、比对及信号的来源，并交代绘图时对数据所做的选择。

<a id="sources"></a>

## 从一张图追溯来源 {#sources}

从[图库](gallery.md)选一张完整图并下载 R 脚本。案例列出随包数据对象及使用的子集。[输入清单与校验和](../../data-raw/flagship-data-sources.tsv)标明完整案例使用的文件，[数据选取脚本](../../data-raw/generate_flagship_data.R)记录过滤与排序。其他教程输入可查[教学数据来源](../../data-raw/website-data-sources.tsv)。

[图稿与数据来源](../ASSET-SOURCES.md)列出 ggchord 原画以及网站资产的来源和许可证。[配套包源码](../../)包含示例所用的代码及随包安装的质粒绘图配方。

<a id="feedback"></a>

## 反馈可复现的问题 {#feedback}

请附上可复现现象的最小输入、单位、绘图代码及 `packageVersion("ggchord")` 的结果。对位置或裁切问题，请同时提供输出宽高、设备和实际成图。对比对方向的问题，请提供查询和目标端的原始起止值及链向字段。[反馈问题](https://github.com/DangJem/ggchord/issues)
