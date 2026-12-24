在局部放大视图中，读者应当能够准确追踪总览面板与放大详图之间的同一段序列。`ggchord` 提供三种循序渐进的写法：全自动放大（`fusion_magnify_auto()`）、双面板手工配对（`fusion_magnify_manual(overview, detail, region)`），以及在多面板 `ggchord_fusion()` 中直接叠加的**图层式放大**（`+ fusion_magnify_manual(from = ..., to = ...)`）。

## 自动派生局部注释窗口 {#auto}

向 `fusion_magnify_auto()` 传入完整的环形总览图和一段源区间（R 上的 `15–40 bp`）。指定 `level = "feature"` 后，`ggchord` 会自动派生线性放大详图，仅保留窗口内的特征（`20–35 bp`）并过滤掉窗外特征（`60–75 bp`）。

先观察包含两个特征的完整环形总览：

{{step:fusion-auto-interval:overview}}

再调用 `fusion_magnify_auto()` 自动生成放大面板与桥接连带：

{{example:fusion-auto-interval}}

## 手工准备自定义详图面板 {#manual}

当详图需要使用完全不同的图层组合时（例如在 `15–40 bp` 显示窗口内仅标出 `25 bp` 处的单个位点），可自行构造详图，再用 `fusion_magnify_manual(overview, detail, region)` 将两幅图桥接起来。

先单独检视准备好的线性详图：

{{step:fusion-manual-interval:detail}}

再将其与环形总览组合连接：

{{example:fusion-manual-interval}}

## 在多面板 `ggchord_fusion()` 中以图层方式添加放大桥接 {#layer-syntax}

当整张图已包含三个或更多面板时（例如[六面板比较与序列细节旗舰案例](case-fusion.md)），不必局限于两图包装形式：先用 `ggchord_fusion()` 组合全部面板，再直接叠加 **`+ fusion_magnify_manual(from = "overview", to = "detail", region = reg)`**，按面板名连接任意总览与详图：

{{example:fusion-manual-layer}}

下一节：在[放大到真实字符](fusion-characters.md)中从 57 kb 完整基因组一路放大到单个碱基。
