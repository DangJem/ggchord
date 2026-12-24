真实的比较基因组图常常同时用 `fill` 表达两种互不相干的变量——例如连带用**相似度百分比**（连续或分级），基因箭头用**生物学链向**（离散）。借助 `scale_for()`，每个命名图层都能持有各自独立的填充标度与图例。

## 明确颜色所承载的含义 {#categories}

统一装饰性外观写在 `aes()` 外，数据驱动的差异放进 `aes()`（见[显式映射与图层语法](layer-grammar.md#scales)与[图例与图例键](legends.md#participation)）。

## 为连带与基因分别绑定填充标度 {#styles}

先将连带层命名为 `id = "matches"`，并将 `scale_fill_identity_pct()` 限定到该层：

{{step:chord-scoped-colours:ribbons}}

再叠加命名为 `id = "coding"` 的基因层并将 `scale_fill_strand()` 单独绑定到 `"coding"`。两层都映射了 `fill`，图例却清晰分离为相似度色条与正负链离散图例，互不干扰。

{{example:chord-scoped-colours}}

继续前往[标度作用域](scale-scope.md)学习多轨带与跨面板标度绑定，或浏览[主题与调色板](themes-palettes.md)查看全部内置配色与版式。
