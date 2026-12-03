在长 100 bp 的示意参考 R 上，两个特征分别位于 20–35 和 60–75 bp。选取 15–40 bp 的窗口后，里面只有第一个特征。

## 从总览派生注释窗口 {#auto}

将完整总览和源区间交给 `fusion_magnify_auto()`。设置 `level = "feature"` 可让新窗口显示注释。对照详图边界和圆上高亮的对应区间。若只展示 HSP 的一部分，要精确到比对列裁切，还需逐列证据。

{{example:fusion-auto-interval}}

## 分别准备总览和详图 {#manual}

在线性详图中标出该特征内的 25 bp 位点，为显示窗口指定实例标识。`fusion_magnify_manual()` 把准备好的详图连到圆形总览中相同的 15–40 bp 区间。需要自行决定详图的图层时，可以采用这种方式。

{{example:fusion-manual-interval}}

核对两个面板都实际含有请求的参考标识和位置。若需显示单个碱基，可继续阅读[真实字符详图](fusion-characters.md)。
