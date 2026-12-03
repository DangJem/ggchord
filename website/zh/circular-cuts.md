结合区间、识别区间的首个碱基和链上的切口各有自己的坐标。下面直接列出 [pUC19 完整案例](case-circular.md#inputs)中两条 M13 结合注释和 EcoRI 的坐标。

## 定位已经注释的结合区间 {#binding}

先看 pUC19 的 370–490 bp 窗口。注释中 M13 fwd 位于正链 379–395 bp，M13 rev 位于负链 465–481 bp。按各自的边界和链向绘制箭头。图上的位置直接来自已有注释。

{{example:circular-primer-sites}}

## 逐碱基读出两条链的切口 {#boundaries}

放大到 394–403 号碱基。底色标记 396–401 bp 的识别区间，`pos` 处的圆点表示识别区间的首个碱基。顶链切口刚好在 396 号碱基之后，底链切口在 400 号之后。`cut_top` 和 `cut_bottom` 表示切口之前的碱基数。按这种约定，边界 0 位于第 1 个碱基之前；缺失切口值表示边界未知。

{{example:circular-cut-detail}}

单个碱基位置用 `geom_site()`，两条链的边界用 `geom_restriction_site()`。完整图中多个酶名挤在一起时，可以保留各自锚点，再[安排标签](annotations.md)。
