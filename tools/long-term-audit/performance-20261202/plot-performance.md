# 绘图耗时与输出一致性

本组数据对应本地提交 `c73d2921` 所记录的绘图样式。随后用户要求为沿圆周的
圈外引导线增加可见折点，该项外观调整单独复绘、测量。复现本表请使用上述提交。

本次计时使用随包数据和九种实际绘图调用。八种普通或中等密度场景在一个 R 进程中交替启用两个实现，每种实现各画三次。密集场景各画一次。基线取 `c3ccaf2b` 中与性能有关的六个函数，两种实现均采用同一轮的坐标规则、数据、字号、主题和设备。未把坐标修正与性能变更混在一次旧版截图比较中。

机器为 Apple Silicon，R 4.6.0，ggplot2 4.0.3，ragg 1.5.2。使用各旗舰示例定义的 PNG 尺寸，pUC19 为 10 × 8 英寸、110 dpi，密集质粒为 README 使用的 16.5 × 8 英寸、144 dpi。经过一次基础绘图预热，计时从创建图对象到设备关闭，包含布局、绘制和 PNG 编码，不含启动 R 或加载包。下表给出每列的实测中位数，单位为秒。各阶段中位数独立计算，另有创建图对象的开销。Fusion 在绘制时构建内部面板，耗时记入最后一列。原始逐次记录见 `plot-timings.csv`。

| 图 | 每种实现的次数 | 原实现总耗时 | 当前总耗时 | 当前 build | 当前 gtable | 当前绘制和关闭 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 基础骨架 | 3 | 0.221 | 0.196 | 0.056 | 0.080 | 0.034 |
| Dotplot | 3 | 0.393 | 0.420 | 0.095 | 0.060 | 0.134 |
| Chord | 3 | 8.841 | 7.923 | 0.976 | 6.875 | 0.145 |
| Collinear | 3 | 2.115 | 1.676 | 0.654 | 0.785 | 0.095 |
| Radial | 3 | 2.473 | 2.387 | 0.656 | 1.491 | 0.126 |
| Sankey | 3 | 4.839 | 4.577 | 0.928 | 3.409 | 0.144 |
| Fusion | 3 | 9.278 | 8.881 | — | — | 8.572 |
| pUC19，43 条注释 | 3 | 4.726 | 4.104 | 1.875 | 2.053 | 0.088 |
| README 密集质粒，84 条注释 | 1 | 241.368 | 165.144 | 15.512 | 149.055 | 0.184 |

密集图本次节省了 76.224 秒（31.6%），pUC19 的三次中位数减少了 13.2%。密集图的最终设备布局仍需 149 秒。Dotplot 的 27 毫秒差值位于其重复测量的波动范围内，该场景未经过优化的标签求解分支。短耗时用例和单次密集用例均不足以推断跨机器速度。

九个场景的 25 对 PNG 全部逐字节一致。七种直接布局的完整本体位置、注释位置和各层几何逐项 `identical()`；另外两种视图通过公开导出核对。Dotplot 的三层几何一致，Fusion 的 33 层几何、89 条位置、600 行路径及 240 行连接端面均相同。两个质粒图的 43 和 84 条注释全部就位。另用旋转文字、仅含空格的文字、多行文字、超过 64 字形的长标签和不同半径检查候选坐标及碰撞布尔结果。

## 实现与热点

旧实现的 README 密集图在 10 ms 间隔的 Rprof 单次采样中有 93.5% 的时间位于注释求解器，候选文字布局、碰撞检查和引线生成占主要部分。各函数的包含式采样比例有重叠。对照抽样中，弦图、共线性、径向和桑基示例在注释求解器中的比例分别约 40%、17%、22% 和 27%。点阵图和基础骨架主要花费在 ggplot2 构建、图例以及设备绘制。Fusion 还要测量多幅子图、组合图例并计算跨图路径。

- 比较两组实际字形时，先筛掉不可能相交的外接框，再成批计算剩余旋转矩形的分离轴。长字符串分批处理，限制临时向量大小。较短的弧形文字在不同候选位置间共享非相邻字形的下标，继续按当前角度逐对求交。
- 弧形候选只复制测量所需的字形样式。碰撞求解与实际绘制使用同一条原始引线，在位置确定后才生成附带整套绘图字段的行。原有候选位置、搜索顺序、成本、停止条件和字体测量路径继续参与求解。

## 复现

以下命令在仓库根目录运行。`paired` 在同一进程中只切换列出的性能函数，每次绘图后保存 PNG，并自动检查每一对文件的 MD5 是否一致。`profile` 保存 Rprof 的完整采样记录和摘要。`geometry` 走公开的位置和几何导出接口。

```sh
GGCHORD_PROFILE_BASELINE=c3ccaf2b Rscript --vanilla tools/profile-showcase-render.R /tmp/ggchord-views paired base dotplot chord collinear radial sankey fusion puc19
GGCHORD_PROFILE_BASELINE=c3ccaf2b GGCHORD_PROFILE_REPEATS=1 Rscript --vanilla tools/profile-showcase-render.R /tmp/ggchord-dense paired circular
Rscript --vanilla tools/profile-showcase-render.R /tmp/ggchord-profile profile circular
GGCHORD_PROFILE_BASELINE=c3ccaf2b Rscript --vanilla tools/profile-showcase-render.R /tmp/ggchord-old-export geometry dotplot fusion
Rscript --vanilla tools/profile-showcase-render.R /tmp/ggchord-new-export geometry dotplot fusion
```
