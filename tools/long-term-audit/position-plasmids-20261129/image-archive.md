# 历史审计图归档

2026-12-01 按用户要求，从当前工作树移除了两批 Position 审计目录中的 81 张 PNG，
共 15,528,287 字节。保留测量表、布局导出、配方、验证记录与已有图像哈希。README
引用的包内配图仍放在 `man/figures/`。已有 Git 提交继续保存历史图像，因此此次清理
减少工作树和 OneDrive 同步文件，Git 对象库大小不因此缩减。

历史原图对应的本地提交如下。

| 路径 | 提交 |
| --- | --- |
| `tools/long-term-audit/position-20261127/` | `0b6eb57b` |
| 本目录的 `old/`、`before/`、`matched/`、`matched-after/`、`after/` | `cf9f044f` |
| 本目录的 `inner-final/`、`inner-controls/` | `0b6eb57b` |

从仓库根目录取回单张图到临时目录。

```sh
git show 0b6eb57b:tools/long-term-audit/position-plasmids-20261129/inner-final/pUC19.png > /tmp/ggchord-pUC19-inner-final.png
```

当前代码的重新绘制使用 [十三图脚本](render.R)，并将输出指向临时目录。脚本依赖
本目录的清单及冻存配方。比较或重做验证时，按[十三图记录](report.md)指定旧源码，
生成旧版并保留各版设备、尺寸和数据口径。

2026-12-01 的重绘命令与测量见[圈内文字道复核](inner-corridors-20261201.md)。
