"""Crop three real pEarleyGate renders at the same scale and registered cut anchor."""

import argparse
import subprocess
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


def cut_anchor(layout, width, height):
    code = """
args <- commandArgs(TRUE)
l <- readRDS(args[1])
ctx <- l$render_context
texts <- do.call(rbind, lapply(l$layer_geometry, function(g) {
  x <- g$domain_label
  if (NROW(x)) x[x$.component %in% 'text' & x$label %in% 'KpnI (411)', 'request_id', drop=FALSE]
}))
stopifnot(nrow(texts)==1L)
a <- l$annotation_positions$leader_attachment[[match(texts$request_id, l$annotation_positions$request_id)]]
x <- ctx$panel_bounds_mm[['xmin']] + (a$x - ctx$x_range[1])/ctx$units_per_mm[1]
y <- ctx$panel_bounds_mm[['ymin']] + (a$y - ctx$y_range[1])/ctx$units_per_mm[2]
cat(x/ctx$canvas_mm[1]*as.numeric(args[2]), (1-y/ctx$canvas_mm[2])*as.numeric(args[3]))
"""
    result = subprocess.run(
        ["Rscript", "--vanilla", "-e", code, str(layout), str(width), str(height)],
        capture_output=True, text=True, check=True,
    )
    return tuple(round(float(v)) for v in result.stdout.split())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("previous", type=Path)
    parser.add_argument("current", type=Path)
    parser.add_argument("perimeter", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    maps = [("上一版沿圆周排列", args.previous), ("本轮沿圆周排列", args.current),
            ("原四周排列", args.perimeter)]
    width, height = 469, 158
    scale, margin, gutter = 2, 22, 12
    panel = width * scale
    atlas = Image.new("RGB", (2*margin + 3*panel + 2*gutter, 130 + height*scale + margin), "white")
    pen = ImageDraw.Draw(atlas)
    title = ImageFont.truetype("Arial.ttf", 34)
    fonts = ("/System/Library/Fonts/STHeiti Light.ttc", "NotoSansCJK-Regular.ttc", "msyh.ttc")
    for font in fonts:
        try:
            subtitle = ImageFont.truetype(font, 27)
            break
        except OSError:
            continue
    else:
        raise RuntimeError("Install a Hans font, for example Noto Sans CJK")
    pen.text((margin, 19), "pEarleyGate 201    |    KpnI (411) – Eco47III (758)", font=title, fill="#213732")
    for i, (name, directory) in enumerate(maps):
        stem = directory / "pEarleyGate-201"
        with Image.open(stem.with_suffix(".png")) as raw:
            x, y = cut_anchor(stem.with_suffix(".rds"), *raw.size)
            left, top = x - 80, y - 74
            crop = raw.crop((left, top, left+width, top+height))
        edge = margin + i*(panel+gutter)
        pen.text((edge, 80), name, font=subtitle, fill="#27463f")
        atlas.paste(crop.resize((panel, height*scale), Image.Resampling.LANCZOS), (edge, 123))
    atlas.save(args.output)


if __name__ == "__main__":
    main()
