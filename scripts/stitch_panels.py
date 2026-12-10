# -*- coding: utf-8 -*-
# 将 4 个面板 PNG 精确拼接为 2x2 汇总图：裁白边、统一行高、均匀间距、顶部标题
# 保证面板充满整个画布，消除下部空白与拥挤
from PIL import Image, ImageDraw, ImageFont
import numpy as np
import os

ROOT = os.environ.get("TBI_MR_ROOT", ".")
FIG = os.path.join(ROOT, "figures")
OUT = os.path.join(FIG, "summary_overview_2x2.png")

def crop_to_content(im, tol=245, pad=14):
    g = np.array(im.convert("L"))
    mask = g < tol
    rows = np.where(mask.any(axis=1))[0]
    cols = np.where(mask.any(axis=0))[0]
    r0, r1 = max(0, rows.min() - pad), min(im.height, rows.max() + pad)
    c0, c1 = max(0, cols.min() - pad), min(im.width, cols.max() + pad)
    return im.crop((c0, r0, c1, r1))

panels = {}
for nm in ["a", "b", "c", "d"]:
    p = os.path.join(FIG, f"panel_{nm}.png")
    panels[nm] = crop_to_content(Image.open(p).convert("RGB"))
    print(f"panel_{nm} cropped:", panels[nm].size)

# 统一两列宽度（取较宽者），行高按内容比例（火山图行较矮，热图行较高）
col_w = max(panels["a"].width, panels["b"].width,
            panels["c"].width, panels["d"].width)
row1_h = max(panels["a"].height, panels["b"].height)
row2_h = max(panels["c"].height, panels["d"].height)

gap = 36          # 面板间距（300dpi 下约 0.12 英寸）
margin = 36       # 画布外边距
title_h = 150     # 顶部标题区高度

canvas_w = margin * 2 + col_w * 2 + gap
canvas_h = margin * 2 + title_h + row1_h + gap + row2_h
print(f"canvas: {canvas_w} x {canvas_h}")

canvas = Image.new("RGB", (canvas_w, canvas_h), "white")

def center_fit(im, box_w, box_h):
    # 保持比例居中放入指定格子
    r = min(box_w / im.width, box_h / im.height)
    nw, nh = int(im.width * r), int(im.height * r)
    im_r = im.resize((nw, nh), Image.LANCZOS)
    x = (box_w - nw) // 2
    y = (box_h - nh) // 2
    return im_r, x, y

positions = {
    "a": (margin, margin + title_h),
    "b": (margin + col_w + gap, margin + title_h),
    "c": (margin, margin + title_h + row1_h + gap),
    "d": (margin + col_w + gap, margin + title_h + row1_h + gap),
}
for nm, (x, y) in positions.items():
    im_r, dx, dy = center_fit(panels[nm], col_w, row1_h if nm in ("a", "b") else row2_h)
    canvas.paste(im_r, (x + dx, y + dy))

# 顶部标题
draw = ImageDraw.Draw(canvas)
title = "Summary of the TBI plasma-proteome MR analysis"
subtitle = ("(A) Discovery volcano plot;  (B) candidate proteins across MR methods;  "
            "(C) cross-cohort triangulation;  (D) expression context")
try:
    f_title = ImageFont.truetype("arial.ttf", 64)
    f_sub = ImageFont.truetype("arial.ttf", 34)
except Exception:
    f_title = ImageFont.load_default()
    f_sub = ImageFont.load_default()
tw = draw.textlength(title, font=f_title)
draw.text(((canvas_w - tw) / 2, margin - 20), title, fill=(20, 20, 20), font=f_title)
sw = draw.textlength(subtitle, font=f_sub)
draw.text(((canvas_w - sw) / 2, margin + 58), subtitle, fill=(90, 90, 90), font=f_sub)

canvas.save(OUT, dpi=(300, 300))
print("已生成:", OUT, canvas.size)

# 验证内容分布
g = np.array(canvas.convert("L"))
mask = g < 245
rows = np.where(mask.any(axis=1))[0]
print("内容纵向占画布: %.1f%%" % (100 * (rows.max() - rows.min()) / canvas.height))
