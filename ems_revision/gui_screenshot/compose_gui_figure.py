"""Compose three GUI screenshots into a single publication figure."""
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont

HERE = Path(__file__).resolve().parent
OUT  = HERE / 'results'

# Load screenshots
demo = Image.open(OUT / 'gui_demo.png')
play = Image.open(OUT / 'gui_playground.png')
cust = Image.open(OUT / 'gui_custom.png')

# Target: 2-row layout.  Top: demo (full width).
# Bottom: playground (left half) + custom (right half).
W = demo.width

# Resize playground and custom to half width
pw = W // 2
play_r = play.resize((pw, int(play.height * pw / play.width)), Image.LANCZOS)
cust_r = cust.resize((pw, int(cust.height * pw / cust.width)), Image.LANCZOS)
bottom_h = max(play_r.height, cust_r.height)

# Labels
label_h = 60
total_h = demo.height + label_h + bottom_h + label_h

canvas = Image.new('RGB', (W, total_h), 'white')

# Draw label (a) Demo Examples
draw = ImageDraw.Draw(canvas)
try:
    font = ImageFont.truetype("arial.ttf", 48)
except OSError:
    font = ImageFont.load_default()

y = 0
draw.text((20, y + 5), "(a) Demo Examples mode", fill='black', font=font)
y += label_h
canvas.paste(demo, (0, y))
y += demo.height

draw.text((20, y + 5), "(b) Playground mode", fill='black', font=font)
draw.text((pw + 20, y + 5), "(c) Custom Parameters mode", fill='black', font=font)
y += label_h
canvas.paste(play_r, (0, y))
canvas.paste(cust_r, (pw, y))

out_path = OUT / 'fig_gui_screenshots.png'
canvas.save(out_path, dpi=(300, 300))
print(f"Wrote: {out_path}")

# Also save as PDF for LaTeX
pdf_path = OUT / 'fig_gui_screenshots.pdf'
canvas.save(pdf_path, 'PDF', resolution=300)
print(f"Wrote: {pdf_path}")
