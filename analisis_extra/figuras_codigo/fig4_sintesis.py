"""Figure 4 (final): synthesis schematic for the Discussion. Box texts come from construccion/texto_sldsc.py (FIG4) so they match the results."""
import sys, textwrap
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
AQ = Path(__file__).parent; OUT = AQ.parents[1] / "figuras"
sys.path.insert(0, str(AQ.parent / "construccion"))
from texto_sldsc import FIG4
plt.rcParams.update({"font.family": "Arial", "font.size": 7, "pdf.fonttype": 42})
fig = plt.figure(figsize=(7.09, 4.3)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 100); ax.set_ylim(0, 64); ax.axis("off")
def caja(x, y, w, h, titulo, cuerpo, fc, ec, ancho=None, bullets=False):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.2", fc=fc, ec=ec, lw=0.9))
    ax.text(x + w / 2, y + h - 1.4, titulo, ha="center", va="top", fontsize=7, fontweight="bold")
    ax.text(x + 1.0, y + h - 5.0, "\n".join(textwrap.fill(("• " + c) if bullets else c, ancho or int(w * 1.5), subsequent_indent="   " if (bullets or c.startswith("•")) else "") for c in cuerpo),
            ha="left", va="top", fontsize=6.8, linespacing=1.3)
def flecha(x1, y1, x2, y2):
    ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>", mutation_scale=9, lw=0.9, color="#444444"))
caja(30, 52, 40, 10, FIG4["top"][0], FIG4["top"][1], "#f0f0f0", "#666666")
cols = [("#E8F1FA", "#0072B2"), ("#FDF1DE", "#E69F00"), ("#E6F5EF", "#009E73")]
xs = [1, 34.5, 68]
for (t, cuerpo), x, (fc, ec) in zip(FIG4["mid"], xs, cols):
    caja(x, 19, 31, 29, t, cuerpo, fc, ec, bullets=True)
    flecha(50, 51.5, x + 15.5, 48.6)
caja(1, 1, 98, 16, FIG4["bottom"][0], FIG4["bottom"][1], "#FBEAF2", "#CC79A7", ancho=150)
for x in xs:
    flecha(x + 15.5, 18.4, x + 15.5, 17.6)
import io
from PIL import Image
fig.savefig(OUT / "Figure4.pdf")
fig.savefig(OUT / "Figure4.png", dpi=300)
_b = io.BytesIO(); fig.savefig(_b, format="png", dpi=600); _b.seek(0)
Image.open(_b).convert("RGB").save(OUT / "Figure4.tiff", compression="tiff_lzw", dpi=(600, 600))  # RGB, no alpha channel
print("ok")
