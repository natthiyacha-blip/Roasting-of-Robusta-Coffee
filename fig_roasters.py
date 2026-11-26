"""Fig. 1 (revision 1): the two roasting systems, four equal square panels.
(a) MW roaster photograph, (b) MW operating principle, (c) HA roaster photograph, (d) HA operating principle.
Open-source tools only (Matplotlib, Pillow). Usage: python3 fig_roasters.py <MW_photo.jpg> <HA_photo.jpg> [output_stem]"""
import sys, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle, FancyArrowPatch, FancyBboxPatch
from PIL import Image
MW_PHOTO, HA_PHOTO = sys.argv[1], sys.argv[2]
out = sys.argv[3] if len(sys.argv) > 3 else "Fig1_roasting_systems"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7})
INK, MW, HA, GR, BEAN = "#222222", "#2a78d6", "#eb6834", "#8a8a8a", "#6b3e26"
rng = np.random.default_rng(1)
S = 93.0                                                     # panel side, mm
fig = plt.figure(figsize=(190 / 25.4, 190 / 25.4))
pos = {"a": (0, 1), "b": (1, 1), "c": (0, 0), "d": (1, 0)}   # (column, row from bottom)
def panel(k):
    c, r = pos[k]; x0 = (2 + c * (S + 2)) / 190; y0 = (2 + r * (S + 2)) / 190
    return fig.add_axes([x0, y0, S / 190, S / 190])
def lab(ax, s): ax.text(0.0, 1.0, s, transform=ax.transAxes, fontsize=9, fontweight="bold", va="top", ha="left",
                        color="white", bbox=dict(boxstyle="square,pad=0.25", fc=INK, ec="none"), zorder=10)
def call(ax, xy, txt, xyt, ha="left", fs=6.0):
    ax.annotate(txt, xy=xy, xytext=xyt, fontsize=fs, color=INK, ha=ha, va="center", zorder=9,
                bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=GR, lw=0.5, alpha=0.93),
                arrowprops=dict(arrowstyle="-", lw=0.6, color=INK))
def schematic(ax, title, col):
    ax.set_xlim(0, 100); ax.set_ylim(0, 100); ax.set_xticks([]); ax.set_yticks([]); ax.set_aspect("equal")
    for s_ in ax.spines.values(): s_.set_edgecolor("#cccccc"); s_.set_linewidth(0.6)
    ax.text(12, 94, title, fontsize=7.2, fontweight="bold", color=col, va="center")
# ---- (a) MW photograph (square crop) ----
ax = panel("a"); ax.imshow(Image.open(MW_PHOTO).crop((130, 0, 1238, 1108))); ax.axis("off")
call(ax, (300, 560), "Shielded cavity, stainless\nsteel 304, viewing windows", (40, 1020))
call(ax, (810, 250), "Exhaust: 2 fans,\n0.5 µm filter", (620, 90))
call(ax, (770, 540), "Temperature\ncontroller", (860, 420))
call(ax, (880, 655), "Drum-speed\ngovernor", (860, 760))
call(ax, (850, 860), "Magnetron power\nselectors (1–5)", (720, 1010))
lab(ax, "a")
# ---- (b) MW operating principle ----
ax = panel("b"); schematic(ax, "Microwave roaster (MW)", MW)
ax.add_patch(Rectangle((10, 22), 56, 56, fc="#eef3f8", ec=INK, lw=1.0)); ax.text(56, 74, "Shielded cavity", ha="center", fontsize=6.0)
ax.add_patch(Circle((38, 47), 19, fc="white", ec=MW, lw=1.2))
bx, by = 38 + rng.uniform(-15, 15, 80), 34 + rng.uniform(0, 9, 80); k = (bx - 38) ** 2 + (by - 47) ** 2 < 17 ** 2
ax.scatter(bx[k], by[k], s=6, c=BEAN)
ax.add_patch(FancyArrowPatch((53, 55), (46, 64), connectionstyle="arc3,rad=0.4", arrowstyle="-|>", mutation_scale=7, color=MW, lw=0.9))
ax.text(38, 24.5, "rotating drum 20 L, 22 rpm", ha="center", fontsize=5.5)
for yy in (56, 36):
    ax.add_patch(Rectangle((70, yy - 5), 12, 10, fc=MW, ec=INK, lw=0.6)); ax.text(76, yy, "MG\n800 W", ha="center", va="center", color="white", fontsize=5.2)
    for j in range(3):
        x0 = 68 - j * 2.2; ax.plot([x0, x0 - 1.1, x0 - 2.2], [yy - 2, yy + 2, yy - 2], color=MW, lw=0.7)
ax.text(84, 46, "level 4;\nnominal\n350 W\neach,\n700 W\ntotal;\ncyclic", fontsize=5.0, va="center")
ax.add_patch(Rectangle((24, 78), 8, 5, fc="#cccccc", ec=INK, lw=0.5)); ax.text(34, 80.5, "IR array (MLX90640)", va="center", fontsize=5.4)
ax.plot([28, 32], [78, 54], ls=":", color="#b33", lw=0.8); ax.plot([28, 44], [78, 54], ls=":", color="#b33", lw=0.8)
ax.add_patch(Rectangle((3, 40), 7, 14, fc="#d9d9d9", ec=INK, lw=0.5)); ax.text(6.5, 38, "fans +\nfilter", ha="center", va="top", fontsize=5.0)
ax.annotate("", xy=(0.5, 47), xytext=(3, 47), arrowprops=dict(arrowstyle="-|>", color=GR, lw=0.8))
ax.add_patch(Rectangle((80, 74), 17, 9, fc="white", ec=INK, lw=0.6)); ax.text(88.5, 78.5, "kWh meter\n(mains)", ha="center", va="center", fontsize=5.0)
ax.text(50, 14, "Volumetric (dielectric) heating; started cold,\nstart-up energy metered. End point: visual colour match.", ha="center", va="top", fontsize=5.6)
lab(ax, "b")
# ---- (c) HA photograph (square crop) ----
ax = panel("c"); ax.imshow(Image.open(HA_PHOTO).crop((0, 150, 864, 1014))); ax.axis("off")
call(ax, (380, 130), "Exhaust outlet to duct", (560, 40))
call(ax, (390, 520), "Roasting chamber\nwith viewing\nwindows", (735, 330), ha="center", fs=5.8)
call(ax, (390, 820), "Base unit: heater\n(~1,500 W) + fan", (690, 820), ha="center", fs=5.8)
lab(ax, "c")
# ---- (d) HA operating principle ----
ax = panel("d"); schematic(ax, "Hot-air roaster (HA)", HA)
ax.add_patch(Rectangle((30, 18), 26, 26, fc="#e9e9e9", ec=INK, lw=0.9))                       # base unit
ax.add_patch(Rectangle((34, 21), 18, 7, fc="#cfcfcf", ec=INK, lw=0.6)); ax.text(43, 24.5, "Fan", ha="center", va="center", fontsize=5.8)
ax.add_patch(Rectangle((34, 33), 18, 8, fc=HA, ec=INK, lw=0.6)); ax.text(43, 37, "Heater ~1,500 W", ha="center", va="center", fontsize=5.0, color="white")
for x0 in (38, 43, 48):
    ax.annotate("", xy=(x0, 32.7), xytext=(x0, 28.3), arrowprops=dict(arrowstyle="-|>", color=GR, lw=0.6))
    ax.annotate("", xy=(x0, 49), xytext=(x0, 41.3), arrowprops=dict(arrowstyle="-|>", color=HA, lw=0.9))
ax.add_patch(FancyBboxPatch((31, 44.5), 24, 28, boxstyle="round,pad=0.3", fc="#fbf0ea", ec=INK, lw=0.9))
ax.add_patch(Rectangle((29, 72.5), 28, 5, fc="#444444", ec=INK, lw=0.6))
bx, by = 43 + rng.uniform(-9, 9, 60), 47 + rng.uniform(0, 14, 60); ax.scatter(bx, by, s=6, c=BEAN)
for x0, rad in ((35, -0.5), (51, 0.5)):
    ax.add_patch(FancyArrowPatch((x0, 50), (43 + (x0 - 43) * 0.2, 66), connectionstyle=f"arc3,rad={rad}", arrowstyle="-|>", mutation_scale=6, color=HA, lw=0.8))
ax.annotate("", xy=(43, 88), xytext=(43, 78), arrowprops=dict(arrowstyle="-|>", color=GR, lw=1.0)); ax.text(45, 84, "exhaust (duct)", fontsize=5.4, va="center")
ax.text(58, 62, "vertical roasting\nchamber; beans\nagitated by hot air", fontsize=5.4, va="center")
ax.text(58, 31, "base unit", fontsize=5.4, va="center")
ax.text(15, 58, "preheated to\nset-point\n(180/190/\n210 °C)\nbefore\ncharging", fontsize=5.2, va="center", ha="center", color=HA)
ax.add_patch(Rectangle((80, 74), 17, 9, fc="white", ec=INK, lw=0.6)); ax.text(88.5, 78.5, "kWh meter\n(mains)", ha="center", va="center", fontsize=5.0)
ax.add_patch(Rectangle((59, 49), 8, 4, fc="#ffd84d", ec=INK, lw=0.5)); ax.plot([59, 46], [51, 51], color=INK, lw=0.8); ax.text(68, 51, "thermocouple", fontsize=5.0, va="center")
ax.text(50, 15, "Convective heating by forced hot air; energy logged from\nthe end of preheating. End point: bean T 180/190/210 °C.", ha="center", va="top", fontsize=5.6)
lab(ax, "d")
fig.savefig(f"{out}.png", dpi=300); fig.savefig(f"{out}.pdf")
fig.savefig(f"{out}_tmp.png", dpi=600)
im = Image.open(f"{out}_tmp.png").convert("RGB"); im.save(f"{out}.tif", dpi=(600, 600), compression="tiff_lzw")
import os; os.remove(f"{out}_tmp.png")
print("saved", out)
