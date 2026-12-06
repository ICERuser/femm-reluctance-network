"""Plot the mesh-derived MEC network for motor.fem (data exported from MATLAB/Octave)."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
import matplotlib.colors as mcolors

import os
HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, "data") + os.sep
OUT = os.path.join(HERE, "..", "figures") + os.sep
plt.rcParams.update({"font.size": 8, "axes.titlesize": 9, "font.family": "serif"})

nodes = np.loadtxt(D + "nodes.csv", delimiter=",") * 1e3          # mm
tri = np.loadtxt(D + "tri.csv", delimiter=",").astype(int) - 1
cells = np.loadtxt(D + "cells.csv", delimiter=",")
mats = [l.strip() for l in open(D + "mats.txt") if l.strip()]
cent = cells[:, 0:2] * 1e3
cc = cells[:, 2:4] * 1e3
mat = cells[:, 4].astype(int) - 1
rotor = cells[:, 5] > 0.5

def mat_group(name):
    if "Magnet" in name: return "Magnet"
    if "Rotor" in name: return "Rotor iron"
    if "Stator" in name: return "Stator iron"
    if name.startswith("Js"): return "Coil"
    if name == "Airgap": return "Air gap"
    return "Air"
groups = ["Rotor iron", "Magnet", "Air gap", "Stator iron", "Coil", "Air"]
gcol = {"Rotor iron": "#8c8c8c", "Magnet": "#d62728", "Air gap": "#9ecae1",
        "Stator iron": "#636363", "Coil": "#e6a817", "Air": "#c6dbef"}
light = {k: mcolors.to_rgba(v, 0.35) for k, v in gcol.items()}
cgroup = np.array([mat_group(mats[m]) for m in mat])

def load_branches(ang):
    B = np.loadtxt(D + f"branches_{ang:g}.csv", delimiter=",")
    return dict(a=B[:, 0].astype(int) - 1, b=B[:, 1].astype(int) - 1, typ=B[:, 2].astype(int),
                useC=B[:, 3] > 0.5, phi=B[:, 4], area=B[:, 5], shift=B[:, 6].astype(int))

def rot(p, ang):
    c, s = np.cos(ang), np.sin(ang)
    return np.c_[c * p[:, 0] - s * p[:, 1], s * p[:, 0] + c * p[:, 1]]

def dual_points(ang_deg):
    p = cc.copy()
    p[rotor] = rot(p[rotor], np.radians(ang_deg))
    return p

def tri_polys(ang_deg, sel):
    P = nodes[tri[sel]]
    if ang_deg:
        r = rotor[sel]
        P[r] = rot(P[r].reshape(-1, 2), np.radians(ang_deg)).reshape(-1, 3, 2)
    return P

def in_box(p, box):
    x0, x1, y0, y1 = box
    return (p[:, 0] >= x0) & (p[:, 0] <= x1) & (p[:, 1] >= y0) & (p[:, 1] <= y1)

def draw_mesh(ax, box, ang=0, alpha_edge=0.5, fill=True):
    m = in_box(cent if not ang else dual_points(ang), (box[0]-0.3, box[1]+0.3, box[2]-0.3, box[3]+0.3))
    sel = np.where(m)[0]
    P = tri_polys(ang, sel)
    fc = [light[g] for g in cgroup[sel]] if fill else "none"
    ax.add_collection(PolyCollection(P, facecolors=fc, edgecolors=(0.55, 0.55, 0.55, alpha_edge), linewidths=0.25))

def draw_network(ax, box, br, ang=0, lw=0.5, node_size=3, show_fallback=True):
    p = dual_points(ang)
    a, b = br["a"], br["b"]
    pa, pb = p[a], p[b].copy()
    odd = (br["shift"] % 2) == 1
    pb[odd] = -pb[odd]                       # periodic neighbour position
    keep = in_box(pa, box) | in_box(pb, box)
    seg_len = np.linalg.norm(pa - pb, axis=1)
    keep &= seg_len < 2.0
    ordc = keep & (br["typ"] == 0) & br["useC"]
    ordf = keep & (br["typ"] == 0) & ~br["useC"]
    sl = keep & (br["typ"] == 2)
    ax.add_collection(LineCollection(np.stack([pa[ordc], pb[ordc]], 1), colors="k", linewidths=lw))
    if show_fallback:
        ax.add_collection(LineCollection(np.stack([pa[ordf], pb[ordf]], 1), colors="#ff7f0e", linewidths=lw * 1.4))
    ax.add_collection(LineCollection(np.stack([pa[sl], pb[sl]], 1), colors="#d62728", linewidths=lw * 1.6))
    mk = in_box(p, box)
    ax.scatter(p[mk, 0], p[mk, 1], s=node_size, c=[gcol[g] for g in cgroup[mk]], edgecolors="k",
               linewidths=0.2, zorder=3)

def finish(ax, box, title):
    ax.set_xlim(box[0], box[1]); ax.set_ylim(box[2], box[3]); ax.set_aspect("equal")
    ax.set_title(title); ax.set_xlabel("x (mm)"); ax.set_ylabel("y (mm)")

def arc(ax, r, th0, th1, **kw):
    t = np.radians(np.linspace(th0, th1, 200)); ax.plot(r * np.cos(t), r * np.sin(t), **kw)

br0 = load_branches(0)
br1 = load_branches(0.04)

# ---------------------------------------------------------------- Figure 1
fig = plt.figure(figsize=(7.2, 7.6))
gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.15], hspace=0.28, wspace=0.25)
ax = fig.add_subplot(gs[0, :])
P = nodes[tri]
ax.add_collection(PolyCollection(P, facecolors=[gcol[g] for g in cgroup], edgecolors="none"))
ax.set_xlim(-92, 92); ax.set_ylim(-2, 92); ax.set_aspect("equal")
ax.set_title("(a) Modelled 180° sector: 63 262 triangles = 63 262 network nodes, 94 827 branches")
ax.set_xlabel("x (mm)"); ax.set_ylabel("y (mm)")
boxB = (52.6, 56.2, 14.0, 17.6)
boxC = (54.55, 55.25, 15.55, 16.25)
ax.add_patch(Rectangle((boxB[0], boxB[2]), boxB[1]-boxB[0], boxB[3]-boxB[2], fill=False, ec="k", lw=0.9))
ax.annotate("(b)", (boxB[0], boxB[3]), xytext=(38, 30), arrowprops=dict(arrowstyle="-", lw=0.6))
handles = [Line2D([], [], marker="s", ls="", color=gcol[g], label=g, markersize=6) for g in groups]
ax.legend(handles=handles, loc="upper left", ncol=3, frameon=False, fontsize=7)

ax = fig.add_subplot(gs[1, 0])
draw_mesh(ax, boxB)
draw_network(ax, boxB, br0, lw=0.25, node_size=0.8, show_fallback=False)
ax.add_patch(Rectangle((boxC[0], boxC[2]), boxC[1]-boxC[0], boxC[3]-boxC[2], fill=False, ec="b", lw=0.9))
finish(ax, boxB, "(b) Tooth tip, slot opening, air gap, magnet edge")

ax = fig.add_subplot(gs[1, 1])
draw_mesh(ax, boxC, alpha_edge=0.8)
draw_network(ax, boxC, br0, lw=0.6, node_size=10)
for r in (56.9667, 57.2333):
    arc(ax, r, 15.5, 17.5, color="#d62728", lw=0.6, ls=":")
finish(ax, boxC, "(c) Detail across the sliding interface")
leg = [Line2D([], [], color="k", lw=0.8, label="branch (circumcentric halves)"),
       Line2D([], [], color="#ff7f0e", lw=1.1, label="branch (rescaled/clamped halves)"),
       Line2D([], [], color="#d62728", lw=1.2, label="rotor–stator gap link"),
       Line2D([], [], marker="o", ls="", color="w", markeredgecolor="k", markersize=4, label="node = triangle circumcentre"),
       Line2D([], [], color="0.55", lw=0.6, label="FEMM triangle edge")]
ax.legend(handles=leg, loc="lower left", fontsize=6, frameon=True, framealpha=0.9)
fig.savefig(OUT + "fig_network_overview.pdf", bbox_inches="tight")
fig.savefig(OUT + "fig_network_overview.png", dpi=150, bbox_inches="tight")
plt.close(fig)

# ---------------------------------------------------------------- Figure 2
fig, axs = plt.subplots(1, 3, figsize=(7.4, 3.2), gridspec_kw=dict(wspace=0.35))
th = np.radians(16.0)
def gap_box(half=0.32):
    xm, ym = 57.1 * np.cos(th), 57.1 * np.sin(th)
    return (xm - half, xm + half, ym - half, ym + half)
boxG = gap_box()
for ax, br, ang, ttl in [(axs[0], br0, 0, "(a) rotor at 0°: one-to-one links"),
                         (axs[1], br1, 0.04, "(b) rotor at 0.04°: links split")]:
    draw_mesh(ax, boxG, ang=ang, alpha_edge=0.8)
    p = dual_points(ang)
    sl = br["typ"] == 2
    pa, pb = p[br["a"]], p[br["b"]].copy()
    odd = (br["shift"] % 2) == 1; pb[odd] = -pb[odd]
    k = sl & (in_box(pa, boxG) | in_box(pb, boxG))
    w = br["area"][k] / np.median(br["area"][k & True]) if k.any() else 1
    amax = br["area"][sl].max()
    ax.add_collection(LineCollection(np.stack([pa[k], pb[k]], 1), colors="#d62728",
                                     linewidths=0.25 + 1.3 * br["area"][k] / amax))
    mk = in_box(p, boxG)
    ax.scatter(p[mk, 0], p[mk, 1], s=8, c=[gcol[g] for g in cgroup[mk]], edgecolors="k", linewidths=0.2, zorder=3)
    for r in (56.9667, 57.2333):
        arc(ax, r, 15.0, 17.0, color="#d62728", lw=0.6, ls=":")
    finish(ax, boxG, ttl)
    ax.tick_params(labelsize=6)

# (c) branch flux density in zoom box B
ax = axs[2]
boxF = (53.4, 55.9, 14.6, 17.1)
p = dual_points(0)
a, b = br0["a"], br0["b"]; pa, pb = p[a], p[b].copy()
odd = (br0["shift"] % 2) == 1; pb[odd] = -pb[odd]
k = (in_box(pa, boxF) | in_box(pb, boxF)) & (np.linalg.norm(pa - pb, axis=1) < 2)
bn = np.abs(br0["phi"][k]) / br0["area"][k]
lc = LineCollection(np.stack([pa[k], pb[k]], 1), array=bn, cmap="inferno_r",
                    norm=mcolors.Normalize(0, 1.6), linewidths=0.8)
ax.add_collection(lc)
cb = fig.colorbar(lc, ax=ax, fraction=0.046, pad=0.03); cb.set_label("|branch flux| / area (T)", fontsize=7)
cb.ax.tick_params(labelsize=6)
finish(ax, boxF, "(c) no-load flux density per branch")
ax.tick_params(labelsize=6)
fig.savefig(OUT + "fig_network_gap.pdf", bbox_inches="tight")
fig.savefig(OUT + "fig_network_gap.png", dpi=150, bbox_inches="tight")
print("figures written")
