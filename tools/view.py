#!/usr/bin/env python3
"""A quick look at a run (numpy and matplotlib only):  python3 tools/view.py RUN [SPECIES]

RUN/history.png: the energies (and their total) and each species' vertex count against time, log scales.
A PNG beside each density frame RUN/render/<step>/<species>_n*.npy: log10 of the density, one pixel per pixel, row 0
at the bottom. RUN/frames_<SPECIES>.png: up to 12 of that species' frames side by side (default: the first species
rendered). Colours: three decades up to the 99.9th percentile of a species' frames, the same in all its frames.
Prints the first and last rows of history.csv."""
import pathlib
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

if len(sys.argv) < 2 or sys.argv[1] in ("-h", "--help"):
    sys.exit(__doc__)
run = pathlib.Path(sys.argv[1])
h = np.atleast_1d(np.genfromtxt(run / "history.csv", delimiter=",", names=True))
species = [n[len("vertices_"):] for n in h.dtype.names if n.startswith("vertices_")]
total = h["kinetic"] + h["electric"] + h["magnetic"]
for r, e in ((h[0], total[0]), (h[-1], total[-1])):
    print(f"step {r['step']:.0f}  t {r['time']:.4f}  magnetic {r['magnetic']:.8g}  electric {r['electric']:.6g}  "
          f"kinetic {r['kinetic']:.8g}  total {e:.8g}  vertices {r['vertices']:.0f}")
fig, ax = plt.subplots(1, 2, figsize=(11, 4), constrained_layout=True)
for name in ("kinetic", "electric", "magnetic"):
    ax[0].semilogy(h["time"], np.where(h[name] > 0, h[name], np.nan), label=name)
ax[0].semilogy(h["time"], total, "k--", label="total")
ax[0].set(xlabel="t (1/w_p)", ylabel="energy (plasma units)")
for s in species:
    ax[1].semilogy(h["time"], h["vertices_" + s], label=s)
ax[1].set(xlabel="t (1/w_p)", ylabel="vertices (PIC: particles)")
for a in ax:
    a.legend(fontsize=8)
fig.suptitle(str(run))
fig.savefig(run / "history.png", dpi=100)
print("wrote", run / "history.png")

# density frames: render/<step>/<species>_n.npy and the sub-step frames <species>_n_s<j>of<K>.npy
frames = {f: re.fullmatch(r"(.+)_n(_s\d+of\d+)?\.npy", f.name) for f in sorted(run.glob("render/*/*.npy"))}
frames = {f: m.group(1) for f, m in frames.items() if m}
if not frames:
    sys.exit(0)
dt = float(dict(line.strip().split("=", 1) for line in open(run / "run.txt") if "=" in line)["dt"])
rendered = [s for s in species if s in frames.values()]
pick = sys.argv[2] if len(sys.argv) > 2 else rendered[0]
if pick not in rendered:
    sys.exit(f"no frames of {pick}; rendered: {', '.join(rendered)}")
load = lambda f: np.load(f).astype(np.float32)
for s in rendered:
    mine = [f for f, name in frames.items() if name == s]
    top = max(float(np.percentile(load(f), 99.9)) for f in mine)  # (one frame in memory at a time)
    top = top if top > 0 else 1.0
    for f in mine:
        plt.imsave(f.with_suffix(".png"), np.log10(np.clip(load(f), top / 1e3, top)), origin="lower", cmap="inferno",
                   vmin=np.log10(top) - 3, vmax=np.log10(top))
    if s != pick:
        continue
    whole = [f for f in mine if f.name == s + "_n.npy"]  # (not the sub-step frames)
    whole = [whole[k] for k in sorted(set(np.linspace(0, len(whole) - 1, min(len(whole), 12)).round().astype(int)))]
    cols = min(4, len(whole))
    rows = -(-len(whole) // cols)
    fig, axes = plt.subplots(rows, cols, figsize=(3.2 * cols, 3.2 * rows + 0.4), squeeze=False,
                             constrained_layout=True)
    for a in axes.flat:
        a.set_axis_off()
    for a, f in zip(axes.flat, whole):
        im = a.imshow(np.clip(load(f), top / 1e3, top), origin="lower", cmap="inferno",
                      norm=matplotlib.colors.LogNorm(top / 1e3, top))
        a.set_title(f"step {int(f.parent.name)}, t = {int(f.parent.name) * dt:.2f}", fontsize=9)
    fig.colorbar(im, ax=axes, shrink=0.6, label=f"density of {s} (n0)")
    fig.savefig(run / f"frames_{s}.png", dpi=100)
    print("wrote", run / f"frames_{s}.png")
print("wrote a PNG beside each of the", len(frames), "frames in", run / "render")
