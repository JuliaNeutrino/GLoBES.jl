"""Draw the figures of the GLoBES.jl manual from the tables in figures/data.

The tables are computed by make_figures.jl; this script only plots them, one
PDF per panel, in figures/. Run with `python3 make_plots.py` (needs matplotlib).
"""

from pathlib import Path

import matplotlib

matplotlib.use("pdf")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8,
        "axes.labelsize": 8,
        "axes.titlesize": 8,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "legend.fontsize": 6.5,
        "axes.linewidth": 0.6,
        "axes.edgecolor": "black",
        "axes.grid": True,
        "grid.color": "#dddddd",
        "grid.linewidth": 0.5,
        "lines.linewidth": 1.0,
        "lines.markersize": 2.5,
        "legend.frameon": True,
        "legend.framealpha": 0.9,
        "legend.edgecolor": "#cccccc",
        "legend.fancybox": True,
        "legend.handlelength": 2.4,
        "mathtext.default": "it",
        "pdf.fonttype": 42,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.02,
    }
)

# Colours and line styles, one per series, in the order of the legends
STYLES = [
    dict(color="red", linestyle="--", marker="o"),
    dict(color="blue", linestyle="-.", marker="s"),
    dict(color="green", linestyle=":", marker="^"),
    dict(color="black", linestyle="-.", marker="D"),
    dict(color="orange", linestyle="--", marker="v"),
]
PANEL = (3.0, 2.15)  # one of two panels side by side
WIDE = (5.6, 2.2)  # a figure across the page


def load(name):
    """A table with a header line, as a dict of columns."""
    with open(DATA / name) as io:
        header = io.readline().split()
        rows = [list(map(float, line.split())) for line in io if line.strip()]
    columns = np.array(rows).T
    return dict(zip(header, columns))


def series(ax, x, y, k, label=None, every=None, **kw):
    """A line in style k with markers on every `every`-th point."""
    style = dict(STYLES[k])
    style.update(kw)
    n = len(x)
    ax.plot(x, y, label=label, markevery=every or max(1, n // 12), **style)


def steps(ax, d, col, k, label=None, **kw):
    """A binned spectrum as steps over the bin edges."""
    lo = d["E"] - d["w"] / 2
    edges = np.append(lo, lo[-1] + d["w"][-1])
    y = np.append(d[col], d[col][-1])
    style = dict(color=STYLES[k]["color"], linestyle=STYLES[k]["linestyle"])
    style.update(kw)
    ax.step(edges, y, where="post", label=label, **style)


def save(fig, name):
    fig.savefig(HERE / f"{name}.pdf")
    plt.close(fig)
    print("wrote", f"{name}.pdf")


# Oscillation probabilities at 1300 km -----------------------------------------
for file, name, ylabel in (
    ("prob_nu.dat", "prob_nu", r"$P(\nu_\mu\rightarrow\nu_e)$"),
    ("prob_nubar.dat", "prob_nubar", r"$P(\bar\nu_\mu\rightarrow\bar\nu_e)$"),
):
    d = load(file)
    fig, ax = plt.subplots(figsize=PANEL)
    for k, (col, lab) in enumerate(
        (("d0", r"$\delta=0$"), ("d90", r"$\delta=\pi/2$"), ("d180", r"$\delta=\pi$"), ("d270", r"$\delta=3\pi/2$"))
    ):
        series(ax, d["E"], d[col], k, lab, every=24)
    ax.plot(d["E"], d["vac270"], color="gray", linestyle=(0, (1, 1)), label=r"vacuum, $\delta=3\pi/2$")
    ax.set(xlabel="E [GeV]", ylabel=ylabel, xlim=(0.3, 5), ylim=(0, 0.16))
    if name == "prob_nu":
        ax.legend(loc="upper right")
    save(fig, name)

# Earth density along three baselines ------------------------------------------
fig, ax = plt.subplots(figsize=WIDE)
for k, L in enumerate((3000, 7500, 11000)):
    d = load(f"prem_{L}.dat")
    ax.step(d["x"], d["rho"], where="post", color=STYLES[k]["color"], label=f"L = {L} km")
    ax.plot(d["x"], d["avg"], color=STYLES[k]["color"], linestyle="--", linewidth=0.7)
ax.set(xlabel="distance from the source [km]", ylabel=r"$\rho$ [g/cm$^3$]", xlim=(0, 11000), ylim=(2, 12))
ax.legend(loc="upper right")
save(fig, "prem")

# NOvA appearance spectra --------------------------------------------------------
d = load("nova_app.dat")
fig, ax = plt.subplots(figsize=PANEL)
lo = d["E"] - d["w"] / 2
ax.bar(lo, d["signal"], width=d["w"], align="edge", color="#f4a6a6", edgecolor="red", linewidth=0.6, label="signal")
ax.bar(
    lo, d["bg"], width=d["w"], align="edge", bottom=d["signal"], color="#d0d0d0", edgecolor="gray",
    linewidth=0.6, label="background",
)
ax.set(xlabel=r"$E_{rec}$ [GeV]", ylabel="events per bin", xlim=(1, 3.5), ylim=(0, None))
ax.legend(loc="upper right")
save(fig, "nova_app_sb")

fig, ax = plt.subplots(figsize=PANEL)
for k, (col, lab) in enumerate(
    (("total", r"true ($\delta=3\pi/2$)"), ("total_d90", r"$\delta=\pi/2$"), ("total_io", "inverted ordering"))
):
    steps(ax, d, col, k, lab)
    ax.plot(d["E"], d[col], linestyle="none", marker=STYLES[k]["marker"], color=STYLES[k]["color"])
ax.set(xlabel=r"$E_{rec}$ [GeV]", ylabel="events per bin", xlim=(1, 3.5), ylim=(0, None))
ax.legend(loc="upper right")
save(fig, "nova_app_hyp")

# Energy smearing of the T2K appearance signal -----------------------------------
fig, ax = plt.subplots(figsize=WIDE)
for k, (file, lab) in enumerate(
    (("smear_pre.dat", "true energy (sampling points)"), ("smear_post.dat", "reconstructed energy (bins)"))
):
    d = load(file)
    steps(ax, d, "rate", k, lab, linestyle="-" if k == 0 else "--")
ax.set(xlabel="E [GeV]", ylabel="events per GeV", xlim=(0, 1.6), ylim=(0, None))
ax.legend(loc="upper right")
save(fig, "smearing")

# Poisson chi^2 of one bin --------------------------------------------------------
d = load("poisson.dat")
fig, ax = plt.subplots(figsize=WIDE)
for k, n in enumerate((0, 1, 5, 10)):
    series(ax, d["fit"], d[f"n{n}"], k, f"n = {n}", every=25)
ax.plot(d["fit"], d["gauss10"], color="gray", linestyle=(0, (1, 1)), label=r"$(N-10)^2/10$")
ax.set(xlabel="predicted events N", ylabel=r"$\chi^2_P(n, N)$", xlim=(0, 25), ylim=(0, 20))
ax.legend(loc="upper right", ncol=2)
save(fig, "poisson")

# Energy scale shift ------------------------------------------------------------
d = load("escale_spec.dat")
fig, ax = plt.subplots(figsize=PANEL)
steps(ax, d, "nominal", 3, "b = 0", linestyle="-")
steps(ax, d, "jl_p", 0, "b = +0.05")
steps(ax, d, "jl_m", 1, "b = -0.05")
ax.plot(d["E"], d["c_p"], linestyle="none", marker="o", mfc="none", color="red", label="C, +0.05")
ax.plot(d["E"], d["c_m"], linestyle="none", marker="x", color="blue", label="C, -0.05")
ax.set(xlabel=r"$E_{rec}$ [GeV]", ylabel="events per bin", xlim=(1, 3.5), ylim=(0, None))
ax.legend(loc="upper right")
save(fig, "escale_spec")

d = load("escale_chi.dat")
fig, ax = plt.subplots(figsize=PANEL)
series(ax, d["b"], d["jl"], 0, "GLoBES.jl", every=20)
series(ax, d["b"], d["c"], 1, "C GLoBES", every=20)
ax.set(xlabel="b", ylabel=r"$\chi^2$", xlim=(-0.01, 0.01), ylim=(0, None))
ax.ticklabel_format(axis="x", style="plain")
ax.legend(loc="upper center")
save(fig, "escale_chi")

# NOvA delta projection -------------------------------------------------------
d = load("nova_delta.dat")
fig, ax = plt.subplots(figsize=WIDE)
series(ax, d["delta"], d["sys"], 3, "systematics only", every=4)
series(ax, d["delta"], d["fit"], 0, r"fit of $\theta_{23}$, $\Delta m^2_{31}$, $\rho$", every=4)
series(ax, d["delta"], d["fit_io"], 1, "fit started at inverted ordering", every=4)
for level, tag in ((1, r"1$\sigma$"), (4, r"2$\sigma$"), (9, r"3$\sigma$")):
    ax.axhline(level, color="gray", linewidth=0.6, linestyle=(0, (4, 2)))
    ax.text(2.01, level, tag, fontsize=6.5, va="center", color="gray")
ax.set(xlabel=r"$\delta_{CP}/\pi$", ylabel=r"$\Delta\chi^2$", xlim=(0, 2), ylim=(0, 40))
ax.legend(loc="upper left", ncol=3)
save(fig, "nova_delta")

# T2K + NOvA allowed regions ------------------------------------------------------
fig, ax = plt.subplots(figsize=(4.0, 2.8))
for k, tag in enumerate(("1s", "2s", "3s")):
    with open(DATA / f"t2k_nova_{tag}.dat") as io:
        io.readline()
        pts = [tuple(map(float, l.split())) for l in io if l.strip()]
    segs = [pts[i : i + 2] for i in range(0, len(pts) - 1, 2)]
    ax.add_collection(LineCollection(segs, colors=STYLES[k]["color"], linewidths=1.0))
    ax.plot([], [], color=STYLES[k]["color"], label=f"{k + 1}" + r"$\sigma$")
ax.plot([0.086064], [1.5], marker="*", color="black", markersize=7, linestyle="none", label="true values")
ax.set(xlabel=r"$\sin^2 2\theta_{13}$", ylabel=r"$\delta_{CP}/\pi$", xlim=(0.06, 0.115), ylim=(0, 2))
ax.legend(loc="lower right")
save(fig, "contours")

# Neutrino factory flux and cross sections ----------------------------------------
d = load("nf_flux.dat")
fig, ax = plt.subplots(figsize=PANEL)
series(ax, d["E"], d["numubar"], 0, r"$\bar\nu_\mu$", every=15)
series(ax, d["E"], d["nue"], 1, r"$\nu_e$", every=15)
ax.set(xlabel="E [GeV]", ylabel=r"$\phi$ at 1 km [a.u.]", xlim=(0, 50), ylim=(0, None))
ax.legend(loc="upper left")
save(fig, "nf_flux")

d = load("xsec.dat")
fig, ax = plt.subplots(figsize=PANEL)
series(ax, d["E"], d["numu"], 0, r"$\nu_\mu$", every=12)
series(ax, d["E"], d["numubar"], 1, r"$\bar\nu_\mu$", every=12)
ax.set_xscale("log")
ax.set(xlabel="E [GeV]", ylabel=r"$\sigma/E$ [$10^{-38}$ cm$^2$/GeV]", xlim=(0.1, 100), ylim=(0, None))
ax.legend(loc="upper left")
save(fig, "xsec")
