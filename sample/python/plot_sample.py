"""Reproduce the eight figures for the 41 x 21 sample."""

from pathlib import Path

import h5py
import matplotlib as mpl
import numpy as np

mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe

run = Path(__file__).resolve().parents[1] / "run"
out = run / "output"


def means():
    with h5py.File(run / "input/eos.h5") as eos:
        temp = eos["temp"][:]
        pressure = eos["pres"][:] / 1e6
        rho = eos["rho"][:]
    np.testing.assert_allclose(
        temp, np.repeat(np.logspace(2.5, 7.5, 41), 21), rtol=1e-12
    )
    np.testing.assert_allclose(
        pressure, np.tile(np.logspace(-10, 0, 21), 41), rtol=1e-12, atol=0
    )
    rows = []
    for i, (t, p, r) in enumerate(zip(temp, pressure, rho), 1):
        with h5py.File(out / f"mono_{i:05d}.h5") as f:
            if f["temp"][0] != t or f["rho"][0] != r or f["temp2"][0] != 6000 or r <= 0:
                raise ValueError(f"Inconsistent sample at layer {i}")
            ross, pc, pl, pc2, pl2 = [
                f[key][0] / r for key in ("ros", "plac", "plal", "plac2", "plal2")
            ]
            rows.append([t, p, ross, pc + pl, pc2 + pl2])
    data = np.array(rows)
    if not np.isfinite(data).all() or (data <= 0).any():
        raise ValueError("Nonpositive or nonfinite sample values")
    return data


a = means()
ink = "#162e44"
plt.rcParams.update(
    {
        "font.size": 12,
        "axes.labelsize": 14,
        "axes.edgecolor": "#51687a",
        "text.color": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "axes.labelcolor": ink,
        "figure.facecolor": "white",
        "mathtext.fontset": "dejavusans",
    }
)
x, y = np.log10(a[:, :2]).T
z = np.log10(a[:, 2:5])


def header(title, sub):
    fig = plt.figure(figsize=(10, 7.6))
    fig.text(0.106, 0.917, title, fontsize=21, weight="bold")
    fig.text(0.108, 0.867, sub, fontsize=12.3, color="#415b70")
    return fig


def save(f, name):
    f.savefig(out / (name + ".png"), dpi=180)

    plt.close(f)


def heatmap(fig, values, cmap, norm, ticks, label, extend="neither"):
    ax = fig.add_axes([0.108, 0.166, 0.725, 0.653])
    im = ax.imshow(
        values.reshape(41, 21).T,
        origin="lower",
        extent=[2.4375, 7.5625, -10.25, 0.25],
        aspect="auto",
        interpolation="nearest",
        cmap=cmap,
        norm=norm,
    )
    ax.set(
        xlabel=r"$\log_{10}(T\,/\,\mathrm{K})$",
        ylabel=r"$\log_{10}(P_{\rm gas}\,/\,\mathrm{bar})$",
        yticks=np.arange(-10, 1),
        xticks=np.arange(2.5, 7.51, 0.5),
    )
    fig.text(
        0.108,
        0.034,
        "H I cutoff: 0.1 eV    •    Estimated pressure change from level dissolution below 1% at all 861 points.",
        fontsize=11.5,
    )
    cb = fig.colorbar(
        im,
        cax=fig.add_axes([0.858, 0.166, 0.024, 0.653]),
        extend=extend,
        ticks=ticks,
    )
    cb.set_label(label)
    return ax


with h5py.File(run / "input/eos.h5") as eos:
    eint, cv, gamma1 = [eos[key][:] for key in ("eint", "cv", "gamma1")]
for key, values in (("eint", eint), ("cv", cv), ("gamma1", gamma1)):
    if values.shape != (861,) or not np.isfinite(values).all():
        raise ValueError(f"Invalid {key} dataset")
    if key != "eint" and np.any(values <= 0):
        raise ValueError(f"Nonpositive {key} at layer {np.flatnonzero(values <= 0)[0] + 1}")

fig = header("Specific internal energy", "41 × 21 grid    •    Ideal gas    •    Symmetric log scale, linear within ±10¹⁰ erg/g")
heatmap(
    fig, eint, "RdBu_r", mpl.colors.SymLogNorm(linthresh=1e10, vmin=-1e16, vmax=1e16),
    [-1e16, -1e14, -1e12, -1e10, 0, 1e10, 1e12, 1e14, 1e16],
    r"$e\;[\mathrm{erg}\,\mathrm{g}^{-1}]$",
)
save(fig, "eint")

fig = header("Specific heat at constant volume", "41 × 21 grid    •    Ideal gas    •    Chemical equilibrium")
heatmap(
    fig, np.log10(cv), "jet", mpl.colors.Normalize(7.9, 10),
    [7.9, 8.2, 8.5, 8.8, 9.1, 9.4, 9.7, 10],
    r"$\log_{10}[c_V\, /\, (\mathrm{erg}\,\mathrm{g}^{-1}\,\mathrm{K}^{-1})]$",
)
save(fig, "cv")

fig = header("First adiabatic exponent", "41 × 21 grid    •    Ideal gas    •    Chemical equilibrium")
heatmap(
    fig, gamma1, "jet", mpl.colors.Normalize(1, 1.67),
    [1, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.67],
    r"$\Gamma_1 = (\partial \ln P / \partial \ln \rho)_s$",
)
save(fig, "gamma1")

for i, (name, title) in enumerate(
    [
        ("ross", "Rosseland mean opacity"),
        ("pla", "Planck mean opacity"),
        ("pla2", "Two-temperature Planck mean opacity"),
    ]
):
    fig = header(
        title,
        "41 × 21 grid    •    CHIANTI + APAP (152 ions)"
        + ("    •    Radiation temperature 6,000 K" if i == 2 else ""),
    )
    ax = heatmap(
        fig, z[:, i], "jet", mpl.colors.Normalize(-6, 7),
        [-6, -4, -2, 0, 2, 4, 6, 7],
        r"$\log_{10}[\kappa\,/\,(\mathrm{cm}^2\,\mathrm{g}^{-1})]$",
        extend="both" if z.max() > 7 else "min",
    )
    for j, (tx, ty) in [(52, (3.18, -4.15)), (587, (6.31, -0.95))]:
        ax.scatter(
            x[j],
            y[j],
            s=75,
            marker="o",
            facecolor="none",
            edgecolor="white",
            lw=1.7,
            zorder=6,
            path_effects=[pe.withStroke(linewidth=4.1, foreground=ink)],
        )
        ax.annotate(
            "Layer " + str(j + 1),
            xy=(x[j], y[j]),
            xytext=(tx, ty),
            ha="left",
            va="center",
            fontsize=11.8,
            color=ink,
            weight="bold",
            bbox=dict(boxstyle="round,pad=.28", fc="white", ec=ink, lw=1.1),
            arrowprops=dict(
                arrowstyle="-",
                color=ink,
                lw=1.5,
                shrinkB=6,
                path_effects=[pe.withStroke(linewidth=3.4, foreground="white")],
            ),
            zorder=5,
        )
    save(fig, name)

for i in (53, 588):
    name = f"mono_{i:05d}"
    with h5py.File(out / (name + ".h5")) as f:
        t = f["temp"][0]
        g = f["grd"][:]
        p = a[i - 1, 1]
        fig = header(
            "Monochromatic opacity",
            f"Layer {i}    •    T = {t:,.2f} K    •    P = {p:.3g} bar    •    CHIANTI + APAP (152 ions)",
        )
        ax = fig.add_axes([0.119, 0.12, 0.835, 0.654])
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_axisbelow(True)
        ax.grid(color="#dbe2ea", lw=0.8)
        for k, c, l in [
            ("line", "#c82038", "Line absorption"),
            ("abs", "#445369", "Continuum absorption"),
            ("sca", "#175fdf", "Scattering"),
        ]:
            v = f[k][:]

            ax.plot(g, np.ma.masked_equal(v, 0), color=c, label=l, lw=1.05)
        u = np.geomspace(g[0], g[-1], 1601)
        b = 1.438775 * u / t
        B = u**3 * np.exp(-b) / (-np.expm1(-b))
        B /= B.max()
        ax.plot(u, B, ls="--", color="#00844b", lw=1.85, label="Planck (normalized)")
        ax.set_ylim(*((1e-40, 1e5) if i == 53 else (1e-14, 3)))
        ax.set_xlim(10, 1e9)
        ax.set_xticks(10.0 ** np.arange(1, 10))
        ticks = np.arange(-40, 6, 5) if i == 53 else np.arange(-14, 1, 2)
        ax.set_yticks(10.0 ** ticks)
        ax.set_xlabel(r"Wavenumber [cm$^{-1}$]")
        ax.set_ylabel(r"Absorption and scattering coefficients [cm$^{-1}$]")
        ax.legend(
            ncol=4,
            loc="lower center",
            bbox_to_anchor=(0.5, 1.01),
            fontsize=11.1,
            frameon=False,
            columnspacing=1.15,
            handlelength=1.65,
            handletextpad=0.42,
        )
        save(fig, name)
