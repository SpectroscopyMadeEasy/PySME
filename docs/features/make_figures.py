"""Regenerate the figures of the features page (docs/features/index.md) in docs/_static/features.

Run with an installed PySME that has these features:

    python docs/features/make_figures.py nlte mu hydrogen scattering sphtau

The atmosphere grids come from PySME's large file storage. The NLTE figures read
the Ca grid (set PYSME_CA_GRID to its path, or let PySME locate it), and the
scattering figure needs a VALD line list for 3920-3980 A (PYSME_NUV_LINELIST).
"""
import json
import logging
import os
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgba

from pysme.abund import Abund
from pysme.atmosphere.interpolation import AtmosphereInterpolator
from pysme.atmosphere.savfile import SavFile
from pysme.large_file_storage import setup_atmo, setup_nlte
from pysme.linelist.vald import ValdFile
from pysme.nlte import DirectAccessFile, Grid, NLTEGridCoverageError
from pysme.sme import SME_Structure
from pysme.sme_synth import SME_DLL
from pysme.synthesize import Synthesizer, synthesize_spectrum

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "_static" / "features"
OLD, NEW, GREY = "#2a78d6", "#e8702a", "#8d8c85"
logging.disable(logging.INFO)
plt.rcParams.update({"font.size": 11, "axes.grid": False, "figure.dpi": 100})


# colours of the dark variant of every figure
INK, FRAME = "#ced6dd", "#8a929b"
DARK = {"#000000": INK, OLD: "#5b9ae6", NEW: "#f08555"}


def darken(fig):
    """Recolour a figure drawn for a white page for the dark theme of the documentation"""
    swap = {to_rgba(k)[:3]: to_rgba(v)[:3] for k, v in DARK.items()}

    def new(colour):
        rgba = to_rgba(colour)
        return (*swap.get(rgba[:3], rgba[:3]), rgba[3])

    for text in fig.findobj(matplotlib.text.Text):
        text.set_color(new(text.get_color()))
    for line in fig.findobj(matplotlib.lines.Line2D):
        line.set_color(new(line.get_color()))
        line.set_markerfacecolor(new(line.get_markerfacecolor()))
        line.set_markeredgecolor(new(line.get_markeredgecolor()))
    for ax in fig.axes:
        ax.patch.set_alpha(0)
        for spine in ax.spines.values():
            spine.set_edgecolor(FRAME)
        ax.tick_params(which="both", color=FRAME)
        legend = ax.get_legend()
        if legend is not None:
            legend.get_frame().set_facecolor("#1d2126")
            legend.get_frame().set_edgecolor("#3a4149")


def dark_name(name):
    return name.replace(".png", "_dark.png")


def save(fig, name):
    """Write the figure for the light theme and, recoloured, for the dark theme"""
    fig.tight_layout()
    fig.savefig(OUT / name, dpi=130, facecolor="white")
    darken(fig)
    fig.savefig(OUT / dark_name(name), dpi=130, transparent=True)
    plt.close(fig)
    print("wrote", name, "and", dark_name(name), flush=True)


# --- NLTE grids -------------------------------------------------------------
def ca_grid(safe):
    path = os.environ.get("PYSME_CA_GRID") or setup_nlte().get("nlte_Ca_pysme.grd")
    d = DirectAccessFile(path)
    g = Grid.__new__(Grid)
    g.elem, g.depth_name, g.directory = "Ca", "rhox", d
    g._teff, g._grav, g._feh, g._xfe = d["teff"], d["grav"], d["feh"], d["abund"]
    g._keys, g._depth = d["models"].astype("U"), d["rhox"]
    g.iused = np.arange(d[g._keys[0, 0, 0, 0]].shape[0])
    g.subgrid_size = [1, 5, 5, 3]
    g.limits, g.bgrid = {}, None
    g.scaled_rel_abund = lambda a: a
    g.safe_interpolation = safe
    g.first_warning = False
    return g


def node_states(g, f, x):
    """One string per log g row: how safe_interpolation treats every node of one [M/H] plane

    c computed; 1 or 2 filled, with that many missing nodes in a row along the
    direction used; w not filled although computed nodes exist further away on
    both sides along some axis; - no computed node to fill it from.
    """

    def between(axis, idx):
        size = (g._feh, g._grav, g._teff)[axis].size
        found = []
        for sign in (-1, 1):
            k = idx[axis] + sign
            while 0 <= k < size:
                other = list(idx)
                other[axis] = k
                if g._node_is_computed(*other):
                    found.append(k)
                    break
                k += sign
        return len(found) == 2

    rows = []
    for gi in range(g._grav.size):
        row = ""
        for ti in range(g._teff.size):
            idx = (f, gi, ti, x)
            if g._node_is_computed(*idx):
                row += "c"
            elif g._fill_estimate(*idx) is not None:
                # 2 is teff, 1 is logg; [M/H] (0) only if neither works
                found = [g._bracket(a, idx) for a in (2, 1)]
                found = [k for k in found if k] or [g._bracket(0, idx)]
                row += str(min(k[2] for k in found))
            else:
                row += "w" if any(between(a, idx) for a in (0, 1, 2)) else "-"
        rows.append(row)
    return rows


def nlte():
    """Coverage of the grids: data of the interactive map and a static picture"""
    grid = ca_grid(True)
    T, G, Z = grid._teff, grid._grav, grid._feh
    x = int(np.argmin(abs(grid._xfe)))
    # All 17 default grids have the same computed nodes for Teff >= 3000 K and the
    # same log g and [M/H] axes, so the Ca grid serves for all of them. They differ
    # only in where the Teff axis starts: (elements, lowest Teff).
    data = dict(
        groups=[["H Li C N O Na Mg Al Si K Ca Ti Mn Ba", 2500], ["Fe S Cu", 3000]],
        teff=[float(v) for v in T],
        logg=[float(v) for v in G],
        monh=[float(v) for v in Z],
        nodes=[node_states(grid, f, x) for f in range(Z.size)],
    )
    text = json.dumps(data, separators=(",", ":"))
    (OUT / "nlte_coverage_data.js").write_text(
        "// Written by docs/features/make_figures.py nlte\n"
        f"window.PYSME_NLTE_COVERAGE = {text};\n"
    )
    print("wrote nlte_coverage_data.js", flush=True)

    f = int(np.argmin(abs(Z)))
    coverage_picture(T, G, data["nodes"][f], "nlte_safe_interpolation.png",
                     node="#2a78d6", fill={"1": "#e25f2b", "2": "#7a2e8f"}, full="#d3e3f8",
                     filled="#fde3b0", ink="#222832", muted="#48566b", background="white")
    coverage_picture(T, G, data["nodes"][f], dark_name("nlte_safe_interpolation.png"),
                     node="#5b9ae6", fill={"1": "#f08555", "2": "#b570c8"}, full="#21385a",
                     filled="#57431a", ink=INK, muted="#9ca4af", background="none")


def coverage_picture(T, G, rows, name, node, fill, full, filled, ink, muted, background):
    """The interactive map (safe_interpolation on) as a still picture, in the colours of one theme"""
    ng, nt = G.size, T.size
    inside = np.array([[all(rows[j][i] in "c12" for j in (g, g + 1) for i in (t, t + 1))
                        for t in range(nt - 1)] for g in range(ng - 1)])

    def is_in(g, t):
        return 0 <= g < ng - 1 and 0 <= t < nt - 1 and inside[g, t]

    # sizes follow the 760 x 500 drawing of the interactive map; one unit is 0.72 pt
    fig = plt.figure(figsize=(7.6, 5.0))
    a = fig.add_axes([48 / 760, 42 / 500, 698 / 760, 444 / 500])
    a.patch.set_alpha(0)
    for g in range(ng - 1):
        for t in range(nt - 1):
            if inside[g, t]:
                computed = all(rows[j][i] == "c" for j in (g, g + 1) for i in (t, t + 1))
                a.add_patch(plt.Rectangle((T[t], G[g]), T[t + 1] - T[t], G[g + 1] - G[g],
                                          color=full if computed else filled, lw=0))
    dash = dict(color=ink, lw=1.15, ls=(0, (3.8, 1.9)))
    for g in range(ng):
        for t in range(nt - 1):
            if is_in(g - 1, t) != is_in(g, t):
                a.plot(T[t : t + 2], [G[g], G[g]], **dash)
    for g in range(ng - 1):
        for t in range(nt):
            if is_in(g, t - 1) != is_in(g, t):
                a.plot([T[t], T[t]], G[g : g + 2], **dash)
    for g in range(ng):
        for t in range(nt):
            state = rows[g][t]
            used = any(is_in(j, i) for j in (g - 1, g) for i in (t - 1, t))
            if state == "c":
                a.plot(T[t], G[g], "s", color=node, ms=4.3, mew=0, zorder=3)
            elif state in "12" and used:
                a.plot(T[t], G[g], "o", color=fill[state], ms=9, mew=0, zorder=4)
                a.text(T[t], G[g], state, color="white", fontsize=6.5, fontweight="bold",
                       ha="center", va="center", zorder=5)
    a.set_xlim(8150, 2350)
    a.set_ylim(5.8, -0.8)
    a.set_xticks(range(8000, 2999, -1000))
    a.set_yticks(range(0, 6))
    for side in ("top", "right"):
        a.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        a.spines[side].set_color(muted)
    a.tick_params(color=muted, labelcolor=muted, labelsize=8.6)
    a.set_xlabel("Effective temperature (K)", color=muted, fontsize=8.6)
    a.set_ylabel("log g", color=muted, fontsize=8.6)
    fig.savefig(OUT / name, dpi=200, facecolor=background, transparent=background == "none")
    plt.close(fig)
    print("wrote", name, flush=True)


# --- spherical atmospheres ------------------------------------------------
def marcs_sph():
    grid = SavFile(setup_atmo().get("marcs2014.sav"), source="marcs2014.sav")
    return grid[grid.radius > 1]


def marcs_node(grid, teff, logg, monh=-0.75):
    i = np.flatnonzero((grid.teff == teff) & (grid.logg == logg) & (grid.monh == monh))
    a = grid[i[0]]
    used = np.flatnonzero(a.temp > 0)
    for name in ("rhox", "tau", "temp", "rho", "xna", "xne", "height"):
        setattr(a, name, getattr(a, name)[used])
    a.method, a.geom, a.depth = "embedded", "SPH", "RHOX"
    return a


def continuum(dll, lines, teff, logg, atmo, mu, wave):
    dll.InputLineList(lines)
    dll.InputModel(teff, logg, 1.5, atmo)
    dll.InputAbund(Abund(monh=-0.75, pattern="asplund2009"))
    dll.Ionization(0)
    dll.InputWaveRange(wave[0], wave[-1])
    dll.Opacity()
    _, _, inten, cont = dll.Transf(np.asarray(mu), wave=wave.copy(), accrt=1e-4)
    return np.asarray(inten), np.asarray(cont)


def rays_of(atmo, n_core, n_graze):
    """The rays PySME places with sme.mu_dynamic = True"""
    holder = type("S", (), {})()
    holder._atmo, holder.nmu_dyn, holder.mu = atmo, [n_core, n_graze], None
    atmo.ndep = len(atmo.height)
    Synthesizer.dynamically_update_mu(None, holder)
    return np.asarray(holder.mu)


def static_rays(n):
    return np.sqrt((np.arange(n)[::-1] + 0.5) / n)


def mu():
    """Left: where the rays sit on the whole disc of one extended giant; right: the flux error against log g"""
    grid, dll = marcs_sph(), SME_DLL()
    lines = ValdFile(str(HERE / "brackett_br10_br11.lin"))
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.5))

    logg = 0.5
    atmo = marcs_node(grid, 4500.0, logg)
    atmo.ndep = len(atmo.height)
    edge = (atmo.height[-1] + atmo.radius) / (atmo.height[0] + atmo.radius)
    dense = np.concatenate([[1.0], rays_of(atmo, 38, 37)])  # with the disc centre
    _, cont = continuum(dll, lines, 4500.0, logg, atmo, dense, np.arange(5170.0, 5171.0, 0.5))
    p, c = np.sqrt(1 - dense**2), cont[:, 0] / cont[:, 0].max()
    order = np.argsort(p)
    p, c = p[order], c[order]
    a = ax[0]
    a.semilogy(p, c, color=GREY, lw=1.5, label="intensity")
    for rays, marker, color, label, size in (
        (static_rays(7), "o", OLD, "default: 7 fixed rays", 11),
        (rays_of(atmo, 15, 15), "^", NEW, "mu_dynamic: 15 + 15 rays", 6),
    ):
        q = np.sqrt(1 - rays**2)
        a.plot(q, np.exp(np.interp(q, p, np.log(c))), marker, color=color, ms=size,
               mfc="none" if marker == "o" else color, mew=2 if marker == "o" else 1, label=label)
    a.axvline(edge, color="k", ls="--", lw=1, label="beyond: grazing rays")
    a.set_xlim(0, 1.02)
    a.set_title(f"Rays across the whole disc, log g = {logg}")
    a.set_xlabel("distance from disc centre / outer radius")
    a.set_ylabel("continuum intensity / centre")
    a.legend(fontsize=9, loc="lower left")

    wave = np.arange(5170.0, 5172.0 + 1e-9, 0.04)
    loggs = (0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5)
    err = {"static": [], "dynamic": []}
    for logg in loggs:
        atmo = marcs_node(grid, 4500.0, logg)
        atmo.ndep = len(atmo.height)
        flux = {}
        for key, rays in (("ref", rays_of(atmo, 38, 37)), ("static", static_rays(7)), ("dynamic", rays_of(atmo, 15, 15))):
            _, cont = continuum(dll, lines, 4500.0, logg, atmo, rays, wave)
            flux[key] = Synthesizer.integrate_flux(rays, cont, 1.0, 0.0, 0.0)
        for key in err:
            err[key].append(100 * np.median(flux[key] / flux["ref"] - 1))
        print("log g", logg, {k: round(v[-1], 3) for k, v in err.items()}, flush=True)
    a = ax[1]
    a.axhline(0, color="k", lw=0.6)
    a.plot(loggs, err["static"], "o-", color=OLD, lw=2, label="default: 7 fixed rays")
    a.plot(loggs, err["dynamic"], "^-", color=NEW, lw=2, label="mu_dynamic: 15 + 15 rays")
    a.set_xlabel("log g  (Teff 4500 K, [M/H] = -0.75)")
    a.set_ylabel("continuum flux error (%)")
    a.set_title("Error against 75 rays, 5170 A")
    a.legend(fontsize=9)
    save(fig, "mu_dynamic.png")


# --- spectra --------------------------------------------------------------
def spectrum(teff, logg, monh, linelist, wave, atmo="marcs2012.sav", **settings):
    sme = SME_Structure()
    sme.teff, sme.logg, sme.monh, sme.vmic, sme.vmac, sme.vsini = teff, logg, monh, 1.5, 2.0, 1.0
    sme.iptype, sme.ipres = "gauss", settings.pop("ipres", 40000.0)
    sme.atmo.method, sme.atmo.source = "grid", atmo
    sme.abund = Abund(pattern="asplund2009", monh=0.0)
    sme.linelist = linelist
    sme.wave = [wave]
    sme.normalize_by_continuum = True
    sme.vrad_flag = sme.cscale_flag = "none"
    for key, value in settings.items():
        target = sme
        *path, name = key.split("__")
        for step in path:
            target = getattr(target, step)
        setattr(target, name, value)
    return np.asarray(synthesize_spectrum(sme, linelist_mode="all").synth[0])


def two_panel(wave, first, second, labels, title, name):
    fig, ax = plt.subplots(2, 1, figsize=(10, 4.8), sharex=True, gridspec_kw=dict(height_ratios=[3, 1]))
    ax[0].plot(wave, first, color=OLD, lw=1.3, label=labels[0])
    ax[0].plot(wave, second, color=NEW, lw=1.3, label=labels[1])
    ax[0].set_ylabel("normalized flux")
    ax[0].set_title(title)
    ax[0].legend(fontsize=9, loc="lower left")
    ax[1].axhline(0, color="k", lw=0.5)
    ax[1].plot(wave, second - first, color="k", lw=0.9)
    ax[1].set_ylabel("difference")
    ax[1].set_xlabel("wavelength (A)")
    save(fig, name)


def hydrogen():
    lines = ValdFile(str(HERE / "brackett_br10_br11.lin"))
    wave = np.arange(16780.0, 16833.0, 0.1)
    fine = dict(ipres=100000.0, accwi=3e-4, accrt=3e-5)
    legacy = spectrum(5772, 4.44, 0.0, lines, wave, h_line_profile="legacy", **fine)
    new = spectrum(5772, 4.44, 0.0, lines, wave, **fine)
    two_panel(wave, legacy, new, ('h_line_profile = "legacy"', "default now (convolved)"),
              "Br 11 in the solar model", "hydrogen_br11.png")


def scattering():
    path = os.environ["PYSME_NUV_LINELIST"]
    wave = np.arange(3925.0, 3975.0, 0.05)
    base = spectrum(4500, 1.5, -2.5, ValdFile(path), wave, ipres=20000.0)
    coherent = spectrum(4500, 1.5, -2.5, ValdFile(path), wave, ipres=20000.0, continuum_scattering_mode=2)
    two_panel(wave, base, coherent, ("default (mode 0)", "continuum_scattering_mode = 2"),
              "Metal-poor giant, 4500 K, log g 1.5, [M/H] = -2.5: Ca H and K region", "scattering_mode2.png")


def sphtau():
    lines = ValdFile(str(HERE / "brackett_br10_br11.lin"))
    wave = np.arange(16795.0, 16818.0, 0.05)
    rhox = spectrum(4300, 1.2, -0.6, lines, wave, atmo="marcs2014.sav", ipres=45000.0,
                    atmo__geom="SPH", atmo__interp="RHOX", atmo__depth="RHOX")
    tau = spectrum(4300, 1.2, -0.6, lines, wave, atmo="marcs2014.sav", ipres=45000.0,
                   atmo__geom="SPH", atmo__interp="TAU", atmo__depth="TAU")
    two_panel(wave, rhox, tau, ("spherical on the RHOX scale", "spherical on the TAU scale"),
              "A giant between model nodes (4300 K, log g 1.2, [M/H] = -0.6), H band", "sph_tau.png")


if __name__ == "__main__":
    for step in sys.argv[1:]:
        globals()[step]()
