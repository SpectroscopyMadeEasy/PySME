"""Regenerate the figures of the features page (docs/features/index.md) in docs/_static/features.

Run with an installed PySME that has these features:

    python docs/features/make_figures.py nlte rays hydrogen scattering sphtau mu_error

The atmosphere grids come from PySME's large file storage. The NLTE figures read
the Ca grid (set PYSME_CA_GRID to its path, or let PySME locate it), and the
scattering figure needs a VALD line list for 3920-3980 A (PYSME_NUV_LINELIST).
"""
import logging
import os
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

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


def save(fig, name):
    fig.tight_layout()
    fig.savefig(OUT / name, dpi=130, facecolor="white")
    plt.close(fig)
    print("wrote", name, flush=True)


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


def nlte():
    old, new = ca_grid(False), ca_grid(True)
    T, G, Z = new._teff, new._grav, new._feh
    f = int(np.argmin(abs(Z)))
    x = int(np.argmin(abs(new._xfe)))
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.8), gridspec_kw=dict(width_ratios=[1.35, 1]))
    a = ax[0]
    warm = np.nonzero(T >= 3000)[0]
    for gi in range(G.size):
        for ti in warm:
            if new._node_is_computed(f, gi, ti, x):
                a.plot(T[ti], G[gi], "s", color=OLD, ms=4)
            elif new._fill_estimate(f, gi, ti, x) is not None:
                a.plot(T[ti], G[gi], "o", color=NEW, ms=9)
    a.plot([], [], "s", color=OLD, label="computed node")
    a.plot([], [], "o", color=NEW, label="not computed, filled from neighbours")
    a.set_xlim(8150, 2900)
    a.set_ylim(5.8, -0.8)
    a.set_xlabel("Teff (K)")
    a.set_ylabel("log g")
    a.set_title("Ca NLTE grid, [M/H] = 0 (blank: no model, LTE)")
    a.legend(loc="upper left", fontsize=9)
    gi = int(np.argmin(abs(G - 3.5)))
    atmo = {"rhox": new._depth[f, gi, int(np.argmin(abs(T - 6750)))]}
    teff = np.linspace(6750, 7250, 21)
    b_old = np.array([old.get(0.0, t, G[gi], Z[f], atmo) for t in teff])
    b_new = np.array([new.get(0.0, t, G[gi], Z[f], atmo) for t in teff])
    depth, level = np.unravel_index(np.argmax(np.abs(np.log10(b_old[10]) - np.log10(b_new[10]))), b_old[10].shape)
    a = ax[1]
    a.plot(teff, b_old[:, depth, level], "-", color=OLD, lw=2, label="default: fill value b = 1 used as data")
    a.plot(teff, b_new[:, depth, level], "-", color=NEW, lw=2.5, label="safe_interpolation = True")
    a.axvline(7000, color=GREY, ls=":", lw=1)
    a.text(7005, 0.03, "7000 K node\nnot computed", color=GREY, fontsize=9, transform=a.get_xaxis_transform())
    a.set_yscale("log")
    a.set_xlabel("Teff (K)")
    a.set_ylabel("departure coefficient b")
    a.set_title("One Ca level, log g = 3.5 (largest difference)")
    a.legend(fontsize=9)
    save(fig, "nlte_safe_interpolation.png")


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


def rays():
    grid, dll = marcs_sph(), SME_DLL()
    lines = ValdFile(str(HERE / "brackett_br10_br11.lin"))
    wave = np.arange(5170.0, 5171.0, 0.5)
    fig, ax = plt.subplots(1, 2, figsize=(13, 4.6))
    for a, logg in zip(ax, (0.5, 3.0)):
        atmo = marcs_node(grid, 4500.0, logg)
        atmo.ndep = len(atmo.height)
        top = atmo.height[0] + atmo.radius
        edge = (atmo.height[-1] + atmo.radius) / top
        dense = rays_of(atmo, 38, 37)
        _, cont = continuum(dll, lines, 4500.0, logg, atmo, dense, wave)
        p, c = np.sqrt(1 - dense**2), cont[:, 0] / cont[:, 0].max()
        order = np.argsort(p)
        p, c = p[order], c[order]
        a.semilogy(p, c, color=GREY, lw=1.5, label="intensity (75 rays)")
        for mu, marker, color, label, size in (
            (static_rays(7), "o", OLD, "default: 7 fixed rays", 10),
            (rays_of(atmo, 15, 15), "^", NEW, "mu_dynamic: 15 + 15 rays", 6),
        ):
            q = np.sqrt(1 - mu**2)
            a.plot(q, np.interp(q, p, c), marker, color=color, ms=size,
                   mfc="none" if marker == "o" else color, mew=2 if marker == "o" else 1, label=label)
        a.axvline(edge, color="k", ls="--", lw=1)
        a.set_xlim(edge - 0.35 * (1 - edge), 1.0005)
        a.set_title(f"log g = {logg}: outer edge of the star")
        a.set_xlabel("distance from disk centre / outer radius")
    ax[0].set_ylabel("continuum intensity / centre")
    ax[0].legend(fontsize=9, loc="lower left")
    save(fig, "mu_dynamic_rays.png")


def mu_error():
    grid, dll = marcs_sph(), SME_DLL()
    lines = ValdFile(str(HERE / "brackett_br10_br11.lin"))
    wave = np.arange(5170.0, 5172.0 + 1e-9, 0.04)
    loggs = (0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5)
    err = {"static": [], "dynamic": []}
    for logg in loggs:
        atmo = marcs_node(grid, 4500.0, logg)
        atmo.ndep = len(atmo.height)
        flux = {}
        for key, mu in (("ref", rays_of(atmo, 38, 37)), ("static", static_rays(7)), ("dynamic", rays_of(atmo, 15, 15))):
            _, cont = continuum(dll, lines, 4500.0, logg, atmo, mu, wave)
            flux[key] = Synthesizer.integrate_flux(mu, cont, 1.0, 0.0, 0.0)
        for key in err:
            err[key].append(100 * np.median(flux[key] / flux["ref"] - 1))
        print("log g", logg, {k: round(v[-1], 3) for k, v in err.items()}, flush=True)
    fig, a = plt.subplots(figsize=(6.5, 4.6))
    a.axhline(0, color="k", lw=0.6)
    a.plot(loggs, err["static"], "o-", color=OLD, lw=2, label="default: 7 fixed rays")
    a.plot(loggs, err["dynamic"], "^-", color=NEW, lw=2, label="mu_dynamic: 15 + 15 rays")
    a.set_xlabel("log g  (Teff 4500 K, [M/H] = -0.75)")
    a.set_ylabel("continuum flux error (%)")
    a.set_title("Error against 75 rays, 5170 A")
    a.legend(fontsize=9)
    save(fig, "mu_dynamic_error.png")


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
