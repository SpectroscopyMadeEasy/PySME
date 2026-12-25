"""Experimental contribution functions on a prepared native transfer solution."""
from copy import deepcopy
import numpy as np


def _check_depth_scale(coordinate):
    # None: not yet chosen, the synthesis decides (and is checked again afterwards)
    if coordinate is not None and str(coordinate).upper() != "RHOX":
        raise NotImplementedError(
            "Spherical contribution functions require the RHOX depth scale, "
            f"got atmo.depth={coordinate!r}"
        )


def _flux_form(work, result, edges):
    """Disc-integrated form of a spherical result, with PySME's own ray weights."""
    from .synthesize import Synthesizer

    weights = Synthesizer.mu_area_weights(work.mu)
    flux = np.pi * np.einsum("r,wri->wi", weights, result["contributions"])
    boundary = np.pi * np.einsum("r,wr->w", weights, result["boundary"])
    out = dict(area_weights=weights, flux_contributions=flux, flux_boundary=boundary)
    tau = np.asarray(work.atmo.tau, dtype=float) if work.atmo.tau is not None else None
    if tau is not None and len(tau) == len(edges) and np.all(tau > 0) and np.all(np.diff(tau) > 0):
        log_tau = np.log10(tau)
        out.update(log_tau_edges=log_tau, flux_per_dex=flux / np.abs(np.diff(log_tau)))
    return out


def contribution_function(sme, kind="intensity", *, quadrature=24):
    """Prepare a private SME state and return native, unbroadened contributions.

    Returns a list of segment dictionaries with wavelength (Angstrom), depth,
    depth_coordinate, mu and contributions (wavelength, ray, depth). Spherical
    results are shell integrals with depth_edges; divide by the chosen edges'
    widths to obtain a density. Line depression also returns L, Q, N and boundary.
    Spherical results also carry the disc-integrated flux form: area_weights
    (the weights PySME's own flux integration uses for these rays),
    flux_contributions (wavelength, depth) and flux_boundary, so that
    flux_contributions.sum(-1) + flux_boundary is the continuum-minus-full flux
    (line depression) or the full flux (intensity). log_tau_edges is
    log10 of the model's reference optical depth (tau at atmo.wlstd, 5000 A
    for MARCS) at depth_edges, and flux_per_dex = flux_contributions /
    |diff(log_tau_edges)| is the disc-integrated contribution function per dex
    of that depth, the form used by Kravchenko et al. (2018).
    No observer-frame shifts, disc integration or instrumental broadening apply.
    The experimental interface may change.
    """
    if kind not in ("intensity", "line_depression"):
        raise ValueError("kind must be 'intensity' or 'line_depression'")
    from .synthesize import Synthesizer
    from .sme_synth import smelib_session
    if str(sme.atmo.geom).upper() == "SPH":
        _check_depth_scale(sme.atmo.depth)
    work = deepcopy(sme)
    work.specific_intensities_only = True
    work.normalize_by_continuum = False
    work.vrad_flag = "none"
    work.cscale_flag = "none"
    synth = Synthesizer()
    results = []
    # Preparation and diagnostics share one lock and the same DLL instance.
    with smelib_session():
        for segment in range(len(work.wran)):
            synth.synthesize_spectrum(work, segments=[segment],
                                      keep_line_opacity=True,
                                      linelist_mode="all")
            dll = synth.get_dll()
            wave = np.asarray(work.wint[segment], dtype=float)
            coordinate = work.atmo.depth
            edges = np.asarray(work.atmo[coordinate], dtype=float).copy()
            spherical = str(work.atmo.geom).upper() == "SPH"
            if spherical:
                _check_depth_scale(coordinate)
            result = dict(kind=kind, wavelength=wave.copy(), mu=np.array(work.mu),
                          depth_coordinate=coordinate,
                          intensity=np.asarray(work.sint[segment]).T.copy(),
                          continuum_intensity=np.asarray(work.cint[segment]).T.copy())
            if spherical:
                native = dll._GetLineDepressionContributionfunction(
                    wave, work.mu, len(edges), quadrature=quadrature)
                result.update(depth=(edges[:-1]+edges[1:])/2,
                              depth_edges=edges, representation="shell_integrals")
                if kind == "line_depression":
                    result.update(contributions=native.total, L=native.channels[..., 0, :],
                                  Q=native.channels[..., 4, :], N=native.channels[..., 5, :],
                                  boundary=native.boundary)
                else:
                    # Same native emission recurrence, with safe spherical folding.
                    result.update(contributions=native.channels[..., 3, :],
                                  continuum=native.channels[..., 2, :],
                                  boundary=native.metadata[..., 3],
                                  continuum_boundary=native.metadata[..., 2])
                result.update(native_metadata=native.metadata)
                result.update(_flux_form(work, result, edges))
            elif kind == "line_depression":
                raise NotImplementedError("Line depression currently requires a spherical atmosphere")
            else:
                full, continuum = dll.GetContributionfunction(work.mu, wave)
                result.update(depth=edges, contributions=full, continuum=continuum,
                              representation="native_intensity_contribution")
            results.append(result)
    return results
