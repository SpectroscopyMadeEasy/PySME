# -*- coding: utf-8 -*-
"""
Calculates the spectrum, based on a set of stellar parameters
And also determines the best fit parameters
"""

import json
import logging
import warnings
from numbers import Number, Real
from os.path import splitext

import numpy as np
from scipy.constants import speed_of_light
from scipy.optimize import OptimizeWarning, least_squares
from scipy.optimize._numdiff import approx_derivative
from scipy.stats import norm
from tqdm import tqdm

from . import __file_ending__
from .abund import Abund
from .atmosphere.atmosphere import AtmosphereError
from .atmosphere.krzfile import KrzFile
from .atmosphere.savfile import SavFile
from .large_file_storage import setup_lfs
from .isotopes import IsotopeMixture, validate_ratio_lines
from .isotopes.mixture import parse_ratio_parameter
from .nlte import DirectAccessFile
from .sme import MASK_VALUES
from .sme_synth import serialized_smelib_session
from .synthesize import Synthesizer, _normalize_line_precompute_database_arg
from . import util
from .util import print_to_log

# # Debug usage
# from memory_profiler import profile

logger = logging.getLogger(__name__)

clight = speed_of_light * 1e-3  # km/s
warnings.filterwarnings("ignore", category=OptimizeWarning)


def _format_log_value(value, precision=4):
    def _format_nested(obj):
        if isinstance(obj, list):
            return "[" + ", ".join(_format_nested(item) for item in obj) + "]"
        if isinstance(obj, Real) and np.isfinite(obj):
            return f"{float(obj):.{precision}f}"
        return str(obj)

    if isinstance(value, Real) and np.isfinite(value):
        return f"{float(value):.{precision}f}"

    arr = np.asarray(value)
    if arr.ndim == 0:
        try:
            scalar = float(arr)
        except (TypeError, ValueError):
            return str(value)
        if np.isfinite(scalar):
            return f"{scalar:.{precision}f}"
        return str(value)

    try:
        return _format_nested(np.asarray(arr, dtype=float).tolist())
    except (TypeError, ValueError):
        return str(value)


def _is_abund_parameter(name):
    return str(name).strip().casefold().startswith("abund")


def _is_wavelength_parameter(name):
    """True for the wavelength of a line, 'linelist n wlcent'."""
    words = str(name).casefold().split()
    return len(words) == 3 and words[0] == "linelist" and words[2] == "wlcent"


def _get_abund_element(name):
    parts = str(name).strip().split()
    if len(parts) < 2 or parts[0].casefold() != "abund":
        raise ValueError(f"Could not parse abundance parameter name {name!r}")
    return parts[1].capitalize()


def _uses_metallicity_scaled_pattern(sme, element):
    return sme.abund.elem_dict[element] >= 2 and sme.monh is not None


def _get_solve_parameter_value(sme, name):
    """Return parameter value in the solver's internal scale.

    Free abundances are handled in abundance-pattern scale for now, because the
    existing ``SME_Structure.__setitem__`` abundance path writes into the
    underlying pattern rather than the effective abundance after ``[M/H]``.
    """
    if _is_abund_parameter(name):
        element = _get_abund_element(name)
        pattern = sme.abund.get_pattern(type="H=12", raw=True)
        return pattern[sme.abund.elem_dict[element]]
    return sme[name]


def _set_solve_parameter_value(sme, name, value):
    """Write parameter value using the solver's internal scale."""
    sme[name] = value


def _to_pattern_abundance_bound(sme, element, value):
    if _uses_metallicity_scaled_pattern(sme, element):
        return value - sme.monh
    return value


class VariableNumber(np.lib.mixins.NDArrayOperatorsMixin):
    """
    This is essentially a pointer to the value, but will interact with operators
    as though it was the value. This is useful to pass one f_scale parameter
    to the least squares fit, that can then be modified during the iterations.
    """

    def __init__(self, value):
        self.value = value

    _HANDLED_TYPES = (np.ndarray, Number)

    def __array_ufunc__(self, ufunc, method, *inputs, **kwargs):
        out = kwargs.get("out", ())
        for x in inputs + out:
            # Only support operations with instances of _HANDLED_TYPES.
            # Use ArrayLike instead of type(self) for isinstance to
            # allow subclasses that don't override __array_ufunc__ to
            # handle ArrayLike objects.
            if not isinstance(x, self._HANDLED_TYPES + (VariableNumber,)):
                return NotImplemented

        # Defer to the implementation of the ufunc on unwrapped values.
        inputs = tuple(x.value if isinstance(x, VariableNumber) else x for x in inputs)
        if out:
            kwargs["out"] = tuple(
                x.value if isinstance(x, VariableNumber) else x for x in out
            )
        result = getattr(ufunc, method)(*inputs, **kwargs)

        if type(result) is tuple:
            # multiple return values
            return result
        elif method == "at":
            # no return value
            return None
        else:
            # one return value
            return result


class SME_Solver:
    def __init__(self, filename=None, restore=False):
        self.config, self.lfs_atmo, self.lfs_nlte = setup_lfs()
        self.synthesizer = Synthesizer(
            config=self.config,
            lfs_atmo=self.lfs_atmo,
            lfs_nlte=self.lfs_nlte,
        )

        # Various parameters to keep track of during solving
        self.filename = filename
        self.iteration = 0
        self.parameter_names = []
        self.update_linelist = False
        self.derived_param = None
        self._prepare_abundance_synthesis = False
        self._smelib_state_prepared = False
        self._prepared_mixture = None
        self._ratio_parameters = {}
        self._ratio_reference = None
        self._single_family = set()
        self._latest_residual = None
        self._latest_jacobian = None
        self.restore = restore
        self._ignore_backup_history = False
        self.f_scale = 0.2
        # For displaying the progressbars
        self.progressbar = None
        self.progressbar_jacobian = None

    @property
    def nparam(self):
        return len(self.parameter_names)

    @property
    def _checkpoint_filename(self):
        return splitext(self.filename)[0] + "_iter.json"

    def _ignore_checkpoint(self, exc):
        self._ignore_backup_history = True
        logger.warning("Ignoring backup %s: %s", self._checkpoint_filename, exc)

    def _read_checkpoint(self, *, ordinary, warn):
        try:
            with open(self._checkpoint_filename) as f:
                data = json.load(f)
            if not isinstance(data, dict) or not data:
                raise ValueError("expected a nonempty checkpoint object")
            iteration = None
            # The legacy writer could append iterations to a flat map. Its
            # ordinary flat-file pass still used the top-level parameter names.
            iteration_keys = [key.isdecimal() for key in data]
            if all(iteration_keys):
                iteration = max(int(key) for key in data)
                data = data[str(iteration)]
            elif any(iteration_keys) and not ordinary:
                raise ValueError("mixed parameter names and iteration keys")
            if not isinstance(data, dict):
                raise ValueError("expected a mapping of parameter names to values")
            return iteration, data
        except Exception as exc:
            if warn:
                self._ignore_checkpoint(exc)
            return None

    def restore_func(self, sme, *, flat_names=None, history_only=False):
        # Ordinary fits retry the file after computing p0. Report read errors
        # there, so a corrupt or absent file produces just one warning.
        checkpoint = self._read_checkpoint(
            ordinary=flat_names is not None or history_only or not self._ratio_parameters,
            warn=flat_names is None,
        )
        if checkpoint is None:
            return sme
        iteration, entry = checkpoint
        if history_only and iteration is None:
            return sme
        names = self.parameter_names
        if flat_names is not None:
            if iteration is not None:
                return sme
            # The original flat-file pass used the caller's exact spelling and
            # stopped at the first absent key, before computing bounds.
            names = []
            for name in flat_names:
                if name not in entry:
                    break
                names.append(name)
        if flat_names is not None or (iteration is not None and not self._ratio_parameters):
            entry = {name: entry[name] for name in (*names, "isotopes") if name in entry}
        try:
            self._restore_checkpoint_entry(sme, entry, names)
        except Exception as exc:
            self._ignore_checkpoint(exc)
        else:
            self._ignore_backup_history = False
            if self._ratio_parameters and iteration is not None:
                self.iteration = iteration
            logger.warning("Restoring existing backup data from %s", self._checkpoint_filename)
        return sme

    def _restore_checkpoint_entry(self, sme, entry, names):
        entry = {key.casefold(): value for key, value in entry.items()}
        values = {p: entry[p.casefold()] for p in names if p.casefold() in entry}
        if not values and "isotopes" not in entry:
            raise ValueError("no matching fit parameters")
        for p, value in values.items():
            if isinstance(value, bool) or not isinstance(value, Real) or not np.isfinite(value):
                raise ValueError(f"invalid checkpoint value for {p}")

        # Validate mixture compatibility off the live structure. A serialized
        # mixture is authoritative, including its pivot and unfitted fractions.
        mixture = sme.isotopes
        if "isotopes" in entry:
            mixture = IsotopeMixture.from_dict(entry["isotopes"])
        ratios = {p: ratio for p in names if (ratio := parse_ratio_parameter(p))}
        if ratios and ("isotopes" in entry or any(p in values for p in ratios)):
            trial = mixture.copy()
            for p, ratio in ratios.items():
                if p not in values and "isotopes" not in entry:
                    continue
                q = trial.get_q(*ratio)
                value = values.pop(p, q)
                if "isotopes" in entry and not np.isclose(q, value, rtol=0., atol=1e-12):
                    raise ValueError(f"checkpoint mixture disagrees with {p}")
                trial.set_q(*ratio, value)
            if "isotopes" not in entry:
                mixture = trial

        # Restore matching scalars on their solver scale. Roll back earlier
        # setters if a later value is incompatible with the current structure.
        previous = {}
        try:
            for p, value in values.items():
                previous[p] = _get_solve_parameter_value(sme, p)
                _set_solve_parameter_value(sme, p, value)
        except Exception:
            for p in reversed(previous):
                _set_solve_parameter_value(sme, p, previous[p])
            raise
        sme.isotopes = mixture

    def backup(self, sme):
        fname = self._checkpoint_filename
        data = {}
        if not self._ignore_backup_history:
            try:
                with open(fname) as f:
                    history = json.load(f)
                if isinstance(history, dict) and all(k.isdecimal() for k in history):
                    data = history
            except Exception:
                pass
        entry = {
            fp: _get_solve_parameter_value(sme, fp) for fp in self.parameter_names
        }
        if sme.isotopes is not None:
            entry["isotopes"] = sme.isotopes.to_dict()
        data[str(self.iteration)] = entry
        try:
            with open(fname, "w") as f:
                json.dump(data, f)
            self._ignore_backup_history = False
        except:
            pass

    def _residuals(
        self,
        param,
        sme,
        spec,
        uncs,
        mask,
        segments="all",
        isJacobian=False,
        final=False,
        linelist_mode="all",
        smelib_lineinfo_mode=0,
        line_precompute_database=None,
        cdr_database=None,
        cdr_create=False,
        keep_line_opacity=False,
        vbroad_expend_ratio=2,
        **_,
    ):
        """
        Calculates the synthetic spectrum with sme_func and
        returns the residuals between observation and synthetic spectrum

        residual = (obs - synth) / uncs

        Parameters
        ----------
        param : list(float) of size (n,)
            parameter values to use for synthetic spectrum, order is the same as names
        names : list(str) of size (n,)
            names of the parameters to set, as defined by SME_Struct
        sme : SME_Struct
            sme structure holding all relevant information for the synthetic spectrum generation
        spec : array(float) of size (m,)
            observed spectrum
        uncs : array(float) of size (m,)
            uncertainties of the observed spectrum
        mask : array(bool) of size (k,)
            mask to apply to the synthetic spectrum to select the same points as spec
            The size of the synthetic spectrum is given by sme.wave
            then mask must have the same size, with m True values
        isJacobian : bool, optional
            Flag to use when within the calculation of the Jacobian (default: False)
        fname : str, optional
            filename of the intermediary product (default: "sme.npy")
        fig : Figure, optional
            plotting interface, fig.add(x, y, title) will be called each non jacobian iteration

        Returns
        -------
        resid : array(float) of size (m,)
            residuals of the synthetic spectrum
        """
        update = not isJacobian
        save = not isJacobian and self.filename is not None
        reuse_wavelength_grid = isJacobian and not self._ratio_parameters
        radial_velocity_mode = "robust" if not isJacobian else "fast"

        # change parameters
        if self._ratio_reference is not None:
            # Reconstruct each trial from the same fixed fractions. In a
            # multi-isotope element the unfitted ratios must have no history
            # of how many times another column was perturbed.
            sme.isotopes = self._ratio_reference.copy()
        for name, value in zip(self.parameter_names, param):
            if self.derived_param is not None:
                if name in self.derived_param.keys():
                    raise ValueError(f"fitting parameter {name} cannot be also in derived parameter.")
            _set_solve_parameter_value(sme, name, value)
        # change derived parameters
        if self.derived_param is not None:
            for name in self.derived_param.keys():
                if _is_abund_parameter(name):
                    abund_name = _get_abund_element(name)
                    sme.abund[abund_name] = self.derived_param[name](sme) - sme.monh
                else:
                    sme[name] = self.derived_param[name](sme)

        synth_values = [
            f"{name}={_format_log_value(value)}"
            for name, value in zip(self.parameter_names, param)
        ]
        if self.derived_param is not None:
            for name in self.derived_param.keys():
                if _is_abund_parameter(name):
                    abund_name = _get_abund_element(name)
                    derived_value = sme.abund[abund_name] + sme.monh
                else:
                    derived_value = sme[name]
                synth_values.append(f"{name}(derived)={_format_log_value(derived_value)}")
        logger.info(
            "Synthesizing %s with values %s",
            "jacobian" if isJacobian else "residual",
            ", ".join(synth_values),
        )
        mixture = None
        if self._prepare_abundance_synthesis and sme.isotopes is not None:
            mixture = sme.isotopes.to_dict()
        reuse_prepared_state = (
            self._prepare_abundance_synthesis
            and self._smelib_state_prepared
            and mixture == self._prepared_mixture
        )

        # Run spectral synthesis. For an abundance-only fit, the first call
        # installs the complete line-list/model state and later calls update
        # only abundances and the EOS before recomputing opacity and transfer.
        try:
            result = self.synthesizer.synthesize_spectrum(
                sme,
                updateStructure=update,
                reuse_wavelength_grid=reuse_wavelength_grid,
                segments=segments,
                passLineList=not reuse_prepared_state,
                passAtmosphere=not reuse_prepared_state,
                passAbund=reuse_prepared_state,
                updateLineList=self.update_linelist,
                radial_velocity_mode=radial_velocity_mode,
                linelist_mode=linelist_mode,
                smelib_lineinfo_mode=smelib_lineinfo_mode,
                line_precompute_database=line_precompute_database,
                cdr_database=cdr_database,
                cdr_create=cdr_create,
                keep_line_opacity=keep_line_opacity,
                vbroad_expend_ratio=vbroad_expend_ratio,
            )
        except AtmosphereError as ae:
            self._smelib_state_prepared = False
            # Something went wrong (left the grid? Don't go there)
            # If returned value is not finite, the fit algorithm will not go there
            logger.debug(ae)
            return np.full(spec.size, np.inf)
        except Exception:
            self._smelib_state_prepared = False
            raise
        else:
            if self._prepare_abundance_synthesis:
                self._smelib_state_prepared = True
                self._prepared_mixture = mixture

        segments = Synthesizer.check_segments(sme, segments)

        # Get the correct results for the comparison
        synth = sme.synth if update else result[1]
        synth = synth[segments]
        synth = synth[mask] if mask is not None else synth

        if sme.telluric is not None:
            tell = sme.telluric[segments]
            tell = tell[mask] if mask is not None else tell
            synth = synth * tell

        resid = (synth - spec) / (uncs)
        resid = resid.ravel()
        resid = np.nan_to_num(resid, copy=False)

        # Update progress bars
        if isJacobian:
            self.progressbar_jacobian.update(1)
        elif not final:
            self.progressbar.total += 1
            self.progressbar.update(1)

        if not isJacobian:
            # Update f_scale
            # self.f_scale.value = np.percentile(np.abs(resid), 95)
            # print(self.f_scale.value)
            # Save result for jacobian
            self._latest_residual = resid
            if not final:
                self.iteration += 1
        logger.debug("%s", {n: f"{v:.3f}" for n, v in zip(self.parameter_names, param)})

        # Also save intermediary results, because we can
        if save:
            self.backup(sme)

        return resid

    def _jacobian(
        self,
        param,
        *args,
        bounds=None,
        segments="all",
        step_sizes=None,
        method="2-point",
        linelist_mode='all',
        smelib_lineinfo_mode=0,
        line_precompute_database=None,
        cdr_database=None,
        cdr_create=False,
        keep_line_opacity=False,
        vbroad_expend_ratio=2,
        **_,
    ):
        """
        Approximate the jacobian numerically
        The calculation is the same as "2-point"
        but we can tell residuals that we are within a jacobian.

        Note that when we reuse the wavelength grid, the results are
        slightly different for reasons(?). Therefore the step size should
        be larger than those differences, which is why we specify the
        step size for each parameter.
        """
        self.progressbar_jacobian.reset()

        # Here we replace the scipy version of approx_derivative with our own
        # The only difference being that we use Multiprocessing for the jacobian
        g = approx_derivative(
            self._residuals,
            param,
            method=method,
            # This feels pretty bad, passing the latest synthetic spectrum
            # by reference as a parameter of the residuals function object
            f0=self._latest_residual,
            abs_step=step_sizes,
            bounds=bounds,
            args=args,
            kwargs={
                "isJacobian": True,
                "segments": segments,
                "linelist_mode": linelist_mode,
                "smelib_lineinfo_mode": smelib_lineinfo_mode,
                "line_precompute_database": line_precompute_database,
                "cdr_database": cdr_database,
                "cdr_create": cdr_create,
                "keep_line_opacity": keep_line_opacity,
                "vbroad_expend_ratio": vbroad_expend_ratio,
            },
        )

        if not np.all(np.isfinite(g)):
            g[~np.isfinite(g)] = 0
            logger.warning(
                "Some derivatives are non-finite, setting them to zero. "
                "Final uncertainties will be inaccurate. "
                "You might be running into the boundary of the grid"
            )
        self._latest_jacobian = np.copy(g)
        return g

    def get_bounds(self, sme):
        """
        Create Bounds based on atmosphere grid and general rules

        Note that bounds define by definition a cube in the parameter space,
        but the grid might not be a cube. I.e. Not all combinations of teff, logg, monh are valid
        This method will choose the outerbounds of that space as the boundary, which means that
        we can still run into problems when interpolating the atmospheres

        Parameters
        ----------
        param_names : array(str)
            names of the parameters to vary
        sme : SME_Structure
            sme structure to get bounds for

        Raises
        ------
        IOError
            If the atmosphere file can't be read, allowed types
            are IDL savefiles (.sav), and .krz files

        Returns
        -------
        bounds : dict
            Bounds for the given parameters
        """

        bounds = {}

        # Create bounds based on atmosphere grid
        if (
            "teff" in self.parameter_names
            or "logg" in self.parameter_names
            or "monh" in self.parameter_names
        ):
            if sme.atmo.method == "grid":
                atmo_source = sme.atmo.source
                _, ext = splitext(atmo_source)
                atmo_file = self.lfs_atmo.get(atmo_source)

                if ext == ".sav":
                    atmo_grid = SavFile(
                        atmo_file, source=atmo_source, lfs=self.lfs_atmo
                    )

                    teff = np.unique(atmo_grid.teff)
                    teff = np.min(teff), np.max(teff)
                    bounds["teff"] = teff

                    logg = np.unique(atmo_grid.logg)
                    logg = np.min(logg), np.max(logg)
                    bounds["logg"] = logg

                    monh = np.unique(atmo_grid.monh)
                    monh = np.min(monh), np.max(monh)
                    bounds["monh"] = monh
                elif ext == ".krz":
                    # krz atmospheres are fixed to one parameter set
                    # allow just "small" area around that
                    atmo = KrzFile(atmo_file, source=atmo_source)
                    bounds["teff"] = atmo.teff - 500, atmo.teff + 500
                    bounds["logg"] = atmo.logg - 1, atmo.logg + 1
                    bounds["monh"] = atmo.monh - 1, atmo.monh + 1
                else:
                    raise IOError(f"File extension {ext} not recognized")
            if sme.atmo.method == "embedded":
                atmo = sme.atmo
                bounds["teff"] = atmo.teff - 500, atmo.teff + 500
                bounds["logg"] = atmo.logg - 1, atmo.logg + 1
                bounds["monh"] = atmo.monh - 1, atmo.monh + 1
        # Add generic bounds
        bounds.update(
            {
                "vmic": [0, clight],
                "vmac": [0, clight],
                "vsini": [0, clight],
                "ipres": [1, 500_000],
            }
        )
        # bounds.update({"abund %s" % el: [-10, 11] for el in abund_elem})

        result = np.array([[-np.inf, np.inf]] * self.nparam)
        solar = Abund.solar()
        for i, name in enumerate(self.parameter_names):
            if name[:5].lower() == "abund":
                element = name[5:].strip().capitalize()
                if element in sme.nlte.elements:
                    fname = sme.nlte.grids[element]
                    fname = self.lfs_nlte.get(fname)
                    grid = DirectAccessFile(fname)
                    available = grid["abund"]
                    xmin, xmax = available.min(), available.max()
                    xmin += solar[element]
                    xmax += solar[element]
                    xmin = _to_pattern_abundance_bound(sme, element, xmin)
                    xmax = _to_pattern_abundance_bound(sme, element, xmax)
                    if xmin == xmax:
                        xmin -= 1
                        xmax += 1
                    result[i] = [xmin, xmax]
                else:
                    result[i] = [-10, 11]
            elif name[:8].lower() == "linelist":
                if "excit" in name.lower():
                    value = sme.linelist[int(name.split()[1])]["excit"][0]
                    result[i] = [value - 0.005, value + 0.005]
                else:
                    result[i] = [-np.inf, np.inf]
            elif parse_ratio_parameter(name):
                result[i] = [0., 3.]
            else:
                result[i] = bounds[name]

        result = result.T

        if len(result) > 0:
            return result
        else:
            return [-np.inf, np.inf]

    def get_scale(self):
        """
        Returns scales for each parameter so that values are on order ~1

        Parameters
        ----------
        param_names : list(str)
            names of the parameters

        Returns
        -------
        scales : list(float)
            scales of the parameters in the same order as input array
        """

        # The only parameter we want to scale right now is temperature,
        # as it is orders of magnitude larger than all others
        scales = {"teff": 1000}
        scales = [
            scales[name] if name in scales.keys() else 1
            for name in self.parameter_names
        ]
        return scales

    def get_step_sizes(self, parameter_names):
        steps = {
            "teff": 10,
            "logg": 0.01,
            "monh": 0.01,
            "vmic": 0.01,
            "vmac": 0.1,
            "vsini": 0.05,
            "vrad": 0.05,
            "gam6": 0.02,
            "ipres": 1000,
        }
        step_sizes = []
        for param in parameter_names:
            if param in steps.keys():
                step_sizes += [steps[param]]
            elif _is_abund_parameter(param) or parse_ratio_parameter(param):
                step_sizes += [0.01]
            elif _is_wavelength_parameter(param):
                # in A; the step has to be small compared with the line width
                step_sizes += [0.001]
            elif param.startswith("linelist"):
                if "excit" in param:
                    step_sizes += [0.001]
                else:
                    step_sizes += [0.2]
            else:
                step_sizes += [0.001]
        step_sizes = np.asarray(step_sizes)
        return step_sizes

    def get_default_values(self, sme):
        """Default parameter values for each name"""
        d = {"teff": 5778, "logg": 4.4, "monh": 0, "vmac": 1, "vmic": 1}
        d.update({f"{el} abund": v for el, v in Abund.solar()().items()})

        def default(name):
            logger.info("No value for %s set, using default value %s", name, d[name])
            return d[name]

        values = [
            _get_solve_parameter_value(sme, s)
            if _get_solve_parameter_value(sme, s) is not None
            else default(s)
            for s in self.parameter_names
        ]
        return np.array(values)

    @staticmethod
    def estimate_uncertainties(resid, deriv):
        """
        Estimate the uncertainties by fitting the cumulative distribution of
        derivative / uncertainties vs. residual / derivative
        with the generalized normal distribution and use the 68% percentile
        as the 1 sigma approximation for a normally distributed variable

        Parameters
        ----------
        unc : array of shape (n,)
            uncertainties
        resid : array of shape (n,)
            residuals of the least squares fit
        deriv : array of shape (n, p)
            derivatives (jacobian) of the least squares fit for each parameter

        Returns
        -------
        freep_unc : array of shape (p,)
            uncertainties for each free paramater, in the same order as self.parameter_names
        """

        nparameters = deriv.shape[1]
        freep_unc = np.zeros(nparameters)

        for i in range(nparameters):
            pder = deriv[:, i]
            idx = pder != 0
            idx &= np.isfinite(pder)

            if np.count_nonzero(idx) <= 5:
                logger.warning(
                    "Not enough data points with a suitable derivative "
                    "to determine the uncertainties"
                )
                continue
            # Sort pixels according to the change of the i
            # parameter needed to match the observations
            idx_sort = np.argsort(resid[idx] / pder[idx])
            ch_x = resid[idx][idx_sort] / pder[idx][idx_sort]
            # Weights of the individual pixels also sorted
            # uncertainties are already included in pder / unc[idx][idx_sort]
            ch_y = np.abs(pder[idx][idx_sort])
            # Cumulative weights
            ch_y = np.cumsum(ch_y)
            # Normalized cumulative weights
            ch_y /= ch_y[-1]

            # hmed = np.interp(0.5, ch_y, ch_x)
            interval = np.interp([0.16, 0.84], ch_y, ch_x)
            sigma_estimate = (interval[1] - interval[0]) / 2
            freep_unc[i] = sigma_estimate

        return freep_unc

    def update_fitresults(self, sme, result, segments, bounds=None, step_sizes=None):
        # Update SME structure
        sme.fitresults.clear()

        popt = result.x
        sme.fitresults.values = popt
        sme.fitresults.parameters = self.parameter_names

        # Determine the covariance
        # hessian == fisher information matrix
        if self._ratio_parameters:
            # Avoid squaring the condition number before computing covariance.
            inverse = np.linalg.pinv(result.jac)
            covar = inverse @ inverse.T
        else:
            fisher = result.jac.T.dot(result.jac)
            covar = np.linalg.pinv(fisher)
        sig = np.sqrt(covar.diagonal())

        # Update fitresults
        sme.fitresults.covariance = covar
        sme.fitresults.gradient = result.grad
        sme.fitresults.derivative = result.jac
        sme.fitresults.residuals = (
            (sme.spec[segments] - sme.synth[segments]) / sme.uncs[segments]
        )[sme.mask_line[segments]]
        sme.fitresults.chisq = np.sum(sme.fitresults.residuals ** 2) / (
            result.fun.size - len(self.parameter_names)
        )
        sme.fitresults.iterations = self.iteration

        sme.fitresults.formal_uncertainties = sig
        sme.fitresults.fit_uncertainties = sig * np.sqrt(sme.fitresults.chisq)

        try:
            sme.fitresults.uncertainties = self.estimate_uncertainties(
                sme.fitresults.residuals,
                sme.fitresults.derivative,
            )
        except:
            logger.warning(
                "Could not determine the uncertainties from the probability "
                "distribution, using fit uncertainties instead"
            )
            sme.fitresults.uncertainties = sme.fitresults.fit_uncertainties
        if self._ratio_parameters:
            self._flag_ratio_uncertainties(sme.fitresults, result, bounds, step_sizes)
        return sme

    def _flag_ratio_uncertainties(self, fit, result, bounds, step_sizes):
        """Suppress unidentifiable errors and summarize ratios using formal errors."""
        condition = fit.jacobian_condition
        singular = not np.isfinite(condition) or condition >= 1 / np.sqrt(np.finfo(float).eps)
        logger.info("Weighted Jacobian condition number %.6g", condition)
        invalid = result.active_mask != 0
        if singular:
            invalid[:] = True
        fit.ratio_flags = {}
        lo, hi = bounds
        distance = np.minimum(result.x - lo, hi - result.x)
        near_bound = distance <= np.abs(step_sizes)
        for name, (element, _, _) in self._ratio_parameters.items():
            i = self.parameter_names.index(name)
            flags = []
            if singular:
                flags.append("near-singular Jacobian")
            if name in self._single_family:
                flags.append("single isotope family")
            if result.active_mask[i]:
                flags.append("at bound")
            elif near_bound[i]:
                flags.append("within one difference step of bound")
            for j, other in enumerate(self.parameter_names):
                if other.casefold() == f"abund {element.lower()}":
                    if result.active_mask[j]:
                        flags.append(f"abund {element} at bound")
                    if name in self._single_family:
                        invalid[j] = True
            fit.ratio_flags[name] = flags
            if flags:
                invalid[i] = True

        for errors in (fit.formal_uncertainties, fit.fit_uncertainties, fit.uncertainties):
            errors[invalid] = np.nan
        for name, flags in fit.ratio_flags.items():
            i = self.parameter_names.index(name)
            r, sigma_r, corr = fit.isotope_ratio(name, formal=True)
            log = logger.warning if flags else logger.info
            log("%s: q=%.6g +/- %.4g dex, R=%.6g +/- %.4g (formal errors), corr(abund,q)=%.5g%s",
                name, result.x[i], fit.formal_uncertainties[i], r, sigma_r, corr,
                ", " + ", ".join(flags) if flags else "")

    def sanitize_parameter_names(self, sme, param_names):
        # Sanitize parameter names
        param_names = [p.casefold() for p in param_names]
        param_names = [p.capitalize() if p[:5] == "abund" else p for p in param_names]

        ratios = {}
        trial = None
        for j, name in enumerate(param_names):
            ratio = parse_ratio_parameter(name)
            if ratio is None:
                continue
            element, pivot, isotope = ratio
            canonical = f"logiso {element} {pivot}/{isotope}"
            if canonical in ratios:
                raise ValueError(f"Duplicate ratio parameter {canonical}")
            if sme.isotopes is None:
                raise ValueError(f"{canonical} requires sme.isotopes")
            if trial is None:
                trial = sme.isotopes.copy()
            trial.set_q(*ratio, trial.get_q(*ratio))
            ratios[canonical] = ratio
            param_names[j] = canonical
        self._ratio_parameters = ratios

        param_names = [p if p != "grav" else "logg" for p in param_names]
        param_names = [p if p != "feh" else "monh" for p in param_names]

        # Parameters are unique
        # But keep the order the same
        param_names, index = np.unique(param_names, return_index=True)
        param_names = param_names[np.argsort(index)]
        param_names = list(param_names)

        if "vrad" in param_names:
            param_names.remove("vrad")
            if sme.vrad_flag in ["fix", "none"]:
                sme.vrad_flag = "whole"
                logger.info(
                    f"Removed fit parameter 'vrad', instead set radial velocity flag to {sme.vrad_flag}"
                )

        if "cont" in param_names:
            param_names.remove("cont")
            if sme.cscale_flag in ["fix", "none"]:
                sme.cscale_flag = "linear"
                logger.info(
                    "Removed fit parameter 'cont', instead set continuum flag to %s",
                    sme.cscale_flag,
                )
        return param_names

    def _validate_ratio_windows(self, sme, segments):
        self._single_family = set()
        if not self._ratio_parameters:
            return
        if sme.linelist is None or not len(sme.linelist):
            raise ValueError("No labelled lines in fit windows for " + ", ".join(self._ratio_parameters))
        wl = sme.linelist.wlcent
        inside = np.zeros(len(wl), dtype=bool)
        for segment in segments:
            wave = np.asarray(sme.wave[segment])
            lo, hi = sme.wran[segment]
            selected = (lo <= wl) & (wl <= hi)
            if sme.mask is not None and wave.size:
                # Assign line centres to the nearest observed pixel, including
                # disconnected LINE intervals inside a single fitted segment.
                pixels = np.searchsorted((wave[1:] + wave[:-1]) / 2, wl[selected])
                selected[selected] = sme.mask_line[segment][pixels]
            inside |= selected
        lines = sme.linelist[inside]
        # The stored rule identifies the weight actually used, including after a .sme reload.
        kco_count = 0
        if "isotope_rule" in lines.columns and "gf_basis" in lines.columns:
            rules = lines.isotope_rule[lines.gf_basis == "reference_scaled"]
            kco_count = sum(str(rule).endswith("/KCO") for rule in rules)
        if kco_count:
            logger.warning(
                "This isotope-ratio fit applies a KCO rule to %d of the lines in its fit windows. "
                "The reversal recovers the Kurucz strengths. Compared with DR17 (Li2015) in 9360-24240 A, reversed "
                "log gf are lower by a median of 0.096 dex for 12C16O (2221 common lines), "
                "0.044 dex for 13C16O (2219), and 0.041 dex for 12C18O (2255). "
                "The isotopologue-dependent difference can bias a fitted isotope ratio.",
                kco_count,
            )
        families = {}
        for name, (element, pivot, isotope) in self._ratio_parameters.items():
            if element not in families:
                families[element] = validate_ratio_lines(lines, element)
            seen = families[element]
            if seen.isdisjoint((pivot, isotope)):
                raise ValueError(f"No labelled {pivot}{element} or {isotope}{element} lines in fit windows for {name}")
            if len(seen) == 1 and any(p.casefold() == f"abund {element.lower()}" for p in self.parameter_names):
                logger.warning("Only one isotope family of %s in fit windows: %s and abund %s may be degenerate",
                               element, name, element)
                # An unlabelled atomic line can independently constrain total abundance.
                if not any(row.species.split()[0] == element and not getattr(row, "isotope_label", "")
                           for row in lines):
                    self._single_family.add(name)

    def _can_prepare_abundance_synthesis(
        self, sme, *, linelist_mode, cdr_create
    ):
        """Return whether repeated calls may retain line-list/model state."""
        variable_names = list(self.parameter_names)
        if self.derived_param is not None:
            variable_names.extend(self.derived_param.keys())

        return (
            bool(variable_names)
            and all(_is_abund_parameter(name) for name in variable_names)
            and not self.update_linelist
            and linelist_mode == "all"
            and not cdr_create
            and str(getattr(sme, "line_select_method", "almax")).lower()
            in ("almax", "internal")
            and str(getattr(sme, "line_select_recompute", "if_stale")).lower()
            != "always"
            and str(getattr(sme.atmo, "method", "")).lower()
            in ("grid", "embedded")
        )

    @staticmethod
    def _validate_field_against_wave(sme, field_name):
        """Ensure a segmented field has same nseg and per-segment lengths as wave."""
        field = getattr(sme, field_name)
        wave = sme.wave

        try:
            nseg_wave = int(wave.shape[0])
        except Exception as exc:
            raise ValueError("SME Structure has invalid wavelength grid ('wave').") from exc

        try:
            nseg_field = int(field.shape[0])
        except Exception:
            try:
                nseg_field = len(field)
            except Exception as exc:
                raise ValueError(
                    f"SME Structure field '{field_name}' must be segmented and match 'wave'."
                ) from exc

        if nseg_field != nseg_wave:
            raise ValueError(
                f"SME Structure field '{field_name}' has {nseg_field} segments, "
                f"but wave has {nseg_wave}."
            )

        for seg in range(nseg_wave):
            nw = 0 if wave[seg] is None else len(wave[seg])
            nf = 0 if field[seg] is None else len(field[seg])
            if nf != nw:
                raise ValueError(
                    f"SME Structure field '{field_name}' does not match wave at segment {seg}: "
                    f"expected length {nw}, got {nf}."
                )

    @serialized_smelib_session
    def solve(
        self,
        sme,
        param_names=None,
        segments="all",
        bounds=None,
        step_sizes=None,
        derived_param=None,
        dynamic_param=None,
        linelist_mode="all",
        smelib_lineinfo_mode=0,
        line_precompute_database=None,
        cdr_database=None,
        cdr_create=False,
        keep_line_opacity=False,
        vbroad_expend_ratio=2,
    ):
        """
        Find the least squares fit parameters to an observed spectrum

        NOTE: intermediary results will be saved in filename ("sme.npy")

        Parameters
        ----------
        sme : SME_Struct
            sme struct containing all input (and output) parameters
        param_names : list, optional
            the names of the parameters to fit (default: ["teff", "logg", "monh"])
        filename : str, optional
            the sme structure will be saved to this file, use None to suppress this behaviour (default: "sme.npy")

        Returns
        -------
        sme : SME_Struct
            same sme structure with fit results in sme.fitresults, and best fit spectrum in sme.smod
        """

        if "wave" not in sme or sme.wave is None:
            raise ValueError("SME Structure has no wavelength grid ('wave').")
        if "spec" not in sme or sme.spec is None:
            raise ValueError("SME Structure has no observed spectrum ('spec').")

        if derived_param is not None and dynamic_param is not None and derived_param is not dynamic_param:
            raise ValueError("Specify only one of derived_param or dynamic_param, not both.")
        if dynamic_param is not None:
            warnings.warn(
                "'dynamic_param' is deprecated and will be removed in a future release; use 'derived_param' instead.",
                DeprecationWarning,
                stacklevel=2,
            )
        self.derived_param = derived_param if derived_param is not None else dynamic_param
        line_precompute_database = _normalize_line_precompute_database_arg(
            line_precompute_database=line_precompute_database,
            cdr_database=cdr_database,
            stacklevel=2,
        )
        cdr_database = None

        restore = self.restore and self.filename is not None
        if restore and param_names is not None and not any(parse_ratio_parameter(p) for p in param_names):
            self.restore_func(sme, flat_names=param_names)

        if "uncs" not in sme:
            sme.uncs = [np.ones(len(w), dtype=float) for w in sme.wave]
            logger.warning("SME Structure has no uncertainties, using all ones instead")
        if "mask" not in sme:
            sme.mask = [
                np.full(len(w), MASK_VALUES.LINE, dtype=np.int16) for w in sme.wave
            ]

        self._validate_field_against_wave(sme, "spec")
        self._validate_field_against_wave(sme, "uncs")
        self._validate_field_against_wave(sme, "mask")

        segments = Synthesizer.check_segments(sme, segments)

        # Clean parameter values
        if param_names is None:
            param_names = sme.fitparameters
        if param_names is None or len(param_names) == 0:
            logger.warning(
                "No Fit Parameters have been set. Using ('teff', 'logg', 'monh') instead."
            )
            param_names = ("teff", "logg", "monh")
        self.parameter_names = self.sanitize_parameter_names(sme, param_names)
        if restore and self._ratio_parameters:
            self.restore_func(sme)
        self._ratio_reference = sme.isotopes.copy() if self._ratio_parameters else None

        self.update_linelist = False
        for name in self.parameter_names:
            if name[:8] == "linelist":
                if self.update_linelist is False:
                    self.update_linelist = []
                try:
                    idx = int(name.split()[1])
                except IndexError:
                    raise ValueError(
                        f"Could not parse fit parameter {name}, expected a "
                        "linelist parameter like 'linelist n gflog'"
                    )
                self.update_linelist += [idx]
        if self.update_linelist:
            self.update_linelist = np.unique(self.update_linelist)

        self._smelib_state_prepared = False
        self._prepare_abundance_synthesis = self._can_prepare_abundance_synthesis(
            sme,
            linelist_mode=linelist_mode,
            cdr_create=cdr_create,
        )
        if self._prepare_abundance_synthesis:
            logger.info(
                "Reusing prepared SMElib line-list and atmosphere state for "
                "abundance-only iterations"
            )

        # Create appropiate bounds
        if bounds is None:
            bounds = self.get_bounds(sme)
        # scales = self.get_scale()
        if step_sizes is None:
            step_sizes = self.get_step_sizes(self.parameter_names)
        # Starting values
        p0 = self.get_default_values(sme)
        if np.any((p0 < bounds[0]) | (p0 > bounds[1])):
            logger.warning(
                "Initial values are incompatible with the bounds, clipping initial values"
            )
            p0 = np.clip(p0, bounds[0], bounds[1])

        # Ordinary fits historically restore iteration-keyed values on the
        # structure here, leaving the optimizer's clipped p0 and counter alone.
        if restore and not self._ratio_parameters:
            self.restore_func(sme, history_only=True)

        # Get constant data from sme structure
        for seg in segments:
            sme.mask[seg, sme.uncs[seg] == 0] = MASK_VALUES.BAD
        self._validate_ratio_windows(sme, segments)
        mask = sme.mask_line[segments]
        spec = sme.spec[segments][mask]
        uncs = sme.uncs[segments][mask]

        # Divide the uncertainties by the spectrum, to improve the fit in the continuum
        # Just as in IDL SME, this increases the relative error for points inside lines
        # uncs /= np.abs(spec)

        # This is the expected range of the uncertainty
        # if the residuals are larger, they are dampened by log(1 + z)
        self.f_scale = 0.2 * np.nanmean(spec.ravel()) / np.nanmean(uncs.ravel())

        logger.info("Fitting Spectrum with Parameters: %s", ",".join(param_names))
        logger.debug("Initial values: %s", p0)
        logger.debug("Bounds: %s", bounds)

        if (
            sme.wran.min() * (1 - 100 / clight) > sme.linelist.wlcent.min()
            or sme.wran.max() * (1 + 100 / clight) < sme.linelist.wlcent.max()
        ):
            logger.warning(
                "The linelist extends far beyond the requested wavelength range."
                " This will slow down the calculation, consider using only relevant lines\n"
                f"Wavelength range: {sme.wran.min()} - {sme.wran.max()} Å"
                f" ; Linelist range: {sme.linelist.wlcent.min()} - {sme.linelist.wlcent.max()} Å"
            )

        # Setup LineList only once (Mingjie: not needed?)
        # dll = self.synthesizer.get_dll()
        # dll.SetLibraryPath()
        # _ = dll.InputLineList(sme.linelist)

        # least_squares stops when a step is below xtol times the size of the
        # parameters. For a wavelength of 5500 A the default 1e-6 is 5.5 mA.
        xtol = sme.accxt
        if any(_is_wavelength_parameter(name) for name in self.parameter_names):
            xtol = min(xtol, 1e-8)

        # Do the heavy lifting
        if self.nparam > 0:
            self.progressbar = tqdm(
                desc="Iteration", total=0, disable=not util.show_progress_bars
            )
            self.progressbar_jacobian = tqdm(
                desc="Jacobian", total=len(p0), disable=not util.show_progress_bars
            )
            with print_to_log():
                res = least_squares(
                    self._residuals,
                    jac=self._jacobian,
                    x0=p0,
                    bounds=bounds,
                    loss=sme.leastsquares_loss,
                    f_scale=self.f_scale,
                    method=sme.leastsquares_method,
                    x_scale=sme.leastsquares_xscale,
                    # These control the tolerance, for early termination
                    # since each iteration is quite expensive
                    xtol=xtol,
                    ftol=sme.accft,
                    gtol=sme.accgt,
                    verbose=2,
                    args=(sme, spec, uncs, mask),
                    kwargs={
                        "bounds": bounds,
                        "segments": segments,
                        "step_sizes": step_sizes,
                        "method": sme.leastsquares_jac,
                        "linelist_mode": linelist_mode,
                        "smelib_lineinfo_mode": smelib_lineinfo_mode,
                        "line_precompute_database": line_precompute_database,
                        "cdr_database": cdr_database,
                        "cdr_create": cdr_create,
                        "keep_line_opacity": keep_line_opacity,
                        "vbroad_expend_ratio": vbroad_expend_ratio,
                    },
                )
                # The jacobian is altered by the loss function
                # This lets us keep the original for our uncertainty estimate
                res.jac = self._latest_jacobian

            self.progressbar.close()
            self.progressbar_jacobian.close()
            if self._ratio_parameters:
                # The last residual may be a rejected trial, and the native state
                # is typically still at the last Jacobian perturbation.
                self._residuals(res.x, sme, spec, uncs, mask, segments=segments, final=True,
                                linelist_mode=linelist_mode, smelib_lineinfo_mode=smelib_lineinfo_mode,
                                line_precompute_database=line_precompute_database, cdr_create=cdr_create,
                                keep_line_opacity=keep_line_opacity, vbroad_expend_ratio=vbroad_expend_ratio)
            else:
                for name, value in zip(self.parameter_names, res.x):
                    _set_solve_parameter_value(sme, name, value)
            sme = self.update_fitresults(sme, res, segments, bounds, step_sizes)
            logger.debug("Reduced chi square: %.3f", sme.fitresults.chisq)
            try:
                for name, value, unc in zip(
                    self.parameter_names, res.x, sme.fitresults.fit_uncertainties
                ):
                    if isinstance(value, Real) and isinstance(unc, Real):
                        logger.info(
                            "Final %s %12.4f +- %12.4f",
                            name.ljust(10),
                            float(value),
                            float(unc),
                        )
                    else:
                        logger.info(
                            "Final %s %s +- %s",
                            name.ljust(10),
                            _format_log_value(value),
                            _format_log_value(unc),
                        )
                logger.info(
                    "Final %s %s +- %s",
                    "vrad".ljust(10),
                    _format_log_value(sme.vrad),
                    _format_log_value(sme.vrad_unc),
                )
            except Exception:
                pass
        elif len(param_names) > 0:
            # This happens when vrad and/or cscale are given as parameters but nothing else
            # We could try to reuse the already calculated synthetic spectrum (if it already exists)
            # However it is much lower resolution then the newly synthethized one (usually)
            # Therefore the radial velocity wont be as good as when redoing the whole thing
            sme = self.synthesizer.synthesize_spectrum(
                sme,
                segments,
                linelist_mode=linelist_mode,
                smelib_lineinfo_mode=smelib_lineinfo_mode,
                line_precompute_database=line_precompute_database,
                cdr_database=cdr_database,
                cdr_create=cdr_create,
                keep_line_opacity=keep_line_opacity,
                vbroad_expend_ratio=vbroad_expend_ratio,
            )
        else:
            raise ValueError("No fit parameters given")

        if self.filename is not None:
            sme.save(self.filename)

        return sme


@serialized_smelib_session
def solve(
    sme,
    param_names=None,
    segments="all",
    filename=None,
    restore=False,
    derived_param=None,
    dynamic_param=None,
    **kwargs,
):
    if "cdr_database" in kwargs:
        kwargs["line_precompute_database"] = _normalize_line_precompute_database_arg(
            line_precompute_database=kwargs.get("line_precompute_database"),
            cdr_database=kwargs.get("cdr_database"),
            stacklevel=2,
        )
        kwargs["cdr_database"] = None
    solver = SME_Solver(filename=filename, restore=restore)
    synthesizer = getattr(solver, "synthesizer", None)
    get_dll = getattr(synthesizer, "get_dll", None)
    dll = get_dll() if get_dll is not None else getattr(synthesizer, "dll", None)
    warm_control = getattr(dll, "SetEosWarmStartMode", None)
    requested_parameters = param_names
    if requested_parameters is None:
        requested_parameters = getattr(sme, "fitparameters", ())
    if requested_parameters is None:
        requested_parameters = ()
    use_eos_history = any(
        str(name).strip().lower().startswith("abund")
        for name in requested_parameters
    ) and not any(parse_ratio_parameter(name) for name in requested_parameters)
    if warm_control is not None and use_eos_history:
        warm_control(True)
    try:
        return solver.solve(
            sme,
            param_names,
            segments,
            derived_param=derived_param,
            dynamic_param=dynamic_param,
            **kwargs,
        )
    finally:
        if warm_control is not None and use_eos_history:
            warm_control(False)
