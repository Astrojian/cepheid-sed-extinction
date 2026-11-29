"""Fiducial G23 Cepheid model in Teff, log g, [M/H], A550, R550 and log10(R/D)."""
from collections import OrderedDict

import numpy as np
from scipy.interpolate import PchipInterpolator
from fitting.g23_cache import _evaluate_law
from fitting.period_colour_model import intrinsic_color_syn, stable_whiten

PARAMETERS = ("Teff", "logg", "MH", "A550", "R550", "logR_over_D")
R_SUN_CM = 6.957e10
KPC_CM = 3.0856775814913673e21


def _native_mapping_arrays(model):
    if hasattr(model, "_avrv_native_mapping"):
        return model._avrv_native_mapping
    native_rv = np.asarray(model.h5["native_shape_for_r550"][:], dtype=float)
    r550 = np.asarray(model.r550_grid, dtype=float)
    order = np.argsort(native_rv)
    native_rv = native_rv[order]
    r550 = r550[order]
    extinction_law = model.h5.attrs.get("extinction_law", "G23")
    if isinstance(extinction_law, bytes):
        extinction_law = extinction_law.decode("utf-8")
    k550 = np.asarray(
        [
            float(np.asarray(_evaluate_law(str(extinction_law), float(rv), [0.550])).reshape(-1)[0])
            for rv in native_rv
        ],
        dtype=float,
    )
    r550_of_rv = PchipInterpolator(native_rv, r550, extrapolate=False)
    k550_of_rv = PchipInterpolator(native_rv, k550, extrapolate=False)
    r550_order = np.argsort(r550)
    rv_of_r550 = PchipInterpolator(
        r550[r550_order],
        native_rv[r550_order],
        extrapolate=False,
    )
    model._avrv_native_mapping = (
        native_rv,
        r550,
        k550,
        r550_of_rv,
        k550_of_rv,
        rv_of_r550,
    )
    return model._avrv_native_mapping


def _native_to_av_rv(model, a550, r550):
    (
        _native_rv,
        _r550_grid_for_rv,
        _k550_for_rv,
        _r550_of_rv,
        k550_of_rv,
        rv_of_r550,
    ) = _native_mapping_arrays(model)
    r550_values = np.asarray(r550, dtype=float)
    a550_values = np.asarray(a550, dtype=float)
    rv_values = np.asarray(rv_of_r550(r550_values), dtype=float)
    k550_values = np.asarray(k550_of_rv(rv_values), dtype=float)
    av_values = a550_values / k550_values
    if (
        np.any(~np.isfinite(av_values))
        or np.any(~np.isfinite(rv_values))
        or np.any(k550_values <= 0)
    ):
        raise ValueError("invalid native A550/R550 to Av/Rv conversion")
    return av_values, rv_values


def _vertex_n(model, vertex):
    if not hasattr(model, "_native_n_lru"):
        model._native_n_lru = OrderedDict()
    cache = model._native_n_lru
    vertex = int(vertex)
    if vertex in cache:
        value = cache.pop(vertex)
        cache[vertex] = value
        return value
    value = np.asarray(model.h5["N"][vertex, :, :, :], dtype=np.float32)
    cache[vertex] = value
    while len(cache) > model.vertex_cache_size:
        cache.popitem(last=False)
    return value


def band_n_native(model, teff, logg, mh, r550, a550, used_bands=None):
    vertices, weights = model._simplex_weights(float(teff), float(logg), float(mh))
    ir0, ir1, tr = model._bracket(model.r550_grid, float(r550))
    ia0, ia1, ta = model._bracket(model.a550_grid, float(a550))
    n_interp = np.zeros(len(model.bands), dtype=float)
    for vertex, weight in zip(vertices, weights):
        n_v = _vertex_n(model, vertex)
        n_interp += float(weight) * (
            (1.0 - tr) * (1.0 - ta) * n_v[ir0, ia0, :]
            + tr * (1.0 - ta) * n_v[ir1, ia0, :]
            + (1.0 - tr) * ta * n_v[ir0, ia1, :]
            + tr * ta * n_v[ir1, ia1, :]
        )
    check = n_interp if used_bands is None else n_interp[[model.band_index[b] for b in used_bands]]
    if np.any(~np.isfinite(check)) or np.any(check <= 0):
        raise ValueError("non-positive interpolated native A550/R550 band integral")
    return n_interp


def bounds_native(model):
    if not getattr(model, "is_native_a550_r550", False):
        raise ValueError(
            f"A550/R550 fitting requires a native cache, "
            f"got {model.cache_file}"
        )
    p = np.asarray(model.params, dtype=float)
    teff_lower, teff_upper = np.min(p[:, 0]), np.max(p[:, 0])
    amount_lower = float(model.a550_grid[0])
    amount_upper = float(model.a550_grid[-1])
    shape_lower = float(model.r550_grid[0])
    shape_upper = float(model.r550_grid[-1])
    lower = np.asarray([
        teff_lower, np.min(p[:, 1]), np.min(p[:, 2]),
        amount_lower, shape_lower,
        np.log10(3.0) - np.log10(50.0),
    ], dtype=float)
    upper = np.asarray([
        teff_upper, np.max(p[:, 1]), np.max(p[:, 2]),
        amount_upper, shape_upper,
        np.log10(1000.0) - np.log10(0.05),
    ], dtype=float)
    return {"lower": lower, "upper": upper}


def model_magnitudes(theta, model, zps, sed_bands):
    teff, logg, mh, a550, r550, q = theta
    n = band_n_native(model, teff, logg, mh, r550, a550, used_bands=sed_bands)
    scale = (10.0**q * R_SUN_CM / KPC_CM) ** 2
    if not np.isfinite(scale) or scale <= 0:
        raise ValueError("bad R/D scale")
    return np.asarray([
        -2.5 * np.log10(n[model.band_index[band]]) + zps[band] - 2.5 * np.log10(scale)
        for band in sed_bands
    ], dtype=float)


def _finite(x):
    try:
        y = float(x)
    except Exception:
        return np.nan
    return y if np.isfinite(y) else np.nan


def stellar_prior_residuals(theta, row):
    from fitting import stellar_priors

    teff, logg, mh = theta[:3]
    res = []

    mu_loggF = stellar_priors.loggF_prior_mu_latest(row)
    if np.isfinite(mu_loggF) and np.isfinite(teff) and teff > 0:
        loggF = logg - 4.0 * np.log10(teff / 1.0e4)
        res.append((loggF - mu_loggF) / stellar_priors.LOGGF_PRIOR_SIGMA)

    mu_mh = _finite(row.get("mh_prior_mu_used", np.nan))
    sig_mh = _finite(row.get("mh_prior_sigma", stellar_priors.FE_GRAD_SIGMA))
    if np.isfinite(mu_mh) and np.isfinite(sig_mh) and sig_mh > 0:
        res.append((mh - mu_mh) / sig_mh)

    return np.asarray(res, dtype=float)


def log_probability(theta, row, model, zps, sed_bands, sed_obs, sed_err, pc_prior, pc_cov, bounds):
    """Evaluate the photometric likelihood and the calibrated colour and stellar priors."""
    theta = np.asarray(theta, dtype=float)
    if (theta.shape != (len(PARAMETERS),) or not np.isfinite(theta).all()
            or np.any(theta < bounds["lower"]) or np.any(theta > bounds["upper"])):
        return -np.inf
    try:
        predicted = model_magnitudes(theta, model, zps, sed_bands)
        photometry = (np.asarray(sed_obs) - predicted) / np.asarray(sed_err)
        colours = intrinsic_color_syn(theta, model, zps, pc_prior)
        colour_residuals, _ = stable_whiten(colours - pc_prior["C_PC"].to_numpy(float), pc_cov)
        residuals = np.concatenate((photometry, colour_residuals, stellar_prior_residuals(theta, row)))
    except (ValueError, FloatingPointError, np.linalg.LinAlgError, OverflowError):
        return -np.inf
    if not np.isfinite(residuals).all() or np.any(np.abs(residuals) > 1e5):
        return -np.inf
    return -0.5 * float(np.sum(residuals * residuals))
