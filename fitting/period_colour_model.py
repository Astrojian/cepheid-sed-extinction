"""Intrinsic BOSZ colours and correlated period–colour residuals."""
import math
import numpy as np
from pathlib import Path

CACHE_FILE = Path(__file__).resolve().parents[1] / "bosz_r500_G23_A550_R550_preconvolved_ND.h5"


def band_d_interpolated(model, teff, logg, mh, used_bands=None):
    vertices, weights = model._simplex_weights(float(teff), float(logg), float(mh))
    if not hasattr(model, "_sed_d_vertex_cache"):
        model._sed_d_vertex_cache = {}
    d_interp = np.zeros(len(model.bands), dtype=float)
    for vertex, weight in zip(vertices, weights):
        vertex = int(vertex)
        if vertex not in model._sed_d_vertex_cache:
            model._sed_d_vertex_cache[vertex] = model.h5["D"][vertex, :].astype(np.float32)
        d_interp += float(weight) * model._sed_d_vertex_cache[vertex].astype(float)
    if used_bands is None:
        check = d_interp
    else:
        idx = [model.band_index[b] for b in used_bands]
        check = d_interp[idx]
    if np.any(~np.isfinite(check)) or np.any(check <= 0):
        raise ValueError("non-positive interpolated intrinsic band integral in used bands")
    return d_interp


def stable_whiten(delta: np.ndarray, cov: np.ndarray):
    cov = np.asarray(cov, dtype=float)
    delta = np.asarray(delta, dtype=float)
    for jitter in [0.0, 1e-8, 1e-6, 1e-4]:
        try:
            L = np.linalg.cholesky(cov + np.eye(cov.shape[0]) * jitter)
            return np.linalg.solve(L, delta), f"cholesky_jitter_{jitter:g}"
        except np.linalg.LinAlgError:
            continue
    inv_cov = np.linalg.pinv(cov)
    # Return a vector whose squared norm equals delta^T inv_cov delta.
    val = float(delta.T @ inv_cov @ delta)
    if not np.isfinite(val) or val < 0:
        return np.full_like(delta, 1e6), "pinv_failed"
    out = np.zeros_like(delta)
    out[0] = math.sqrt(val)
    return out, "pinv_scalar"


def intrinsic_color_syn(theta, model, zps, pc_prior):
    teff, logg, mh = theta[:3]
    used_main = sorted(
        b
        for b in set(pc_prior["band1"].astype(str)).union(set(pc_prior["band2"].astype(str)))
        if b in model.band_index
    )
    d_main = band_d_interpolated(model, teff, logg, mh, used_bands=used_main) if used_main else None
    colors = []
    for _, r in pc_prior.iterrows():
        b1 = str(r["band1"])
        b2 = str(r["band2"])

        def mag_for_band(band):
            if band not in zps:
                raise KeyError(f"zero-point table lacks band {band}; cannot evaluate {r['color']}")
            if band in model.band_index:
                return -2.5 * np.log10(d_main[model.band_index[band]]) + zps[band]
            raise KeyError(f"model cache lacks band {band}; cannot evaluate {r['color']}")

        m1 = mag_for_band(b1)
        m2 = mag_for_band(b2)
        colors.append(float(m1 - m2))
    return np.asarray(colors, dtype=float)
