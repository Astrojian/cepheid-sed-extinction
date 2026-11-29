"""Band-integrated flux interpolation and SED normalization constants."""
from pathlib import Path

import numpy as np

R_SUN_CM = 6.957e10
KPC_CM = 3.0856775814913673e21
CACHE_FILE = Path(__file__).resolve().parents[1] / "bosz_r500_G23_A550_R550_preconvolved_ND.h5"


def _import_model():
    from fitting.bosz_grid import PreconvolvedBOSZModel

    return PreconvolvedBOSZModel


def band_n_interpolated(model, teff, logg, mh, rv, av):
    vertices, weights = model._simplex_weights(float(teff), float(logg), float(mh))
    ir0, ir1, tr = model._bracket(model.rv_grid, float(rv))
    ia0, ia1, ta = model._bracket(model.av_grid, float(av))
    n_interp = np.zeros(len(model.bands), dtype=float)
    if not hasattr(model, "_sed_n_vertex_cache"):
        model._sed_n_vertex_cache = {}

    for vertex, weight in zip(vertices, weights):
        vertex = int(vertex)
        if vertex not in model._sed_n_vertex_cache:
            # One vertex is about a few MB as float32. Caching the visited
            # simplex vertices makes emcee much faster than repeated HDF5 reads.
            model._sed_n_vertex_cache[vertex] = model.h5["N"][vertex, :, :, :].astype(np.float32)
        n_v = model._sed_n_vertex_cache[vertex]
        n00 = n_v[ir0, ia0, :].astype(float)
        n10 = n_v[ir1, ia0, :].astype(float)
        n01 = n_v[ir0, ia1, :].astype(float)
        n11 = n_v[ir1, ia1, :].astype(float)
        n_rv_av = (
            (1.0 - tr) * (1.0 - ta) * n00
            + tr * (1.0 - ta) * n10
            + (1.0 - tr) * ta * n01
            + tr * ta * n11
        )
        n_interp += float(weight) * n_rv_av

    if np.any(~np.isfinite(n_interp)) or np.any(n_interp <= 0):
        raise ValueError("non-positive interpolated band integral")
    return n_interp


def safe_name(name):
    return "".join(ch if ch.isalnum() or ch in "-_." else "_" for ch in str(name))[:80]


def band_d_interpolated(model, teff, logg, mh):
    vertices, weights = model._simplex_weights(float(teff), float(logg), float(mh))
    if not hasattr(model, "_sed_d_vertex_cache"):
        model._sed_d_vertex_cache = {}
    d_interp = np.zeros(len(model.bands), dtype=float)
    for vertex, weight in zip(vertices, weights):
        vertex = int(vertex)
        if vertex not in model._sed_d_vertex_cache:
            model._sed_d_vertex_cache[vertex] = model.h5["D"][vertex, :].astype(np.float32)
        d_interp += float(weight) * model._sed_d_vertex_cache[vertex].astype(float)
    if np.any(~np.isfinite(d_interp)) or np.any(d_interp <= 0):
        raise ValueError("non-positive interpolated intrinsic band integral")
    return d_interp
