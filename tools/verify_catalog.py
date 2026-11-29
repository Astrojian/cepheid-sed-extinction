"""Verify the released fiducial catalogue and trace its stars to the parent selection."""
import argparse
import csv
import hashlib
from pathlib import Path

from astropy.table import Table
import numpy as np


def records(path):
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def verify(data):
    manifest = data / "SHA256SUMS"
    if manifest.exists():
        for line in manifest.read_text().splitlines():
            expected, name = line.split("  ", 1)
            path = (data / name).resolve()
            if not path.is_relative_to(data.resolve()) or hashlib.sha256(path.read_bytes()).hexdigest() != expected:
                raise ValueError(f"Catalogue package checksum mismatch: {name}")

    stem = data / "catalog" / "cepheids_2410_sed_coordinates_distances"
    catalogue = records(stem.with_suffix(".csv"))
    fits = Table.read(stem.with_suffix(".fits"))
    ids = [row["GaiaDR3"] for row in catalogue]
    flags = records(data / "selection.csv")
    selected = [row["GaiaDR3"] for row in flags if row["in_final_catalog"] == "1"]
    quality_path = data / "fiducial" / "fit_quality.csv"
    if not quality_path.exists():
        quality_path = data / "results" / "fiducial" / "final_summary_converged.csv"
    fit_rows = records(quality_path)
    by_id = {row["GaiaDR3"]: row for row in fit_rows}
    if len(flags) != 3640 or len(selected) != 2410 or len(ids) != len(set(ids)) or len(ids) != 2410:
        raise ValueError("Unexpected catalogue population")
    if set(ids) != set(selected) or set(ids) != set(by_id) or len(fit_rows) != len(ids):
        raise ValueError("Catalogue, selection and fit membership differ")
    if list(catalogue[0]) != fits.colnames or len(fits) != len(ids):
        raise ValueError("CSV and FITS schemas or row counts differ")
    for key in fits.colnames:
        values = [row[key] for row in catalogue]
        kind = fits[key].dtype.kind
        if kind in "iu":
            np.testing.assert_array_equal([int(value) for value in values], fits[key])
        elif kind == "f":
            np.testing.assert_allclose(np.asarray(values, dtype=float), fits[key], rtol=1e-13, atol=0)
        else:
            np.testing.assert_array_equal(values, fits[key].astype(str))

    if "Teff_p50" in fit_rows[0]:  # Earlier archives also contain independent fiducial quantiles.
        for param in ("Teff", "logg", "MH", "A550", "R550"):
            for q in ("p16", "p50", "p84"):
                key = f"{param}_{q}"
                np.testing.assert_allclose([float(row[key]) for row in catalogue],
                                           [float(by_id[i][key]) for i in ids], rtol=1e-12)
    else:
        for row in fit_rows:
            if row["autocorr_final_pass_50tau"] != "True":
                raise ValueError(f"Fiducial convergence flag missing for {row['GaiaDR3']}")
        for param in ("Teff", "logg", "MH", "A550", "R550", "logR_over_D_physical"):
            low, mid, high = (fits[f"{param}_{q}"] for q in ("p16", "p50", "p84"))
            if not np.all(np.isfinite(mid) & (low <= mid) & (mid <= high)):
                raise ValueError(f"Invalid posterior interval for {param}")
    print(f"Verified {len(ids)} unique Cepheids and {len(fits.colnames)} CSV/FITS columns.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path, help="Directory containing the extracted catalogue archive")
    verify(parser.parse_args().data)
