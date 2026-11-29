# Mapping the Milky Way extinction curve with classical Cepheids

We forward model photometric spectral energy distributions in $G_{\mathrm{BP}}$, $G$, $G_{\mathrm{RP}}$, $J$, $H$, $K_s$, and $W1$ using MARCS-based BOSZ spectra, the Gordon et al. (2023) extinction law, and the corresponding passband transmission curves. The Bayesian model simultaneously infers $T_{\mathrm{eff}}$, $\log g$, $[\mathrm{M/H}]$, <i>A</i><sub>550</sub>, $R_{550}$, and $\log(R/D)$. Period–color relations calibrated with Large Magellanic Cloud Cepheids alleviate the $T_{\mathrm{eff}}$–<i>A</i><sub>550</sub> degeneracy, while period–flux-weighted gravity and Galactic metallicity gradient relations provide additional constraints.

## Run the fits

Complete the [one-time setup](#one-time-setup), then run these commands from the repository root.

**One star (AW Per)**

```sh
python fit_example.py --output aw-per
```

Choose a new output directory. This example fits Gaia DR3 source 174489098011145216 with 32 walkers for 10,000 steps. It checks the model magnitudes and log posterior at archived reference points, then compares the six fitted medians with the original 16–84% intervals. Add `--short` for a 600-step check of the fitting workflow.

**Full sample (fiducial G23 fit)**

```sh
python run_paper_fit_suite.py --mode full --workers 4
python tools/complete_fiducial_convergence.py --mode full --workers 4
```

Run the commands in order. The first applies the paper's selection and runs the initial and recovery chains. The second continues sources requiring longer chains. Set `--workers` to the number of CPU workers available to you. Outputs go under `outputs/paper_fit_suite_PCvariCepheidOnly_include2MASS_H_steps10000/`. For a five-star test of the batch entry point, run:

```sh
python run_paper_fit_suite.py --mode smoke --workers 2
```

The [fiducial fitter](fitting/fiducial.py) uses the [six-parameter model](fitting/six_parameter_model.py) for both single-star and batch fits. Its log posterior combines the observed magnitudes, the [period–colour relation](fitting/period_colour_model.py) and [stellar priors](fitting/stellar_priors.py). To inspect options for rebuilding the G23 cache, run `python -m fitting.g23_cache --help`.

## One-time setup

1. The workflow was tested on Linux with Python 3.12. From the repository root, create the environment and fetch the CALSPEC Vega reference spectrum.

   ```sh
   python3.12 -m venv .venv
   . .venv/bin/activate
   python -m pip install -r environment-linux.txt
   python tools/fetch_calibration.py
   export OPENBLAS_NUM_THREADS=1
   ```

2. Both fitting commands use two companion files: **`fit-inputs.zip`** (six CSV files containing the photometry, period and distance inputs, zero points, and PC calibration) and **`bosz_r500_G23_A550_R550_preconvolved_ND.h5`** (the preconvolved model grid). Place both files alongside `fit_example.py`. From that directory, verify the downloads and extract the inputs:

   ```sh
   python -m zipfile -t fit-inputs.zip
   shasum -a 256 fit-inputs.zip bosz_r500_G23_A550_R550_preconvolved_ND.h5
   unzip fit-inputs.zip
   ```

   Expected SHA-256 values are `5d4e74917e0e9cfe2d08ea3033c46eb52be918c667ec08aff2343d7c79c074f3` for the ZIP and `cdb382decbecd143b09d11a77e601679d1591347f044590a5211aae8743f8f44` for the HDF5 file. The ZIP extracts four tables at the repository root and two in `pc_calibration_variCepheidOnly_include2MASS_H/`.

**To use the catalogue**, extract `catalog-and-supporting-data.zip` into a separate directory. Open the 2,410-star fiducial G23 catalogue in `catalog/` (CSV or FITS). The column guide gives units and posterior statistics. The archive includes parent selection flags, fiducial fit quality, band photometry and extinction estimates, and the passbands. Only the two files listed in step 2 are needed from the data deposit to run either fit.

To check the catalogue against the parent selection, compare all CSV and FITS fields, and verify the archive contents, run:

```sh
python tools/verify_catalog.py /path/to/extracted-catalogue
```

## Licence

The software is available under the [MIT licence](LICENSE). Please cite the paper and the original data and model providers when using it.
