# Mapping the Milky Way extinction curve with classical Cepheids

We fit the broadband spectral energy distributions of Galactic classical Cepheids using Markov chain Monte Carlo (MCMC). The model combines BOSZ stellar spectra, the G23 extinction law and a period–colour prior. For each star, we infer the effective temperature ($T_{\rm eff}$), surface gravity ($\log g$), metallicity ($[\mathrm{M/H}]$), monochromatic extinction at 550 nm ($A_{550}$), extinction-curve parameter ($R_{550}$) and logarithmic radius-to-distance ratio ($\log_{10}(R/D)$).

## Run the fits

Complete the [one-time setup](#one-time-setup), then run these commands from the repository root.

**One star (AW Per)**

```sh
python fit_example.py --output aw-per
```

Choose a new output directory. This example fits Gaia DR3 source 174489098011145216 with 32 walkers for 10,000 steps. It checks the model magnitudes and log posterior at archived reference points, then compares the six fitted medians with the original 16–84% intervals. Add `--short` for a 600-step check of the fitting workflow.

**Full sample (fiducial G23 fit)**

```sh
python run_paper_fit_suite.py --mode full --branch fiducial_G23_pc1sigma --workers 4
python tools/complete_fiducial_convergence.py --mode full --workers 4
```

Run the commands in order. The first applies the paper's selection and runs the initial and recovery chains. The second continues sources requiring longer chains. Set `--workers` to the number of CPU workers available to you. Outputs go under `outputs/paper_fit_suite_PCvariCepheidOnly_include2MASS_H_steps10000/`. For a five-star test of the batch entry point, run:

```sh
python run_paper_fit_suite.py --mode smoke --branch fiducial_G23_pc1sigma --workers 2
```

## One-time setup

1. The workflow was tested on Linux with Python 3.12. From the repository root, create the environment and fetch the CALSPEC Vega reference spectrum.

   ```sh
   python3.12 -m venv .venv
   . .venv/bin/activate
   python -m pip install -r environment-linux.txt
   python tools/fetch_calibration.py
   export OPENBLAS_NUM_THREADS=1
   ```

2. Obtain the companion files `tables-and-inputs.zip` and `bosz_r500_G23_A550_R550_preconvolved_ND.h5`. These large data products are distributed separately from the software. Check their SHA-256 values against the data manifest.
3. Unzip the tables archive in a separate directory. Copy the **contents of its `inputs/` directory** into the repository root, keeping the subdirectories intact. Place the G23 HDF5 file alongside `fit_example.py`.

## Licence

The software is available under the [MIT licence](LICENSE). Please cite the paper and the original data and model providers when using it.
