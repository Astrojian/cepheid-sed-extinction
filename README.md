# Mapping the Milky Way extinction curve with classical Cepheids

Fit broadband spectral energy distributions of Galactic Cepheids with the method of Huajian Wang, Xiaodian Chen, Shu Wang and Richard I. Anderson. The paper's fiducial fit uses BOSZ spectra, the G23 extinction law and the period–colour (PC) prior.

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

1. Use Linux with Python 3.12. Create the environment and fetch the pinned CALSPEC Vega spectrum:

   ```sh
   python3.12 -m venv .venv
   . .venv/bin/activate
   python -m pip install -r environment-linux.txt
   python tools/fetch_calibration.py
   export OPENBLAS_NUM_THREADS=1
   ```

2. Obtain the companion files `tables-and-inputs.zip` and `bosz_r500_G23_A550_R550_preconvolved_ND.h5`. These large data products are distributed separately from the software. Check their SHA-256 values against the data manifest.
3. Unzip the tables archive in a separate directory. Copy the **contents of its `inputs/` directory** into the repository root, keeping the subdirectories intact. Place the G23 HDF5 file alongside `fit_example.py`.

## What's in the repository

| Location | Purpose |
| --- | --- |
| [fit_example.py](fit_example.py) | Single-star example and reference checks |
| [run_paper_fit_suite.py](run_paper_fit_suite.py) | Batch fits for the fiducial model and appendix comparisons |
| [fitting/](fitting/) | Internal fitting modules, stellar models and extinction-law calculations |
| [tools/](tools/) | Convergence follow-up, calibration downloads and catalogue checks |
| [resources/](resources/) | Reference values for AW Per and the BOSZ spectrum list |

## Appendix fits and catalogue checks

Select a comparison with `--branch`: `G23_pc2sigma`, `G23_noPC`, `G23_fixedLogg2_MH0`, `WC2019_pc1sigma` or `F19_pc1sigma`. The WC2019 and F19 fits each require their own cache. To build these from the 824 spectra listed in [the BOSZ manifest](resources/bosz_spectra.txt), run:

```sh
python tools/fetch_bosz.py
python fitting/bosz_a550_r550_preconvolved.py --law F19 --asset-base . --output-dir .
python fitting/bosz_a550_r550_preconvolved.py --law WC2019 --asset-base . --output-dir .
```

Keep the distributed F19 table and filter curves in the locations specified in the setup. The same builder accepts `--law G23`. The reported monochromatic extinction parameter uses 440 and 550 nm. The native G23 curve parameter is used internally during convolution.

The parent table contains 3,640 sources. Use `selection.csv` in the companion dataset to trace the 2,591 selected stars and the 2,410 entries in the final catalogue. Preserve Gaia DR3 identifiers as strings or 64-bit integers. Run `python tools/verify_catalog.py path/to/extracted/tables` to compare catalogue formats, source IDs and fiducial posterior quantiles. See `catalog/columns.csv` in the archive for the distinction between the distances used for mapping and those used to construct the metallicity prior.

## Provenance and licensing

The companion dataset documents the input provenance, catalogue columns, branch summaries and posterior associations. The [MIT licence](LICENSE) applies to the authors' software. Cite the paper and the original data and model providers when using these products. The [v1.0.0 release](https://github.com/wanghuajian1999-art/cepheid-sed-extinction/releases/tag/v1.0.0) preserves the original repository layout.
