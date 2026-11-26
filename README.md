# Z boson mass from CMS open dimuon data

I fit the Z boson mass in 5064 selected dimuon events from public CMS data with an unbinned likelihood, and compare it with the Particle Data Group value, with a statistical and an indicative systematic uncertainty. I also scan the 15 to 60 GeV region for a bump and turn the largest local fluctuation into a global significance by running the same scan on pseudo-experiments.

## Headline result

- Z mass from the nominal fit: **90.7905 GeV**, statistical error 0.0398 GeV, indicative systematic estimate 0.0548 GeV.
- Reference value (Particle Data Group): 91.1879 GeV.
- Difference (fit minus reference): -0.3974 GeV, which is -9.98 statistical standard errors and -5.86 total standard errors.
- Goodness of fit of the nominal fit: chi-square 102.05 for 72 degrees of freedom, p-value 0.0114.

The fitted mass is lower than the reference value by more than my total uncertainty, so the two do not agree within my uncertainties. Likely reasons are the missing final-state radiation in the model and an uncalibrated muon momentum scale. The J/psi check below puts the scale about 0.11 percent low. If the scale were off by the same fraction at the Z, it would explain only about a quarter of the 0.44 percent gap, so final-state radiation, which pulls the measured mass down, is the more likely main cause. These are likely reasons, not proven ones. In a line-shape study added after the first version (see "Line shape with a radiative tail" below), a Breit-Wigner x Crystal Ball signal with the J/psi scale correction gives 91.0866 GeV, which is -0.1013 GeV from the PDG value.

The nominal fit fixes the Z width at 2.4955 GeV, so it measures the mass and not the width. The J/psi control fit gives 3.09346 GeV against 3.09690 GeV (-0.111 percent), with a fit p-value of 0.0002, so it is a rough check.

![Nominal Z fit](Images/z_fit.png)

![Bump scan](Images/bump_scan.png)

## Systematic variants

Each variant changes one thing from the nominal fit. The group value is the largest absolute shift among the variants of that group that are valid and whose background shape is not negative. The detector-region row is a different sample, so its difference includes statistical fluctuation and it is not added to the total. The indicative systematic estimate is the quadrature sum of the five group values. It covers only my modelling choices, not detector calibration.

| Group | Variant | Events | Mass (GeV) | Shift from nominal (GeV) |
|---|---|---|---|---|
| nominal | nominal fit | 5064 | 90.7905 | +0.0000 |
| 1 background shape | linear background | 5064 | 90.8018 | +0.0112 |
| 1 background shape | second-order background | 5064 | 90.8026 | +0.0120 |
| 2 fit range | range 75 to 105 GeV | 4904 | 90.8103 | +0.0198 |
| 2 fit range | range 66 to 116 GeV | 5140 | 90.7755 | -0.0151 |
| 3 muon pt threshold | pt > 25 GeV | 4582 | 90.8148 | +0.0243 |
| 3 muon pt threshold | pt > 30 GeV | 3878 | 90.8404 | +0.0499 |
| 4 signal model | width free | 5064 | 90.7890 | -0.0016 |
| 5 likelihood type | binned Poisson likelihood | 5064 | 90.7900 | -0.0005 |
| 6 detector region (not in total) | both muons \|eta\| < 1.2 | 2162 | 90.7920 | +0.0015 |

The second-order background row is shown but not counted in group 1, because its background shape goes below zero (explained below the group table).

| Group | Largest shift (GeV) |
|---|---|
| 1 background shape | 0.0112 |
| 2 fit range | 0.0198 |
| 3 muon pt threshold | 0.0499 |
| 4 signal model | 0.0016 |
| 5 likelihood type | 0.0005 |

Indicative systematic estimate: 0.0548 GeV. Total error (statistical and systematic in quadrature): 0.0678 GeV.

The free-width fit gives a width of 2.949 GeV with a Hesse error of 0.191 GeV, against the reference width of 2.4955 GeV, a difference of 2.37 standard errors. The fit is valid and not at a limit, and the width and the resolution are strongly correlated in it (correlation -0.85). The width fit is in `results/z_width_free.json`.

Three variants have a parameter within 3 percent of its allowed range from a fit limit, as `results/z_systematics.csv` records: the linear background (`c`, fitted at -0.984 against a lower limit of -1), the second-order background (`c1`, -0.853 against -0.9) and pt above 30 GeV (`Nb`, 198.9 events against a lower limit of 0). Minuit marks all three fits valid. The limits on `c` and `Nb` are physical edges: the linear background density is proportional to 1 + c x for x from -1 to 1, so it reaches zero at the upper edge of the range at c = -1, and `Nb` is an event count that cannot go below 0.

At the fitted values the second-order background is negative near the upper edge of the range (the lowest value of 1 + c1 x + c2 (2x^2 - 1) is -0.105), so I leave that variant out of the systematic estimate, and the table still shows it. I added this rule after a review, so it is not in `PREREGISTRATION.md`. The linear background stays in, and its lowest value is 0.016.

Group 1 is therefore the linear background alone, with a largest shift of 0.0112 GeV, and pt above 30 GeV gives the group 3 value of 0.0499 GeV, the largest of the five.

## Momentum scale check at two masses

The relative scale is (fitted mass minus reference) divided by reference. It is a rough check at two masses, not a precision measurement.

| Resonance | Fitted mass (GeV) | Reference (GeV) | Relative scale (percent) |
|---|---|---|---|
| J/psi (Crystal Ball) | 3.09346 | 3.09690 | -0.111 |
| J/psi (Gaussian variant) | 3.09297 | 3.09690 | -0.127 |
| Z (nominal) | 90.79054 | 91.18790 | -0.436 |

The J/psi fits describe the data poorly (goodness-of-fit p-value 0.0002 for the Crystal Ball), so this number is rough.

## Line shape with a radiative tail (added after the first version)

I fitted the same 5064 events with a different signal shape, to test the two likely causes named above (plan in `UPGRADE_PLAN.md`). The shape is a Breit-Wigner of the PDG width convolved with a Crystal Ball, which has a low-mass tail like the one radiation from the muons would make. The power n of the tail is a choice, so I used 3 (the value of the J/psi fit), 1.5 and 10. For the scale, I multiplied every mass by k = 1.001112, which is the PDG J/psi mass divided by my fitted J/psi mass (Crystal Ball). The rows are in `results/lineshape_study.csv`. The difference from PDG is the fitted mass minus 91.1879 GeV.

| Fit | Mass (GeV) | Statistical error (GeV) | Difference from PDG (GeV) | Chi-square / ndof | p-value |
|---|---|---|---|---|---|
| Voigt (nominal) | 90.7905 | 0.0398 | -0.3974 | 102.0 / 72 | 0.0114 |
| Breit-Wigner x Crystal Ball, n = 3 | 90.9836 | 0.0637 | -0.2043 | 68.5 / 68 | 0.4604 |
| Breit-Wigner x Crystal Ball, n = 1.5 | 90.9242 | 0.0490 | -0.2637 | 62.8 / 67 | 0.6211 |
| Breit-Wigner x Crystal Ball, n = 10 | 91.0624 | 0.0960 | -0.1255 | 78.8 / 69 | 0.1965 |
| Voigt, masses scaled by k | 90.8907 | 0.0398 | -0.2972 | 108.8 / 72 | 0.0034 |
| Breit-Wigner x Crystal Ball, n = 3, masses scaled by k | 91.0866 | 0.0639 | -0.1013 | 73.7 / 68 | 0.2962 |

![Z line shape with and without a tail](Images/lineshape.png)

The upper panel shows the data with the nominal Voigt fit and the Breit-Wigner x Crystal Ball fit with n = 3, and the lower panel shows (data minus model) divided by the square root of the model for both.

The tail with n = 3 moves the mass from 90.7905 to 90.9836 GeV, so the difference from PDG goes from -0.3974 to -0.2043 GeV, and the p-value goes from 0.0114 to 0.4604. The statistical error grows from 0.0398 to 0.0637 GeV, and the difference depends on n: it is -0.2637 GeV for n = 1.5 and -0.1255 GeV for n = 10. The scale correction alone moves the Voigt fit to a difference of -0.2972 GeV and lowers its p-value to 0.0034. With both changes the difference is -0.1013 GeV, which is 1.59 statistical errors. These fits are not the pre-registered nominal result and they are not part of the systematic uncertainty. I have not checked why the fitted mass depends on n.

## Bump scan

The scan covers 15 to 60 GeV, which contains no resonance I am fitting. A Gaussian with the relative width of the Z peak is moved over 87 test masses.

- Largest local significance: 1.961 at a test mass of 26.0 GeV (local p-value 0.0250).
- Global p-value from 500 background-only pseudo-experiments: 0.7884 (Monte Carlo standard error 0.018).
- Trials factor (global p-value divided by local p-value): 31.58.
- Background-only goodness-of-fit p-value: 0.9361.

The global number is the one that matters, because the scan looks at many places and a fluctuation of about two standard deviations is expected somewhere in a scan with no signal. I do not describe the largest fluctuation as a particle, a hint or a discovery.

## Method in short

- The invariant mass of the two muons is recomputed from the four-vectors and used everywhere.
- Base selection: two global muons, opposite charge, both with absolute pseudorapidity below 2.4. The Z selection adds transverse momentum above 20 GeV for both muons and a mass between 70 and 110 GeV.
- Nominal fit: unbinned extended maximum likelihood with iminuit. Voigt signal with the width fixed to the reference value, exponential background, free mass and resolution.
- Systematic variants: linear and second-order background, two fit ranges, two momentum thresholds, free width, a binned likelihood, and a central-detector region.
- Toy study: 200 pseudo-experiments from the fitted model, with the pull of the fitted mass (mean -0.010, standard deviation 0.950).
- J/psi check: Crystal Ball and Gaussian signals with exponential background.
- Scan: four-parameter smooth background fitted to 0.5 GeV bins, signal fitted at each test mass, likelihood-ratio significance, then the same scan on 500 background-only toys for the global p-value.

## Pre-registration

`PREREGISTRATION.md` was written before the data file was downloaded. It fixes the selections, models, variants, constants and the primary result. Two start values for the J/psi background and yields were not given there, and I added them to `config.py` later. They do not enter the Z fit or the scan. The commit history here does not show this order, because I uploaded the finished project in a few commits.

## Tests

The tests in `tests/test_dimuon.py` use fixed seeds and no network. They cover the invariant mass, the selections and cutflow, density normalization, the flat limit of the exponential, Voigt sampling, fit recovery, yields, binned against unbinned fits, the systematic combination, the scan on background-only and injected spectra, the global p-value arithmetic and reproducibility. `tests/test_lineshape.py` was added after the first version. It has 5 tests: the Breit-Wigner x Crystal Ball density integrates to 1, it equals the Voigt density for a negligible tail, its tail is on the low side, a fit recovers the mass of events drawn from it, and the model has the expected parameter names. There are 28 tests in all.

```bash
pytest
```

## Limitations

- There is no detector simulation, so no efficiency or acceptance correction.
- There is no momentum-scale calibration.
- The model ignores final-state radiation, photon interference and the Drell-Yan line shape.
- The width is fixed in the nominal fit because detector resolution dominates the observed width.
- The reference mass is a Breit-Wigner parameter, which is defined differently from a simple peak position.
- The systematic estimate covers only my modelling choices.
- The data are 100000 preselected events from one run period.
- The scan background is an empirical smooth function.
- The tail shape and the n values (1.5, 3 and 10) are my choices, and the line-shape fits are not part of the systematic uncertainty.

## Data and licence

Data: CERN Open Data record 5201, "Events with two muons from 2011 (Primary dataset DoubleMu 2011A)", CMS experiment, licence CC0 1.0, https://opendata.cern.ch/record/5201. This is an educational analysis of open data and not a CMS result. The code is under the MIT licence (`LICENSE`).

## File layout

- `README.md`: this file.
- `PREREGISTRATION.md`: choices fixed before the data download.
- `LICENSE`: MIT licence.
- `config.py`: all constants.
- `dimuon.py`: selections, densities, fits, toys, scan.
- `download_data.py`: downloads the data file and writes its metadata.
- `run_z_fit.py`: Z fit, variants, toy study and J/psi check.
- `run_scan.py`: bump scan, toys, global p-value and `results/summary.csv`.
- `run_lineshape.py`: the line-shape study (added after the first version).
- `UPGRADE_PLAN.md`: the plan for the line-shape study, written before its results.
- `check_consistency.py`: checks that the README numbers match `results/`.
- `1_Z_Boson_Analysis.ipynb`: the executed analysis notebook.
- `requirements.txt`: pinned package versions.
- `tests/test_dimuon.py`: unit tests.
- `tests/test_lineshape.py`: unit tests for the line shape.
- `data/Dimuon_DoubleMu.csv`: the downloaded file, unchanged.
- `data/metadata.json`: download time, URL, size, SHA-256, rows, columns.
- `results/cutflow.csv`: events after every cut.
- `results/z_fit_nominal.json`: nominal fit, goodness of fit, uncertainties.
- `results/z_systematics.csv`: one row per variant. The column `at_limit` is Minuit's own flag. The column `at_limit_params` lists parameters within 3 percent of a fit limit, so the two can differ (the pt > 30 GeV row is an example).
- `results/z_width_free.json`: width, resolution and correlation from the free-width fit.
- `results/z_toys.csv` and `results/z_toys_summary.json`: toy fits and the pull summary.
- `results/jpsi_fit.json` and `results/scale_check.csv`: J/psi fits and the two-mass scale check.
- `results/scan_background_fit.json`, `results/scan_local.csv`, `results/scan_toys.csv`, `results/scan_summary.json`: bump scan.
- `results/summary.csv`: headline numbers.
- `results/lineshape_study.csv` and `results/lineshape_study.json`: the line-shape fits, with k and the J/psi mean used.
- `Images/`: figures written by the notebook, and `Images/lineshape.png` written by `run_lineshape.py`.

## How to run from a fresh clone

Python 3.12.5 on macOS. Run each command from the project folder with the environment active (`source .venv/bin/activate`). The times were measured on my laptop with another job running. `python download_data.py` is optional, because `data/` already has the file. If the file is there, the script prints that nothing is to do and stops. `--refresh` downloads it again. Everything else runs offline.

| Command | What it does | Time |
|---|---|---|
| `python3 -m venv .venv` | makes the environment | 1.3 s |
| `pip install -r requirements.txt` | installs the pinned packages | 22 s |
| `pytest` | runs the 28 tests | 2.3 s |
| `python download_data.py` | optional, nothing to do while the file is there; not run | not run |
| `python run_z_fit.py` | the Z fit, variants, toys and J/psi check | 8.6 s |
| `python run_scan.py` | the bump scan with its 500 toys (1 s if the saved toys are reused) | 19 s |
| `python run_lineshape.py` | the line-shape study (added after the first version) | 2.4 s |
| `jupyter nbconvert --to notebook --execute --inplace 1_Z_Boson_Analysis.ipynb` | re-executes the analysis notebook | 5.1 s |
| `python check_consistency.py` | checks the numbers in this README | 0.2 s |

## References

- CMS experiment, "Events with two muons from 2011 (Primary dataset DoubleMu 2011A)", CERN Open Data record 5201, https://opendata.cern.ch/record/5201.
- Particle Data Group, Review of Particle Physics, 2026 edition, Int. J. Mod. Phys. A 41, 2630011 (2026).

## What's next

Use the full CMS open data with simulation, apply a momentum calibration, and fit a proper line shape with radiation.
