# ThinFilmXRD

I use ThinFilmXRD to fit diffraction peaks and estimate coherent film thickness from Laue fringes. On one (In,Mn)As film, the low-angle fringes of (002) and (004) both give **25.30 nm**. Move to the high-angle side of (002) on the same specimen and the estimate becomes **26.33 nm**. The difference is larger than the regression error on either fit. [Fringe positions and fit residuals](reports/inas_002_004.json)

The input is a two-column CSV with 2θ in degrees and measured intensity, plus a YAML file with the wavelength in ångströms.

## Run a peak analysis

From a clone of this repository, using Python 3.10 or newer:

```shell
python -m pip install -r requirements.txt
python -m src.analyze examples/data/sample_data.csv examples/data/sample_metadata.yaml --center 46.5 --window 0.5 --reflection-l 2
```

The command writes JSON with input hashes, peak parameters, observed FWHM, fit residual RMS, and Bragg spacing. The 11-point bundled demonstration gives a center of 46.50879° and a spacing of 1.95104 Å. Assigning the reflection as (002) gives a normal repeat of 3.90209 Å. The example metadata describes a substrate demonstration and supplies no independent film-strain or thickness reference.

The CLI uses a constant background by default. Use `--background linear` when the local baseline slopes. The original `fit_single_peak(scan, guess_center, window)` API and [notebook](examples/demonstration.ipynb) retain the zero-background default. The profile combines a Gaussian and Lorentzian with a shared scale. The reported `fwhm_deg` solves the half-height of the combined profile above background. Covariance errors assume unweighted residuals and omit instrument calibration, wavelength error and model uncertainty.

The metadata must have `scan_type: theta_2theta` and a positive `wavelength_angstrom`. The reported plane spacing is λ/(2 sin θ). For an explicitly assigned (00l), the (001) normal repeat equals l times that spacing. Identifying this repeat with a crystallographic c axis requires c perpendicular to (001). Supply a stress-free (001) normal repeat of the same material with `--reference-repeat-angstrom` to compute out-of-plane strain in percent. A substrate peak, an unindexed peak or an unresolved film/substrate doublet cannot establish film strain.

## Estimate coherent film thickness from indexed minima

Select well-resolved Laue minima belonging to one film reflection. Provide a second CSV with columns `order,approx_two_theta_deg`. Orders increase with angle, with the central Bragg maximum at zero and the nearest minima at −1 and +1. Missing orders are allowed when their indices are known. Give at least three nonzero orders. Add `--fringes minima.csv --fringe-window 0.055` to the peak command, choosing a half-width in degrees appropriate to the scan. The bundled 11-point example has no identified fringes.

The routine locates a bracketed intensity minimum within each selected window, refines it locally with three measured points, and regresses qz = 4π sin θ / λ against order. The coherent thickness is 2π divided by the fitted slope. Inspect the returned positions, residuals and R². The slope standard error only represents scatter around the fitted period. Fringe indexing, substrate interference, thickness distributions and angle calibration can all affect the estimate. Specular XRR Kiessig fringes require a separate reflectivity treatment. [Laue oscillation analysis in thin films](https://doi.org/10.1515/znb-2022-0020)

## Measured example

The xrayutilities InAs(002) and InAs(004) scans contain diffraction from an (In,Mn)As film on an InAs substrate. Run this example from the repository root. The script verifies the compressed measurement against its pinned SHA-256 and applies the original example's +0.035° correction to the measured 2θ. [Upstream measurement](https://github.com/dkriegner/xrayutilities/blob/deff08fbe98d5995513757b7a6d57cffe21b9a3f/examples/data/inas_layer_radial_002_004.ras.bz2) · [Upstream model and acquisition settings](https://github.com/dkriegner/xrayutilities/blob/deff08fbe98d5995513757b7a6d57cffe21b9a3f/examples/simpack_xrd_InAs_fitting.py)

```shell
curl.exe -fL https://raw.githubusercontent.com/dkriegner/xrayutilities/deff08fbe98d5995513757b7a6d57cffe21b9a3f/examples/data/inas_layer_radial_002_004.ras.bz2 -o inas.ras.bz2
python -m examples.inas_measured inas.ras.bz2
```

On macOS or Linux use `curl` in place of `curl.exe`. The 2,501-point trace gives a substrate-dominated center of 61.15852° and a corresponding normal repeat of 6.05663 Å. The upstream model uses 6.057 Å for the substrate. Five low-angle film minima give **25.30 nm coherent thickness**, with a regression-only standard error of 0.36 nm and R² = 0.99940. The upstream example describes the film as approximately 25 nm and initializes its model at 25.4 nm. This result checks consistency with that description. Independent thickness metrology is unavailable in the cited example. The archived result includes the five refined minima, their assigned orders and the fit residuals. [Measured run JSON](reports/inas_004.json)

### Cross-check on the (002) reflection

The first scan in the same RAS file records 1,501 points around (002). Its low- and high-angle tails provide two sets of consecutive minima on the same specimen. Each tail is fitted separately with its own intercept and relative indices. Offsetting all indices on one tail changes only its intercept. The comparison uses the periods to estimate coherent thickness and makes no absolute-order or film-strain assignment.

| Reflection and tail | Minima | Coherent thickness (nm) | Regression SE (nm) |
| --- | ---: | ---: | ---: |
| (002) low angle | 6 | 25.297 | 0.438 |
| (002) high angle | 4 | 26.332 | 0.685 |
| (004) low angle | 5 | 25.296 | 0.358 |

Changing the (002) search half-width from 0.055° to 0.040° or 0.070° retained all ten refined positions. The two low-angle results agree closely, while changing sides on (002) shifts the estimate by 1.035 nm, larger than either individual regression standard error. These are measurements on one specimen. The side dependence shows a source of variation beyond scatter around each fitted line. [Full comparison, minima and residuals](reports/inas_002_004.json)

![Measured (002) and (004) traces with selected low-angle and high-angle minima marked](reports/inas_002_004.png)

Rebuild the figure from the verified source scan with the optional plotting dependency:

```shell
python -m pip install matplotlib
python -m examples.inas_measured inas.ras.bz2 --plot reports/inas_002_004.png
```

## Tests

```shell
python -m pip install pytest
python -m pytest -q
```

Tests cover the original parser, real CLI entry point, known peak profiles with sloping background, Bragg-law strain, and a finite stack of planes with independently calculated diffraction intensity.

## License

The repository owner's original software and documentation are licensed under the [PolyForm Noncommercial License 1.0.0](LICENSE). Use of that material outside the permitted purposes requires separate permission from the owner.

Copies previously distributed under the [BSD-2-Clause license](licenses/BSD-2-Clause.txt) retain those terms. [Previous revision](https://github.com/mufeedkeenari/ThinFilmXRD/tree/5a6a4e11286fccf12631ecbf40a1e7c69b463d27)

The InAs measurements and acquisition settings come from the xrayutilities example and retain their source terms. [Upstream example](https://github.com/dkriegner/xrayutilities/tree/deff08fbe98d5995513757b7a6d57cffe21b9a3f/examples)
