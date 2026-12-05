# Stage 10 IRAF cross-validation

**PARTIAL.** IRAF reproduced the primary 300 s extraction geometry and a source-matched wavelength solution for both targets. Strict IRAF extraction supports both fixed-window G191-B2B absorption measurements and YZ CMi Hβ. It excludes two detector-compromised columns within 5 Å of YZ CMi Hα, so the IRAF value for that line is a valid-pixel sum.

| Quantity | G191-B2B | YZ CMi |
|---|---:|---:|
| Trace median, IRAF minus delivered (pixel) | −0.219 | +0.097 |
| Trace 90th percentile absolute difference (pixel) | 0.296 | 0.152 |
| Source arc fit RMS (Å) | 0.080 | 0.077 |
| Source arc withheld RMS, 5 lines per star (Å) | 0.524 | 0.506 |
| Mean [O I] 5577 shift subtracted (Å) | +24.002 | +5.150 |
| 5577 shift difference between sky sides (Å) | 0.282 | 1.885 |
| Median wavelength difference, IRAF minus delivered (Å) | −0.166 | +0.243 |
| Hα pEW (Å) | −5.44 ± 0.23 | Partial, +6.08 over 86.6% |
| Hβ pEW (Å) | −4.87 ± 0.12 | +8.33 ± 0.42 |

### Extraction and wavelength calibration

- `apall` traced each source from its own delivered detector-corrected image. The extraction half-width was 12 detector pixels. Two sky strips from offsets −120 to −80 and +80 to +120 pixels fed a constant spatial background model. The run used gain 1.005604267 e⁻/ADU and read noise 8.5 e⁻ from FITS. The working FITS retain native dispersion columns and use detector rows 1300–1650 inclusive, zero indexed.
- The header-verified 30 s 600-labelled calibration exposure uses the previous project's Ar–Ne identification. Its extracted detector rows contain zero pixels at or above 65,000 raw ADU (maximum 61,740 ADU). The full raw image contains one pixel above that threshold outside these rows.
- `apall` extracted Ar–Ne lamp spectra along each source trace and along each side trace offset by 100 spatial pixels. `autoidentify` ran IRAF's headless matching and wrote `identify` databases using only the existing fit-line reference list. For each matched side lamp spectrum, `reidentify` refit the spatially specific mapping with added features disabled. FITS `REFSPEC1` was attached via `hedit`, and `dispcor(linearize=no)` preserved the native wavelength grid. The Python analysis verifies the IRAF FITS nonlinear WCS against the source identification database.
- The five held-out references per target were excluded from calibration and measured separately by Gaussian centroid fitting. They test interpolation and identification consistency. The shared source of initial arc reference identifications and approximate dispersion anchors limits independence from the existing pipeline.
- A separate Python check measured [O I] 5577 in each science sky side, evaluated it against that side's IRAF lamp dispersion, and applied the mean shift when both sides agreed to within 3 Å. The search used a shared arc-coordinate interval from 12 Å below to 40 Å above each reference. Candidate [O I] 6300 and 6364 peaks did not meet the identification criteria. A 5577-based zero point leaves independent red sky validation unresolved. The IRAF `*_disp.fits` files retain the lamp-coordinate WCS, and the tables contain both lamp and sky-adjusted wavelength columns.
- IRAF scratch images use a column-wise median placeholder where detector values are undefined or DQ-flagged. IRAF receives finite numbers for tracing. The exported strict mask excludes wavelengths with any such input pixel in the fractional source aperture and requires at least 60 finite, unflagged sky samples across the strips. Delivered bad-sky, wavelength, and telluric flags further restrict the comparison. No inferred replacement is counted in a strict pEW.
- The local continuum and finite integration use the Stage 07 primary windows (±35 Å for G191-B2B and ±14 Å for YZ CMi) and sign convention, with positive emission. The comparison CSV retains alternative window definitions, valid-pixel coverage, and a delivered boxcar measurement restricted to common usable detector columns. This delivered boxcar remeasurement and the Stage 07 adopted profile-masked YZ/CALSPEC comparison baselines are different estimators.
- Formal uncertainties propagate delivered per-pixel variance and an approximate median-background variance through a Monte Carlo continuum fit. These errors omit correlated sky-pixel rejection, wavelength zero point, trace, aperture, and response covariance. The 5577 difference between sky sides and alternative integration-window results remain separate diagnostics.
- The normalized comparison does not invoke `standard`, `sensfunc`, or `calibrate`. Absolute sensitivity is outside the controlled extraction comparison. `autoidentify` replaces the interactive `identify` front end and scripted pEW measurements replace `splot`.

### Reproduce

Run `stage10_iraf/run.sh /absolute/path/to/stage09_software /absolute/path/to/new_stage_output` with a new workspace output folder. See the Stage 09 IRAF installation note for the environment. Each application's derived spectra, databases, and logs are produced inside the new directory. The analysis reads fixed project data paths from `prepare.py`. The stage ZIP includes compact spectra, tables, plots and configuration. It excludes the cropped scratch science inputs, the raw FITS, and installed software.
