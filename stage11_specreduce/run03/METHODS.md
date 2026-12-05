# Stage 11 Specreduce cross-validation

Specreduce 1.9.0 extracted the two 300 s detector-corrected frames from 2026-10-17. FITS records dispersion along x, binning 1 × 1, Sony IMX533, camera gain setting 100, effective gain 1.005604 electrons per ADU, and read noise 8.5 electrons. Both extractions used the delivered variance and read-only DQ images.

- FitTrace fitted a second-degree trace from Gaussian centroids in 36 dispersion bins after deriving the peak seed from the science pixels. The delivered trace set the broad crop and was compared after fitting. The trace RMS differences from the delivered trace are 0.255 px for G191-B2B and 0.355 px for YZ CMi.
- Background estimated a 3-sigma-clipped average in two 41-pixel strips at offsets −100 and +100. BoxcarExtract used a 37-pixel fractional aperture. A bad spatial pixel rejected the boxcar column. Independent and delivered-grid values in the table separate wavelength changes from extraction changes.
- The 30 s 600-labelled Ar–Ne lamp has one detector sample above 65,000 ADU at zero-indexed detector (x, y) = (1436, 605), far from every used source and sky strip (near y=1360–1600). Corrected arc strip extraction masked flagged samples. The delivered line IDs and fit/holdout roles seeded Gaussian centroids at the independently fitted source trace and both offset sky strips. A separate WavelengthCalibration1D quadratic was fitted in each strip. Held-out source-strip RMS is 0.244 Å for G191-B2B and 0.292 Å for YZ CMi, with five lines each. Shared lamp exposures and identities limit independence.
- A common shift estimated from the [O I] 5577 Å centroid in the two sky strips is 24.537 Å for G191-B2B and 5.841 Å for YZ CMi. The strip-to-strip differences are 0.974 and 0.741 Å. The delivered shifts supplied approximate search registration, while the adopted shifts came from the measured centroids. Only one held-out sky centroid (YZ CMi 6300 Å on the positive side, residual 0.079 Å) met fit-quality thresholds. Sky validation remains partial. The wavelength solutions were retained as method-specific candidates. Stages 01–07 continue to use their original wavelength solutions.
- HorneExtract tested interpolated spatial-profile recovery. Flux, DQ and variance were aligned together using rounded trace positions for this test, with no interpolation of detector or wavelength pixels. The library extraction was checked against its recovered fitted weights before propagating the coherent sky term. Replay of each actual bad-pixel pattern on clean, high-S/N adjacent continuum columns measured a maximum p90 absolute fractional deviation of 1.71% for the tested YZ CMi H-alpha patterns, based on 104 controls per pattern. This exercise tests profile sensitivity on continuum columns and leaves wavelength-dependent profile effects unresolved.
- Line integration uses count density, the Stage 07 line/sideband widths, a clipped linear local continuum, and partial-bin integration. Positive pEW denotes emission. Stage 07 G191-B2B applied GD71 relative response and accepted an otherwise adequately covered H-beta window with a missing core sample. The current controlled comparison uses count-density continuum normalization and flags all missing-core integrations as partial, so use rows labeled adopted Stage 07 for the historical measurement. The statistical Monte Carlo keeps the continuum mask fixed and excludes profile and wavelength covariance. Alternative windows quantify sensitivity separately.

| Target | Line | Stage 07 adopted pEW (Å) | Specreduce Horne pEW (Å) | Horne alternative windows (Å) |
|---|---|---|---|---|
| G191-B2B | Hα | −5.06 ± 0.22 | −5.29 ± 0.22 | −5.79 to −4.77 |
| G191-B2B | Hβ | −4.59 ± 0.12 | −5.16 ± 0.12 | −5.68 to −4.69 |
| YZ CMi | Hα | +7.35 ± 0.21 | +7.46 ± 0.22 | +6.46 to +9.52 |
| YZ CMi | Hβ | +8.93 ± 0.41 | +8.94 ± 0.41 | +7.93 to +9.27 |

The strict Specreduce boxcar passes the H-beta window for YZ CMi and H-alpha window for G191-B2B. YZ CMi H-alpha boxcar has 82.2% usable coverage and two missing core pixels. G191-B2B H-beta boxcar has 91.2% usable coverage and one missing core pixel. Horne estimates have full window coverage through profile-based inference at affected spatial pixels. The white-dwarf H-beta difference is material relative to formal errors and mixes coverage and continuum/response choices. These data support line sign and shape; the cross-validation gives method and window sensitivity for pEW.

## Reproduction

Use the isolated Stage 09 virtual environment. The exact dependency list is in software_versions.txt. From Lulin_work run the following, choosing a new output directory.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 stage09_software/specreduce-env/bin/python \
  stage11_specreduce/stage11_cross_validation.py --root '/mnt/E_202/lulin data' \
  --work . --out stage11_specreduce/reproduction
```

Initial run logs retain two corrected API/reporting failures. Run03 contains the verified result. Raw and corrected detector files are referenced in input_manifest.csv and excluded from the ZIP.
