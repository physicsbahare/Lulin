# Three-method extraction comparison

The figure shows the delivered Python boxcar, IRAF apall, Specreduce boxcar and Specreduce Horne extractions from the same 300 s detector frames. The comparison maps each extraction back to its original detector column, uses the delivered air-wavelength coordinate, and keeps only the intersection of valid columns for every displayed spectrum. Flux densities are transformed by the ratio of native and delivered bin widths. Each method's local pseudo-continuum uses the same sideband ranges and clipping criteria. These comparisons use count density to control the normalization. Stage 07's adopted G191-B2B pEWs used a GD71 response correction.

| Target | Line | Shared coverage | Delivered Python (Å) | IRAF apall (Å) | Specreduce boxcar (Å) | Specreduce Horne (Å) |
|---|---|---:|---:|---:|---:|---:|
| G191-B2B | Hα | 94.7% | −5.317 | −5.306 | −5.353 | −5.261 |
| G191-B2B | Hβ | 91.2% | −4.439† | −4.426† | −4.438† | −4.678† |
| YZ CMi | Hα | 82.2% | +6.088† | +6.041† | +6.037† | +6.091† |
| YZ CMi | Hβ | 95.6% | +8.929 | +8.372 | +8.906 | +9.035 |

† Valid-pixel sums. The common mask excludes one G191-B2B Hβ core pixel and two YZ CMi Hα core pixels. The full line integrals are unresolved under the common-mask comparison. The own-mask rows preserve each method's valid columns, including the profile-based Horne measurements with full Hα/Hβ window coverage.

The G191-B2B Hα boxcar values agree within 0.047 Å under the shared mask. The YZ CMi Hβ IRAF value is 0.557 Å below the delivered boxcar. The matching wavelength grid isolates extraction aperture, trace, sky estimation, and local continuum as remaining methodological differences. All three use the same detector exposure, so their statistical uncertainties are correlated.

Native air wavelengths are compared separately in three_method_trace_and_wavelength.csv. RMS deviations from the delivered wavelengths are approximately 0.21–0.30 Å on shared valid columns. An instrument-specific common shift can be checked from the measured 5577 Å sky line on both sides of each trace. Additional sky holdouts are limited by their low signal in these two exposures.

Reproduce with the Stage 09 Specreduce virtual environment and both Stage 10 and Stage 11 per-pixel outputs.

    stage09_software/specreduce-env/bin/python stage11_specreduce/stage14_compare_spectroscopy.py --specreduce stage11_specreduce/run03 --iraf stage10_iraf --out stage11_specreduce/comparison_reproduction
