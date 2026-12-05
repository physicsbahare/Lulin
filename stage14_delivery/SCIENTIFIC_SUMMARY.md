# Lulin observing analysis

| Validation | Status | Finding |
|---|---|---|
| Stage 01–07 archive integrity | PASS | All eight baseline ZIPs passed CRC verification. The Stage 02 baseline recorded 32 corrected 2D reproductions and 30 agreeing FITS/CSV pairs. |
| Night 1 calibration | PARTIAL | All 70 frames were calibrated. Individual temperatures are missing in 63 headers. |
| Night 1 identification and photometry | PASS | Gaia plate holdout median 0.35 arcsec. Target match 0.38 arcsec. All 70 r′ exposures passed with seven comparison stars and a separate check star. IRAF and Photutils agree to 0.00047 mag RMS. |
| Independent period identification | PARTIAL | The 129.3-minute run gives an 85.5-minute sinusoidal peak. Time subsets and model choice move it to roughly 81–89 minutes. The published 69.6 minutes remains the literature value. |
| IRAF, PyRAF and Specreduce execution | PASS | IRAF extraction, arc calibration, dispersion correction and apphot ran. PyRAF verified arc assignments. Specreduce tracing, extraction and wavelength fitting ran. |
| Night 2 wavelength validation | PARTIAL | Arc holdouts and two-sided 5577 Å checks passed. Additional independent sky-line evidence is weak. Native wavelengths differ from delivered wavelengths by 0.21–0.30 Å RMS on shared columns. |
| Night 2 Balmer cross-validation | PARTIAL | Shared masks exclude one G191-B2B Hβ core column and two YZ CMi Hα core columns. Full-coverage YZ CMi Hα requires a spatial profile model. |
| G191-B2B relative CALSPEC continuum | PARTIAL | GD71-only sensitivity gives a 10.3% median absolute continuum-shape discrepancy after fitted normalization at 300 s. |

## Primary Night 2 measurements

| Target | Hα pEW (Å) | Hβ pEW (Å) | Adopted Stage 07 method |
|---|---:|---:|---|
| G191-B2B | −5.06 ± 0.22 | −4.59 ± 0.12 | GD71 response and fixed absorption windows |
| YZ CMi | +7.35 ± 0.21 | +8.93 ± 0.41 | Profile-masked extraction |

Positive pEW denotes emission. Quoted errors are formal statistical errors. YZ CMi window ranges span 6.35–9.40 Å for Hα and 7.88–9.12 Å for Hβ. Specreduce Horne recovered full-window YZ CMi measurements of +7.46 ± 0.22 Å and +8.94 ± 0.41 Å. IRAF YZ Hα had 86.6% coverage with two missing core columns. G191-B2B Hα agrees to 0.05 Å across three boxcar implementations on the common mask and grid. IRAF YZ Hβ differs from delivered Python by 0.56 Å in that controlled comparison. G191 Hβ depends on the response, mask and wavelength grid. The linked methods and CSVs specify each choice and preserve correlated, shared-input measurements.

The 30 s Ar–Ne lamp has one pixel at or above 65000 ADU globally. The extraction and line masks control the fit. Both independent reductions used the same lamp and reference transition identities, then fit centroids and held out lines. Their 5577 Å offsets set the instrumental zero points. The fixed absorption windows measure pEW over part of each broad Balmer profile. The data do not support absolute flux calibration, luminosity, precise radial velocity, atmospheric parameters, or a flare claim.
