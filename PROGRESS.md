# Lulin progress

- **Stage 08 PASS** — inventoried Night 1 and verified all eight prior stage archives.
- **Stage 09 PASS** — executed workspace-local Community IRAF, PyRAF, Specreduce, and astrometry software. The existing phd environment was read-only.
- **Stage 10 PARTIAL** — reduced both 300 s spectra with IRAF. Arc holdouts validated. Weak red sky lines and missing YZ CMi Hα core columns limit validation.
- **Stage 11 PARTIAL** — reduced both spectra with Specreduce. Arc holdouts and profile extraction validated. Additional sky-line validation remains limited.
- **Stage 12 PARTIAL** — calibrated 70 frames and validated the Gaia WCS. Individual detector temperature is missing in 63 science headers.
- **Stage 13 PASS for differential photometry and PARTIAL for period** — used all 70 exposures. Photutils and IRAF agree within 0.00047 mag RMS. The 85.5-minute candidate depends on waveform and sampled time span.
- **Stage 14** — assembled presentation and report materials in FINAL_RESULTS with compact stage outputs and scientific status tables.

The scripts and documentation are on GitHub main at commit ded03966eb1b41f9782828342c2c88d42fc754d6. Raw inputs and large products remain on E_202.

## Stage 15 final scientific validation

- **PASS** — independently verified Night 1 FITS timing and Gaia identity, reproduced the 70-point 0.315 mag variability and audited comparison stability and source tracking.
- **PARTIAL** — empirical periodogram peak remains 85.51 min. The period is unresolved given the 21.77 min gap, position–time confounding and sensitivity to the waveform. Injection tests and systematics checks are included.
- **PASS for line detections, PARTIAL for full cross-validation** — G191-B2B Balmer absorption and YZ CMi Balmer emission are reproducible. The historical G191-B2B Hβ and strict IRAF YZ CMi Hα integrals have incomplete cores. Additional sky-line checks are limited.
- The Stage 15 deliverables are in stage15_final_validation and Lulin_FINAL_VALIDATED.zip. The prior Lulin_FINAL_RESULTS.zip is preserved.
