# Lulin final scientific validation

Stage 15 rechecks the archived reduction and the original FITS, scripts, and execution logs. It uses the 70 existing r′ apertures and the primary 300 s spectra of G191-B2B and YZ CMi. The previous final archive is preserved. The [measurement table](FINAL_MEASUREMENTS.csv) gives method, provenance, formal statistical uncertainty, tested systematic sensitivity, and validation status for each reported quantity.

| Conclusion | Status | Evidence |
|---|---|---|
| RAT J000147 timing, identity, tracking and variability | PASS | Original timestamps and independent barycentric correction agree. Gaia confirms identification. All 630 selected stellar aperture visits pass saturation and mask checks. The target varies by 0.31535 mag. |
| RAT J000147 photometric scale and calibration compatibility | PARTIAL | Seven comparison stars and a withheld check support the variability. IRAF and Photutils agree to 0.00047 mag RMS. Individual temperatures are missing in 63 science headers. |
| Preferred sinusoidal timescale during Night 1 | PARTIAL | The periodogram peaks at 85.51 min. A two-harmonic fit gives 82.85 min and predicts held-out blocks better. Detector position, waveform, and sampling affect the inference. |
| Unique astrophysical period from Night 1 | FAIL | The series spans fewer than two cycles, the best sinusoid leaves correlated residuals, and even more flexible fits do not isolate cadence and detector effects. The published period remains 69.6 min. |
| IRAF/PyRAF and Specreduce processing | PASS | Native tasks and independently generated extraction, arc, and dispersion products are backed by execution records. The preserved initial IRAF failure is documented along with its successful retry. |
| External wavelength accuracy | PARTIAL | Five source-aperture arc holdouts per star and method give RMS 0.24–0.52 Å. A two-sided 5577 Å measurement supplies the zero point. Additional sky lines lack sufficient signal for a comparable external check. |
| G191-B2B Balmer absorption | PASS | Hα is consistent across common-mask extractions. Hβ absorption is present in the full-coverage methods. |
| G191-B2B continuum and quantitative Hβ baseline | PARTIAL | Median absolute GD71-response continuum discrepancy is 10.30% over 27 bands. The original −4.586 Å Hβ pEW omitted one core column. It remains a historical valid-pixel sum. |
| YZ CMi Balmer emission | PASS | Stage 06 profile replay reproduces full-window Hα and Hβ. Specreduce Horne independently recovers the spatially masked samples using the same input images. |
| YZ CMi strict IRAF Hα and epoch variability | PARTIAL | Strict IRAF retains 86.6% coverage with two missing core columns. Three exposure measurements and window sensitivity provide insufficient evidence for time variability or a flare. |

## Night 1

The original frames are dated 2026-10-16 UTC. Site data and FITS comments support the exposure-start interpretation. JD and heliocentric keyword checks and an independent Earth-vector BJD calculation confirm the time frame. The 21.77 min midpoint gap is real. Target identification is secure against published coordinates and Gaia DR3. No target, comparison or check aperture contains a saturated or rejected pixel. On reserved frames the check-star scatter is 0.00465 mag, compared with the 0.31535 mag target range. The 0.00673 mag median formal error and 0.00047 mag cross-code RMS describe measurement precision under a shared reduction. They do not capture calibration uncertainty.

The preferred one-sinusoid fit is near 85.5 min with reduced χ² = 13.13. The same model fixed at 69.6 min performs worse. The time gap reduces recovery for some realistic stress scenarios. The tested cadence and noise models did not shift a 69.6 min injection to near 85.5 min. Detector y changed by 46.34 pixels around the gap and strongly covaries with the target light curve. The check star was stable and both dark and flat stress variants preserve the variability and the fitted one-sinusoid peak near 85.5 min. Position-dependent throughput and wavelength-independent calibration errors cannot be uniquely separated from the intrinsic waveform over this interval. The [period investigation](PERIOD_DISCREPANCY_REPORT.md) gives the model, sampling and injection details.

## Night 2

The original header dates are 2026-10-17 UTC. Wavelengths are in air Å with dispersion along the detector x axis. The numerical audit compares zero-based detector coordinates and converts to the relevant IRAF indexing when needed. Spectra share corrected images, arc exposures and reference transitions. Independently fitted centroids, profiles and held-out residuals demonstrate cross-method reproducibility within those shared inputs. The 5577 Å zero point is applied once. Arc precision alone cannot establish an absolute stellar wavelength scale.

The GD71-only response reproduces the G191-B2B continuum discrepancy. The recreated fitted Hα pEW is −5.058 ± 0.238 Å, compared with −3.740 Å for the broadened CALSPEC model on identical valid pixels. The difference persists over the tested continuum, wavelength, resolution and extraction choices. The individual cause remains unresolved. The G191-B2B historical Hβ result (−4.586 Å) is incomplete in the line core. The full-coverage GD71-matched Horne estimate is about −5.34 Å and is method dependent.

For YZ CMi, the adopted 300 s spatial-profile values are +7.354 ± 0.211 Å for Hα and +8.930 ± 0.405 Å for Hβ in this statistical replay. Alternate windows give 6.35–9.40 Å and 7.88–9.12 Å, respectively. Positive pEW is emission and negative pEW is absorption. The four Hα spatial pixels implicated in the mask are far below saturation. Specreduce Horne gives +7.462 and +8.936 Å with full line-window coverage. Common-mask Hα sums are incomplete and should remain separate from profile-based full-window pEWs. The [Night 2 validation](night2/NIGHT2_VALIDATION.md) documents the extraction, wavelength checks, systematics and simulations.

## Course alignment

- CCD calibration uses matched raw darks with bias included, detector bad-pixel masks and normalized flats.
- Imaging uses Gaia source identification, aperture integration, local sky annuli and ensemble differential photometry. IRAF apphot.phot is the independent aperture check.
- Time-series analysis uses UTC/BJD timing, weighted periodograms, the sampling window, phase folds, residual diagnosis, and explicit injection-recovery.
- Long-slit spectroscopy uses detector-corrected frames, traced extraction apertures, off-source backgrounds, arc reference identification, and shared-pixel comparisons. The logs document IRAF apall, autoidentify, reidentify, hedit and dispcor, with PyRAF imgets verifying arc-reference assignment. Specreduce used FitTrace, Background, BoxcarExtract, HorneExtract and WavelengthCalibration1D.
- Relative response validation uses the Python GD71-only spline and CALSPEC after normalization; IRAF standard, sensfunc and calibrate were not run. The file named calibrate.cl runs arc identification, reference assignment and dispersion correction.

## Limitations

Night 1 covers a single short sequence with a 21.77 min interruption. Airmass, time and parts of the guiding drift covary. The available FITS cannot explain what happened during the gap or verify individual detector temperatures for 63 frames. Color-dependent extinction, unresolved blending, residual flat-field structure, and correlated noise are not fully identifiable. Tested dark and flat stress curves are bounds for those constructed scenarios, not error bars. Injection frequencies, phases, amplitudes and nuisance models are finite choices. The simulated recoveries are conditional on those choices.

Night 2 uses only two primary exposures, with a common lamp and delivered calibration lineage. Weak independent sky lines limit absolute wavelength validation. Strict masks omit some common-grid core pixels, and full-window masked-profile estimates depend on the reconstructed spatial profile. The CALSPEC spectrum and GD71 response carry shared systematics, and broad Balmer absorption depends on the chosen windows and effective resolution. Statistical pEW uncertainties omit calibration covariance, and systematic ranges are sensitivities rather than confidence intervals. The exposure-to-exposure YZ estimates do not resolve time variability after those effects. The observations do not support atmosphere parameters, a precise radial velocity, absolute flux or luminosity, or a flare inference.
