# Final presentation figures

All figures were rendered in Stage 15 at 300 DPI PNG and as PDF. Statistical plots use vector graphics in PDF. Image panels retain detector pixels with vector axes and annotations. Paths below point to the PDF. Use the same filename stem for the PNG.

## Night 1

| Figure | Scientific purpose and source |
|---|---|
| [Finding chart](night1_audit/figures/night1_finding_chart.pdf) | Identifies the target, seven comparison stars, and check star with a target aperture inset. Stage 12 reference image/WCS and Stage 13 centroid table. |
| [Raw and calibrated image](night1_audit/figures/night1_raw_calibrated.pdf) | Compares original and dark/flat-corrected frames on labeled ADU scales. Original FITS and Stage 12 corrected FITS. |
| [Comparison and check stars](night1_audit/figures/night1_comparison_check.pdf) | Tests ensemble stability with the withheld check-star and seven leave-one-out curves. Stage 13 photometry independently reconstructed in Stage 15. |
| [Seeing, airmass, and sky](night1_audit/figures/night1_fwhm_airmass_sky.pdf) | Shows observing conditions across the gap. Stage 13 registration QC and verified BJD TDB times. |
| [Differential light curve](period/figures/differential_light_curve.pdf) | Shows the 70 measurements, formal errors and missing time interval. Stage 13 aperture photometry and Stage 15 timing audit. |
| [GLS periodogram](period/figures/gls_periodogram.pdf) | Shows independent floating-mean power for target and check, with the observed and published periods marked. Stage 15 fit to Stage 13 series. |
| [Spectral window](period/figures/spectral_window.pdf) | Identifies frequency response of the measured cadence and marks the separation between the two candidate frequencies. Stage 15 calculation on verified times. |
| [Phase-folded light curves](period/figures/phase_folded.pdf) | Shows each tested fold over two displayed cycles and the corresponding fitted sinusoid. Stage 15 independent weighted fits. |
| [Two fits and residuals](period/figures/period_fits_residuals.pdf) | Compares time-domain predictions and structured residuals with the gap flagged. Stage 15 fit to Stage 13 series. |
| [Injection recovery](period/figures/injection_recovery.pdf) | Shows period recovery rates for observed timestamps and distributions for 69.6 min injections under alternate cadences. The dashed line marks 69.6 min and the dotted line marks the observed peak. Stage 15 simulated cadence and waveform tests. |

## Night 2

| Figure | Scientific purpose and source |
|---|---|
| [Raw corrected spectra](night2/figures/raw_corrected_spectra.pdf) | Raw and detector-corrected UVEX cutouts. Each panel labels its own ADU scale. Original FITS and delivered Stage 02 images; Stage 15 display. |
| [Spectral traces](night2/figures/spectral_traces.pdf) | Detector coordinates of fitted traces and actual IRAF extraction/background windows. Stage 10 apall parameters and Stage 11 trace; Stage 15 display. |
| [Identified arc](night2/figures/identified_arc.pdf) | Extracted Ar–Ne lamp and accepted source-aperture references. Stage 10 native lamp FITS and arc-line table; Stage 15 display. |
| [Dispersion and residuals](night2/figures/dispersion_and_residuals.pdf) | Native air-wavelength solutions and separate fit and holdout lamp residuals. Stages 10–11 independent centroid and wavelength products; Stage 15 audit. |
| [Shared mask profiles](night2/figures/shared_mask_profiles.pdf) | Matched detector columns and air grid isolate extraction choices. Gaps mark rejected samples. Stages 10–11 per-pixel spectra; Stage 15 recomputation. |
| [G191 calspec](night2/figures/g191_calspec.pdf) | GD71-only continuum shape comparison and continuum-band residuals. Stages 04–05 masks and response method; Stage 15 reconstruction from FITS. |
| [G191 balmer](night2/figures/g191_balmer.pdf) | Fixed ±35 Å Balmer pseudo-equivalent widths with local sidebands. Missing observed bins are omitted from both curves. Stage 05 measurement conventions; Stage 15 FITS and CALSPEC audit. |
| [Yz balmer profiles](night2/figures/yz_balmer_profiles.pdf) | Full-window Balmer emission from two independent profile estimators on shared inputs. Stages 06 and 11 extraction products; Stage 15 normalization. |
| [Yz bad pixel extraction](night2/figures/yz_bad_pixel_extraction.pdf) | Flagged spatial pixels and incomplete strict IRAF profile compared with masked spatial-profile estimates. Original/delivered UVEX FITS and Stages 06, 10–11 extraction products. |
| [Yz overview](night2/figures/yz_overview.pdf) | Native-grid Horne spectrum with only securely identified Balmer features marked. Stage 11 native-grid Horne extraction; Stage 15 display. |
| [Balmer measurement summary](night2/figures/balmer_measurement_summary.pdf) | Formal errors and empirical systematic ranges shown separately. G191 ranges use complete sensitivity variants and YZ ranges use alternate windows. Stage 15 G191 sensitivity and YZ profile recalculations; Stage 07 adopted values reproduced. |
