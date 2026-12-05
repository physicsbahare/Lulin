# RAT J000147 period discrepancy

**PASS for variability. PARTIAL for identification of a period.** The 70 measurements show a 0.31535 mag observed peak-to-peak range, with a median formal uncertainty of 0.00673 mag. The run establishes substantial r′ variability. It does not establish a replacement for the published 69.6-minute period.

## Timing and cadence

The independent header audit identifies UTC exposure starts and 90 s integrations for all 70 images. Header JD agrees with DATE-OBS plus TIME-OBS and JD-HELIO agrees with a heliocentric-corrected midpoint. The independent ERFA calculation reproduces the delivered BJD TDB to about 38 μs. Midpoints cover 129.317 min. There are no duplicates. The median separation is 1.583 min. The 21.767 min gap is between frames 025 and 026 at 16:58:09 and 17:19:55 UTC (start times). The usable phase coverage extends over only 1.86 cycles at 69.6 min or 1.51 cycles at 85.5 min.

## Independent period search

The validation solves weighted least squares with an independent QR projection and a floating mean. The power differs from the previous generalized Lomb–Scargle result by at most 4.9 × 10⁻⁹. Frequencies use cycles per minute and periods are their reciprocals. The search covers 0.00387–0.125 cycles/min (roughly 8–259 min) with 6500 frequencies and 1.86 × 10⁻⁵ cycles/min spacing. The minimum trial period is about five median cadences. Oversampling makes the peak numerically stable. The baseline scale 1/T is 0.00773 cycles/min, larger than the 0.00267 cycles/min separating the two test frequencies. That scale is a window diagnostic. Precision for a correctly specified high-S/N model can be better.

The grid peak is 85.51 min and refining the single-sinusoid fit gives 85.50 min. The next target local peak is 32.57 min with power 0.159 versus 0.950 at the main peak. The spectral window at the two test frequencies’ difference has power 0.616, within its broad central response. The window alone does not identify an alias that maps the published period to the observed peak. At 85.5 min, the largest folded phase interval without samples is 0.186 cycles. The 69.6-min fold has smaller gaps from overlap across the two cycles, although each individual cycle is incompletely observed.

## Fit residuals and instrumental sensitivity

| Fit | Period (min) | Reduced χ² from formal errors | Residual RMS (mag) | Five-block prediction RMS (mag) |
|---|---:|---:|---:|---:|
| Published period fixed | 69.6 | 86.17 | 0.05794 | 0.11227 |
| Observed-period reference fixed | 85.51 | 12.93 | 0.02586 | 0.03128 |
| Single sinusoid, free | 85.50 | 13.13 | 0.02586 | 0.04265 |
| Single sinusoid with linear baseline, free | 86.19 | 11.66 | 0.02444 | 0.07032 |
| Two harmonics, free | 82.85 | 2.29 | 0.01012 | 0.01919 |
| Two harmonics, published period fixed | 69.6 | 48.53 | 0.05011 | 0.08894 |

The free two-harmonic model improves AICc by 119.4 and BIC by 115.8 relative to the free sinusoid, under a Gaussian model with a fitted common error scale. Its lower time-block prediction error also supports a non-sinusoidal shape over the observed interval. The linear baseline gives a modest in-sample improvement and worsens predictions. Lag-one residual correlation is 0.81 for the free single sinusoid and 0.23 for the free two-harmonic fit. Information criteria and ordinary chi-square references assume independent residuals. The criteria are descriptive here. The fixed 85.51-minute model uses a period estimated from the entire series and its displayed blocked prediction error benefits from that choice. Use the free-period row for strictly held-out comparison.

Omitting the first or last fifth gives 88.73 or 81.32 min. Fitting either side of the gap alone gives peaks above 107 min, beyond the individual subsequence baselines and poorly constrained. Leaving each comparison star out moves the optimum only between 85.47 and 85.53 min. Detector y is strongly degenerate with the astrophysical light curve (Spearman ρ = −0.884 overall, and −0.982 and −0.884 within the two segments). The detector y correlation drops to 0.018 in the two-harmonic residual. Single-harmonic residuals correlate with background (ρ = 0.588), dropping to 0.270 for two harmonics. Airmass and time have identical ranks. These correlations cannot distinguish brightness changes from detector drift or other time-dependent effects.

Adding one nuisance regressor at a time moves the free two-harmonic solution to 80.67 min for detector y, 83.21 min for sky background, or 83.50 min for a step across the gap. A free single sinusoid with a gap step instead gives a poorly identified 232 min period and a fitted 0.56 mag offset. The 69.6 min fits that include detector y require contributions of 0.23–0.27 mag across the detector range. They still have worse held-out prediction than the free two-harmonic model. These unconstrained fits diagnose degeneracy. They do not measure an instrumental correction, and none was applied to the light curve.

The cutout audit's two dark-template stress variants change the curve by 0.0096–0.0104 mag peak-to-peak, and omitting the whole flat changes it by 0.0458 mag. Adding those perturbations back to the verified curve gives single-sinusoid periods of 85.27–85.72 min and target variations of 0.313–0.317 mag. The two-harmonic peak shifts to 82.70–84.30 min. The stress tests rule out the measured dark template or the entire measured flat correction, at those tested amplitudes, as the sole source of the observed range. They leave time-dependent calibration changes or unresolved contamination unmeasured.

## Injection-recovery

Seed 20261205 reproduces 12,960 trials. The signals have 0.137 mag fundamental semiamplitude, finite 90 s integration, and periods of 60, 69.6, 77, 85.51, or 100 min. Each cadence/noise/period combination has 24 trials at each of 12 starting phases. There are three noise scenarios. Formal white noise uses the measured per-point errors. Correlated noise adds 0.025 mag RMS with an illustrative 7 min exponential correlation time, scaled using the single-sinusoid residuals. The waveform stress adds a 0.045 mag second harmonic of varying phase and a linear drift of up to ±0.03 mag end to end. All trials are recovered with the same floating-mean single-sinusoid search. Controls retain 70 samples and the observed baseline. One moves 13 observations into the large gap and the other uses uniform sampling. These schedules are simulations, with interpolated formal errors.

For a 69.6 min input at the observed timestamps, 288/288 formal-white trials, 277/288 correlated trials, and 192/288 correlated-plus-waveform trials recovered within 5%. In the stress scenario the 16th–84th percentiles were 66.3–73.5 min, and gap redistribution improved recovery to 239/288. No trial with a 69.6 min input at the observed timestamps landed within 5% of 85.5 min under any of the tested scenarios. The upper Wilson interval endpoint per scenario is about 1.3% for 0/288 under the trial sampling model. These are conditional simulation results. The true waveform, phase, and instrument-dependent trends remain unknown. Simulations show that the sampling gap can degrade period recovery for some waveforms. They do not reproduce the observed displacement or assign a probability to the star's true period.

The repeatable result is strong variability with a preferred single-sinusoid timescale near 85.5 min for this run. The published 69.6 min and the empirical fit should be shown separately. Residual structure, phase sampling, and the coupling of drift to time prevent a precise independent astrophysical period determination.
