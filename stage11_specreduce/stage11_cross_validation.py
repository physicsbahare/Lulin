#!/usr/bin/env python3
"""Controlled two-star Specreduce extraction and air-wavelength validation."""
import argparse
import csv
import json
from pathlib import Path
import shutil
import traceback
from zipfile import ZipFile

import astropy
from astropy import units as u
from astropy.io import fits
from astropy.modeling.models import Polynomial1D
from astropy.nddata import NDData, VarianceUncertainty
from astropy.stats import sigma_clip
from astropy.table import Table
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import trapezoid
from scipy.optimize import curve_fit
from scipy.signal import find_peaks
import specreduce
from specreduce.background import Background
from specreduce.extract import BoxcarExtract, HorneExtract
from specreduce.tracing import ArrayTrace, FitTrace, FlatTrace
from specreduce.wavecal1d import WavelengthCalibration1D

STARS = ('G191-B2B', 'YZ-CMi')
BALMER = {'Hbeta': 4861.333, 'Halpha': 6562.8}
SKY = (5577.338, 6300.304, 6363.776)
WIDTH = 37
SKY_WIDTH = 41
SKY_OFFSET = 100

def only(paths):
    paths = list(paths)
    if len(paths) != 1:
        raise ValueError(f'Expected one file, got {paths}')
    return paths[0]


def write_rows(path, rows):
    fields = list(dict.fromkeys(k for row in rows for k in row)) or ['status']
    with path.open('w', newline='') as stream:
        w = csv.DictWriter(stream, fields)
        w.writeheader()
        w.writerows(rows)


def read_rows(path):
    with path.open(newline='') as stream:
        return list(csv.DictReader(stream))


def rms(a):
    return float(np.sqrt(np.mean(np.square(a)))) if len(a) else None


def data_image(image, variance, mask):
    return NDData(image, uncertainty=VarianceUncertainty(variance), unit=u.adu, mask=mask)


def fit_peak(x, y, expected, radius, smax):
    within = np.isfinite(y) & (abs(x - expected) <= radius)
    xx = x[within] - expected
    yy = y[within]
    if len(xx) < 10:
        return {'status': 'too_few'}
    noise = 1.4826 * np.median(abs(np.diff(yy) - np.median(np.diff(yy)))) / np.sqrt(2)
    peaks = find_peaks(yy, prominence=max(2 * noise, 1e-8))[0]
    peaks = peaks[abs(xx[peaks]) < radius * .7]
    if not len(peaks):
        return {'status': 'no_peak'}
    top = peaks[np.argmax(yy[peaks])]
    baseline = np.median(yy)
    def model(x, amp, mu, sigma, zero, slope):
        return amp * np.exp(-.5 * ((x - mu) / sigma)**2) + zero + slope*x
    try:
        p, cov = curve_fit(model, xx, yy, p0=[max(yy[top]-baseline, 1), xx[top], 3, baseline, 0],
                           bounds=([0, -.8*radius, .7, -np.inf, -np.inf],
                                   [np.inf, .8*radius, smax, np.inf, np.inf]), maxfev=2500)
    except (ValueError, RuntimeError) as exc:
        return {'status': 'fit_failed', 'detail': str(exc)}
    error = np.sqrt(np.diag(cov))
    snr = p[0] / max(error[0], 1e-12)
    usable = snr >= 5 and error[1] < 1.6 and abs(p[1]) < .7*radius and .75 < p[2] < .97*smax
    return {'status': 'accepted' if usable else 'weak_or_boundary', 'centroid': expected + p[1],
            'centroid_error': error[1], 'sigma': p[2], 'amplitude_snr': snr}


def strip(image, mask, trace, offset, halfwidth, median):
    x = np.arange(image.shape[1])
    y = np.rint(trace).astype(int)[None,:] + offset + np.arange(-halfwidth, halfwidth + 1)[:,None]
    values = np.ma.array(image[y,x], mask=mask[y,x] | ~np.isfinite(image[y,x]))
    if median:
        return np.ma.median(values, axis=0).filled(np.nan)
    return sigma_clip(values, sigma=3, axis=0).mean(axis=0).filled(np.nan)


def arc_solution(x, arc_profile, references, target, offset):
    lines = []
    for row in references:
        result = fit_peak(x, arc_profile, float(row['centroid_px']), radius=14, smax=9)
        lines.append(dict(target=target, spatial_offset_px=offset, air_A=float(row['reference_air_A']),
                          role=row['role'], seed_px=float(row['centroid_px']), **result))
    fit = [r for r in lines if r['status'] == 'accepted' and r['role'] == 'fit']
    holdout = [r for r in lines if r['status'] == 'accepted' and r['role'] == 'holdout']
    if len(fit) < 14 or len(holdout) < 3:
        raise ValueError(f'Insufficient accepted arc lines at spatial offset {offset}')
    wavecal = WavelengthCalibration1D(pix_bounds=(0, int(x[-1])), ref_pixel=float(np.median(x)), wave_air=True)
    def model(rows):
        return wavecal.fit_lines([r['centroid'] for r in rows], [r['air_A'] for r in rows],
                                 degree=2, refine_fit=False).p2w
    for _ in range(3):
        current = model(fit)
        clean = [r for r in fit if abs(current(r['centroid']) - r['air_A']) < .9]
        if len(clean) < 14 or len(clean) == len(fit):
            break
        fit = clean
    solution = model(fit)
    wave = solution(x)
    if not np.all(np.diff(wave) > 0):
        raise ValueError('Nonmonotonic wavelength solution')
    for row in lines:
        row['used_in_fit'] = row in fit
        if 'centroid' in row:
            row['residual_A'] = solution(row['centroid']) - row['air_A']
    metrics = dict(target=target, spatial_offset_px=offset, n_fit=len(fit), n_holdout=len(holdout),
                   fit_rms_A=rms([r['residual_A'] for r in fit]),
                   holdout_rms_A=rms([r['residual_A'] for r in holdout]))
    return wave, lines, metrics


def measure(w, f, e, center, widths, rng):
    half, inner, outer = widths
    dx = w - center
    good = np.isfinite(f) & np.isfinite(e) & (e > 0)
    cont = good & (abs(dx) >= inner) & (abs(dx) <= outer)
    A = np.column_stack((np.ones(len(w)), dx / 50))
    edge = np.r_[w[0]-(w[1]-w[0])/2, (w[:-1]+w[1:])/2, w[-1]+(w[-1]-w[-2])/2]
    dw = np.maximum(0, np.minimum(edge[1:], center+half)-np.maximum(edge[:-1], center-half))
    line = good & (dw > 0)
    coverage = float(dw[line].sum() / (2 * half))
    result = dict(coverage=coverage, missing_core_pixels=int(np.sum(~good & (dw > 0) & (abs(dx) < 5))))
    for _ in range(4):
        if min(np.sum(cont & (dx < 0)), np.sum(cont & (dx > 0))) < 6:
            return dict(result, status='insufficient_continuum'), None
        inv = np.linalg.pinv(A[cont] / e[cont,None])
        c = A @ (inv @ (f[cont] / e[cont]))
        resid = f - c
        mad = 1.4826 * np.median(abs(resid[cont] - np.median(resid[cont])))
        new = cont & (abs(resid) < 4*np.sqrt(e**2 + mad**2))
        if np.array_equal(new, cont):
            break
        cont = new
    if min(np.sum(cont & (dx<0)), np.sum(cont & (dx>0))) < 6:
        return dict(result, status='clip_failure'), None
    inv = np.linalg.pinv(A[cont]/e[cont,None])
    c = A @ (inv @ (f[cont]/e[cont]))
    if not np.any(line) or np.any(c[line] <= 0):
        return dict(result, status='nonpositive_continuum_or_no_line'), c
    partial = float(np.sum((f[line]/c[line]-1) * dw[line]))
    result['valid_pixels_pEW_A'] = partial
    if coverage < .9 or result['missing_core_pixels']:
        return dict(result, status='partial_only'), c
    cc = ((f[cont] / e[cont] + rng.normal(size=(1000,cont.sum()))) @ inv.T) @ A[line].T
    ff = f[line] + rng.normal(size=(1000,line.sum()))*e[line]
    ok = np.all(cc > 0, axis=1)
    if ok.sum() < 900:
        return dict(result, status='unstable_continuum'), c
    low, high = np.percentile(np.sum((ff[ok]/cc[ok]-1)*dw[line], axis=1), [16,84])
    return dict(result, status='ok', pEW_A=partial, formal_stat_sigma_A=float((high-low)/2)), c


def export(fig, path):
    fig.savefig(path.with_suffix('.png'), dpi=165, bbox_inches='tight')
    fig.savefig(path.with_suffix('.pdf'), bbox_inches='tight')
    plt.close(fig)


def run_target(target, one, two, arc_data, arc_mask, refs, zero_points, work, out, rng):
    source = only(one.glob(f'*{target}*300s_spectrum.fits'))
    base = source.name.removesuffix('_spectrum.fits')
    corrected = two / (base + '_corrected.fits')
    with fits.open(source, memmap=False) as hd:
        baseline = hd['SPECTRUM'].data.copy()
    with fits.open(corrected, memmap=False) as hd:
        hdr = hd[0].header.copy()
        # Crop around the rough source position to limit peak memory. The trace is
        # independently fitted from the detector pixels within this broad window.
        nominal = int(np.median(baseline['TRACE_Y']))
        start, end = nominal-145, nominal+146
        im = hd[0].data[start:end].astype(float)
        var = hd['VARIANCE'].data[start:end].astype(float)
        dq = hd['DQ'].data[start:end].copy()
    assert hdr['EXPTIME'] == 300 and hdr['DISPAXIS'] == 1 and hdr['DATE-OBS'] == '2026-10-17'
    x = np.arange(im.shape[1])
    bad = (dq != 0) | ~np.isfinite(im) | ~np.isfinite(var) | (var <= 0)
    delivered_wave = np.asarray(baseline['WAVELENGTH'], float)
    arr = data_image(im, var, bad)
    guess = np.argmax(np.ma.median(np.ma.array(im[:,500:1800], mask=bad[:,500:1800]), axis=1))
    first_fit = FitTrace(arr, bins=36, guess=int(guess), window=26, disp_bounds=(170, 2650),
                         trace_model=Polynomial1D(2), peak_method='gaussian')
    trace_y = np.asarray(first_fit.trace.data)
    if not np.all(np.isfinite(trace_y)) or np.ptp(trace_y) > 50:
        raise ValueError('Unstable independently fitted trace')
    trace = ArrayTrace(arr, trace_y)
    bkg = Background.two_sided(arr, trace, separation=SKY_OFFSET, width=SKY_WIDTH, sigma=3)
    bkg_spectrum = bkg.bkg_spectrum()
    sky = bkg_spectrum.flux.value
    skyvar = bkg_spectrum.uncertainty.represent_as(VarianceUncertainty).array
    net = im - sky[None,:]
    aperture = abs(np.arange(len(im))[:,None]-trace_y) < WIDTH / 2 + .5
    incomplete = np.any(bad & aperture, axis=0)
    valid_sky = np.isfinite(sky) & np.isfinite(skyvar) & (skyvar >= 0)
    net_image = data_image(net, var, bad)
    box = BoxcarExtract(net_image, trace, width=WIDTH)()
    boxerr = np.sqrt(box.uncertainty.represent_as(VarianceUncertainty).array + WIDTH**2 * skyvar)
    # Wavelength solution: measure the lamp at the source trace and at each
    # sky strip, so detector-dependent line tilt does not masquerade as drift.
    waves, arc_rows, arc_metrics, profiles = {}, [], [], {}
    for offset in (0, -SKY_OFFSET, SKY_OFFSET):
        profile = strip(arc_data, arc_mask, trace_y+start, offset, 18 if offset == 0 else 20, True)
        wave, rows, metrics = arc_solution(x, profile, refs, target, offset)
        waves[offset], profiles[offset] = wave, profile
        arc_rows.extend(rows)
        arc_metrics.append(metrics)
    old_shift = float(zero_points['delivered_shift_A'])
    sky_rows = []
    for offset in (-SKY_OFFSET, SKY_OFFSET):
        profile = strip(im, bad, trace_y, offset, 20, False)
        for ref in SKY:
            peak = fit_peak(waves[offset]-old_shift, profile, ref, radius=18, smax=8)
            if 'centroid' in peak:
                peak['observed_minus_reference_A'] = peak['centroid'] - ref
                peak['implied_shift_A'] = old_shift + peak['observed_minus_reference_A']
            sky_rows.append(dict(target=target, spatial_offset_px=offset, air_A=ref,
                                 role='zero_point' if ref == SKY[0] else 'holdout', **peak))
    shifts = [row['implied_shift_A'] for row in sky_rows if row['role']=='zero_point' and row['status']=='accepted']
    side_difference = float(abs(shifts[0]-shifts[1])) if len(shifts)==2 else None
    good_zero = side_difference is not None and side_difference <= 1.5
    # Show a literature-independent zero-point test, retaining the delivered
    # offset explicitly as fallback when the two [O I] strips disagree.
    adopted_shift = float(np.mean(shifts)) if good_zero else old_shift
    independent_wave = waves[0] - adopted_shift
    for row in sky_rows:
        if 'implied_shift_A' in row:
            row['residual_after_adopted_shift_A'] = row['implied_shift_A'] - adopted_shift
    inherited_column_mask = (np.asarray(baseline['DQ'], int) & 88) != 0
    secure_reference = [r['air_A'] for r in arc_rows if r['spatial_offset_px']==0 and r['used_in_fit']]
    waves_ok = (waves[0] >= min(secure_reference)) & (waves[0] <= max(secure_reference))
    common = valid_sky & ~inherited_column_mask & waves_ok
    spectrum = {'boxcar': (box.flux.value, boxerr, common & ~incomplete)}
    # Integer align science, variance and masks consistently before Horne.
    # Specreduce 1.9.0 internally shifts flux only for a curved trace.
    offsets = np.arange(-18,19)
    aligned_y = np.rint(trace_y).astype(int)[None,:] + offsets[:,None]
    aligned = data_image(net[aligned_y,x], var[aligned_y,x], bad[aligned_y,x])
    aligned_trace = FlatTrace(aligned, 18)
    operation = HorneExtract(aligned, aligned_trace, spatial_profile='interpolated_profile')
    horne = operation()
    # Recover the fitted 1.9.0 profile to propagate the coherent sky term.
    # Check that these diagnostics reproduce the library's extracted flux.
    kernel = operation._interp_spatial_prof(x, np.arange(WIDTH)).T
    norm = trapezoid(kernel, axis=0)
    def horne_weights(mask):
        safe_variance = np.where(mask, 1., aligned.uncertainty.array)
        ratio = np.where(mask, 0., kernel / safe_variance)
        denom = np.sum(ratio * kernel, axis=0)
        return np.divide(norm * ratio, denom, out=np.zeros_like(ratio), where=denom > 0)
    weights = horne_weights(aligned.mask)
    direct = np.sum(weights * np.where(aligned.mask,0.,aligned.data),axis=0)
    library_flux = horne.flux.value
    agree = np.isfinite(library_flux)
    if not np.allclose(direct[agree],library_flux[agree],rtol=1e-10,atol=1e-8):
        raise ValueError('Recovered Horne weights do not reproduce library flux')
    horneerr = np.sqrt(horne.uncertainty.represent_as(VarianceUncertainty).array
                       + np.sum(weights,axis=0)**2 * skyvar)
    holdout = []
    # Replay the actual core bad-pixel patterns on fully valid, positive,
    # independently extracted continuum columns near each Balmer line.
    for line, center in BALMER.items():
        core = abs(independent_wave-center)<5
        patterns = np.unique(aligned.mask[:,core].T,axis=0)
        controls = ((abs(independent_wave-center)>55) & (abs(independent_wave-center)<125)
                    & common & ~aligned.mask.any(axis=0) & (library_flux>5*horneerr))
        for pattern in patterns:
            if not pattern.any() or not controls.any():
                continue
            replay = horne_weights(aligned.mask | pattern[:,None])
            restored = np.sum(replay * np.where(aligned.mask,0.,aligned.data),axis=0)
            bias = (restored[controls]-library_flux[controls])/library_flux[controls]
            holdout.append(dict(target=target,line=line,n_control_columns=len(bias),
                                masked_spatial_offsets=' '.join(map(str,offsets[pattern])),
                                median_relative_bias=float(np.median(bias)),
                                p90_absolute_fraction=float(np.percentile(abs(bias),90))))
    saturated = np.any(((dq & 4)!=0) & aperture, axis=0)
    spectrum['horne'] = (horne.flux.value, horneerr, common & ~saturated & (np.sum(~aligned.mask,axis=0) >= 29))
    dw = np.gradient(independent_wave)
    delivered_dw = np.gradient(delivered_wave)
    base_flux = baseline['RATE']/delivered_dw
    base_err = baseline['RATE_ERROR']/delivered_dw
    baseline_ok = (np.asarray(baseline['DQ'], int) & 95)==0
    spectra = Table(dict(pixel=x, trace_y=trace_y+start, delivered_trace_y=baseline['TRACE_Y'],
                         wavelength_air_A=independent_wave, delivered_wavelength_air_A=delivered_wave,
                         sky_adu_per_pixel=sky, delivered_sky_adu_per_pixel=baseline['SKY'],
                         delivered_flux_density=np.where(baseline_ok,base_flux,np.nan),
                         delivered_sigma_density=np.where(baseline_ok,base_err,np.nan)))
    results = []
    fig, axes = plt.subplots(1,2, figsize=(10,3.8), layout='constrained')
    if target == 'G191-B2B':
        configs = [(35,55,85), (28,50,80), (42,60,95)]
        final = read_rows(only(work.glob('stage07_*/G191_B2B_300s_balmer.csv')))
        baseline_summary = {r['line']: (r['pEW_A'],r['stat_sigma_A']) for r in final}
    else:
        configs = [(14,22,42), (11,19,36), (18,26,50)]
        final = read_rows(only(work.glob('stage07_*/YZ_CMi_final_measurements.csv')))
        baseline_summary = {r['line']: (r['pEW_A'],r['formal_stat_sigma_A']) for r in final if r['exposure_s']=='300'}
    methods = {'delivered_boxcar': (delivered_wave, np.where(baseline_ok,base_flux,np.nan),
                                   np.where(baseline_ok,base_err,np.nan))}
    for method, (flux, sigma, mask) in spectrum.items():
        f = np.where(mask, flux/(hdr['EXPTIME']*dw), np.nan)
        e = np.where(mask, sigma/(hdr['EXPTIME']*dw), np.nan)
        methods[method] = (independent_wave, f, e)
        spectra[f'{method}_flux_density'] = f
        spectra[f'{method}_sigma_density'] = e
        spectra[f'{method}_valid'] = np.isfinite(f) & np.isfinite(e)
        # Re-evaluate both extraction methods on the same digital wavelength grid to
        # distinguish extraction differences from independent calibration differences.
        methods[f'{method}_delivered_grid'] = (delivered_wave, f*dw/delivered_dw, e*dw/delivered_dw)
    spectra.write(out / f'{target}_spectra.csv', format='ascii.csv')
    for ax, (line, center) in zip(axes, BALMER.items()):
        for method, (w,f,e) in methods.items():
            for i, bounds in enumerate(configs):
                metrics, continuum = measure(w,f,e,center,bounds,rng)
                results.append(dict(target=target, line=line, method=method,
                                    variant='primary' if i==0 else f'alternative_{i}',
                                    halfwidth_A=bounds[0], continuum_inner_A=bounds[1],
                                    continuum_outer_A=bounds[2], **metrics))
                if i==0 and continuum is not None and not method.endswith('_delivered_grid'):
                    local = abs(w-center) < configs[0][2]
                    ax.plot(w[local], f[local]/continuum[local], lw=.95, label=method.replace('_',' '))
        ew, sigma = baseline_summary[line]
        results.append(dict(target=target, line=line, method='adopted_stage07', variant='primary',
                            halfwidth_A=configs[0][0], continuum_inner_A=configs[0][1],
                            continuum_outer_A=configs[0][2], status='published_baseline',
                            pEW_A=float(ew),formal_stat_sigma_A=float(sigma)))
        ax.axvspan(center-configs[0][0], center+configs[0][0], color='gray', alpha=.16)
        ax.axhline(1,color='gray',ls=':',lw=.8)
        ax.set(xlabel='Air wavelength (Å)', ylabel='Continuum-normalized flux', title=line.replace('H','H '))
        ax.legend(fontsize=8)
    fig.suptitle(f'{target} · 300 s')
    export(fig,out / f'{target}_specreduce_Balmer')
    fig, axes = plt.subplots(2,2, figsize=(10,6), layout='constrained')
    y0, y1 = 15, len(im)-15
    lo, hi = np.nanpercentile(im[::4,::4],[20,99.7])
    axes[0,0].imshow(im[y0:y1], origin='lower', aspect='auto', vmin=lo, vmax=hi, cmap='gray',
                     extent=[-.5,len(x)-.5,y0+start-.5,y1+start-.5])
    axes[0,0].plot(x, trace_y+start, c='tab:orange', lw=.8, label='FitTrace')
    for off in (-100,100):
        axes[0,0].fill_between(x,trace_y+start+off-20,trace_y+start+off+20, color='tab:blue', alpha=.28)
    axes[0,0].set(ylabel='Cross-dispersion pixel',title='Trace and sky regions')
    axes[0,1].plot(x, trace_y+start-baseline['TRACE_Y'],lw=1)
    axes[0,1].set(ylabel='Specreduce − delivered trace (px)',title='Trace comparison')
    axes[1,0].plot(x, profiles[0],lw=.75,color='black')
    for row in arc_rows:
        if row['spatial_offset_px']==0 and row['status']=='accepted':
            col = 'tab:blue' if row['used_in_fit'] else 'tab:orange'
            axes[1,0].axvline(row['centroid'],color=col,alpha=.4,lw=.7)
            axes[1,1].scatter(row['air_A'],row['residual_A'],color=col,s=10)
    axes[1,0].set(ylabel='Arc signal (ADU / spatial pixel)',title='Ar–Ne candidates from the source strip')
    axes[1,1].axhline(0,color='gray',ls=':',lw=.8)
    axes[1,1].set(xlabel='Reference air wavelength (Å)',ylabel='Residual (Å)',title='Arc residuals (blue: fitted)')
    for ax in [axes[0,0],axes[0,1],axes[1,0]]:
        ax.set_xlabel('Dispersion pixel')
    fig.suptitle(f'{target} · extraction and wavelength diagnostics')
    export(fig,out / f'{target}_specreduce_QC')
    metrics = dict(target=target, adopted_sky_shift_A=adopted_shift, delivered_sky_shift_A=old_shift,
                   independent_two_side_sky_zero_point=good_zero, sky_side_difference_A=side_difference,
                   delta_trace_rms_px=rms(trace_y+start-baseline['TRACE_Y']),
                   median_wave_difference_A=float(np.median((independent_wave-delivered_wave)[waves_ok])),
                   rms_wave_difference_A=rms((independent_wave-delivered_wave)[waves_ok]),
                   valid_boxcar_columns=int(np.sum(spectrum['boxcar'][2])),
                   valid_horne_columns=int(np.sum(spectrum['horne'][2])),
                   gain_setting=hdr.get('GAIN'), gain_electron_per_ADU=hdr.get('EGAIN'),
                   read_noise_electron=hdr.get('RDNOISE'))
    manifest = [dict(file=str(path),purpose=purpose) for path,purpose in
                [(source,'delivered extraction and mask'),(corrected,'detector-corrected science')]]
    return results, arc_rows, arc_metrics, sky_rows, metrics, holdout, manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--work', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    root, work, out = args.root.resolve(), args.work.resolve(), args.out.resolve()
    if not root.is_dir() or root in (out,*out.parents) or work not in out.parents:
        raise ValueError('Write into a new project-workspace subdirectory only')
    out.mkdir(parents=True, exist_ok=False)
    one = only(root.glob('Calibrated_spectra_Lulin/**/calibrated_1D'))
    two = only(root.glob('Calibrated_spectra_Lulin/**/calibrated_2D'))
    arc = only(two.glob('*30_calibration_600-*_corrected.fits'))
    raw_arc = only(root.glob(f'Albert/LOT20261017/HBL/**/{arc.name.replace("_corrected.fits",".fit")}'))
    raw = fits.getdata(raw_arc)
    arc_header = fits.getheader(arc)
    if arc_header['EXPTIME'] != 30 or arc_header['DATE-OBS'] != '2026-10-17':
        raise ValueError('Unexpected arc metadata')
    with fits.open(arc,memmap=False) as hd:
        arc_data = hd[0].data.copy()
        arc_mask = hd['DQ'].data != 0
    references = only(root.glob('Calibrated_spectra_Lulin/**/arc_identifications.csv'))
    prior_shifts = only(work.glob('stage04_*/exposure_zero_points.csv'))
    refs = read_rows(references)
    zp = read_rows(prior_shifts)
    rng = np.random.default_rng(20261205)
    tables = [[],[],[],[],[],[],[dict(file=str(path),purpose=purpose) for path,purpose in
                             [(arc,'detector-corrected lamp'),(raw_arc,'lamp saturation audit'),
                              (references,'seed references and holdout roles'),(prior_shifts,'previous approximate sky registration')]]]
    failures = []
    for target in STARS:
        match = only(r['raw'] for r in zp if r['target']==target and r['exp_s']=='300.0')
        try:
            outputs = run_target(target,one,two,arc_data,arc_mask,[r for r in refs if r['raw']==match],
                                 only(r for r in zp if r['raw']==match),work,out,rng)
            for table, records in zip(tables,outputs):
                table.extend(records if isinstance(records,list) else [records])
        except Exception as exc:
            failures.append(dict(target=target,error=repr(exc),traceback=traceback.format_exc()))
            traceback.print_exc()
    names = ('matched_window_pew','arc_lines','arc_metrics','sky_lines','extraction_metrics','horne_mask_replay','input_manifest')
    for name,rows in zip(names,tables):
        write_rows(out/f'{name}.csv',rows)
    write_rows(out/'errors.csv',failures)
    summary = dict(status='PARTIAL' if failures or not all(
        row['independent_two_side_sky_zero_point'] for row in tables[4]) else 'PASS',
        software=dict(specreduce=specreduce.__version__,astropy=astropy.__version__,numpy=np.__version__),
        raw_arc_peak_ADU=int(raw.max()), raw_arc_pixels_ge65000=int(np.count_nonzero(raw>=65000)),
        aperture_width_px=WIDTH, sky_strip_width_px=SKY_WIDTH, sky_strip_separation_px=SKY_OFFSET,
        arc_model='quadratic per spatial strip; fit roles and independent Gaussian centroids',
        primary_exposures_s=300, stars=tables[4], errors=failures)
    summary['subvalidations'] = {
        'arc_holdout': 'PASS' if len(tables[2])==6 and all(row['holdout_rms_A']<.9 for row in tables[2]) else 'PARTIAL',
        'two_sided_sky_5577_zero_point': 'PASS' if len(tables[4])==2 and all(
            row['independent_two_side_sky_zero_point'] for row in tables[4]) else 'PARTIAL',
        'independent_sky_line_holdouts': 'PASS' if all(
            any(r['target']==target and r['air_A']==ref and r['status']=='accepted'
                and abs(r['residual_after_adopted_shift_A'])<1.5 for r in tables[3])
            for target in STARS for ref in SKY[1:]) else 'PARTIAL',
    }
    if len(tables[4]) != 2 or 'PARTIAL' in summary['subvalidations'].values():
        summary['status'] = 'PARTIAL'
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    shutil.copy2(Path(__file__),out / Path(__file__).name)
    shutil.copy2(Path(__file__).with_name('software_versions.txt'),out/'software_versions.txt')
    print(json.dumps(summary,indent=2))
    if not tables[4]:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
