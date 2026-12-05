"""Audit IRAF native grids, fit independent sky centroids, and measure local line profiles."""
import csv
import json
import re
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.stats import sigma_clip
from matplotlib import pyplot as plt
from scipy.optimize import curve_fit

from prepare import CROP, HERE, WORK, TARGETS

SKY_REFERENCE = (5577.338, 6300.304, 6363.776)
BALMER = {'Hbeta':4861.333,'Halpha':6562.8}
PLOTS = HERE / 'figures'
RNG = np.random.default_rng(10122026)


def table(name, rows):
    keys = list(dict.fromkeys(key for row in rows for key in row))
    with (HERE/name).open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=keys)
        writer.writeheader()
        writer.writerows(rows)


def plot(fig, basename):
    fig.tight_layout()
    for suffix in ('png','pdf'):
        fig.savefig(PLOTS/f'{basename}.{suffix}', dpi=175)
    plt.close(fig)


def fit_legendre(coefficients, pixel):
    kind, degree, start, end, *values = coefficients
    assert kind == 2 and degree == len(values)
    z = (2*pixel-start-end)/(end-start)
    return np.polynomial.legendre.legval(z, values)


def iraf_database(name):
    lines = (WORK/'database'/f'id{name}').read_text().splitlines()
    feature_idx = next(idx for idx, line in enumerate(lines) if line.lstrip().startswith('features'))
    coef_idx = next(idx for idx, line in enumerate(lines) if line.lstrip().startswith('coefficients'))
    nfeatures = int(lines[feature_idx].split()[1])
    ncoeff = int(lines[coef_idx].split()[1])
    features = np.array([list(map(float, row.split()[:6])) for row in
                         lines[feature_idx+1:feature_idx+1+nfeatures]])
    coefs = list(map(float, lines[coef_idx+1:coef_idx+1+ncoeff]))
    return features, coefs


def trace_model(stem, pixel):
    lines = (WORK/'database'/f'ap{stem}').read_text().splitlines()
    center = float(next(line.split()[2] for line in lines if line.lstrip().startswith('center')))
    loc = next(idx for idx, line in enumerate(lines) if line.lstrip().startswith('curve'))
    coeff = list(map(float, lines[loc+1:loc+8]))
    return center + fit_legendre(coeff, pixel) + CROP[0] - 1


def multispec_wave(header, pixel):
    wat = ''.join(header[key].ljust(68) for key in sorted(header) if key.startswith('WAT2_'))
    spec = re.search(r'spec1\s*=\s*"([^"]+)"', wat)
    if spec is None:
        raise RuntimeError('No native IRAF multispec WCS')
    fields = list(map(float, spec[1].split()))
    if fields[2] != 2 or fields[6] != 0 or len(fields) != 18:
        raise RuntimeError(f'Unexpected dispersion description {fields}')
    assert fields[9:11] == [1,0]
    return fit_legendre(fields[11:], pixel)


def peak(pixel, counts, around, window=12):
    delta = pixel-around
    sel = (abs(delta)<=window) & np.isfinite(counts)
    xx, yy = delta[sel], counts[sel]
    if len(xx) < 12:
        return None
    c0 = np.median(yy)
    x0 = xx[np.argmax(yy)]
    def gaussian(x, a, y0, slope, center, sigma):
        return y0+slope*x+a*np.exp(-0.5*((x-center)/sigma)**2)
    try:
        best, cov = curve_fit(gaussian, xx, yy, p0=(max(yy.max()-c0,0.01),c0,0,np.clip(x0,-7,7),3),
                              bounds=([0,-np.inf,-np.inf,-8,.9],[np.inf,np.inf,np.inf,8,7]))
    except (RuntimeError, ValueError):
        return None
    residual = yy-gaussian(xx, *best)
    noise = 1.4826*np.median(abs(residual-np.median(residual)))
    snr = best[0]/max(noise,1e-12)
    if snr < 5 or abs(best[3]) > 7.6 or not np.isfinite(cov[3,3]):
        return None
    return float(around+best[3]), float(np.sqrt(cov[3,3])), float(snr)


def integrate(wave, flux, sigma, valid, center, window):
    half, inner, outer = window
    delta = wave-center
    continuum = valid & (abs(delta)>=inner) & (abs(delta)<=outer)
    edges = np.r_[wave[0]-(wave[1]-wave[0])/2,(wave[:-1]+wave[1:])/2,
                  wave[-1]+(wave[-1]-wave[-2])/2]
    widths = np.maximum(0,np.minimum(edges[1:],center+half)-np.maximum(edges[:-1],center-half))
    line = valid & (widths>0)
    coverage = float(np.sum(widths[line])/(2*half))
    missing_core = int(np.count_nonzero(~valid & (abs(delta)<5)))
    status = {'coverage':coverage,'missing_core_pixels':missing_core}
    design = np.column_stack([np.ones(len(wave)),delta/50])
    for _ in range(5):
        if min(np.sum(continuum & (delta<0)), np.sum(continuum & (delta>0))) < 6:
            return dict(status,status='insufficient_continuum'), None
        transform = np.linalg.pinv(design[continuum]/sigma[continuum,None])
        fit = design @ (transform @ (flux[continuum]/sigma[continuum]))
        residual = flux-fit
        mad = 1.4826*np.median(abs(residual[continuum]-np.median(residual[continuum])))
        clip = continuum & (abs(residual)<4*np.sqrt(sigma**2+mad**2))
        if np.array_equal(clip,continuum):
            break
        continuum = clip
    if np.any(fit[line]<=0):
        return dict(status,status='nonpositive_continuum'), None
    normalized = np.divide(flux,fit,out=np.full_like(flux,np.nan),where=valid&(fit>0))
    pew = float(np.sum((normalized[line]-1)*widths[line]))
    if coverage<.9 or missing_core:
        return dict(status,status='partial_only',valid_pixels_pEW_A=pew), normalized
    coefficients = ((flux[continuum]+RNG.normal(size=(1200,continuum.sum()))*sigma[continuum])/sigma[continuum])@transform.T
    simulated_cont = coefficients@design[line].T
    simulated_flux = flux[line]+RNG.normal(size=(1200,line.sum()))*sigma[line]
    safe = (simulated_cont>0).all(axis=1)
    if safe.sum()<1080:
        return dict(status,status='unstable_continuum'), normalized
    simulations = np.sum((simulated_flux[safe]/simulated_cont[safe]-1)*widths[line],axis=1)
    bounds = np.percentile(simulations,[16,84])
    return dict(status,status='ok',pEW_A=pew,formal_stat_sigma_A=float(np.diff(bounds)[0]/2)), normalized


def main():
    PLOTS.mkdir(exist_ok=True)
    manifest = json.loads((HERE/'input_manifest.json').read_text())
    arcrows, skyrows, results, stats = [], [], [], []
    for row in manifest[1:]:
        target = row['target']
        stem = next(key for key,value in TARGETS.items() if value == target)
        science = Path(row['path'])
        calibration = science.parent.parent/'calibration'
        basename = science.name.replace('_corrected.fits','.fit')
        with (calibration/'arc_identifications.csv').open() as stream:
            refs = [r for r in csv.DictReader(stream) if r['raw']==basename]
        with fits.open(row['delivered']) as hdus:
            delivered = hdus['SPECTRUM'].data.copy()
        with fits.open(science) as hdus:
            image = hdus[0].data[slice(*CROP)].astype(float)
            var = hdus['VARIANCE'].data[slice(*CROP)]
            dq = hdus['DQ'].data[slice(*CROP)]
        fig, axes = plt.subplots(2,1,figsize=(10,5),sharex=True)
        raw_image = fits.getdata(row['raw_path'])[slice(*CROP)]
        for ax, data, label in zip(axes,(raw_image,image),('Raw detector','Delivered detector-corrected')):
            view = data[::2,::3]
            lo,hi = np.nanpercentile(view,[15,99.5])
            ax.imshow(view,origin='lower',aspect='auto',cmap='gray',vmin=lo,vmax=hi,
                      extent=(0,data.shape[1],*CROP))
            ax.set(ylabel='Detector row',title=label)
        axes[-1].set_xlabel('Detector column (zero indexed)')
        fig.suptitle(f'{target} · 300 s UVEX science frame')
        plot(fig,f'{target}_raw_corrected')
        raw_pixel = np.arange(image.shape[1])
        pixel = raw_pixel+1
        trace = trace_model(stem,pixel)
        yy = np.arange(*CROP)[:,None]
        offset = yy-trace[None,:]
        valid_pixels = np.isfinite(image) & (dq == 0) & np.isfinite(var) & (var > 0)
        sky_sides = {}
        for suffix, sign in (('_lo',-1),('_hi',1)):
            region = (offset*sign>=80)&(offset*sign<=120)
            masked = np.ma.array(image,mask=~(valid_pixels & region))
            sky_sides[suffix] = sigma_clip(masked,sigma=3,maxiters=4,axis=0).mean(axis=0).filled(np.nan)
        with fits.open(WORK/f'{stem}_disp.fits') as hdus:
            flux, iraf_background = hdus[0].data[:,0,:].astype(float)
            wave_arc = multispec_wave(hdus[0].header,pixel)
        arc_fig, (ax_lamp, ax_resid) = plt.subplots(2,1,figsize=(10,6),sharex=True,
                                                   gridspec_kw={'height_ratios':[2,1]})
        side_offsets = []
        arc_rms = []
        for side in ('','_lo','_hi'):
            name = f'{stem}_arc{side}'
            features, coeffs = iraf_database(name)
            model = fit_legendre(coeffs,pixel)
            if not side:
                assert np.max(abs(model-wave_arc)) < 1e-5
            arc = fits.getdata(WORK/f'{name}.fits').ravel()
            active = features[:,-1]>0
            rms = np.sqrt(np.mean((features[active,1]-features[active,2])**2))
            residual_holdout = []
            for px, fit, ref, _, _, weight in features:
                arcrows.append(dict(target=target,region=side or 'source',role='fit',status='used' if weight>0 else 'rejected',
                                    reference_air_A=ref,centroid_px0=px-1,residual_A=fit-ref))
                if not side and weight>0:
                    ax_lamp.axvline(ref,color='C0',alpha=.20,lw=.7)
                    ax_resid.scatter(ref,fit-ref,s=14,color='C0')
            for r in refs:
                if r['role']!='holdout':
                    continue
                ref = float(r['reference_air_A'])
                p = peak(pixel,arc,np.interp(ref,model,pixel))
                if p is None:
                    arcrows.append(dict(target=target,region=side or 'source',role='holdout',status='failed',reference_air_A=ref))
                    continue
                pc, error, snr = p
                residual = float(fit_legendre(coeffs,pc)-ref)
                residual_holdout.append(residual)
                arcrows.append(dict(target=target,region=side or 'source',role='holdout',status='independent_centroid',
                                    reference_air_A=ref,centroid_px0=pc-1,centroid_sigma_px=error,residual_A=residual,snr=snr))
                if not side:
                    ax_lamp.axvline(ref,color='C3',alpha=.45,lw=.8)
                    ax_resid.scatter(ref,residual,s=22,marker='x',color='C3')
            if not side:
                ax_lamp.plot(model,arc,lw=.55,c='0.15')
            arc_rms.append(dict(region=side or 'source',fit_rms_A=float(rms),n_fit=int(active.sum()),
                                n_holdout=len(residual_holdout),holdout_rms_A=float(np.sqrt(np.mean(np.square(residual_holdout))))))
            if not side:
                continue
            for ref in SKY_REFERENCE:
                # Search the actual side-sky spectrum at the side arc coordinate,
                # without importing the delivered zero point. FITS lamp/science
                # offset is bracketed with a local window and validated on both sides.
                sort_window = (model>ref-12)&(model<ref+40)
                sky = sky_sides[side]
                usable = sort_window & np.isfinite(sky)
                if np.count_nonzero(usable) < 12:
                    p = None
                else:
                    smoothed = np.convolve(sky[usable],np.ones(3)/3,mode='same')
                    rough_pixel = pixel[usable][np.argmax(smoothed)]
                    p = peak(pixel,sky,rough_pixel,14)
                if p is None:
                    skyrows.append(dict(target=target,region=side,reference_air_A=ref,status='no_secure_peak'))
                    continue
                pc,error,snr=p
                measured = float(fit_legendre(coeffs,pc))
                skyrows.append(dict(target=target,region=side,reference_air_A=ref,status='measured',
                                    centroid_px0=pc-1,centroid_sigma_px=error,amplitude_snr=snr,
                                    arc_coordinate_A=measured,raw_offset_A=measured-ref))
                if ref == SKY_REFERENCE[0]:
                    side_offsets.append(measured-ref)
        ax_lamp.set(title=f'{target} · IRAF source-matched Ar–Ne arc',ylabel='Summed arc (ADU)')
        ax_resid.axhline(0,c='0.6',lw=.8)
        ax_resid.scatter([],[],color='C0',label='IRAF fit lines')
        ax_resid.scatter([],[],color='C3',marker='x',label='Held-out line centroids')
        ax_resid.legend(loc='best',frameon=False)
        ax_resid.set(xlabel='Reference air wavelength (Å)',ylabel='Residual (Å)')
        plot(arc_fig,f'{target}_iraf_arc_residuals')
        sky_ok = len(side_offsets)==2 and abs(side_offsets[0]-side_offsets[1])<3
        shift = float(np.mean(side_offsets)) if sky_ok else 0.0
        wave = wave_arc-shift
        for rec in skyrows:
            if rec['target']==target and 'raw_offset_A' in rec:
                rec['residual_after_5577_shift_A'] = rec['raw_offset_A']-shift
                if rec['reference_air_A'] != SKY_REFERENCE[0]:
                    rec['status'] = ('heldout_sky_match' if sky_ok and abs(rec['residual_after_5577_shift_A'])<3
                                     else 'unconfirmed_candidate')
        weights = np.clip(np.minimum(offset+.5,12)-np.maximum(offset-.5,-12),0,1)
        aperture = weights>0
        is_contaminated = np.any(aperture & ~valid_pixels,axis=0)
        side_region = (abs(offset)>=80)&(abs(offset)<=120)
        sky_good = side_region & valid_pixels
        n_sky = sky_good.sum(axis=0)
        sky_median_variance = np.pi/2 * np.sum(np.where(sky_good,var,0),axis=0)/np.maximum(n_sky,1)**2
        formal_variance = np.sum(np.where(valid_pixels,var,0)*weights**2,axis=0)+weights.sum(axis=0)**2*sky_median_variance
        width = np.gradient(wave)
        useful = (pixel>=123)&(pixel<=2887)&((delivered['DQ']&88)==0)&(n_sky>=60)
        valid = useful & ~is_contaminated & np.isfinite(flux) & (formal_variance>0)
        density = flux/300/width
        sigma = np.sqrt(formal_variance)/300/width
        cols = np.column_stack((raw_pixel,trace,wave,delivered['WAVELENGTH'],density,sigma,valid,
                                wave_arc,iraf_background, np.sum(aperture & ~valid_pixels,axis=0)))
        np.savetxt(HERE/f'{target}_spectrum.csv',cols,delimiter=',',fmt=['%d']+['%.9g']*5+['%d','%.9g','%.9g','%d'],
                   header='pixel,trace_y,wavelength_air_A,delivered_wavelength_air_A,flux_density,sigma_density,valid,arc_wavelength_air_A,iraf_summed_background_adu,masked_aperture_pixels',comments='')
        trace_diff = trace-delivered['TRACE_Y']
        stats.append(dict(target=target,zero_point_status='two_sides_measured' if sky_ok else 'arc_only',
                          side_offsets_A=side_offsets,subtracted_shift_A=shift,arc=arc_rms,
                          trace_median_delta_px=float(np.median(trace_diff[useful])),
                          trace_p90_absolute_delta_px=float(np.percentile(abs(trace_diff[useful]),90)),
                          wavelength_median_delta_A=float(np.median((wave-delivered['WAVELENGTH'])[useful])),
                          wavelength_p90_absolute_delta_A=float(np.percentile(abs(wave-delivered['WAVELENGTH'])[useful],90)),
                          strict_valid_columns=int(np.sum(valid))))
        fig, (ax_image,ax_trace) = plt.subplots(2,1,figsize=(10,5),sharex=True,
                                                gridspec_kw={'height_ratios':[2.5,1]})
        display = image[::2,::3]
        lo, hi = np.nanpercentile(display,[15,99.5])
        ax_image.imshow(display,origin='lower',aspect='auto',cmap='gray',vmin=lo,vmax=hi,
                        extent=(0,image.shape[1],*CROP))
        ax_image.plot(raw_pixel,trace,c='C0',lw=.8,label='IRAF trace')
        ax_image.fill_between(raw_pixel,trace-12,trace+12,color='C0',alpha=.25,label='Extraction')
        for sign in (-1,1):
            ax_image.fill_between(raw_pixel,trace+sign*80,trace+sign*120,color='C1',alpha=.25,
                                  label='Sky' if sign==1 else None)
        ax_image.legend(loc='upper right',ncol=3,framealpha=.8)
        ax_image.set(title=f'{target} · IRAF extraction geometry',ylabel='Detector row')
        ax_trace.plot(raw_pixel,trace_diff,lw=.8,c='C0')
        ax_trace.axhline(0,ls=':',c='0.5')
        ax_trace.set(xlabel='Detector column (zero indexed)',ylabel='IRAF − delivered\ntrace (pixels)')
        plot(fig,f'{target}_iraf_trace')
        fig, axes = plt.subplots(1,2,figsize=(10,4))
        for ax, (line, center) in zip(axes,BALMER.items()):
            windows = ((35,55,85),(30,50,80),(40,60,90)) if stem=='g191' else ((14,22,42),(11,19,36),(18,26,50))
            for index, window in enumerate(windows):
                verdict, iraf_norm = integrate(wave,density,sigma,valid,center,window)
                results.append(dict(target=target,line=line,method='IRAF_apall_strict',line_halfwidth_A=window[0],
                                    continuum_inner_A=window[1],continuum_outer_A=window[2],**verdict))
                if not index and iraf_norm is not None:
                    select = abs(wave-center)<=window[2]+5
                    ax.plot(wave[select]-center,iraf_norm[select],label='IRAF, strict DQ',lw=.9)
            oldw = delivered['WAVELENGTH']
            old_width = np.gradient(oldw)
            old_valid = valid & ((delivered['DQ']&95)==0)
            oldf, olde = delivered['RATE']/old_width,delivered['RATE_ERROR']/old_width
            old_valid &= np.isfinite(oldf)&np.isfinite(olde)&(olde>0)
            verdict, old_norm = integrate(oldw,oldf,olde,old_valid,center,windows[0])
            results.append(dict(target=target,line=line,method='Delivered_boxcar_on_common_pixels',
                                line_halfwidth_A=windows[0][0],continuum_inner_A=windows[0][1],
                                continuum_outer_A=windows[0][2],**verdict))
            if old_norm is not None:
                sel = abs(oldw-center)<=windows[0][2]+5
                ax.plot(oldw[sel]-center,old_norm[sel],label='Delivered, common pixels',lw=.9,alpha=.8)
            ax.axvspan(-windows[0][0],windows[0][0],color='0.8',alpha=.35)
            ax.axhline(1,color='0.5',lw=.65,ls=':')
            ax.set(title=line,xlabel='Wavelength offset (Å)',ylabel='Normalized flux')
            if ax.lines and ax.get_legend_handles_labels()[0]:
                ax.legend(frameon=False,fontsize=8)
        fig.suptitle(f'{target} · 300 s local Balmer profiles')
        plot(fig,f'{target}_iraf_profiles')
    table('arc_line_validation.csv',arcrows)
    table('sky_line_validation.csv',skyrows)
    table('matched_window_pew.csv',results)
    (HERE/'summary.json').write_text(json.dumps({'targets':stats,'line_measurements':results},indent=2)+'\n')

if __name__ == '__main__':
    main()
