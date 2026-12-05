#!/usr/bin/env python3
"""Compare IRAF, delivered Python and Specreduce on a controlled pixel grid."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.table import Table

from stage11_cross_validation import BALMER, STARS, export, measure, only, rms, write_rows

LABELS = {'python': 'Delivered Python boxcar', 'iraf': 'IRAF apall',
          'specreduce_boxcar': 'Specreduce boxcar', 'specreduce_horne': 'Specreduce Horne'}

def on_grid(rate, error, native_wave, grid, valid):
    jacobian = np.gradient(native_wave) / np.gradient(grid)
    return (np.where(valid, rate*jacobian, np.nan), np.where(valid, error*jacobian, np.nan))


def compare(star, spec_path, iraf_path, rng, fig_row):
    spec = Table.read(spec_path / f'{star}_spectra.csv', format='ascii.csv')
    iraf = Table.read(iraf_path / f'{star}_spectrum.csv', format='ascii.csv')
    if not np.array_equal(spec['pixel'],iraf['pixel']):
        raise ValueError(f'Detector column mismatch for {star}')
    w = np.asarray(spec['delivered_wavelength_air_A'],float)
    if not np.allclose(w,iraf['delivered_wavelength_air_A'],atol=1e-4,rtol=0):
        raise ValueError(f'Delivered wavelength mismatch for {star}')
    iw = np.asarray(iraf['wavelength_air_A'],float)
    sw = np.asarray(spec['wavelength_air_A'],float)
    data = {'python': (np.asarray(spec['delivered_flux_density'],float),
                       np.asarray(spec['delivered_sigma_density'],float)),
            'iraf': on_grid(iraf['flux_density'],iraf['sigma_density'],iw,w,iraf['valid']==1)}
    for method in ('boxcar','horne'):
        data[f'specreduce_{method}'] = on_grid(spec[f'{method}_flux_density'],spec[f'{method}_sigma_density'],
                                              sw,w,np.isfinite(spec[f'{method}_flux_density']))
    valid = {k: np.isfinite(f) & np.isfinite(e) & (e>0) for k,(f,e) in data.items()}
    common = np.logical_and.reduce(list(valid.values()))
    rows = []
    bounds = (35,55,85) if star=='G191-B2B' else (14,22,42)
    for ax, (line, center) in zip(fig_row,BALMER.items()):
        profiles = {}
        local = abs(w-center) <= bounds[2]
        # The common-pixel pass fixes both the wavelength grid and the data
        # mask. The own-mask pass shows the information lost by that control.
        for method,(flux,error) in data.items():
            for design,mask in [('intersection',common),('own_mask',valid[method])]:
                f,e = np.where(mask,flux,np.nan),np.where(mask,error,np.nan)
                metrics,c = measure(w,f,e,center,bounds,rng)
                row = dict(target=star,line=line,method=method,pixel_mask=design,
                           halfwidth_A=bounds[0],cont_inner_A=bounds[1],cont_outer_A=bounds[2],**metrics)
                if design=='intersection' and c is not None:
                    profiles[method] = f/c
                    ax.plot(w[local],profiles[method][local],lw=1,label=LABELS[method])
                rows.append(row)
        for row in rows:
            if row['line']!=line or row['pixel_mask']!='intersection':
                continue
            if not {'python',row['method']}.issubset(profiles):
                continue
            residual = profiles[row['method']] - profiles['python']
            pixels = (abs(w-center)<bounds[0]) & np.isfinite(residual)
            row['rms_line_normalized_difference_from_python'] = rms(residual[pixels])
        ax.axvspan(center-bounds[0],center+bounds[0],color='gray',alpha=.15,lw=0)
        ax.axhline(1,color='gray',ls=':',lw=.8)
        ax.set(title=f'{star} · {line.replace("H","H ")}',xlabel='Delivered air wavelength (Å)',
               ylabel='Flux / local pseudo-continuum')
    trace_reference = spec['delivered_trace_y']
    diagnostics = []
    for name,trace,wave in [('iraf',iraf['trace_y'],iw),('specreduce',spec['trace_y'],sw)]:
        diagnostics.append(dict(target=star,method=name,n_shared_valid_columns=int(common.sum()),
                                rms_trace_delta_px=rms((trace-trace_reference)[common]),
                                median_native_wave_minus_delivered_A=float(np.median((wave-w)[common])),
                                rms_native_wave_minus_delivered_A=rms((wave-w)[common])))
    return rows,diagnostics


def raw_corrected_figure(root, spec_path, out):
    corrected_dir = only(root.glob('Calibrated_spectra_Lulin/**/calibrated_2D'))
    fig, axes = plt.subplots(2,2,figsize=(11,6),layout='constrained')
    for row, star in zip(axes,STARS):
        corrected = only(corrected_dir.glob(f'*{star}*300s_corrected.fits'))
        raw = only(root.glob(f'Albert/LOT20261017/HBL/**/{corrected.name.replace("_corrected.fits",".fit")}'))
        trace = Table.read(spec_path/f'{star}_spectra.csv', format='ascii.csv')['trace_y']
        floor, ceiling = int(np.min(trace))-125, int(np.max(trace))+126
        strips = [fits.getdata(path)[floor:ceiling,:].astype(float) for path in (raw,corrected)]
        # Use separate, explicitly labelled ADU scales because raw and corrected
        # frames have different backgrounds. This displays morphology, not ratios.
        for ax, image, tag in zip(row,strips,('Raw','Detector corrected')):
            lo, hi = np.nanpercentile(image[:,::4],[5,99.6])
            display = ax.imshow(image,origin='lower',aspect='auto',cmap='gray',vmin=lo,vmax=hi,
                                extent=(-.5,image.shape[1]-.5,floor-.5,ceiling-.5))
            ax.set(title=f'{star} · {tag}',xlabel='Dispersion pixel',ylabel='Cross-dispersion pixel')
            fig.colorbar(display,ax=ax,label='ADU',shrink=.8)
    fig.suptitle('Night 2 · 300 s UVEX detector cutouts')
    export(fig,out/'night2_raw_corrected')

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--specreduce',type=Path,required=True)
    parser.add_argument('--iraf',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--root',type=Path,help='Observational data root for the optional raw/corrected panel')
    a=parser.parse_args()
    a.out.mkdir(parents=True,exist_ok=False)
    rng=np.random.default_rng(20261214)
    fig,axes=plt.subplots(2,2,figsize=(10,7),layout='constrained')
    rows,stats=[],[]
    for ax,star in zip(axes,STARS):
        measurements,diagnostics=compare(star,a.specreduce,a.iraf,rng,ax)
        rows.extend(measurements)
        stats.extend(diagnostics)
    axes[0,0].legend(fontsize=7,frameon=False)
    fig.suptitle('300 s extraction comparison on shared detector columns')
    export(fig,a.out/'three_method_shared_grid')
    write_rows(a.out/'three_method_common_grid_pew.csv',rows)
    write_rows(a.out/'three_method_trace_and_wavelength.csv',stats)
    if a.root:
        raw_corrected_figure(a.root,a.specreduce,a.out)

if __name__=='__main__':
    main()
