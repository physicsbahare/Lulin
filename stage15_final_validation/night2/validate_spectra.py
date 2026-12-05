#!/usr/bin/env python3
"""Audit saved UVEX extractions and recompute targeted Night 2 measurements."""
from hashlib import sha256
from pathlib import Path
import json
import shutil

from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.interpolate import UnivariateSpline
from scipy.ndimage import gaussian_filter1d

OUT = Path(__file__).resolve().parent
WORK = OUT.parents[1]
DATA = Path('/mnt/E_202/lulin data')
CAL = next(DATA.glob('Calibrated_spectra_Lulin/**/calibration'))
ONE = CAL.parent / 'calibrated_1D'
IRAF = WORK / 'stage10_iraf'
SPEC = WORK / 'stage11_specreduce/run03'
STARS = ['G191-B2B', 'YZ-CMi']
LINES = {'H-alpha': 6562.8, 'H-beta': 4861.333}
WINDOW = {'G191-B2B': (35,55,85), 'YZ-CMi': (14,22,42)}
RNG = np.random.default_rng(150715)
FIGURES = []
RESULTS = []
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,
                     'axes.spines.right':False,'pdf.fonttype':42})

def stage(n, filename):
    return next(WORK.glob(f'stage{n:02d}_*/{filename}'))

def save(fig, name, purpose, source):
    for ext in ('pdf','png'):
        fig.savefig(OUT/'figures'/f'{name}.{ext}', dpi=300, bbox_inches='tight')
    plt.close(fig)
    FIGURES.append(dict(figure=name, purpose=purpose, source=source))

def result(quantity,target,value,stat,systematic,method,provenance,status):
    RESULTS.append(dict(quantity=quantity,target=target,measured_value=value,
                        statistical_uncertainty=stat,systematic_sensitivity=systematic,
                        measurement_method=method,provenance=provenance,status=status))

def spectrum(star, exp=300):
    path = next(ONE.glob(f'*_{exp}_{star}_*_spectrum.fits'))
    with fits.open(path) as hdus:
        return {name: np.array(hdus['SPECTRUM'].data[name]) for name in hdus['SPECTRUM'].columns.names}

def air_to_vac(w):
    inv2=(1e4/w)**2
    return w*(1+8.34254e-5+0.02406147/(130-inv2)+0.00015998/(38.9-inv2))

def rms(x):
    return np.sqrt(np.mean(np.square(x)))

def line_fit(w, f, e, center, windows, degree=1, draws=0, allow_core=False, rng=RNG):
    """Weighted clipped pseudo-continuum and fractional bin integration."""
    half, inner, outer = windows
    delta = w-center
    finite = np.isfinite(f) & np.isfinite(e) & (e > 0)
    cont = finite & (abs(delta)>=inner) & (abs(delta)<=outer)
    design = np.polynomial.polynomial.polyvander(delta/50, degree)
    for _ in range(4):
        if min(sum(cont&(delta<0)),sum(cont&(delta>0)))<6:
            raise ValueError(f'Insufficient continuum near {center}')
        operator=np.linalg.pinv(design[cont]/e[cont,None])
        resid=f-design@(operator@(f[cont]/e[cont]))
        scatter=1.4826*np.median(abs(resid[cont]-np.median(resid[cont])))
        cont &= abs(resid)<4*np.hypot(e,scatter)
    operator=np.linalg.pinv(design[cont]/e[cont,None])
    coef=operator@(f[cont]/e[cont])
    continuum=design@coef
    edges=np.r_[w[0]-(w[1]-w[0])/2,(w[1:]+w[:-1])/2,w[-1]+(w[-1]-w[-2])/2]
    width=np.maximum(0,np.minimum(edges[1:],center+half)-np.maximum(edges[:-1],center-half))
    use=(width>0)&finite
    coverage=sum(width[use])/(2*half)
    core=int(sum((width>0)&(~finite)&(abs(delta)<5)))
    partial=float(sum((f[use]/continuum[use]-1)*width[use]))
    sig=np.nan
    if draws and coverage>=.90 and (core==0 or allow_core):
        coeffs=coef+rng.standard_normal((draws,cont.sum()))@operator.T
        cont_samples=coeffs@design[use].T
        flux_samples=f[use]+rng.normal(size=(draws,use.sum()))*e[use]
        valid=(cont_samples>0).all(axis=1)
        limits=np.quantile(((flux_samples[valid]/cont_samples[valid]-1)*width[use]).sum(axis=1),[.16,.84])
        sig=(limits[1]-limits[0])/2
    return dict(pew=partial,sigma=sig,coverage=coverage,core=core,continuum=continuum,
                keep=cont,use=use,width=width,design=design)

def save_rows(name, records):
    pd.DataFrame(records).to_csv(OUT/name,index=False)

def response_bands(star, exptime, model):
    data=spectrum(star,exptime)
    w=data['WAVELENGTH']
    ref=np.interp(air_to_vac(w),*model,left=np.nan,right=np.nan)
    ratio=data['RATE']/np.gradient(w)/ref
    good=(data['DQ']==0)&np.isfinite(ratio)&np.isfinite(data['RATE_ERROR'])&(data['RATE_ERROR']>0)
    excluded=[(4780,4940),(6480,6650),(6850,6970),(7160,7380),(7500,7750)]
    rows=[]
    for c in np.arange(4560,7880,80):
        if any(lo-40 < c < hi+40 for lo,hi in excluded):
            continue
        keep=good&(abs(w-c)<40)
        if sum(keep)<20:
            continue
        med=np.median(ratio[keep])
        sn=np.median(data['RATE'][keep])/(np.sqrt(np.pi/2*np.sum(data['RATE_ERROR'][keep]**2))/sum(keep))
        if med>0 and sn>=5:
            rows.append((c,np.log(med)))
    return np.array(rows).T

def native_products(star):
    return (pd.read_csv(IRAF/f'{star}_spectrum.csv'),pd.read_csv(SPEC/f'{star}_spectra.csv'))

def matched_methods(star):
    ir,sp=native_products(star)
    w=sp.delivered_wavelength_air_A.to_numpy()
    assert np.array_equal(ir.pixel,sp.pixel) and np.array_equal(sp.pixel,np.arange(w.size))
    assert np.max(abs(ir.delivered_wavelength_air_A-w))<0.0001
    methods = {'Delivered Python': (sp.delivered_flux_density.to_numpy(),sp.delivered_sigma_density.to_numpy())}
    for label, table, flux, err, ok in [
        ('IRAF apall',ir,'flux_density','sigma_density',ir.valid.eq(1)),
        ('Specreduce boxcar',sp,'boxcar_flux_density','boxcar_sigma_density',sp.boxcar_valid),
        ('Specreduce Horne',sp,'horne_flux_density','horne_sigma_density',sp.horne_valid)]:
        factor=np.gradient(table.wavelength_air_A)/np.gradient(w)
        methods[label]=(np.where(ok,table[flux]*factor,np.nan),np.where(ok,table[err]*factor,np.nan))
    return w,methods

def common_pixel_audit():
    aliases={'Delivered Python':'python','IRAF apall':'iraf','Specreduce boxcar':'specreduce_boxcar','Specreduce Horne':'specreduce_horne'}
    existing=pd.read_csv(SPEC.parent/'comparison/three_method_common_grid_pew.csv')
    rows=[]
    fig, panels=plt.subplots(2,2,figsize=(10.5,7),layout='constrained')
    for star,axes in zip(STARS,panels):
        w,methods=matched_methods(star)
        shared=np.logical_and.reduce([np.isfinite(f)&np.isfinite(e)&(e>0) for f,e in methods.values()])
        for (line,center),ax in zip(LINES.items(),axes):
            h,_,outer=WINDOW[star]
            for method,(flux,err) in methods.items():
                for mask_name,mask in [('intersection',shared),('own_mask',np.ones_like(shared))]:
                    f,e=np.where(mask,flux,np.nan),np.where(mask,err,np.nan)
                    m=line_fit(w,f,e,center,WINDOW[star],draws=4000)
                    original=existing[(existing.target==star)&(existing.line==line.replace('-',''))&
                                      (existing.method==aliases[method])&(existing.pixel_mask==mask_name)].iloc[0]
                    assert abs(m['pew']-original.valid_pixels_pEW_A)<1e-5
                    status='PARTIAL' if m['core'] or m['coverage']<.90 else 'PASS'
                    rows.append(dict(target=star,line=line,method=method,pixel_mask=mask_name,
                                     valid_pixels_pEW_A=m['pew'],formal_sigma_A=m['sigma'],
                                     coverage=m['coverage'],missing_core_pixels=m['core'],status=status))
                    if mask_name=='intersection':
                        sel=abs(w-center)<=outer
                        ax.plot(w[sel]-center,(f/m['continuum'])[sel],lw=.9,label=method)
                        result(f'{line} common-mask pEW',star,f"{m['pew']:+.3f} Å",
                               f"{m['sigma']:.3f} Å (formal)" if np.isfinite(m['sigma']) else 'Unavailable for incomplete line',
                               f"{m['coverage']:.1%} coverage, {m['core']} missing core columns", method,
                               'Night 2 common_pixel_pew.csv; Stage 10/11 per-pixel products',status)
            ax.axvspan(-h,h,color='0.88',zorder=0)
            ax.axhline(1,color='.5',ls=':',lw=.8)
            ax.set(title=f'{star} · {line}',xlabel='Air wavelength offset (Å)',ylabel='Flux / local continuum')
    panels[0,0].legend(fontsize=8,frameon=False)
    save(fig,'shared_mask_profiles','Matched detector columns and air grid isolate extraction choices. Gaps mark rejected samples.',
         'Stages 10–11 per-pixel spectra; Stage 15 recomputation')
    save_rows('common_pixel_pew.csv',rows)
    return pd.DataFrame(rows)

def g191_audit():
    models={}
    for star,name in [('GD71','gd71_mod_012.fits'),('G191-B2B','g191b2b_mod_012.fits')]:
        with fits.open(CAL/name) as h:
            models[star]=(np.array(h[1].data['WAVELENGTH'],float),np.array(h[1].data['FLUX'],float))
        prior=pd.read_csv(stage(4,'model_hashes.csv')).set_index('file').loc[name,'sha256']
        assert sha256((CAL/name).read_bytes()).hexdigest()==prior
    grid=np.arange(4560.,7841.)
    curves=[]
    for exp in (60,90,300):
        bx,by=response_bands('GD71',exp,models['GD71'])
        spline=UnivariateSpline(bx,by,k=3,s=len(bx)*.05**2,ext=3)
        curve=np.exp(spline(grid)-spline(5500))
        curve[(grid<min(bx))|(grid>max(bx))]=np.nan
        curves.append(curve)
    curves=np.array(curves)
    supported=np.isfinite(curves).sum(axis=0)>=2
    response=np.full_like(grid,np.nan)
    response[supported]=np.nanmedian(curves[:,supported],axis=0)
    bx,by=response_bands('G191-B2B',300,models['G191-B2B'])
    ratio=np.exp(by)/np.interp(bx,grid,response)
    norm=np.nanmedian(ratio)
    residual=ratio/norm-1
    med=np.nanmedian(abs(residual))
    old=pd.read_csv(stage(4,'cross_star_metrics.csv'))
    old=old[(old.test_star=='G191-B2B')&old.file.str.contains('_300_')].iloc[0]
    assert abs(med-old.median_abs_shape_error)<1e-10
    save_rows('g191_continuum_bands.csv',dict(air_A=bx,fractional_residual=residual))
    save_rows('gd71_response.csv',dict(air_A=grid,normalized_response=response,n_support=np.isfinite(curves).sum(axis=0)))
    result('GD71-response median absolute continuum residual','G191-B2B',f'{med:.3%} across {sum(np.isfinite(residual))} bands',
           '—','Continuum-band choice and shared instrumental response','GD71-only spline; unbroadened CALSPEC at band scale',
           'Stages 04/15 g191_continuum_bands.csv; CALSPEC mod_012 FITS','PASS')
    data=spectrum('G191-B2B')
    w=data['WAVELENGTH']
    r=np.interp(w,grid,response,left=np.nan,right=np.nan)
    f=data['RATE']/np.gradient(w)/r
    e=data['RATE_ERROR']/np.gradient(w)/r
    valid=((data['DQ']&95)==0)&np.isfinite(f)&np.isfinite(e)&(e>0)
    f,e=np.where(valid,f,np.nan),np.where(valid,e,np.nan)
    mg=np.arange(4450.,8001.,.2)
    dense=np.interp(air_to_vac(mg),*models['G191-B2B'])
    model_by_width={sig:gaussian_filter1d(dense,sig/.2) if sig else dense for sig in (0.,2.,3.5,6.)}
    model=np.interp(w,mg,model_by_width[3.5])
    scale=np.nanmedian(model[(w>=5400)&(w<=5600)])
    fig,(ax,rx)=plt.subplots(2,1,figsize=(10.5,5.5),layout='constrained',sharex=True)
    ax.plot(w,f/(norm*scale),label='Observed · GD71-only response',lw=.65)
    support=np.isfinite(r)
    ax.plot(w,np.where(support,model/scale,np.nan),label='CALSPEC · Gaussian σ = 3.5 Å',lw=.8)
    ax.set(ylabel='Relative flux',title='G191-B2B · 300 s relative continuum')
    ax.legend(frameon=False)
    rx.axhline(0,color='.5',lw=.8)
    rx.scatter(bx,residual*100,s=12,color='#1f5d85')
    rx.set(xlim=(4560,7840),xlabel='Air wavelength (Å)',ylabel='Band residual (%)')
    save(fig,'g191_calspec','GD71-only continuum shape comparison and continuum-band residuals.',
         'Stages 04–05 masks and response method; Stage 15 reconstruction from FITS')
    f2,panel=plt.subplots(1,2,figsize=(10.5,4),layout='constrained')
    variants=[]
    baseline={}
    adopted=pd.read_csv(stage(7,'G191_B2B_300s_balmer.csv')).set_index('line')
    _, methods=matched_methods('G191-B2B')
    for (line,center),ax in zip(LINES.items(),panel):
        case=[('baseline',f,e,35,55,85,0.,1,3.5)]
        case.extend((k,f,e,*wins,0.,deg,3.5) for k,wins,deg in [
            ('near sidebands',(35,45,72),1),('far sidebands',(35,65,95),1),
            ('quadratic continuum',(35,55,85),2),('narrow line',(30,55,85),1),('wide line',(40,55,85),1)])
        case.extend((f'center offset {s:+g} Å',f,e,35,55,85,s,1,3.5) for s in (-1.,1.))
        case.extend((f'model sigma {s:g} Å',f,e,35,55,85,0.,1,s) for s in (0.,2.,6.))
        case.extend((label,a/r,b/r,35,55,85,0.,1,3.5) for label,(a,b) in methods.items() if label!='Delivered Python')
        for name,ff,ee,h,inner,outer,shift,degree,sig in case:
            m=line_fit(w,ff,ee,center+shift,(h,inner,outer),degree,5000 if name in ('baseline','Specreduce Horne') else 0,allow_core=name=='baseline',
                           rng=np.random.default_rng(150716) if name=='Specreduce Horne' else RNG)
            ref=np.interp(w,mg,model_by_width[sig])
            dc=m['design']
            cm=dc@np.linalg.lstsq(dc[m['keep']],ref[m['keep']],rcond=None)[0]
            use=m['use']
            ref_ew=np.sum((ref[use]/cm[use]-1)*m['width'][use])
            variants.append(dict(line=line,variant=name,observed_pew_A=m['pew'],calspec_pew_A=ref_ew,
                                 observed_minus_reference_A=m['pew']-ref_ew,coverage=m['coverage'],
                                 missing_core_pixels=m['core'],formal_sigma_A=m['sigma']))
            if name=='baseline':
                expected=adopted.loc[line.replace('-','')]
                assert abs(m['pew']-expected.pEW_A)<1e-8 and abs(ref_ew-expected.model_pEW_A)<1e-8
                assert abs(m['sigma']-expected.stat_sigma_A)<.025
                baseline[line]=m
                sel=abs(w-center)<=95
                ax.plot(w[sel]-center,(ff/m['continuum'])[sel],label='Observed',lw=.9)
                ax.plot(w[sel]-center,np.where(np.isfinite(ff),ref/cm,np.nan)[sel],label='CALSPEC',lw=.9)
                ax.axvspan(-35,35,color='.89',zorder=0)
                ax.axhline(1,color='.5',ls=':',lw=.8)
                ax.set(title=f'{line} absorption',xlabel='Air wavelength offset (Å)',ylabel='Flux / local continuum')
    panel[0].legend(frameon=False)
    save(f2,'g191_balmer','Fixed ±35 Å Balmer pseudo-equivalent widths with local sidebands. Missing observed bins are omitted from both curves.',
         'Stage 05 measurement conventions; Stage 15 FITS and CALSPEC audit')
    save_rows('g191_pew_sensitivity.csv',variants)
    tab=pd.DataFrame(variants)
    for line,m in baseline.items():
        peer=tab[(tab.line==line)&(tab.variant!='baseline')&(tab.coverage>=.90)&(tab.missing_core_pixels==0)]
        result(f'{line} fixed-window pEW','G191-B2B',f"{m['pew']:+.3f} Å",f"{m['sigma']:.3f} Å (formal)",
               f"{peer.observed_pew_A.min():+.2f} to {peer.observed_pew_A.max():+.2f} Å across complete sensitivity variants",
               'Stage 05 original DQ/coverage rule, GD71-only response, local continuum',
               'Stage 15 g191_pew_sensitivity.csv; delivered 300 s FITS','PARTIAL' if m['core'] else 'PASS')
    candidate=tab[(tab.line=='H-beta')&(tab.variant=='Specreduce Horne')].iloc[0]
    result('H-beta full-coverage pEW','G191-B2B',f'{candidate.observed_pew_A:+.3f} Å',
           f'{candidate.formal_sigma_A:.3f} Å (formal)',
           'Spatial-profile model, GD71 response, and 100% line-window coverage',
           'Specreduce Horne mapped to delivered pixel wavelength grid with GD71-only response',
           'Stage 15 g191_pew_sensitivity.csv; Stage 11 native Horne', 'PARTIAL')
    return tab

def yz_audit():
    fits_rows, replays, defect_rows = [], [], []
    adopted=pd.read_csv(stage(7,'YZ_CMi_final_measurements.csv'))
    recorded=pd.read_csv(stage(6,'profile_mask_holdout.csv'))
    profiles=pd.read_csv(stage(6,'spatial_profiles.csv'))
    hours=[]
    hfig,haxes=plt.subplots(1,2,figsize=(10.5,4),layout='constrained')
    dfig,daxes=plt.subplots(2,1,figsize=(10,5.8),layout='constrained')
    for exp in (60,90,300):
        t=spectrum('YZ-CMi',exp)
        wave=t['WAVELENGTH']
        base=next(CAL.parent.glob(f'calibrated_2D/*_{exp}_YZ-CMi_*_corrected.fits'))
        raw=next(DATA.glob(f'Albert/LOT20261017/HBL/**/{base.name.replace("_corrected.fits",".fit")}'))
        header=fits.getheader(raw)
        hours.append(dict(exposure_s=header['EXPTIME'],date_obs=header['DATE-OBS'],time_obs=header['TIME-OBS'],
                          header_source=raw.name))
        offs=np.arange(-18,19)
        for (line,center),ax in zip(LINES.items(),haxes):
            loc=abs(wave-center)<130
            px=np.where(loc)[0]
            w=wave[loc]
            delta=w-center
            iy=np.rint(t['TRACE_Y'][loc]).astype(int)[None,:]+offs[:,None]
            with fits.open(base) as h:
                sci=h[0].data[iy,px].copy()
                v=h['VARIANCE'].data[iy,px].copy()
                dq=h['DQ'].data[iy,px].copy()
            sky=t['SKY'][loc]
            skyerr=t['SKY_ERROR'][loc]
            net=sci-sky
            valid=(dq==0)&np.isfinite(net)&np.isfinite(v)&(v>0)&((t['DQ'][loc]&88)==0)
            pf=profiles[(profiles.file.str.contains(f'_{exp}_YZ-CMi_'))&(profiles.line==line.replace('-',''))]
            p=pf.sort_values('offset').profile.to_numpy()[:,None]
            assert len(p)==37 and abs(p.sum()-1)<1e-9
            def extract(mask):
                denom=np.sum(np.where(mask,p**2,0),axis=0)
                weight=np.divide(np.where(mask,p,0),denom,out=np.zeros_like(net,dtype=float),where=denom>0)
                fl=np.sum(weight*np.where(mask,net,0),axis=0)
                sig=np.sqrt(np.sum(weight**2*np.where(mask,v,0),axis=0)+np.sum(weight,axis=0)**2*skyerr**2)
                return fl,sig
            fl,sig=extract(valid)
            good=(np.sum(p*valid,axis=0)>=.85)&~np.any((dq&4)!=0,axis=0)
            f=np.where(good,fl/(exp*np.gradient(wave)[loc]),np.nan)
            err=np.where(good,sig/(exp*np.gradient(wave)[loc]),np.nan)
            expected=adopted[(adopted.exposure_s==exp)&(adopted.line==line.replace('-',''))].iloc[0]
            for half,inner,outer in [(14,22,42),(11,19,36),(18,26,50)]:
                m=line_fit(w,f,err,center,(half,inner,outer),draws=5000 if half==14 else 0)
                fits_rows.append(dict(exposure_s=exp,line=line,halfwidth=half,inner=inner,outer=outer,
                                      pew_A=m['pew'],sigma_A=m['sigma'],coverage=m['coverage'],missing_core=m['core']))
                if half!=14:
                    continue
                assert abs(m['pew']-expected.pEW_A)<.0001 and abs(m['sigma']-expected.formal_stat_sigma_A)<.05
                if exp==300:
                    ss=abs(delta)<42
                    ax.plot(delta[ss],(f/m['continuum'])[ss],lw=1,label='Python masked spatial profile')
                    sp=pd.read_csv(SPEC/'YZ-CMi_spectra.csv')
                    hw=sp.wavelength_air_A.to_numpy()
                    hf=sp.horne_flux_density.to_numpy()
                    he=sp.horne_sigma_density.to_numpy()
                    hm=line_fit(hw,hf,he,center,(14,22,42),draws=5000)
                    prior=pd.read_csv(SPEC/'matched_window_pew.csv')
                    old=prior[(prior.target=='YZ-CMi')&(prior.line==line.replace('-',''))&
                              (prior['method']=='horne')&(prior.variant=='primary')].iloc[0]
                    assert abs(hm['pew']-old.pEW_A)<1e-7 and abs(hm['sigma']-old.formal_stat_sigma_A)<.05
                    hs=abs(hw-center)<42
                    ax.plot(hw[hs]-center,(hf/hm['continuum'])[hs],lw=.9,label='Specreduce Horne')
                    ax.axvspan(-14,14,color='.89',zorder=0)
                    ax.axhline(1,color='.5',ls=':',lw=.8)
                    ax.set(title=f'YZ CMi · {line}',xlabel='Air wavelength offset (Å)',ylabel='Flux / local continuum')
                    result(f'{line} Horne pEW','YZ-CMi',f"{hm['pew']:+.3f} Å",f"{hm['sigma']:.3f} Å (formal)",
                           'Spatial-profile sensitivity; extrapolation into masked spatial pixels',
                           'Specreduce Horne with native air grid and ±14 Å line windows',
                           'Stages 11/15 matched_window_pew.csv and native FITS-derived spectra','PARTIAL')
                    result(f'{line} adopted 300 s pEW','YZ-CMi',f"{m['pew']:+.3f} Å",f"{m['sigma']:.3f} Å (formal)",
                           f"{expected.window_min_A:.2f} to {expected.window_max_A:.2f} Å over alternate windows",
                           'Stage 06 masked spatial profile and 100% line coverage',
                           'Stage 15 yz_profile_pew.csv; Stage 06 spatial profile; delivered calibrated 2D FITS',
                           'PASS')
                    if line=='H-alpha':
                        x=delta[ss]
                        with fits.open(raw) as h:
                            rawadu=h[0].data[iy,px].copy()
                        target_bad=(dq!=0)&(abs(delta)<14)[None,:]
                        for ai,xi in zip(*np.where(target_bad)):
                            defect_rows.append(dict(pixel=px[xi],row=iy[ai,xi],air_A=w[xi],dq=int(dq[ai,xi]),
                                                    raw_ADU=int(rawadu[ai,xi]),spatial_offset=offs[ai]))
                        d=daxes[0].imshow(net[:,ss],origin='lower',aspect='auto',cmap='viridis',
                                          extent=(x[0],x[-1],offs[0]-.5,offs[-1]+.5),
                                          vmin=np.nanpercentile(net[:,ss],5),vmax=np.nanpercentile(net[:,ss],99))
                        yy,xx=np.where(dq[:,ss]!=0)
                        daxes[0].scatter(x[xx],offs[yy],s=13,marker='x',color='orange',label='Detector DQ flags')
                        daxes[0].set(ylabel='Spatial offset (pixels)',title='YZ CMi H-alpha · detector defects and extraction')
                        daxes[0].legend(frameon=False)
                        dfig.colorbar(d,ax=daxes[0],label='Sky-subtracted ADU')
                        ir,_=native_products('YZ-CMi')
                        iw=ir.wavelength_air_A.to_numpy()
                        iff=np.where(ir.valid.eq(1),ir.flux_density,np.nan)
                        ie=np.where(ir.valid.eq(1),ir.sigma_density,np.nan)
                        im=line_fit(iw,iff,ie,center,(14,22,42))
                        ii=abs(iw-center)<=42
                        daxes[1].plot(iw[ii]-center,(iff/im['continuum'])[ii],label='IRAF strict mask · incomplete',lw=1)
                        daxes[1].plot(delta[ss],(f/m['continuum'])[ss],label='Python masked spatial profile',lw=.9)
                        daxes[1].plot(hw[hs]-center,(hf/hm['continuum'])[hs],label='Specreduce Horne',lw=.9)
                        daxes[1].set(xlabel='Air wavelength offset (Å)',ylabel='Flux / local continuum')
                        daxes[1].legend(frameon=False,fontsize=8)
                        daxes[1].axvspan(-14,14,color='.89',zorder=0)
                        incomplete=pd.read_csv(IRAF/'matched_window_pew.csv')
                        old=incomplete[(incomplete.target=='YZ-CMi')&(incomplete.line=='Halpha')&
                                       (incomplete.method=='IRAF_apall_strict')&(incomplete.line_halfwidth_A==14)].iloc[0]
                        result('H-alpha IRAF strict valid-pixel sum','YZ-CMi',f"{old.valid_pixels_pEW_A:+.3f} Å",
                               'Unavailable for incomplete line',f'{old.coverage:.1%} coverage and {old.missing_core_pixels} missing core columns',
                               'IRAF apall with strict detector DQ and native air wavelength','Stage 10 matched_window_pew.csv','PARTIAL')
            complete=valid.all(axis=0)&(abs(delta)<55)&(net.sum(axis=0)>0)
            full,fullerr=extract(np.ones_like(valid))
            match=recorded[(recorded.exposure_s==exp)&(recorded.line==line.replace('-',''))]
            for _,row in match.iterrows():
                missing=np.array([int(s) for s in str(row.masked_offsets).split(';')])
                mask=np.broadcast_to(~np.isin(offs,missing)[:,None],net.shape)
                masked,_=extract(mask)
                keep=complete&(full>5*fullerr)&np.isfinite(masked)
                fractions=masked[keep]/full[keep]-1
                assert len(fractions)==row.n_test
                p90=np.percentile(abs(fractions),90)
                assert abs(p90-row.p90_abs_error_fraction)<1e-7
                replays.append(dict(exposure_s=exp,line=line,masked_offsets=row.masked_offsets,n_test=len(fractions),
                                    p90_abs_error_fraction=p90))
    for ax in daxes:
        ax.set_xlim(-42,42)
    haxes[0].legend(frameon=False,fontsize=8)
    save(hfig,'yz_balmer_profiles','Full-window Balmer emission from two independent profile estimators on shared inputs.',
         'Stages 06 and 11 extraction products; Stage 15 normalization')
    save(dfig,'yz_bad_pixel_extraction','Flagged spatial pixels and incomplete strict IRAF profile compared with masked spatial-profile estimates.',
         'Original/delivered UVEX FITS and Stages 06, 10–11 extraction products')
    fit_table=pd.DataFrame(fits_rows)
    temporal=[]
    for line in LINES:
        rows=fit_table[fit_table.line.eq(line)]
        for first,last in [(60,90),(60,300),(90,300)]:
            a=rows[rows.exposure_s.eq(first)].set_index('halfwidth')
            b=rows[rows.exposure_s.eq(last)].set_index('halfwidth')
            delta=b.pew_A-a.pew_A
            sigma=np.hypot(a.loc[14,'sigma_A'],b.loc[14,'sigma_A'])
            temporal.append(dict(line=line,from_exposure_s=first,to_exposure_s=last,
                                 primary_difference_A=delta[14],formal_difference_sigma_A=sigma,
                                 formal_absolute_z=abs(delta[14])/sigma,
                                 min_paired_window_delta_A=delta.min(),max_paired_window_delta_A=delta.max()))
    save_rows('yz_exposure_sensitivity.csv',temporal)
    most=max(temporal,key=lambda row:row['formal_absolute_z'])
    result('Exposure-to-exposure line change','YZ-CMi',
           f"{most['primary_difference_A']:+.3f} Å ({most['line']}, {most['from_exposure_s']} s to {most['to_exposure_s']} s)",
           f"{most['formal_difference_sigma_A']:.3f} Å (formal independent errors)",
           f"{most['min_paired_window_delta_A']:+.2f} to {most['max_paired_window_delta_A']:+.2f} Å across paired windows; profile covariance unquantified",
           'Profile pEW comparison with equal window definition per exposure pair',
           'Stage 15 yz_exposure_sensitivity.csv; 60, 90 and 300 s delivered 2D FITS','PARTIAL')
    sp_test=pd.read_csv(SPEC/'horne_mask_replay.csv')
    replay_ha=sp_test[sp_test.target.eq('YZ-CMi')&sp_test.line.eq('Halpha')]
    assert len(replay_ha)==2 and set(replay_ha.n_control_columns)=={104}
    assert replay_ha.p90_absolute_fraction.between(0,.02).all()
    shutil.copy2(SPEC/'horne_mask_replay.csv',OUT/'specreduce_horne_original_replay.csv')
    save_rows('yz_profile_pew.csv',fits_rows)
    save_rows('yz_mask_replay.csv',replays)
    save_rows('yz_exposure_times.csv',hours)
    save_rows('yz_halpha_detector_defects.csv',defect_rows)
    assert defect_rows and all(r['dq']&2 and not r['dq']&4 and r['raw_ADU']<65000 for r in defect_rows)
    sp=pd.read_csv(SPEC/'YZ-CMi_spectra.csv')
    w=sp.wavelength_air_A
    f=sp.horne_flux_density
    norm=np.nanmedian(f[(w>5400)&(w<5600)])
    fig,ax=plt.subplots(figsize=(10.5,3.7),layout='constrained')
    ax.plot(w,f/norm,lw=.65,color='#214a73')
    for label,c in LINES.items():
        ax.axvline(c,color='.4',ls=':',lw=.8)
        ax.annotate(label,xy=(c,.98),xycoords=('data','axes fraction'),xytext=(5,-6),textcoords='offset points',va='top')
    ax.set(xlim=(4500,7850),xlabel='Air wavelength (Å)',ylabel='Relative count density',title='YZ CMi · 300 s Specreduce Horne')
    save(fig,'yz_overview','Native-grid Horne spectrum with only securely identified Balmer features marked.',
         'Stage 11 native-grid Horne extraction; Stage 15 display')
    return pd.DataFrame(fits_rows),pd.DataFrame(replays),pd.DataFrame(defect_rows)

def execution_and_wavelength():
    manifest=json.loads((IRAF/'input_manifest.json').read_text())
    logfiles=['extract.log','extract_retry.log','calibrate.log','sides.log','pyraf_verification.log',
              'scratch/apextract.log','scratch/identify.log','scratch/reidentify.log']
    for name in logfiles:
        shutil.copy2(IRAF/name,OUT/'logs'/f'iraf_{Path(name).name}')
    shutil.copy2(SPEC.parent/'run03.log',OUT/'logs'/'specreduce_run03.log')
    shutil.copy2(SPEC/'software_versions.txt',OUT/'logs'/'specreduce_software_versions.txt')
    assert 'EXTRACTIONS FINISHED' in (IRAF/'extract_retry.log').read_text()
    assert 'DISPERSION FINISHED' in (IRAF/'calibrate.log').read_text()
    assert 'SIDE CALIBRATION FINISHED' in (IRAF/'sides.log').read_text()
    assert 'PYRAF VERIFIED' in (IRAF/'pyraf_verification.log').read_text()
    assert not json.loads((SPEC.parent/'run03.log').read_text())['errors']
    headers=[]
    source_solutions=json.loads((CAL/'wavelength_solutions.json').read_text())
    sky_audits=[]
    for entry in manifest:
        raw=fits.getheader(entry['raw_path']); corrected=fits.getheader(entry['path'])
        assert raw['DATE-OBS']==corrected['DATE-OBS']=='2026-10-17'
        assert float(raw['EXPTIME'])==float(corrected['EXPTIME'])==(30 if entry['kind']=='arc' else 300)
        keys=['DATE-OBS','TIME-OBS','EXPTIME','NAXIS1','NAXIS2','DISPAXIS','CCD-TEMP','EGAIN','RDNOISE']
        headers.append(dict(target=entry.get('target','Ar–Ne arc'),raw=Path(entry['raw_path']).name,
                            corrected=Path(entry['path']).name,**{k:corrected.get(k) for k in keys}))
    save_rows('fits_header_audit.csv',headers)
    summary=[]
    fig, axes=plt.subplots(2,2,figsize=(11,6),layout='constrained')
    wavefig, wax=plt.subplots(2,2,figsize=(10.5,6.5),layout='constrained')
    tfig, taxes=plt.subplots(2,1,figsize=(10.5,6),layout='constrained')
    arcfig, aaxes=plt.subplots(2,1,figsize=(10.5,5.7),layout='constrained')
    iris=pd.read_csv(IRAF/'arc_line_validation.csv')
    specs=pd.read_csv(SPEC/'arc_lines.csv')
    for star, entry, panel, wp, ta, aax in zip(STARS,manifest[1:],axes,wax,taxes,aaxes):
        ir,sp=native_products(star)
        stem='g191' if star==STARS[0] else 'yz'
        arcw=ir.arc_wavelength_air_A.to_numpy()
        pix=ir.pixel.to_numpy()
        assert np.array_equal(pix,np.arange(3008)) and np.array_equal(sp.pixel,pix)
        for data in (ir.wavelength_air_A,sp.wavelength_air_A,sp.delivered_wavelength_air_A):
            assert (np.diff(data)>0).all() and data.min()>4000 and data.max()<8500
        with fits.open(IRAF/'scratch'/f'{stem}_disp.fits') as hdus:
            sh=hdus[0].header
            assert fits.getheader(IRAF/'scratch'/f'{stem}_science.fits')['REFSPEC1'].startswith(f'{stem}_arc')
            assert 'angstroms' in sh['WAT1_001']
        delta=arcw-ir.wavelength_air_A
        assert np.ptp(delta)<.0002
        sky=pd.read_csv(IRAF/'sky_line_validation.csv')
        si=sky[(sky.target==star)&(sky.reference_air_A==5577.338)&(sky.status=='measured')]
        assert len(si)==2 and abs(np.mean(si.raw_offset_A)-np.median(delta))<.0001
        ss=pd.read_csv(SPEC/'sky_lines.csv')
        ss=ss[(ss.target==star)&(ss.role=='zero_point')&(ss.status=='accepted')]
        assert len(ss)==2
        arcsp=specs[(specs.target==star)&(specs.spatial_offset_px==0)]
        train=arcsp[arcsp.used_in_fit]
        poly=np.polynomial.Polynomial.fit(train.centroid,train.air_A,2)
        spec_shift=np.mean(ss.implied_shift_A)
        assert max(abs(poly(pix)-spec_shift-sp.wavelength_air_A))<1e-6
        # Reconstruct delivered source lamp solution using delivered line fit coefficients.
        delivered=spectrum(star)
        w0=source_solutions[Path(entry['raw_path']).name]
        assert w0['wavelength_medium']=='air' and w0['pixel_origin']==0
        wcalc=np.polyval(w0['coefficients_descending'],pix)-w0['sky_shift_subtracted_A']
        assert np.max(abs(wcalc-delivered['WAVELENGTH']))<1e-8
        sky_audits.append(dict(target=star,method='Delivered Python',sky_shift_A=w0['sky_shift_subtracted_A'],
                               product_max_abs_reconstructed_difference_A=np.max(abs(wcalc-delivered['WAVELENGTH']))))
        sky_audits.append(dict(target=star,method='IRAF',sky_shift_A=float(np.mean(si.raw_offset_A)),
                               product_max_abs_reconstructed_difference_A=np.max(abs(arcw-np.mean(si.raw_offset_A)-ir.wavelength_air_A))))
        sky_audits.append(dict(target=star,method='Specreduce',sky_shift_A=spec_shift,
                               product_max_abs_reconstructed_difference_A=np.max(abs(poly(pix)-spec_shift-sp.wavelength_air_A))))
        assert np.max(abs(delivered['WAVELENGTH']-sp.delivered_wavelength_air_A))<1e-8
        iarc=iris[(iris.target==star)&(iris.region=='source')]
        a=fits.getdata(IRAF/'scratch'/f'{stem}_arc.fits').reshape(-1)
        displayed=iarc[iarc.status.isin(['used','independent_centroid'])]
        aax.plot(pix,a,color='#294965',lw=.65)
        aax.scatter(displayed.centroid_px0,np.interp(displayed.centroid_px0,pix,a),color='#b04b32',s=10,
                    label='Accepted reference lines')
        for ref in (4510.733,5852.488,6402.246,7032.413,7635.106):
            chosen=displayed.iloc[np.argmin(abs(displayed.reference_air_A-ref))]
            if abs(chosen.reference_air_A-ref)<1:
                axx=chosen.centroid_px0
                aax.annotate(f'{ref:.1f} Å',(axx,np.interp(axx,pix,a)),xytext=(2,9),
                             textcoords='offset points',fontsize=7)
        aax.set(title=f'{star} source trace lamp',xlabel='Zero-based dispersion pixel',ylabel='Lamp counts (ADU)')
        aax.legend(frameon=False,fontsize=8)
        wp[0].plot(pix,ir.wavelength_air_A,label='IRAF science wavelength',lw=.9)
        wp[0].plot(pix,sp.wavelength_air_A,label='Specreduce science wavelength',ls=':',lw=1)
        wp[0].set(title=f'{star} dispersion',xlabel='Zero-based dispersion pixel',ylabel='Air wavelength (Å)')
        wp[0].legend(frameon=False,fontsize=8)
        for method,df,event,fit,hold in [
            ('IRAF',iarc,'reference_air_A',iarc.role.eq('fit')&iarc.status.eq('used'),
             iarc.role.eq('holdout')&iarc.residual_A.notna()),
            ('Specreduce',arcsp,'air_A',arcsp.used_in_fit,
             arcsp.role.eq('holdout')&arcsp.status.eq('accepted'))]:
            for mask,mark in [(fit,'.'),(hold,'x')]:
                wp[1].scatter(df.loc[mask,event],df.loc[mask,'residual_A'],marker=mark,s=18,
                              label=f'{method} '+('fit' if mark=='.' else 'holdout'))
            fit_rms=float(rms(df.loc[fit,'residual_A']))
            hold_rms=float(rms(df.loc[hold,'residual_A']))
            result(f'{method} held-out arc RMS',star,f'{hold_rms:.3f} Å ({sum(hold)} lines)','—',
                   'Lamp residuals measure dispersion fit precision; absolute zero point uses sky data',
                   'Source aperture arc reference holdouts','Stage 15 wavelength_audit.csv; original arc tables','PASS')
            summary.append(dict(target=star,method=method,fit_rms_A=fit_rms,holdout_rms_A=hold_rms,
                                n_fit=int(sum(fit)),n_holdout=int(sum(hold)),
                                applied_once_sky_shift_A=float(np.median(delta)) if method=='IRAF' else spec_shift))
        wp[1].axhline(0,color='.5',lw=.7)
        wp[1].set(title=f'{star} lamp residuals',xlabel='Reference air wavelength (Å)',ylabel='Residual (Å)')
        wp[1].legend(frameon=False,ncol=2,fontsize=7)
        raw=fits.getdata(entry['raw_path'])
        cleaned=fits.getdata(entry['path'])
        yc=int(np.median(ir.trace_y)); ylo,yhi=yc-125,yc+126
        for ax,arr,label in zip(panel,[raw,cleaned],['Raw detector','Detector corrected']):
            slab=arr[ylo:yhi]
            low,high=np.nanpercentile(slab,[12,99.5])
            im=ax.imshow(slab,aspect='auto',origin='lower',cmap='gray',vmin=low,vmax=high,
                         extent=(-.5,len(pix)-.5,ylo-.5,yhi-.5))
            ax.set(title=f'{star} · {label}',xlabel='Zero-based dispersion pixel',ylabel='Detector row (pixels)')
            fig.colorbar(im,ax=ax,label='ADU',shrink=.78)
        slab=cleaned[ylo:yhi]
        low,high=np.nanpercentile(slab,[12,99.5])
        ta.imshow(slab,aspect='auto',origin='lower',cmap='gray',vmin=low,vmax=high,
                  extent=(-.5,len(pix)-.5,ylo-.5,yhi-.5))
        y=ir.trace_y.to_numpy()
        ta.plot(pix,y,lw=.9,color='#ffda7b',label='IRAF trace')
        ta.fill_between(pix,y-12,y+12,color='#ffa53d',alpha=.45,label='IRAF extraction')
        for off,label in [(-100,'IRAF background windows'),(100,None)]:
            ta.fill_between(pix,y+off-20,y+off+20,color='#7fbef5',alpha=.42,label=label)
        ta.plot(pix,sp.trace_y,ls=':',lw=.75,color='white',label='Specreduce trace')
        ta.legend(loc='upper right',ncol=2,framealpha=.9,fontsize=8)
        ta.set(title=star,xlabel='Zero-based dispersion pixel',ylabel='Detector row (pixels)')
    save(fig,'raw_corrected_spectra','Raw and detector-corrected UVEX cutouts. Each panel labels its own ADU scale.',
         'Original FITS and delivered Stage 02 images; Stage 15 display')
    save(tfig,'spectral_traces','Detector coordinates of fitted traces and actual IRAF extraction/background windows.',
         'Stage 10 apall parameters and Stage 11 trace; Stage 15 display')
    save(arcfig,'identified_arc','Extracted Ar–Ne lamp and accepted source-aperture references.',
         'Stage 10 native lamp FITS and arc-line table; Stage 15 display')
    save(wavefig,'dispersion_and_residuals','Native air-wavelength solutions and separate fit and holdout lamp residuals.',
         'Stages 10–11 independent centroid and wavelength products; Stage 15 audit')
    save_rows('wavelength_audit.csv',summary)
    save_rows('sky_shift_audit.csv',sky_audits)
    for record in sky_audits:
        result(f"{record['method']} single sky correction",record['target'],f"{record['sky_shift_A']:.3f} Å subtracted",
               '—','Two-sided 5577 Å zero point; weak independent red sky checks',
               'Reconstructed lamp-coordinate minus total measured sky shift',
               'Stage 15 sky_shift_audit.csv; delivered wavelength solutions and original IRAF/Specreduce logs','PASS')
    return summary

def pew_figure(g191,yz):
    fig,ax=plt.subplots(figsize=(9,4),layout='constrained')
    labels=[]
    for i,(star,line) in enumerate((star,line) for star in STARS for line in LINES):
        if star==STARS[0]:
            rows=g191[(g191.line==line)&~g191.variant.str.startswith('model sigma')]
            main=rows[rows.variant=='baseline'].iloc[0]
            value,sigma=main.observed_pew_A,main.formal_sigma_A
            accepted=rows[(rows.coverage>=.90)&(rows.missing_core_pixels==0)]
            limits=accepted.observed_pew_A
        else:
            rows=yz[(yz.line==line)&(yz.exposure_s==300)]
            main=rows[rows.halfwidth==14].iloc[0]
            value,sigma=main.pew_A,main.sigma_A
            limits=rows.pew_A
        incomplete=star==STARS[0] and line=='H-beta'
        ax.errorbar(i-.08,value,sigma,fmt='o',capsize=4,color='#1c5079',mfc='white' if incomplete else '#1c5079',
                    label='Historical value · missing core sample' if incomplete else ('Formal statistical uncertainty' if not i else None))
        ax.vlines(i+.09,limits.min(),limits.max(),lw=3,color='#a64836',label='Tested systematic range' if not i else None)
        labels.append(star+'\n'+line)
    ax.set(xticks=range(4),xticklabels=labels,ylabel='Emission-positive pEW (Å)',title='Primary 300 s spectral measurements')
    ax.axhline(0,color='.5',lw=.8)
    ax.legend(frameon=False,loc='center left')
    save(fig,'balmer_measurement_summary','Formal errors and empirical systematic ranges shown separately. G191 ranges use complete sensitivity variants and YZ ranges use alternate windows.',
         'Stage 15 G191 sensitivity and YZ profile recalculations; Stage 07 adopted values reproduced')

def main():
    for name in ('figures','logs'):
        (OUT/name).mkdir(exist_ok=True)
    out=execution_and_wavelength()
    common=common_pixel_audit()
    g191=g191_audit()
    yz,replay,defects=yz_audit()
    pew_figure(g191,yz)
    save_rows('night2_measurements.csv',RESULTS)
    save_rows('figure_manifest.csv',FIGURES)
    data=dict(status='PARTIAL',targets=STARS,source_arc=out,g191_primary=g191[g191.variant.eq('baseline')].to_dict('records'),
              yz_primary=yz[yz.halfwidth.eq(14)].to_dict('records'),
              yz_halpha_detector_defect_pixels=len(defects),strict_partial_rows=int((common.status=='PARTIAL').sum()),
              yz_300_profile_replay_p90_max=float(replay[replay.exposure_s.eq(300)].p90_abs_error_fraction.max()))
    (OUT/'summary.json').write_text(json.dumps(data,indent=2)+'\n')
    print('Verified two 300 s targets, 32 matched pixel/method measurements, three YZ CMi exposures and eleven Night 2 figures.')

if __name__=='__main__':
    main()
