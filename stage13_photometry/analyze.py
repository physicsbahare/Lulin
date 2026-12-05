"""Build leave-one-out comparison diagnostics and a barycentric period analysis."""
import json
from pathlib import Path
import warnings

from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.timeseries import LombScargle
from astropy.utils import iers
import astropy.units as u
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT=Path(__file__).resolve().parent
CAL=OUT.parent/'stage12_imaging'
LITERATURE=69.6

def save(fig,name):
    for extension in ('png','pdf'):
        fig.savefig(OUT/f'{name}.{extension}',dpi=190)
    plt.close(fig)

def robust_scatter(array,axis=0):
    center=np.nanmedian(array,axis=axis,keepdims=True)
    return 1.4826*np.nanmedian(np.abs(array-center),axis=axis)

def select_reference(mags, train, target):
    good=mags.loc[:,mags.notna().mean()>=.95].drop(columns=target,errors='ignore')
    if good.shape[1]<8:
        raise ValueError(f'Only {good.shape[1]} reliable comparison candidates')
    centered=good-good.loc[train].median()
    scores={}
    for star in good:
        loo=centered[star]-centered.drop(columns=star).median(axis=1)
        scores[star]=robust_scatter(loo.loc[train].to_numpy())
    ranking=pd.Series(scores).sort_values()
    check_pool=ranking.index[:min(10,len(ranking))]
    check=int((mags.loc[train,check_pool].median()-mags.loc[train,target].median()).abs().idxmin())
    comps=[int(star) for star in ranking.index if star!=check][:7]
    return comps,check,float(ranking.loc[comps].median()),ranking

def period_fit(t,y,e,freq,trend=False):
    if trend:
        phase=2*np.pi*freq[:,None]*t[None,:]
        design=np.stack([np.ones_like(phase),np.broadcast_to(t,phase.shape),
                         np.sin(phase),np.cos(phase)],axis=-1)
        weighted=design/e[None,:,None]
        gram=np.swapaxes(weighted,1,2)@weighted
        beta=np.linalg.solve(gram, (np.swapaxes(weighted,1,2)@(y/e)[None,:,None]))[:,:,0]
        chisq=np.sum(((y-(design@beta[:,:,None])[:,:,0])/e)**2,axis=1)
        return float(1/freq[np.argmin(chisq)])
    return float(1/freq[np.argmax(LombScargle(t,y,e).power(freq,method='cython'))])

def main():
    measurements=pd.read_csv(OUT/'aperture_measurements.csv')
    frames=pd.read_csv(OUT/'registration_qc.csv').set_index('path').sort_values('jd_mid_utc')
    sources=pd.read_csv(OUT/'sources.csv').set_index('source')
    target=int(sources.index[sources.target][0])
    files=frames.index[frames.status=='ok']
    train=files[np.arange(len(files))%2==0]
    measurements.loc[(measurements.flux<=0)|(measurements.flux_error<=0),'flux']=np.nan
    measurements['mag']=-2.5*np.log10(measurements.flux)
    measurements['mag_error']=2.5/np.log(10)*measurements.flux_error/measurements.flux
    tuning=[]
    for factor,block in measurements.groupby('factor'):
        mags=block.pivot(index='path',columns='source',values='mag').reindex(files)
        comps,check,score,ranks=select_reference(mags,train,target)
        tuning.append(dict(factor=factor,score=score,comps=comps,check=check))
    best=min(tuning,key=lambda row:row['score'])
    pd.DataFrame(tuning).to_csv(OUT/'aperture_selection.csv',index=False)
    factor,comps,check=best['factor'],best['comps'],best['check']
    block=measurements[measurements.factor==factor]
    mags=block.pivot(index='path',columns='source',values='mag').reindex(files)
    errors=block.pivot(index='path',columns='source',values='mag_error').reindex(files)
    stars=[target,check,*comps]
    centered=mags[stars]-mags.loc[train,stars].median()
    good=centered[stars].notna().all(axis=1)
    valid=files[good]
    frames['photometry_status']=frames.status
    frames.loc[files,'photometry_status']=np.where(good,'used','nonfinite target, check, or comparison aperture')
    frames.to_csv(OUT/'exposure_selection.csv')
    ensemble=centered[comps].mean(axis=1)
    ensemble_error=(errors[comps]**2).sum(axis=1)**.5/len(comps)
    curve=pd.DataFrame(index=valid)
    curve['jd_mid_utc']=frames.loc[valid,'jd_mid_utc']
    reference=fits.getheader(CAL/'calibrated'/valid[0])
    site=EarthLocation.from_geodetic(reference['SITELONG']+'d',reference['SITELAT']+'d',reference['SITEELEV']*u.m)
    coord=SkyCoord('00h01m47.5s +53d23m18.7s')
    iers.conf.auto_download=False
    times=Time(curve.jd_mid_utc.to_numpy(),format='jd',scale='utc',location=site)
    bt=times.tdb+times.light_travel_time(coord)
    curve['bjd_tdb']=bt.jd
    curve['minutes']=(bt-bt[0]).to_value('min')
    curve['target_mag']=centered.loc[valid,target]-ensemble.loc[valid]
    curve['target_error']=(errors.loc[valid,target]**2+ensemble_error.loc[valid]**2)**.5
    curve['check_mag']=centered.loc[valid,check]-ensemble.loc[valid]
    curve['check_error']=(errors.loc[valid,check]**2+ensemble_error.loc[valid]**2)**.5
    for star in comps:
        leave_out=[other for other in comps if other!=star]
        curve[f'comp_{star}']=centered.loc[valid,star]-centered.loc[valid,leave_out].mean(axis=1)
    curve.to_csv(OUT/'light_curve.csv',float_format='%.10f')
    t=curve.minutes.to_numpy()
    y=curve.target_mag.to_numpy()
    e=curve.target_error.to_numpy()
    freq=np.linspace(1/(2*t[-1]),1/8,6500)
    ls=LombScargle(t,y,e)
    power=ls.power(freq,method='cython')
    checkpower=LombScargle(t,curve.check_mag,curve.check_error).power(freq,method='cython')
    spectral_window=np.abs(np.exp(2j*np.pi*freq[:,None]*t).mean(axis=1))**2
    peak=int(np.argmax(power))
    period=float(1/freq[peak])
    trend_period=period_fit(t,y,e,freq,trend=True)
    residual=(y-ls.model(t,1/period))/e
    rng=np.random.default_rng(176)
    bootstrap=[]
    # Circular moving blocks of five exposures preserve short-range correlations.
    for _ in range(400):
        sample=(rng.integers(len(t),size=(len(t)+4)//5)[:,None]+np.arange(5))%len(t)
        synth=ls.model(t,1/period)+e*residual[sample.ravel()[:len(t)]]
        bootstrap.append(period_fit(t,synth,e,freq))
    limits=np.quantile(bootstrap,[.16,.5,.84])
    pd.DataFrame(dict(period_minutes=1/freq,power=power,check_power=checkpower,
                      sampling_window=spectral_window)).to_csv(OUT/'periodogram.csv',index=False)
    pd.DataFrame({'period_minutes':bootstrap}).to_csv(OUT/'period_bootstrap.csv',index=False)
    curve['phase_candidate']=(t/period)%1
    curve['phase_literature']=(t/LITERATURE)%1
    curve.to_csv(OUT/'light_curve.csv',float_format='%.10f')
    fits_to_report={}
    for name,value in [('free',period),('literature_fixed',LITERATURE)]:
        coefficients=ls.model_parameters(1/value)
        model=ls.model(t,1/value)
        fits_to_report[name]=dict(period_minutes=value, semi_amplitude_mag=float(np.hypot(*coefficients[1:])),
                                   chi_square=float(np.sum(((y-model)/e)**2)))
    fig,ax=plt.subplots(figsize=(8,4),layout='constrained')
    ax.errorbar(t,y,yerr=e,fmt='o',ms=3,capsize=1,color='#173e74')
    ax.set(xlabel='Minutes since first exposure midpoint (BJD TDB)',ylabel='Differential r′ magnitude',title='RAT J000147')
    ax.invert_yaxis()
    save(fig,'differential_light_curve')
    fig,axes=plt.subplots(2,1,figsize=(8,6),sharex=True,layout='constrained')
    axes[0].errorbar(t,curve.check_mag,curve.check_error,fmt='o',ms=3,color='black')
    axes[0].set(ylabel='Check star Δmag')
    axes[0].invert_yaxis()
    for star in comps:
        axes[1].plot(t,curve[f'comp_{star}'],'.-',ms=2,lw=.6,label=str(star))
    axes[1].set(xlabel='Minutes since first exposure midpoint (BJD TDB)',ylabel='Comparison star Δmag')
    axes[1].invert_yaxis()
    axes[1].legend(ncol=4,fontsize=8,title='Source IDs')
    save(fig,'comparison_stability')
    fig,axes=plt.subplots(2,1,figsize=(8,6),sharex=True,layout='constrained')
    axes[0].plot(1/freq,power,label='Target')
    axes[0].plot(1/freq,checkpower,label='Check star',alpha=.7)
    axes[0].axvline(LITERATURE,color='gray',ls='--',label='Literature')
    axes[0].legend()
    axes[0].set(ylabel='Lomb–Scargle power')
    axes[1].plot(1/freq,spectral_window,color='black')
    axes[1].set(xlabel='Period (min)',ylabel='Sampling window power',xscale='log')
    save(fig,'periodogram')
    fig,axes=plt.subplots(1,2,figsize=(10,4),sharey=True,layout='constrained')
    for ax,value,label in zip(axes,(period,LITERATURE),('Free period','Literature period')):
        for cycle in (0,1):
            ax.errorbar(t/value%1+cycle,y,e,fmt='o',ms=3,color='#173e74')
        phase=np.linspace(0,2,401)
        ax.plot(phase,ls.model(phase*value,1/value),color='#a63920')
        ax.set(xlabel='Phase',title=f'{label} · {value:.2f} min')
    axes[0].set_ylabel('Differential r′ magnitude')
    axes[0].invert_yaxis()
    save(fig,'phase_folded')
    full_t=(frames.jd_mid_utc-frames.jd_mid_utc.iloc[0])*1440
    fig,axes=plt.subplots(2,1,figsize=(8,5),sharex=True,layout='constrained')
    axes[0].plot(full_t,frames.fwhm,'.-')
    axes[0].set_ylabel('PSF FWHM (px)')
    axes[1].plot(full_t,frames.sky_adu,'.-')
    axes[1].set(xlabel='Minutes since first exposure midpoint (UTC)',ylabel='Sky background (ADU)')
    save(fig,'seeing_background')
    image=fits.getdata(CAL/'calibrated'/json.loads((CAL/'summary.json').read_text())['reference'])
    fig,ax=plt.subplots(figsize=(7,7),layout='constrained')
    ax.imshow(image,origin='lower',cmap='gray',vmin=np.nanpercentile(image,15),vmax=np.nanpercentile(image,99.7))
    for role,ids,color in [('Target',[target],'#ffb000'),('Check',[check],'#56b4e9'),('Comparison',comps,'#d9ef8b')]:
        points=sources.loc[ids]
        ax.scatter(points.x,points.y,s=130,facecolors='none',edgecolors=color,label=role)
        for source,row in points.iterrows():
            ax.annotate(str(source),(row.x,row.y),xytext=(8,8),textcoords='offset points',color=color,fontsize=8)
    ax.set(xlabel='Detector x (px)',ylabel='Detector y (px)',title='RAT J000147 · r′ finding chart')
    ax.legend(loc='upper right')
    save(fig,'finding_chart')
    holdout=valid.difference(train)
    summary=dict(target=target,checks=check,comparison_stars=comps,aperture_fwhm_factor=factor,
                 used=len(valid),total=len(frames),baseline_minutes=float(t[-1]),cycles_at_literature=float(t[-1]/LITERATURE),
                 selected_period_minutes=period,search_period_range=[8.,float(2*t[-1])],
                 bootstrap_q16_q50_q84_minutes=list(limits),trend_fit_period_minutes=trend_period,
                 check_holdout_scatter_mag=float(robust_scatter(curve.loc[holdout,'check_mag'])),
                 comparison_holdout_scatter_mag={star:float(robust_scatter(curve.loc[holdout,f'comp_{star}'])) for star in comps},
                 fits=fits_to_report,formal_target_error_median_mag=float(np.median(e)),
                 check_peak_period_minutes=float(1/freq[np.argmax(checkpower)]))
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(summary)

if __name__=='__main__':
    main()
