#!/usr/bin/env python3
"""Independent weighted sinusoid fits and injection recovery on the Stage 13 light curve."""
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.signal import find_peaks
from scipy.stats import spearmanr

OUT = Path(__file__).resolve().parent
WORK = OUT.parents[1]
STAGE = WORK / 'stage13_photometry'
LITERATURE = 69.6
SEED = 20261205
RECOVERY_TOLERANCE = 0.05
BLUE, RED, GRAY = '#174c78', '#ac422e', '#657380'
plt.rcParams.update({'font.size': 11, 'axes.spines.top': False, 'axes.spines.right': False,
                     'pdf.fonttype': 42, 'savefig.dpi': 300})

def save(fig, name):
    for fmt in ('png', 'pdf'):
        fig.savefig(OUT/'figures'/f'{name}.{fmt}', dpi=300)
    plt.close(fig)

def design(t, frequency, trend=False, harmonics=1):
    """Design columns in magnitudes using cycles per minute."""
    t = np.asarray(t)
    angle = 2*np.pi*np.asarray(frequency)[..., None]*t
    columns = [np.ones_like(angle)]
    if trend:
        columns.append(np.broadcast_to((t-65)/130, angle.shape))
    for term in range(1, harmonics+1):
        columns.extend([np.sin(term*angle), np.cos(term*angle)])
    return np.stack(columns, axis=-1)

def basis(t, freq, e, trend=False, harmonics=1):
    q, _ = np.linalg.qr(design(t,freq,trend,harmonics)/e[None,:,None])
    return q

def period_power(q, values, e, null_trend=False, t=None):
    weighted = values/e
    # The weighted null design is shared across the frequency grid.
    if null_trend:
        null, _ = np.linalg.qr(np.column_stack([np.ones(len(e)),t])/e[:,None])
        centered = weighted - (weighted@null)@null.T
    else:
        unit = 1/e/np.linalg.norm(1/e)
        centered = weighted - (weighted@unit)[...,None]*unit
    shaped = q.transpose(0,2,1).reshape(-1,len(e))
    projection = centered @ shaped.T
    improvements = np.sum(projection.reshape(*centered.shape[:-1],len(q),q.shape[-1])**2,axis=-1)
    return improvements/np.sum(centered**2,axis=-1)[...,None]

def solve(t,y,e,f,trend=False,harmonics=1):
    mat=design(t,f,trend,harmonics)
    coef=np.linalg.lstsq(mat/e[:,None],y/e,rcond=None)[0]
    resid=y-mat@coef
    return coef,resid,np.sum((resid/e)**2)

def best_freq(t,y,e,freq,trend=False,harmonics=1):
    q=basis(t,freq,e,trend,harmonics)
    power=period_power(q,y,e,trend,t)
    i=int(np.argmax(power))
    if i in (0,len(freq)-1):
        return float(freq[i])
    fit=minimize_scalar(lambda f:solve(t,y,e,f,trend,harmonics)[2],
                        bounds=(freq[i-1],freq[i+1]),method='bounded',options={'xatol':1e-12})
    return float(fit.x)

def model_audit(t,y,e,freq):
    rows, models, residuals = [], {}, {}
    for name,period,trend,harmonics in [
        ('constant',None,False,0), ('linear_baseline',None,True,0),
        ('fixed_69.6',LITERATURE,False,1), ('fixed_85.51',85.51,False,1),
        ('free_sinusoid',None,False,1), ('free_sinusoid_plus_linear',None,True,1),
        ('free_two_harmonics',None,False,2), ('fixed_69.6_two_harmonics',LITERATURE,False,2)]:
        free=period is None and harmonics>0
        f=best_freq(t,y,e,freq,trend,harmonics) if free else (0 if not harmonics else 1/period)
        coef,resid,chi=solve(t,y,e,f,trend,harmonics)
        p=len(coef)+int(free)
        k=p+1 # Relative errors retained, with one estimated common variance multiplier.
        n=len(t)
        aicc=n*np.log(chi/n)+2*k+2*k*(k+1)/(n-k-1)
        bic=n*np.log(chi/n)+k*np.log(n)
        # Blocked prediction deliberately spans missing phase and tests extrapolation, not iid CV.
        pred=[]
        for held in np.array_split(np.arange(n),5):
            use=~np.isin(np.arange(n),held)
            f_cv=best_freq(t[use],y[use],e[use],freq[::3],trend,harmonics) if free else f
            c,*_=solve(t[use],y[use],e[use],f_cv,trend,harmonics)
            pred.extend(y[held]-design(t[held],f_cv,trend,harmonics)@c)
        rows.append(dict(model=name,period_minutes=1/f if f else np.nan,fit_parameters=p,chi_square=chi,
                         reduced_chi_square=chi/(n-p),rms_mag=np.std(resid),
                         lag1_residual_r=float(np.corrcoef(resid[:-1],resid[1:])[0,1]),
                         aicc_relative_variances=aicc,bic_relative_variances=bic,
                         five_contiguous_block_prediction_rms_mag=np.sqrt(np.mean(np.square(pred))),
                         fundamental_semi_amplitude_mag=np.hypot(*coef[int(trend)+1:int(trend)+3]) if harmonics else np.nan,
                         end_to_end_trend_mag=coef[1]*np.ptp(t)/130 if trend else 0))
        models[name]=(f,trend,harmonics,coef)
        residuals[name]=resid
    result=pd.DataFrame(rows)
    for col in ('aicc_relative_variances','bic_relative_variances'):
        result['delta_'+col]=result[col]-result[col].min()
    result.to_csv(OUT/'model_comparison.csv',index=False)
    pd.DataFrame(dict(minutes=t,**residuals)).to_csv(OUT/'fit_residuals.csv',index=False)
    return result, models, residuals

def nuisance_audit(t,y,e,freq,nuisance,gap_index):
    """Sensitivity fits only. Position, sky and phase are not randomized."""
    rows, segments = [], []
    groups={'all':np.arange(len(t)), 'before_gap':np.arange(gap_index+1),
            'after_gap':np.arange(gap_index+1,len(t))}
    for label, values in nuisance.items():
        values=np.asarray(values,dtype=float)
        for name,idx in groups.items():
            if np.ptp(values[idx])>0:
                rho,_=spearmanr(values[idx],y[idx])
                segments.append(dict(covariate=label,sample=name,n=len(idx),spearman_rho=rho))
        normalized=(values-values.mean())/np.ptp(values)
        for harmonics in (1,2):
            def matrix(f,idx):
                main=design(t[idx],f,harmonics=harmonics)
                covariate=np.broadcast_to(normalized[idx],main.shape[:-1])
                return np.concatenate([main,covariate[...,None]],axis=-1)

            def fit(f,idx):
                mat=matrix(f,idx)
                coef=np.linalg.lstsq(mat/e[idx,None],y[idx]/e[idx],rcond=None)[0]
                resid=y[idx]-mat@coef
                return float(np.sum((resid/e[idx])**2)),coef,resid

            def optimize(idx):
                q,_=np.linalg.qr(matrix(freq,idx)/e[idx][None,:,None])
                projection=np.einsum('fnk,n->fk',q,y[idx]/e[idx])
                peak=int(np.argmax(np.square(projection).sum(axis=1)))
                if peak in (0,len(freq)-1):
                    return freq[peak]
                return minimize_scalar(lambda f:fit(f,idx)[0],bounds=(freq[peak-1],freq[peak+1]),
                                       method='bounded',options={'xatol':1e-12}).x

            for fixed in (True,False):
                idx=np.arange(len(t))
                f=1/LITERATURE if fixed else optimize(idx)
                chi,coef,resid=fit(f,idx)
                k=len(coef)+int(not fixed)+1
                n=len(idx)
                pred=[]
                for held in np.array_split(idx,5):
                    train=np.setdiff1d(idx,held)
                    if np.ptp(normalized[train])==0:
                        continue
                    use=1/LITERATURE if fixed else optimize(train)
                    bhat=fit(use,train)[1]
                    pred.extend(y[held]-matrix(use,held)@bhat)
                rows.append(dict(covariate=label,harmonics=harmonics,fixed_literature=fixed,
                                 period_minutes=1/f,chi_square=chi,rms_mag=np.std(resid),
                                 fitted_contribution_over_observed_range_mag=coef[-1],
                                 bic_relative_variances=n*np.log(chi/n)+k*np.log(n),
                                 blocked_prediction_rms_mag=np.sqrt(np.mean(np.square(pred))) if pred else np.nan))
    pd.DataFrame(rows).to_csv(OUT/'nuisance_model_sensitivity.csv',index=False)
    pd.DataFrame(segments).to_csv(OUT/'segmented_correlations.csv',index=False)

def wilson(count,n):
    p=count/n
    z=1.95996398454
    center=(p+z*z/(2*n))/(1+z*z/n)
    half=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/(1+z*z/n)
    return max(0,center-half),min(1,center+half)

def injection(t,e,freq,observed,rms):
    rng=np.random.default_rng(SEED)
    synth_rows=[]
    periods=(60.,69.6,77.,85.51,100.)
    phases=np.repeat(np.arange(12)/12,24)
    n=len(phases)
    amplitude=.137
    # Keep N and baseline fixed. The uniform comparison changes the sampling pattern,
    # not only the gap, so it is a cadence control rather than a literal counterfactual.
    uniform=np.linspace(0,t[-1],len(t))
    # A second control preserves every original timestamp except evenly selected
    # interior positions redistributed into the 21.8-minute gap, keeping N fixed.
    cut=np.argmax(np.diff(t))
    cadence=np.median(np.diff(t))
    add=np.arange(t[cut]+cadence,t[cut+1]-.5*cadence,cadence)
    eligible=np.setdiff1d(np.arange(1,len(t)-1),[cut,cut+1])
    relocate=eligible[np.linspace(0,len(eligible)-1,len(add)).astype(int)]
    filled=np.sort(np.r_[np.delete(t,relocate),add])
    extra=np.sqrt(max(0.,rms**2-np.median(e)**2))
    for cadence_name, times in [('observed',t),('gap_redistributed',filled),('uniform',uniform)]:
        errors=np.interp(times,t,e)
        q=basis(times,freq,errors)
        # Exponential covariance is a conservative stress scenario informed by residual RMS.
        cov=np.exp(-np.abs(times[:,None]-times)/7.)
        chol=np.linalg.cholesky(cov+np.eye(len(times))*1.e-10)
        rng=np.random.default_rng(SEED) # Common innovations across sampling controls.
        for p in periods:
            phase=2*np.pi*(times[None,:]/p+phases[:,None])
            first=amplitude*np.sinc(1.5/p)*np.sin(phase)
            white=rng.normal(size=(n,len(t)))*errors
            correlated=rng.normal(size=(n,len(t)))@chol.T*extra
            # Vary the second-harmonic phase separately from the trial phase of the fundamental.
            harmonic_phase=rng.uniform(0,2*np.pi,(n,1))
            slope=rng.uniform(-.03,.03,(n,1))
            stress=.045*np.sinc(3./p)*np.sin(2*phase+harmonic_phase)+slope*(times/times[-1]-.5)
            for tag,y in [('formal_white',first+white),('correlated',first+white+correlated),
                          ('correlated_and_waveform',first+white+correlated+stress)]:
                recovered_parts=[]
                for start in range(0,n,48):
                    power=period_power(q,y[start:start+48],errors)
                    recovered_parts.append(1/freq[np.argmax(power,axis=1)])
                retrieved=np.concatenate(recovered_parts)
                synth_rows.extend(dict(cadence=cadence_name,scenario=tag,injected_minutes=p,
                                       phase_cycles=ph,trial=j,recovered_minutes=rec,
                                       within_five_percent=abs(rec-p)/p<=RECOVERY_TOLERANCE,
                                       near_observed_peak=abs(rec-observed)/observed<=RECOVERY_TOLERANCE)
                                  for j,(ph,rec) in enumerate(zip(phases,retrieved)))
    trials=pd.DataFrame(synth_rows)
    trials.to_csv(OUT/'injection_trials.csv',index=False)
    def summarize(groups):
        rows=[]
        for keys,block in trials.groupby(groups,sort=False):
            count=len(block)
            hit=int(block.within_five_percent.sum())
            observed_hit=int(block.near_observed_peak.sum())
            intervals=wilson(hit,count)
            observed_intervals=wilson(observed_hit,count)
            lo,med,hi=np.quantile(block.recovered_minutes,[.16,.5,.84])
            rows.append(dict(zip(groups,keys),trials=count,within_5pct=hit/count,
                             success_wilson95_low=intervals[0],success_wilson95_high=intervals[1],
                             near_observed_peak=observed_hit/count,near_peak_wilson95_low=observed_intervals[0],
                             near_peak_wilson95_high=observed_intervals[1],
                             recovered_p16_min=lo,recovered_median_min=med,recovered_p84_min=hi))
        return pd.DataFrame(rows)
    group=['cadence','scenario','injected_minutes']
    summary=summarize(group)
    summary.to_csv(OUT/'injection_summary.csv',index=False)
    summarize([*group,'phase_cycles']).to_csv(OUT/'injection_by_phase.csv',index=False)
    meta=dict(trials=len(trials),trials_per_period_scenario_cadence=n,phase_count=12,
              semi_amplitude_mag=amplitude,exposure_integration_minutes=1.5,
              extra_correlated_rms_mag=extra,correlation_time_minutes=7,
              alternate_harmonic_amplitude_mag=.045,maximum_end_to_end_trend_mag=.03,
              relocated_points=len(add),success_fractional_tolerance=RECOVERY_TOLERANCE,seed=SEED)
    return summary, trials, meta

def figures(t,y,e,frequency,power,check,window,models,resid,inj,trials,gap,observed):
    dense=np.linspace(0,t[-1],1200)
    colors={'fixed_69.6':RED,'free_sinusoid':BLUE}
    fig,ax=plt.subplots(figsize=(8.2,4.2),layout='constrained')
    ax.axvspan(*gap,color='.91',label='Sampling gap')
    ax.errorbar(t,y,yerr=e,fmt='o',ms=3,color=BLUE,capsize=1,label='90 s exposures')
    ax.invert_yaxis()
    ax.set(xlabel='Minutes from first midpoint (BJD TDB)',ylabel='Differential r′ magnitude',title='RAT J000147 light curve')
    ax.legend()
    save(fig,'differential_light_curve')
    fig,ax=plt.subplots(figsize=(8.2,4.2),layout='constrained')
    ax.plot(1/frequency,power,color=BLUE,label='Target')
    ax.plot(1/frequency,check,color=GRAY,alpha=.8,label='Check star')
    for p,col,label in [(LITERATURE,RED,'Literature 69.6 min'),(observed,BLUE,'Observed single sinusoid')]:
        ax.axvline(p,color=col,linestyle='--',lw=1.2,label=label)
    ax.set(xscale='log',xlabel='Trial period (min)',ylabel='Floating-mean GLS power')
    ax.legend(ncols=2,fontsize=9)
    save(fig,'gls_periodogram')
    fig,ax=plt.subplots(figsize=(8.2,3.8),layout='constrained')
    ax.plot(frequency,window,color=GRAY)
    ax.axvline(abs(1/LITERATURE-1/observed),color=RED,ls='--',label='Separation of the two test frequencies')
    ax.set(xlabel='Frequency (cycles/min)',ylabel='Normalized sampling power',xlim=(0,np.max(frequency)))
    ax.legend(fontsize=9)
    save(fig,'spectral_window')
    fig,axes=plt.subplots(1,2,figsize=(9.5,4),sharey=True,layout='constrained')
    for ax,name in zip(axes,('fixed_69.6','free_sinusoid')):
        f,trend,harmonics,coef=models[name]
        phase_grid=np.linspace(0,2,800)
        ax.plot(phase_grid,design(phase_grid/f,f,trend,harmonics)@coef,color=colors[name])
        for cycle in (0,1):
            ax.errorbar(t*f%1+cycle,y,e,fmt='o',ms=2.7,color='.22',alpha=.8)
        ax.set(title=f'{1/f:.1f} min'+(' · literature' if name=='fixed_69.6' else ' · observed'),xlabel='Phase from first midpoint')
    axes[0].set_ylabel('Differential r′ magnitude')
    axes[0].invert_yaxis()
    save(fig,'phase_folded')
    fig,axs=plt.subplots(3,1,figsize=(9,7),sharex=True,layout='constrained',gridspec_kw={'height_ratios':[2,1,1]})
    for ax in axs:
        ax.axvspan(*gap,color='.93')
    axs[0].errorbar(t,y,e,fmt='o',ms=2.8,color='.24')
    for ax,name in zip(axs[1:],('fixed_69.6','free_sinusoid')):
        f,trend,harmonics,coef=models[name]
        label=f'{1/f:.1f} min'
        axs[0].plot(dense,design(dense,f,trend,harmonics)@coef,color=colors[name],label=label)
        ax.axhline(0,color='.7',lw=.7)
        ax.errorbar(t,resid[name],e,fmt='o',ms=2.5,color=colors[name])
        ax.set_ylabel(label+'\nresidual (mag)')
    axs[0].set_ylabel('Differential r′ magnitude')
    axs[0].invert_yaxis()
    axs[0].legend()
    axs[-1].set_xlabel('Minutes from first midpoint (BJD TDB)')
    save(fig,'period_fits_residuals')
    fig,axs=plt.subplots(1,2,figsize=(10.5,4.6),layout='constrained')
    for scenario,color,label in [('formal_white',BLUE,'Formal noise'),('correlated',GRAY,'Correlated noise'),
                                 ('correlated_and_waveform',RED,'Correlated + waveform')]:
        rows=inj[(inj.cadence=='observed')&(inj.scenario==scenario)]
        axs[0].plot(rows.injected_minutes,100*rows.within_5pct,'o-',color=color,label=label)
    axs[0].legend(fontsize=8)
    axs[0].set(xlabel='Injected period (min)',ylabel='Trials recovered within 5% (%)',ylim=(-3,105))
    for sample,color,label in [('observed',RED,'Observed times'),('gap_redistributed',BLUE,'Gap redistributed'),
                               ('uniform',GRAY,'Uniform control')]:
        x=trials[(trials.injected_minutes==69.6)&(trials.scenario=='correlated_and_waveform')&(trials.cadence==sample)].recovered_minutes
        axs[1].hist(x,bins=np.arange(49,105,2),histtype='step',lw=1.6,label=label,color=color)
    axs[1].axvline(LITERATURE,ls='--',color='.2',lw=1)
    axs[1].axvline(observed,ls=':',color='.2',lw=1)
    axs[1].legend(fontsize=8)
    axs[1].set(xlabel='Recovered period for 69.6 min injections (min)',ylabel='Trials per 2 min bin')
    save(fig,'injection_recovery')

def main():
    data=pd.read_csv(STAGE/'light_curve.csv').sort_values('bjd_tdb')
    prior_meta=json.loads((STAGE/'summary.json').read_text())
    t=(data.bjd_tdb.to_numpy()-data.bjd_tdb.iloc[0])*1440.
    y,e=data.target_mag.to_numpy(),data.target_error.to_numpy()
    if len(np.unique(t))!=len(t) or not np.all(e>0):
        raise ValueError('Time or uncertainty validation failed')
    baseline=np.ptp(t)
    gaps=np.diff(t)
    i=int(np.argmax(gaps))
    gap=(t[i],t[i+1])
    freq=np.linspace(1/(2*baseline),1/8,6500)
    q=basis(t,freq,e)
    power=period_power(q,y,e)
    check=period_power(basis(t,freq,data.check_error.to_numpy()),data.check_mag.to_numpy(),data.check_error.to_numpy())
    window=np.abs(np.exp(-2j*np.pi*freq[:,None]*t).mean(axis=1))**2
    pd.DataFrame(dict(cycles_per_minute=freq,period_minutes=1/freq,target_gls_power=power,
                      check_gls_power=check,window_power=window)).to_csv(OUT/'independent_gls.csv',index=False)
    prior=pd.read_csv(STAGE/'periodogram.csv')
    delta=float(np.max(np.abs(power-prior.power.to_numpy())))
    if delta>1e-6:
        raise RuntimeError(f'GLS disagrees with prior reduction by {delta}')
    fits,models,resid=model_audit(t,y,e,freq)
    observed=1/models['free_sinusoid'][0]
    phase_edges=[]
    for p in (LITERATURE,observed):
        phase=np.sort(t/p%1)
        phase_edges.append(dict(period_minutes=p,cycles=baseline/p,max_unsampled_phase=np.diff(np.r_[phase,phase[0]+1]).max()))
    def peak_rows(kind,arr):
        ix=find_peaks(arr)[0]
        return [dict(kind=kind,frequency_cycles_per_min=freq[x],period_min=1/freq[x],power=arr[x])
                for x in ix[np.argsort(arr[ix])[::-1]][:12]]
    pd.DataFrame(peak_rows('target',power)+peak_rows('check',check)+peak_rows('window',window)).to_csv(OUT/'spectral_peaks.csv',index=False)
    sensitivity=[]
    for name,idx in [('all',np.arange(len(t))),('before_gap',np.arange(i+1)),('after_gap',np.arange(i+1,len(t))),
                     ('omit_first_fifth',np.arange(len(t)//5,len(t))),('omit_last_fifth',np.arange(len(t)-len(t)//5))]:
        f=best_freq(t[idx],y[idx],e[idx],freq)
        sensitivity.append(dict(subset=name,n=len(idx),baseline_min=np.ptp(t[idx]),peak_period_min=1/f))
    pd.DataFrame(sensitivity).to_csv(OUT/'subset_sensitivity.csv',index=False)
    # Measurement series with the same weights allows a direct leave-one-comparison-out sensitivity test.
    stars=prior_meta['comparison_stars']
    measurements=pd.read_csv(STAGE/'aperture_measurements.csv')
    cur=measurements[np.isclose(measurements.factor,1.6)]
    loo=[]
    for s in stars:
        # The stored comparison differential is relative to the other six stars.
        series=y+data[f'comp_{s}'].to_numpy()/len(stars)
        f=best_freq(t,series,e,freq)
        loo.append(dict(omitted_source=s,peak_period_minutes=1/f,
                        max_abs_light_curve_change_mag=np.max(np.abs(series-y))))
    pd.DataFrame(loo).to_csv(OUT/'leave_one_comparison_out.csv',index=False)
    qc=pd.read_csv(STAGE/'registration_qc.csv').set_index('path').loc[data.path]
    points=cur[cur.source==prior_meta['target']].set_index('path').loc[data.path]
    drivers={'observation_time':t,'airmass':qc.airmass,'fwhm_px':qc.fwhm,'sky_adu':qc.sky_adu,
             'target_x_px':points.x,'target_y_px':points.y,'temperature_recorded':qc.temperature.notna().astype(int)}
    trends=[]
    for key,x in drivers.items():
        x=np.asarray(x)
        for label,series in [('raw_target',y),('check',data.check_mag),('one_harmonic_residual',resid['free_sinusoid']),
                             ('two_harmonic_residual',resid['free_two_harmonics'])]:
            rho,p=spearmanr(x,series)
            trends.append(dict(covariate=key,series=label,spearman_rho=rho,nominal_iid_p=p))
    pd.DataFrame(trends).to_csv(OUT/'photometric_trends.csv',index=False)
    nuisance_audit(t,y,e,freq,{'target_detector_y':points.y,'sky_background':qc.sky_adu,
                               'post_gap_step':np.arange(len(t))>i},i)
    calibration=pd.read_csv(OUT.parent/'night1_audit/calibration_stress_curves.csv').set_index('path').loc[data.path]
    cal_rows=[]
    for col in ('flux_dark_plus_delta','flux_dark_minus_delta','flux_flat_off_delta'):
        effect=calibration[col].to_numpy()
        cal_rows.append(dict(stress=col,perturbation_peak_to_peak_mag=np.ptp(effect),
                             stressed_target_peak_to_peak_mag=np.ptp(y+effect),
                             free_sinusoid_minutes=1/best_freq(t,y+effect,e,freq),
                             free_two_harmonics_minutes=1/best_freq(t,y+effect,e,freq,harmonics=2)))
    pd.DataFrame(cal_rows).to_csv(OUT/'calibration_period_sensitivity.csv',index=False)
    rms=float(fits.set_index('model').loc['free_sinusoid','rms_mag'])
    inj,trials,meta=injection(t,e,freq,observed,rms)
    figures(t,y,e,freq,power,check,window,models,resid,inj,trials,gap,observed)
    iraf=pd.read_csv(STAGE/'iraf_light_curve_check.csv')
    report=dict(exposures=len(t),baseline_minutes=baseline,maximum_gap_minutes=float(gaps[i]),
                gap_start_minutes=float(gap[0]),gap_end_minutes=float(gap[1]),gap_before_file=data.path.iloc[i],
                gap_after_file=data.path.iloc[i+1],cadence_median_minutes=float(np.median(gaps)),
                peak_to_peak_magnitude=float(np.ptp(y)),median_formal_mag_error=float(np.median(e)),
                iraf_photutils_rms_mag=float(np.sqrt(np.mean(iraf.iraf_minus_photutils_centered_mag**2))),
                previous_gls_max_abs_power_difference=delta,observed_period_minutes=observed,
                grid_peak_period_minutes=float(1/freq[np.argmax(power)]),frequency_step_cycles_per_min=float(np.diff(freq)[0]),
                frequency_range_cycles_per_min=[float(freq[0]),float(freq[-1])],
                frequency_resolution_scale_cycles_per_min=1/baseline,
                reciprocal_frequency_separation=abs(1/LITERATURE-1/observed),
                window_at_frequency_separation=float(np.abs(np.exp(-2j*np.pi*abs(1/LITERATURE-1/observed)*t).mean())**2),
                phases=phase_edges,models=fits.replace({np.nan:None}).to_dict('records'),
                leave_one_comparison_out=loo,injections=meta)
    (OUT/'summary.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k not in ('models','leave_one_comparison_out')},indent=2))

if __name__=='__main__':
    main()
