#!/usr/bin/env python3
"""Check original Night 1 FITS metadata and small cutouts without rerunning reduction."""
import argparse
import csv
import json
from pathlib import Path

import astropy.constants as const
from astropy.coordinates import Angle, EarthLocation, SkyCoord
from astropy.io import fits
from astropy.table import Table
from astropy.stats import sigma_clip
from astropy.time import Time, TimeDelta
from astropy.utils import iers
from astropy.wcs import WCS
import astropy.units as u
import erfa
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np
import pandas as pd
from photutils.aperture import CircularAperture
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
IMAGING = ROOT / 'stage12_imaging'
PHOTOMETRY = ROOT / 'stage13_photometry'
TARGET = SkyCoord('00h01m47.5s +53d23m18.7s')
KEYS = ('CAMERA','DETECTOR','NAXIS1','NAXIS2','XBINNING','YBINNING','XORGSUBF','YORGSUBF','GAIN')

def scatter(y):
    return float(1.4826 * np.nanmedian(np.abs(y - np.nanmedian(y))))

def save(fig, name):
    for ext in ('png', 'pdf'):
        fig.savefig(OUT / 'figures' / f'{name}.{ext}', dpi=300)
    plt.close(fig)

def timing(headers, light):
    iers.conf.auto_download = False
    records = []
    for name, h in headers.items():
        records.append(dict(path=name, date=h['DATE-OBS'], utc_start=h['TIME-OBS'],
                            exptime_s=h['EXPTIME'], alternate_exptime_s=h.get('EXPOSURE'),
                            jd_start_header=h['JD'], hjd_mid_header=h['JD-HELIO'],
                            ccd_temp=h.get('CCD-TEMP'), set_temp=h.get('SET-TEMP'),
                            site_lon=h['SITELONG'], site_lat=h['SITELAT'], site_elev_m=h.get('SITEELEV'),
                            timesys=h.get('TIMESYS',''), date_obs_comment=h.comments['DATE-OBS'],
                            time_obs_comment=h.comments['TIME-OBS'], jd_comment=h.comments['JD'],
                            helio_comment=h.comments['JD-HELIO']))
    tab = pd.DataFrame(records).set_index('path').loc[light.index]
    h = next(iter(headers.values()))
    site = EarthLocation.from_geodetic(Angle(h['SITELONG'], unit=u.deg), Angle(h['SITELAT'], unit=u.deg), h['SITEELEV']*u.m)
    starts = Time((tab.date + 'T' + tab.utc_start).to_list(), scale='utc', location=site)
    mid = starts + TimeDelta(tab.exptime_s.to_numpy()/2, format='sec')
    # ERFA epv00 returns separate heliocentric and barycentric Earth-state vectors.
    # Project the Earth-plus-observatory vector directly, independently of Time.light_travel_time.
    helio, bary = erfa.epv00(mid.tdb.jd1, mid.tdb.jd2)
    obs, _ = site.get_gcrs_posvel(mid)
    site_pos = obs.xyz.to_value(u.au).T
    direction = TARGET.icrs.cartesian.xyz.value
    au_light_s = (1*u.au / const.c).to_value(u.s)
    bdelay = ((bary['p'] + site_pos) @ direction) * au_light_s
    hdelay = ((helio['p'] + site_pos) @ direction) * au_light_s
    bjd = mid.tdb + TimeDelta(bdelay, format='sec')
    hjd = mid.utc.jd + hdelay/86400
    tab['header_utc_minus_jd_s'] = (starts - Time(tab.jd_start_header, format='jd', scale='utc')).sec
    tab['hjd_utc_calc_minus_header_s'] = (hjd-tab.hjd_mid_header)*86400
    tab['barycentric_geometric_delay_s'] = bdelay
    tab['bjd_tdb_independent'] = bjd.jd
    tab['bjd_independent_minus_delivered_s'] = (bjd - Time(light.bjd_tdb, format='jd', scale='tdb')).sec
    tab['relative_independent_minus_delivered_s'] = (bjd-bjd[0]).sec-light.minutes*60
    tab['midpoint_delta_previous_s'] = np.r_[np.nan,(bjd[1:]-bjd[:-1]).sec]
    tab['start_delta_previous_s'] = np.r_[np.nan,(starts[1:]-starts[:-1]).sec]
    tab.to_csv(OUT/'timing_audit.csv')
    gap = tab.midpoint_delta_previous_s.argmax()
    t0, t1 = starts[gap-1], starts[gap]
    summary = dict(frames=len(tab), dates=sorted(tab.date.unique()), exptime_s=sorted(tab.exptime_s.unique()),
                   chronological=bool(np.all(tab.start_delta_previous_s.dropna()>0)),
                   duplicate_start_utc=int(len(starts)-len(np.unique(starts.isot))),
                   max_utc_jd_abs_s=float(tab.header_utc_minus_jd_s.abs().max()),
                   max_hjd_header_abs_s=float(tab.hjd_utc_calc_minus_header_s.abs().max()),
                   max_bjd_csv_abs_s=float(tab.bjd_independent_minus_delivered_s.abs().max()),
                   max_relative_bjd_csv_abs_s=float(tab.relative_independent_minus_delivered_s.abs().max()),
                   bjd_delay_s=[float(bdelay.min()),float(bdelay.max())],
                   utc_span_min=float((starts[-1]-starts[0]).sec/60),
                   bjd_span_min=float((bjd[-1]-bjd[0]).sec/60),
                   max_gap_midpoint_min=float(tab.midpoint_delta_previous_s.iloc[gap]/60),
                   max_gap_start_min=float((t1-t0).sec/60),
                   gap_end_to_start_min=float(((t1-t0).sec-tab.exptime_s.iloc[gap-1])/60),
                   gap_previous_name=tab.index[gap-1], gap_next_name=tab.index[gap],
                   gap_previous_utc=t0.isot, gap_next_utc=t1.isot,
                   nominal_cadence_s=float(tab.start_delta_previous_s.median()),
                   missing_ccd_temp=int(tab.ccd_temp.isna().sum()),
                   known_temp_C=sorted(tab.ccd_temp.dropna().unique()),
                   science_exposure_keywords_agree=bool((tab.exptime_s==tab.alternate_exptime_s).all()))
    return summary

def astrometry():
    with (IMAGING/'gaia_dr3.tsv').open() as stream:
        rows = list(csv.DictReader((row for row in stream if row.strip() and not row.startswith('#')), delimiter='\t'))[2:]
    gaia = pd.DataFrame(rows)
    for key in ('RA_ICRS','DE_ICRS','pmRA','pmDE','Gmag'):
        gaia[key] = pd.to_numeric(gaia[key], errors='coerce')
    gaia['Source'] = gaia.Source.str.strip()
    motion = gaia[['pmRA','pmDE']].fillna(0)
    pos = SkyCoord((gaia.RA_ICRS+(2026.79-2016)*motion.pmRA/(3.6e6*np.cos(np.deg2rad(gaia.DE_ICRS)))).to_numpy()*u.deg,
                   (gaia.DE_ICRS+(2026.79-2016)*motion.pmDE/3.6e6).to_numpy()*u.deg)
    wcs = WCS(fits.Header.fromtextfile(IMAGING/'reference_wcs.hdr'))
    source = pd.read_csv(PHOTOMETRY/'sources.csv').set_index('source')
    src_pos = wcs.pixel_to_world(source.x.to_numpy(),source.y.to_numpy())
    j,sep,_ = src_pos.match_to_catalog_sky(pos)
    source['nearest_gaia'] = gaia.Source.iloc[j].to_numpy()
    source['wcs_gaia_sep_arcsec'] = sep.arcsec
    source['gaia_literature_sep_arcsec'] = pos[j].separation(TARGET).arcsec
    source['wcs_literature_sep_arcsec'] = src_pos.separation(TARGET).arcsec
    source['gaia_g_mag'] = gaia.Gmag.iloc[j].to_numpy()
    source.to_csv(OUT/'source_identification.csv')
    match = pd.read_csv(IMAGING/'astrometry_matches.csv')
    reserved = match.loc[match.role=='holdout']
    indices = pd.Series(np.arange(len(gaia)),index=gaia.Source).loc[reserved.gaia_dr3_source.astype(str)].to_numpy()
    residuals = wcs.pixel_to_world(reserved.x_pixel.to_numpy(),reserved.y_pixel.to_numpy()).separation(pos[indices]).arcsec
    reserved.assign(independent_residual_arcsec=residuals).to_csv(OUT/'holdout_astrometry.csv',index=False)
    target = source.loc[source.target].iloc[0]
    return source, dict(gaia_id=target.nearest_gaia,
                         gaia_g_mag=float(target.gaia_g_mag),
                         gaia_wcs_arcsec=float(target.wcs_gaia_sep_arcsec),
                         gaia_literature_arcsec=float(target.gaia_literature_sep_arcsec),
                         wcs_literature_arcsec=float(target.wcs_literature_sep_arcsec),
                         nearest_detected_neighbor_px=float(target.neighbor_px),
                         holdout_count=len(residuals), holdout_median_arcsec=float(np.median(residuals)),
                         holdout_p90_arcsec=float(np.percentile(residuals,90)))

def local_stats(roi, x, y, radius, inner, outer):
    yy,xx = np.mgrid[roi[2]:roi[3],roi[0]:roi[1]]
    rr = np.hypot(xx-x,yy-y)
    return rr, xx, yy, rr<=radius, (rr>=inner)&(rr<=outer)

def cutouts(raw, ap, frame, sources, target):
    rows=[]
    detection = Table.read(IMAGING/'reference_sources.ecsv')
    ref_xy = np.column_stack([detection['x_centroid'],detection['y_centroid']])
    flat = fits.getdata(IMAGING/'master_flat.fits',memmap=True)
    dark = fits.getdata(IMAGING/'master_dark90_raw.fits',memmap=True)
    bias = fits.getdata(IMAGING/'master_bias.fits',memmap=True)
    for name, block in ap.groupby('path'):
        with fits.open(raw[name],memmap=False) as h0, fits.open(IMAGING/'calibrated'/name,memmap=True) as h1:
            r = h0[0].data
            c = h1[0].data
            # The affine motion is small across a stellar postage stamp. Relative neighbor positions use reference offsets.
            for star in block.itertuples():
                ri = float(star.annulus_outer)
                roi = [max(int(star.x-ri)-1,0),min(int(star.x+ri)+2,r.shape[1]),
                       max(int(star.y-ri)-1,0),min(int(star.y+ri)+2,r.shape[0])]
                rr,xx,yy,sm,bg = local_stats(roi,star.x,star.y,star.radius,star.annulus_inner,ri)
                slices=(slice(roi[2],roi[3]),slice(roi[0],roi[1]))
                raw_box,cal_box = r[slices],c[slices]
                raw_sky=np.nanmedian(raw_box[bg])
                cal_sky=np.nanmedian(cal_box[bg])
                psf=rr<1.25*frame.loc[name,'fwhm']
                weights=np.where(psf,np.maximum(cal_box-cal_sky,0),0)
                weights=np.nan_to_num(weights)
                cx=(weights*xx).sum()/weights.sum()
                cy=(weights*yy).sum()/weights.sum()
                offsets=ref_xy - sources.loc[star.source,['x','y']].to_numpy(dtype=float)
                distances=np.hypot(*offsets.T)
                neighbor=offsets[np.argsort(distances)[1]]
                nn=np.hypot(xx-(star.x+neighbor[0]),yy-(star.y+neighbor[1]))
                neighbor_core=nn<=1.5
                neighbor_raw_peak=float(np.max(raw_box[neighbor_core])) if np.any(neighbor_core) else np.nan
                weights=CircularAperture((star.x-roi[0],star.y-roi[2]),star.radius).to_mask(method='exact')
                def measure_patch(data):
                    local_sky=sigma_clip(data[bg][np.isfinite(data[bg])],sigma=3,maxiters=5).compressed()
                    return float(weights.multiply(data)[weights.data>0].sum()-weights.data.sum()*np.median(local_sky))
                flat_box=flat[slices]
                dark_template=(dark[slices]-bias[slices])/flat_box
                nominal_flux=measure_patch(cal_box)
                flux_dark_plus=measure_patch(cal_box+dark_template)
                flux_dark_minus=measure_patch(cal_box-dark_template)
                flux_flat_off=measure_patch(cal_box*flat_box)
                rows.append(dict(path=name,source=star.source,x=star.x,y=star.y,radius_px=star.radius,
                                 centroid_x=cx,centroid_y=cy,centroid_shift_px=np.hypot(cx-star.x,cy-star.y),
                                 raw_peak_adu=int(raw_box[sm].max()),raw_sat_count=int((raw_box[sm]>=65000).sum()),
                                 nominal_patch_flux=nominal_flux,flux_dark_plus=flux_dark_plus,
                                 flux_dark_minus=flux_dark_minus,flux_flat_off=flux_flat_off,
                                 raw_sky_adu=raw_sky,cal_sky_adu=cal_sky,cal_sky_robust_adu=scatter(cal_box[bg]),
                                 masked_aperture=int(np.count_nonzero(~np.isfinite(cal_box[sm]))),
                                 nearest_neighbor_px=float(np.hypot(*neighbor)),neighbor_core_peak_raw_adu=neighbor_raw_peak,
                                 nearest_neighbor_minus_aperture_px=float(np.hypot(*neighbor)-star.radius)))
    tab=pd.DataFrame(rows)
    tab.to_csv(OUT/'stellar_cutout_diagnostics.csv',index=False)
    targ=tab[tab.source==target]
    return tab,dict(raw_peak_adu=int(tab.raw_peak_adu.max()),target_peak_adu=int(targ.raw_peak_adu.max()),
                    saturated_aperture_pixels=int(tab.raw_sat_count.sum()),masked_aperture_pixels=int(tab.masked_aperture.sum()),
                    target_centroid_offset_max_px=float(targ.centroid_shift_px.max()),
                    target_centroid_offset_median_px=float(targ.centroid_shift_px.median()),
                    all_centroid_offset_max_px=float(tab.centroid_shift_px.max()),
                    aperture_edge_to_target_neighbor_min_px=float(targ.nearest_neighbor_minus_aperture_px.min()),
                    target_local_sky_adu=[float(targ.cal_sky_adu.min()),float(targ.cal_sky_adu.max())],
                    target_detector_x=[float(targ.x.min()),float(targ.x.max())],
                    target_detector_y=[float(targ.y.min()),float(targ.y.max())])

def choose_references(mags, train, target):
    pool=mags.loc[:,mags.notna().mean()>=.95].drop(columns=target)
    adjusted=pool-pool.loc[train].median()
    ranks=pd.Series({s:scatter((adjusted[s]-adjusted.drop(columns=s).median(axis=1)).loc[train])
                     for s in adjusted}).sort_values()
    top=ranks.index[:10]
    check=int((mags.loc[train,top].median()-mags.loc[train,target].median()).abs().idxmin())
    comp=[int(s) for s in ranks.index if s!=check][:7]
    return comp,check,float(ranks.loc[comp].median())

def photometry(light, frame, phot, config, cut):
    train=light.index[::2]
    held=light.index[1::2]
    target, comps, check = config['target'],config['comparison_stars'],config['checks']
    rows=[]
    all_mags={}
    for fact,sub in phot.groupby('factor'):
        m=sub.assign(mag=-2.5*np.log10(sub.flux.where((sub.flux>0)&(sub.flux_error>0))))
        m=m.pivot(index='path',columns='source',values='mag').reindex(light.index)
        all_mags[fact]=m-m.loc[train].median()
        comp, control, score = choose_references(m,train,target)
        rows.append(dict(factor=fact,score=score,comps=str(comp),check=control))
    ranking=pd.DataFrame(rows)
    ranking.to_csv(OUT/'comparison_selection_replayed.csv',index=False)
    primary=ranking.loc[ranking.score.idxmin()]
    m=all_mags[float(primary.factor)]
    rebuilt=m[target]-m[comps].mean(axis=1)
    loo=pd.DataFrame({'target_full':rebuilt},index=light.index)
    for s in comps:
        loo[f'omit_{s}']=m[target]-m[[c for c in comps if s!=c]].mean(axis=1)
    for fact, mags in sorted(all_mags.items()):
        loo[f'radius_{fact:g}_fwhm']=mags[target]-mags[comps].mean(axis=1)
    loo.to_csv(OUT/'leave_one_out_light_curves.csv')
    e=phot[phot.factor==primary.factor].pivot(index='path',columns='source',values='flux_error').reindex(light.index)
    flux=phot[phot.factor==primary.factor].pivot(index='path',columns='source',values='flux').reindex(light.index)
    magerr=2.5/np.log(10)*e/flux
    error=np.hypot(magerr[target],np.sqrt((magerr[comps]**2).sum(axis=1))/len(comps))
    corr_input=frame[['airmass','fwhm','sky_adu','sky_rms_adu','dx','dy','registration_rms']].join(
        cut[cut.source==target].set_index('path')[['x','y','centroid_shift_px','cal_sky_adu','cal_sky_robust_adu']])
    corr_input['elapsed_min']=light.minutes
    corr_input['ccd_temperature_present']=frame.temperature.notna().astype(int)
    corr_input['target_mag']=light.target_mag
    corr_input['check_mag']=light.check_mag
    ph=2*np.pi*light.minutes.to_numpy()/85.51
    design=np.column_stack([np.ones(len(ph)),np.sin(ph),np.cos(ph),np.sin(2*ph),np.cos(2*ph)])
    weighted=design/error.to_numpy()[:,None]
    coef=np.linalg.lstsq(weighted,light.target_mag/error,rcond=None)[0]
    corr_input['target_residual_two_harmonics']=light.target_mag-design@coef
    corr_input.to_csv(OUT/'systematics_inputs.csv')
    results=[]
    for resp in ('target_mag','check_mag','target_residual_two_harmonics'):
        for param in corr_input.columns[:-3]:
            rho,p=spearmanr(corr_input[resp],corr_input[param],nan_policy='omit')
            results.append(dict(response=resp,predictor=param,rho=rho,p_uncorrected=p))
    pd.DataFrame(results).to_csv(OUT/'systematics_rank_correlations.csv',index=False)
    sens=pd.DataFrame(index=light.index)
    for option in ('nominal_patch_flux','flux_dark_plus','flux_dark_minus','flux_flat_off'):
        f=cut.pivot(index='path',columns='source',values=option).loc[light.index]
        mag=-2.5*np.log10(f)
        differential=mag[target]-mag[comps].mean(axis=1)
        sens[option]=differential-differential.loc[train].median()
    sens['nominal_aperture_delta']=sens.nominal_patch_flux-rebuilt
    for option in ('flux_dark_plus','flux_dark_minus','flux_flat_off'):
        sens[option+'_delta']=sens[option]-sens.nominal_patch_flux
    sens.to_csv(OUT/'calibration_stress_curves.csv')
    ira=pd.read_csv(PHOTOMETRY/'iraf_light_curve_check.csv').set_index('path').loc[light.index]
    return loo,dict(aperture_fwhm=float(primary.factor), comparison_stars=comps, check_star=check,
                    selection_exact=bool(primary.comps==str(comps) and primary.check==check),
                    rebuilt_target_max_delta_mag=float(np.max(np.abs(rebuilt-light.target_mag))),
                    rebuilt_error_max_delta_mag=float(np.max(np.abs(error-light.target_error))),
                    peak_to_peak_mag=float(np.ptp(light.target_mag)),median_target_error_mag=float(np.median(error)),
                    ira_rms_mag=float(np.sqrt(np.mean(ira.iraf_minus_photutils_centered_mag**2))),
                    check_holdout_scatter_mag=scatter(light.loc[held,'check_mag']),
                    comp_holdout_scatter_mag={s:scatter(light.loc[held,f'comp_{s}']) for s in comps},
                    max_omit_deviation_mag=float(np.abs(loo.filter(like='omit_').sub(rebuilt,axis=0)).max().max()),
                    calibration_stress_peak_to_peak_mag={option:float(np.ptp(sens[option+'_delta']))
                        for option in ('flux_dark_plus','flux_dark_minus','flux_flat_off')},
                    aperture_radius_range_px=[float(cut.radius_px.min()),float(cut.radius_px.max())])

def calibration(headers):
    manifest=pd.read_csv(IMAGING/'calibration_manifest.csv')
    reference=next(iter(headers.values()))
    result=[]
    for row in manifest[manifest.used].itertuples():
        h=fits.getheader(row.path)
        result.append(dict(path=row.path, group=row.group, type=h['IMAGETYP'], exptime_s=h['EXPTIME'],
                           filter=h.get('FILTER'), ccd_temp=h.get('CCD-TEMP'), setpoint=h.get('SET-TEMP'),
                           same_geometry_and_gain=all(h.get(k)==reference.get(k) for k in KEYS)))
    tab=pd.DataFrame(result)
    tab.to_csv(OUT/'calibration_header_audit.csv',index=False)
    flat=fits.getdata(IMAGING/'master_flat.fits',memmap=True)
    dark=fits.getdata(IMAGING/'master_dark90_raw.fits',memmap=True)
    bias=fits.getdata(IMAGING/'master_bias.fits',memmap=True)
    ratio=np.nanmedian((dark-bias)[::4,::4])
    # A deliberately gross 100% error in the median dark level, uniform over each annulus, cancels in local sky subtraction.
    return dict(counts={str(k):int(v) for k,v in tab.groupby('group').size().items()},
                geometry_and_gain_all_match=bool(tab.same_geometry_and_gain.all()),
                science_geometry_and_gain_all_match=all(all(h.get(k)==reference.get(k) for k in KEYS) for h in headers.values()),
                calibration_ccd_temp_C=sorted(tab.ccd_temp.unique()), flat_median=float(np.nanmedian(flat[::4,::4])),
                dark90_minus_bias_median_adu=float(ratio))

def figures(raw, light, frames, sources, config, astro):
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    ref_name=json.loads((IMAGING/'summary.json').read_text())['reference']
    cal=fits.getdata(IMAGING/'calibrated'/ref_name,memmap=True)
    raw_data=fits.getdata(raw[ref_name],memmap=False)
    fig, axs=plt.subplots(1,2,figsize=(10,4.6),layout='constrained')
    for ax,img,title in zip(axs,[raw_data,cal],['Raw','Dark- and flat-corrected']):
        vmin,vmax=np.nanpercentile(img[::3,::3],[10,99.5])
        im=ax.imshow(img,origin='lower',cmap='gray',vmin=vmin,vmax=vmax,rasterized=True)
        ax.set(title=title,xlabel='Detector x (pixels)',ylabel='Detector y (pixels)')
        fig.colorbar(im,ax=ax,shrink=.76,label='ADU')
    save(fig,'night1_raw_calibrated')
    fig,ax=plt.subplots(figsize=(7.4,6.8),layout='constrained')
    ax.imshow(cal,origin='lower',cmap='gray',vmin=np.nanpercentile(cal[::3,::3],15),
              vmax=np.nanpercentile(cal[::3,::3],99.5),rasterized=True)
    for ids,label,color in [([config['target']],'RAT J000147','#f6bc56'),([config['checks']],'Check star','#66ddeb'),
                            (config['comparison_stars'],'Comparison stars','#d8f284')]:
        selected=sources.loc[ids]
        ax.scatter(selected.x,selected.y,s=140,facecolors='none',edgecolors=color,label=label)
        for i,row in selected.iterrows():
            offset, align = ((-9,-8),'right') if i in (34,41,97) else ((8,8),'left')
            ax.annotate(str(i),(row.x,row.y),xytext=offset,textcoords='offset points',
                        color=color,weight='bold',ha=align)
    ax.set(xlabel='Detector x (pixels)',ylabel='Detector y (pixels)',title='RAT J000147 field in Sloan r′')
    ax.legend(loc='upper right',labelcolor='white',facecolor='#181d24')
    cx,cy=sources.loc[config['target'],['x','y']]
    found=ax.inset_axes([.025,.03,.25,.23])
    found.imshow(cal,origin='lower',cmap='gray',vmin=np.nanpercentile(cal[::3,::3],15),
                 vmax=np.nanpercentile(cal[::3,::3],99.8),rasterized=True)
    found.add_patch(Circle((cx,cy),config['aperture_fwhm_factor']*frames.loc[ref_name,'fwhm'],fill=False,color='#f6bc56'))
    found.set(xlim=(cx-24,cx+24),ylim=(cy-24,cy+24),xticks=[],yticks=[])
    found.text(.05,.94,'Target aperture',transform=found.transAxes,color='white',va='top',fontsize=8)
    save(fig,'night1_finding_chart')
    fig,axes=plt.subplots(2,1,figsize=(8,5.7),sharex=True,layout='constrained')
    ax=axes[0]
    ax.errorbar(light.minutes,light.check_mag,light.check_error,fmt='o',ms=2.5,color='#204b78')
    ax.set(ylabel='Check star Δmag',title=f"Check star {config['checks']}")
    ax.invert_yaxis()
    ax=axes[1]
    for s in config['comparison_stars']:
        ax.plot(light.minutes,light[f'comp_{s}'],'.',ms=3,label=str(s))
    ax.set(xlabel='Elapsed time (min, BJD TDB)',ylabel='Comparison Δmag',title='Comparison stars against remaining ensemble')
    ax.legend(ncol=4,fontsize=8)
    ax.invert_yaxis()
    save(fig,'night1_comparison_check')
    fig,axes=plt.subplots(3,1,figsize=(8,6),sharex=True,layout='constrained')
    for ax,(quantity,label) in zip(axes,[('fwhm','FWHM (pixels)'),('airmass','Airmass'),('sky_adu','Sky level (ADU)')]):
        ax.plot(light.minutes,frames.loc[light.index,quantity],'o',ms=3,color='#204b78')
        ax.set_ylabel(label)
    axes[-1].set_xlabel('Elapsed time (min, BJD TDB)')
    save(fig,'night1_fwhm_airmass_sky')

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--data',type=Path,default=Path('/mnt/E_202/lulin data'))
    args=parser.parse_args()
    (OUT/'figures').mkdir(exist_ok=True)
    light=pd.read_csv(PHOTOMETRY/'light_curve.csv').set_index('path')
    raw={p.name:p for p in (args.data/'Albert/LOT20261016/Huy_Bahareh_Lin').rglob('*.fits')}
    headers={name:fits.getheader(path) for name,path in sorted(raw.items())}
    if set(headers)!=set(light.index):
        raise ValueError('Raw Night 1 FITS and light curve manifest mismatch')
    header=timing(headers,light)
    sources, astro=astrometry()
    frame=pd.read_csv(PHOTOMETRY/'registration_qc.csv').set_index('path').loc[light.index]
    config=json.loads((PHOTOMETRY/'summary.json').read_text())
    measure=pd.read_csv(PHOTOMETRY/'aperture_measurements.csv')
    stars=[config['target'],config['checks'],*config['comparison_stars']]
    ap=measure[(measure.factor==config['aperture_fwhm_factor']) & measure.source.isin(stars)]
    cut_table,cut_stats=cutouts(raw,ap,frame,sources,config['target'])
    loo,phot=photometry(light,frame,measure,config,cut_table)
    cal=calibration(headers)
    figures(raw,light,frame,sources,config,astro)
    summary=dict(timing=header, astrometry=astro, cutouts=cut_stats, photometry=phot, calibration=cal)
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    if not (header['chronological'] and header['max_bjd_csv_abs_s']<.001 and phot['selection_exact']
            and phot['rebuilt_target_max_delta_mag']<1e-8 and cut_stats['saturated_aperture_pixels']==0):
        raise RuntimeError('One or more timing, comparison or saturation audit checks failed. Inspect summary.')
    print(json.dumps(summary,indent=2))

if __name__=='__main__':
    main()
