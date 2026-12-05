#!/usr/bin/env python3
"""Stage 05: reproducible science measurements for G191-B2B and YZ CMi."""
import argparse,csv,json,shutil,warnings
from pathlib import Path
import numpy as np
from scipy.interpolate import UnivariateSpline
from scipy.ndimage import gaussian_filter1d
from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--root",type=Path,required=True)
p.add_argument("--stage04",type=Path,required=True)
p.add_argument("--out",type=Path,required=True)
a=p.parse_args();root=a.root.resolve();out=a.out.resolve()
if not root.is_dir() or out==root or root in out.parents:raise SystemExit("Invalid paths")
out.mkdir(parents=True,exist_ok=False);plots=out/"plots";plots.mkdir()
rng=np.random.default_rng(20261205)
warnings.filterwarnings("ignore",message="All-NaN slice encountered")
def unique(paths):
    paths=list(paths)
    if len(paths)!=1:raise RuntimeError(str(paths))
    return paths[0]
def table(name,rows):
    fields=list(dict.fromkeys(k for r in rows for k in r)) or ["status"]
    with (out/name).open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
def readcsv(path):
    with path.open(newline="",encoding="utf-8") as f:return list(csv.DictReader(f))
def edges(w):
    return np.r_[w[0]-(w[1]-w[0])/2,(w[:-1]+w[1:])/2,w[-1]+(w[-1]-w[-2])/2]
def design(x,center):
    return np.column_stack([np.ones(len(x)),(x-center)/50.])
def ew(w,f,e,good,center,half,inner,outer,nsim=1000,shift=0):
    # Positive pEW denotes net emission above a local pseudo-continuum.
    # Pixel integration uses fractional boundary widths; no filling of gaps.
    center+=shift
    x=w-center
    cont=good&(abs(x)>=inner)&(abs(x)<=outer)
    if np.sum(cont&(x<0))<6 or np.sum(cont&(x>0))<6:return {"status":"insufficient_continuum"},None
    A=design(w,center)
    keep=cont.copy()
    for _ in range(4):
        if np.sum(keep&(x<0))<6 or np.sum(keep&(x>0))<6:return {"status":"continuum_clip_failure"},None
        Aw=A[keep]/e[keep,None]
        inv=np.linalg.pinv(Aw)
        coef=inv@(f[keep]/e[keep])
        residual=f-A@coef
        mad=1.4826*np.median(abs(residual[keep]-np.median(residual[keep])))
        new=keep&(abs(residual)<4*np.sqrt(e**2+mad**2))
        if np.array_equal(new,keep):break
        keep=new
    if np.sum(keep&(x<0))<6 or np.sum(keep&(x>0))<6:return {"status":"continuum_clip_failure"},None
    inv=np.linalg.pinv(A[keep]/e[keep,None]);coef=inv@(f[keep]/e[keep])
    c=A@coef
    ed=edges(w);width=np.maximum(0,np.minimum(ed[1:],center+half)-np.maximum(ed[:-1],center-half))
    use=good&(width>0);coverage=float(np.sum(width[use])/(2*half))
    if coverage<.9 or not np.all(c[use]>0):return {"status":"low_coverage_or_nonpositive_continuum","coverage":coverage},None
    v=float(np.sum((f[use]/c[use]-1)*width[use]))
    # Propagate both line-pixel noise and fitted continuum noise.
    # Errors assume independent pixels and fixed clipping mask; no response covariance.
    draws=f[keep]+rng.normal(size=(nsim,keep.sum()))*e[keep]
    co=(draws/e[keep])@inv.T
    cc=co@A[use].T
    ff=f[use]+rng.normal(size=(nsim,use.sum()))*e[use]
    ok=np.all(cc>0,axis=1)
    sim=np.sum((ff[ok]/cc[ok]-1)*width[use],axis=1)
    if len(sim)<.9*nsim:return {"status":"unstable_continuum","coverage":coverage},None
    q=np.percentile(sim,[16,50,84])
    return {"status":"ok","pEW_A":v,"stat_sigma_A":float((q[2]-q[0])/2),"mc_p16_A":float(q[0]),"mc_p84_A":float(q[2]),
            "coverage":coverage,"n_continuum":int(keep.sum()),"continuum_at_center":float(coef[0]),
            "continuum_residual_mad":float(1.4826*np.median(abs((f-c)[keep]-np.median((f-c)[keep]))))},(c,keep,use)
def air_to_vac(w):
    s=1e4/w
    return w*(1+8.34254e-5+.02406147/(130-s*s)+.00015998/(38.9-s*s))
cal=unique(root.glob("Calibrated_spectra_Lulin/**/calibration"))
one=unique(root.glob("Calibrated_spectra_Lulin/**/calibrated_1D"))
two=unique(root.glob("Calibrated_spectra_Lulin/**/calibrated_2D"))
bands=readcsv(a.stage04/"response_bands.csv")
# Reconstruct the stage04 GD71-only response, requiring support by >=2 exposures.
grid=np.arange(4560.,7841.)
curves=[]
for name in sorted({r["file"] for r in bands if r["star"]=="GD71"}):
    rr=sorted([r for r in bands if r["file"]==name],key=lambda x:float(x["center_A"]))
    bx=np.array([float(r["center_A"]) for r in rr]);by=np.array([float(r["log_response"]) for r in rr])
    if len(bx)<15:continue
    fit=UnivariateSpline(bx,by,k=3,s=len(bx)*.05**2,ext=3)
    v=np.exp(fit(grid)-fit(5500));v[(grid<bx.min())|(grid>bx.max())]=np.nan;curves.append(v)
if len(curves)<2:raise RuntimeError("GD71 response unavailable")
curves=np.array(curves);resp=np.nanmedian(curves,axis=0);resp[np.sum(np.isfinite(curves),axis=0)<2]=np.nan
with fits.open(cal/"g191b2b_mod_012.fits",memmap=False) as h:
    mw=np.asarray(h[1].data["WAVELENGTH"],float);mf=np.asarray(h[1].data["FLUX"],float)
# Approximate instrumental broadening for visual comparison only.
# Sky widths in stage04 are a proxy, not a precise point-source LSF.
mg=np.arange(4450.,8001.,.2);m= np.interp(air_to_vac(mg),mw,mf)
ms=gaussian_filter1d(m,3.5/.2)
measure=[];obs=[];white=[];errors=[];yzcurves=[];gcurves=[]
for star in ["YZ-CMi","G191-B2B"]:
  for fpath in sorted(one.glob("*"+star+"*_spectrum.fits")):
    print("CHECK",fpath.name,flush=True)
    try:
      with fits.open(fpath,memmap=False) as h:
        t=h["SPECTRUM"].data.copy();hdr=h[0].header.copy()
      w=np.asarray(t["WAVELENGTH"],float)
      if not np.all(np.diff(w)>0):raise ValueError("Non-monotone wavelength")
      exp=float(hdr["EXPTIME"]);date=str(hdr.get("DATE-OBS",""))
      flag=np.asarray(t["DQ"],int);dw=np.gradient(w)
      rate=np.asarray(t["RATE"],float)/dw;err=np.asarray(t["RATE_ERROR"],float)/dw
      rel=np.asarray(t["REL_FLUX"],float);re=np.asarray(t["REL_ERROR"],float)
      gr=((flag&95)==0)&np.isfinite(rate)&np.isfinite(err)&(err>0)
      gf=(flag==0)&np.isfinite(rel)&np.isfinite(re)&(re>0)
      waveerr=float(np.nanmedian(t["WAVE_ERROR"]))
      meta={"file":fpath.name,"target":star,"exposure_s":exp,"date_obs":date,"reported_wave_error_A":waveerr}
      obs.append({**meta,"valid_relative_fraction":float(gf.mean()),"median_snr":float(np.median(rel[gf]/re[gf])) if gf.any() else None})
      if star=="YZ-CMi":
        fig,axes=plt.subplots(2,1,figsize=(10,7))
        for ax,(line,center) in zip(axes,[("Hbeta",4861.333),("Halpha",6562.8)]):
          # Main pEW: +/- 14 A line, 22--42 A local sidebands.
          configs=[("baseline",14,22,42),("narrow",11,19,36),("wide",18,26,50),
                   ("continuum_near",14,19,36),("continuum_far",14,28,50)]
          local=[]
          for mode,fl,er,mask in [("count_density",rate,err,gr),("relative_flux",rel,re,gf)]:
            for variant,half,inner,outer in configs:
              r,aux=ew(w,fl,er,mask,center,half,inner,outer)
              rec={**meta,"line":line,"reference_air_A":center,"mode":mode,"variant":variant,
                   "line_halfwidth_A":half,"continuum_inner_A":inner,"continuum_outer_A":outer,"center_shift_A":0,**r}
              local.append(rec)
              if mode=="count_density" and variant=="baseline" and aux is not None:
                c,keep,use=aux;sel=(abs(w-center)<55)&mask
                ax.plot(w[sel]-center,fl[sel]/c[sel],lw=.8,color="#1f4f76")
                ax.scatter(w[keep]-center,fl[keep]/c[keep],s=9,color="#777777",label="Continuum samples")
                ax.axvspan(-half,half,alpha=.13,color="#2a9d8f",label="Integration window")
                ax.axhline(1,color="gray",ls="--",lw=.7);ax.axvline(0,color="k",ls=":",lw=.7)
                ax.set(title=f"{line}: pEW = {r['pEW_A']:.2f} +/- {r['stat_sigma_A']:.2f} A (formal)",xlabel="Wavelength offset (A)",ylabel="Local normalized flux")
                ax.legend(fontsize=8)
            for sh in [-waveerr,waveerr]:
              r,_=ew(w,fl,er,mask,center,14,22,42,shift=sh)
              local.append({**meta,"line":line,"reference_air_A":center,"mode":mode,"variant":"wavelength_shift",
                  "line_halfwidth_A":14,"continuum_inner_A":22,"continuum_outer_A":42,"center_shift_A":sh,**r})
          measure.extend(local)
        fig.suptitle(f"YZ CMi | {exp:g} s | emission-positive pseudo-equivalent widths")
        fig.tight_layout();fig.savefig(plots/(fpath.stem+"_pEW.png"),dpi=150);plt.close(fig)
        norm=np.nanmedian(rel[gf&(w>=5400)&(w<=5600)])
        yzcurves.append((exp,w,np.where(gf,rel/norm,np.nan)))
      else:
        response=np.interp(w,grid,resp,left=np.nan,right=np.nan)
        model=np.interp(w,mg,ms,left=np.nan,right=np.nan)
        obsflux=rate/response
        valid=gr&np.isfinite(obsflux)&np.isfinite(model)&(model>0)
        # GD71-only continuum shape; arbitrary normalization fitted near 5500 A.
        nn=valid&(w>=5400)&(w<=5600)
        scale=np.median(obsflux[nn]/model[nn])
        modelscale=np.median(model[nn])
        if not np.isfinite(scale) or scale<=0:raise ValueError("Invalid normalization")
        gcurves.append((exp,w,np.where(valid,obsflux/scale/modelscale,np.nan),model/modelscale))
        fig,axes=plt.subplots(2,1,figsize=(10,6))
        for ax,(line,center) in zip(axes,[("Hbeta",4861.333),("Halpha",6562.8)]):
          # Broad absorption: report a fixed-window pseudo-EW, not a full Balmer EW.
          mask=valid&np.isfinite(err/response)&(err/response>0)
          r,aux=ew(w,obsflux,err/response,mask,center,35,55,85)
          row={**meta,"line":line,"line_halfwidth_A":35,"continuum_inner_A":55,"continuum_outer_A":85,**r}
          if aux is not None:
            c,keep,use=aux
            # Fit model continuum on the identical valid observed sideband pixels.
            cm=design(w,center)@np.linalg.lstsq(design(w[keep],center),model[keep],rcond=None)[0]
            ed=edges(w);wid=np.maximum(0,np.minimum(ed[1:],center+35)-np.maximum(ed[:-1],center-35))
            row["model_pEW_A"]=float(np.sum((model[use]/cm[use]-1)*wid[use])) if np.all(cm[use]>0) else None
            sel=(abs(w-center)<=95)&mask
            ax.plot(w[sel],obsflux[sel]/c[sel],lw=.8,label="Observed")
            ax.plot(w[sel],model[sel]/cm[sel],lw=1.1,label="CALSPEC, approx. broadened")
            ax.axvspan(center-35,center+35,alpha=.12,color="#2a9d8f")
            ax.axhline(1,color="gray",ls="--",lw=.7)
            ax.set(title=line+" local profile",xlabel="Air wavelength (A)",ylabel="Local normalized flux");ax.legend(fontsize=8)
          white.append(row)
        fig.suptitle(f"G191-B2B | {exp:g} s | GD71-only response")
        fig.tight_layout();fig.savefig(plots/(fpath.stem+"_balmer.png"),dpi=150);plt.close(fig)
    except Exception as exc:
      errors.append({"file":fpath.name,"error":repr(exc)});print("ERROR",repr(exc),flush=True)
table("observations.csv",obs);table("yzcmi_pew_all.csv",measure);table("g191_balmer_profiles.csv",white)
summary=[]
for r in measure:
    if r["mode"]!="count_density" or r["variant"]!="baseline":continue
    peers=[q for q in measure if q["file"]==r["file"] and q["line"]==r["line"] and q["status"]=="ok"]
    row=dict(r)
    if r["status"]=="ok":
        for name,sel in [("window_sensitivity_A",lambda q:q["mode"]=="count_density" and q["variant"] not in ("baseline","wavelength_shift")),
                         ("wavelength_sensitivity_A",lambda q:q["mode"]=="count_density" and q["variant"]=="wavelength_shift"),
                         ("relative_response_difference_A",lambda q:q["mode"]=="relative_flux" and q["variant"]=="baseline")]:
            vals=[abs(q["pEW_A"]-r["pEW_A"]) for q in peers if sel(q)]
            row[name]=max(vals) if vals else None
    summary.append(row)
table("yzcmi_pew_summary.csv",summary)
if yzcurves:
    fig,ax=plt.subplots(figsize=(11,4.5))
    for exp,w,v in sorted(yzcurves,key=lambda q:q[0]):
        ax.plot(w,v,lw=1 if exp==300 else .6,alpha=1 if exp==300 else .55,label=f"{exp:g} s")
    for lab,ref in [("H beta",4861.333),("H alpha",6562.8)]:ax.axvline(ref,color="gray",ls=":",lw=.8,label=lab)
    ax.set(xlim=(4560,7840),xlabel="Air wavelength (A)",ylabel="Relative flux / median (5400-5600 A)",title="YZ CMi: individual exposures, not coadded");ax.legend(ncol=2)
    fig.tight_layout();fig.savefig(plots/"YZ_CMi_overview.png",dpi=160);plt.close(fig)
if gcurves:
    fig,ax=plt.subplots(figsize=(11,4.5))
    for exp,w,v,m in sorted(gcurves,key=lambda q:q[0]):
        ax.plot(w,v,lw=1 if exp==300 else .6,alpha=1 if exp==300 else .5,label=f"{exp:g} s")
        if exp==300:ax.plot(w,m,color="black",lw=1.2,ls="--",label="CALSPEC (approx. broadened)")
    ax.set(xlim=(4560,7840),xlabel="Air wavelength (A)",ylabel="Normalized flux",title="G191-B2B: independent GD71 response");ax.legend()
    fig.tight_layout();fig.savefig(plots/"G191_B2B_overview.png",dpi=160);plt.close(fig)
table("errors.csv",errors)
result={"exposures":len(obs),"yz_baseline_rows":len(summary),"g191_profile_rows":len(white),"errors":errors,
        "limitations":"Positive pEW = emission; finite integration and pseudo-continuum, not total line EW. Formal MC assumes independent pixels and fixed clipping, excludes calibration covariance. Window, wavelength and response sensitivity separate, not statistical confidence intervals. No coadding, absolute flux, velocity, flare or temperature claim. White dwarf comparison approximate resolution and local normalization, not an atmosphere fit."}
(out/"summary.json").write_text(json.dumps(result,indent=2),encoding="utf-8")
archive=shutil.make_archive(str(out),"zip",root_dir=out)
print(json.dumps(result,indent=2),flush=True);print("REVIEW ZIP:",archive,flush=True)
