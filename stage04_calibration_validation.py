#!/usr/bin/env python3
"""Stage 04: spatially matched arc/sky zero point and leave-one-star-out response QC.
Read-only inputs; results and ZIP remain in the requested work directory.
"""
import argparse,csv,json,hashlib,shutil,warnings
from pathlib import Path
from collections import defaultdict
import numpy as np
from astropy.io import fits
from astropy.stats import sigma_clip
from scipy.optimize import curve_fit
from scipy.interpolate import UnivariateSpline
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--root",required=True,type=Path)
p.add_argument("--out",required=True,type=Path)
a=p.parse_args();root=a.root.resolve();out=a.out.resolve()
if not root.is_dir() or out==root or root in out.parents: raise SystemExit("Invalid paths")
out.mkdir(parents=True,exist_ok=False);plots=out/"plots";plots.mkdir()
warnings.filterwarnings("ignore",message="All-NaN slice encountered")
def unique(paths):
    paths=list(paths)
    if len(paths)!=1: raise RuntimeError(str(paths))
    return paths[0]
def table(name,rows):
    fields=list(dict.fromkeys(k for r in rows for k in r)) or ["status"]
    with (out/name).open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
def gauss(x,A,c,s,b,m):return A*np.exp(-.5*((x-c)/s)**2)+b+m*x
def peak(w,y,center,window,smin,smax,threshold=5):
    w=np.asarray(w,float);y=np.asarray(y,float)
    ok=np.isfinite(w)&np.isfinite(y)&(abs(w-center)<=window)
    x=w[ok]-center;v=y[ok]
    if len(x)<10:return {"status":"too_few"},None
    interior=abs(x)<window*.7
    guess=x[np.argmax(np.where(interior,np.convolve(v,np.ones(3)/3,"same"),-np.inf))]
    try:
        q,cov=curve_fit(gauss,x,v,p0=[max(np.max(v)-np.median(v),1e-9),guess,min(3.,smax*.8),np.median(v),0],
            bounds=([0,-window*.8,smin,-np.inf,-np.inf],[np.inf,window*.8,smax,np.inf,np.inf]),maxfev=5000)
        err=np.sqrt(np.maximum(np.diag(cov),0));sn=q[0]/max(err[0],1e-30)
        accept=bool(np.isfinite(sn) and sn>=threshold and smin*1.03<q[2]<smax*.97 and abs(q[1])<window*.7 and err[1]<2)
        return {"status":"accepted" if accept else "weak_or_boundary","center":float(center+q[1]),"offset":float(q[1]),"center_error":float(err[1]),"sigma":float(q[2]),"amplitude_snr":float(sn)},(x+center,v,gauss(x,*q))
    except Exception as e:return {"status":"fit_failed","detail":str(e)},None
def strip(im,dq,y,offsets,mean=False):
    x=np.arange(len(y));iy=y[None,:]+np.asarray(offsets)[:,None]
    if iy.min()<0 or iy.max()>=im.shape[0]:raise ValueError("strip outside detector")
    vals=im[iy,x].astype(float);vals[dq[iy,x]!=0]=np.nan
    if mean:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return np.ma.filled(sigma_clip(vals,sigma=3,maxiters=4,axis=0,masked=True).mean(axis=0),np.nan)
    return np.nanmedian(vals,axis=0)
cal=unique(root.glob("Calibrated_spectra_Lulin/**/calibration"))
one=unique(root.glob("Calibrated_spectra_Lulin/**/calibrated_1D"))
two=unique(root.glob("Calibrated_spectra_Lulin/**/calibrated_2D"))
sols=json.loads((cal/"wavelength_solutions.json").read_text())
with (cal/"arc_identifications.csv").open() as f:lines=list(csv.DictReader(f))
with fits.open(unique(two.glob("*30_calibration_600-*_corrected.fits")),memmap=False) as h:
    arc=h[0].data.copy();arcdq=h["DQ"].data.copy()
arcrows=[];skyrows=[];siderows=[];exprows=[];errors=[]
for star in ["G191-B2B","YZ-CMi"]:
  for f in sorted(one.glob("*"+star+"*_spectrum.fits")):
    name=f.name.removesuffix("_spectrum.fits")+".fit"
    print("Spatial arc/sky",name,flush=True)
    try:
      with fits.open(f,memmap=False) as h:t=h["SPECTRUM"].data.copy()
      with fits.open(two/(f.name.removesuffix("_spectrum.fits")+"_corrected.fits"),memmap=False) as h:
        im=h[0].data.copy();dq=h["DQ"].data.copy();exp=float(h[0].header["EXPTIME"])
      x=np.arange(len(t)); y=np.rint(t["TRACE_Y"]).astype(int)
      sol=sols[name];old=float(sol["sky_shift_subtracted_A"]);wsrc=np.polyval(sol["coefficients_descending"],x)
      refs=[(float(r["reference_air_A"]),r["role"]) for r in lines if r["raw"]==name]
      if len(refs)<20:raise RuntimeError("Too few arc references")
      fig,axes=plt.subplots(3,2,figsize=(12,8));sides=[]
      for j,side in enumerate([-1,1]):
        for label,lo,hi in [("full",80,120),("near",80,99),("far",100,120)]:
          offsets=side*np.arange(lo,hi+1)
          arc1=strip(arc,arcdq,y,offsets)
          sky=strip(im,dq,y,offsets,mean=True)
          matches=[]
          for ref,role in refs:
            pred=float(np.interp(ref,wsrc,x))
            fit,_=peak(x,arc1,pred,14,.8,7,threshold=5)
            rec={"raw":name,"target":star,"exp_s":exp,"side":side,"window":label,"ref_A":ref,"role":role,**fit}
            arcrows.append(rec)
            if fit["status"]=="accepted":matches.append((fit["center"],ref,role,rec))
          px=np.array([m[0] for m in matches]);lam=np.array([m[1] for m in matches]);roles=np.array([m[2] for m in matches])
          good=roles=="fit";hold=roles=="holdout"
          if good.sum()<14 or hold.sum()<3:
            siderows.append({"raw":name,"target":star,"exp_s":exp,"side":side,"window":label,"status":"insufficient_arc"})
            continue
          for _ in range(3):
            coef=np.polyfit(px[good],lam[good],2);res=np.polyval(coef,px)-lam
            new=good&(abs(res)<.9)
            if new.sum()<14 or np.array_equal(new,good):break
            good=new
          coef=np.polyfit(px[good],lam[good],2);res=np.polyval(coef,px)-lam
          rms=float(np.sqrt(np.mean(res[good]**2)));holdrms=float(np.sqrt(np.mean(res[hold]**2)))
          for m,r in zip(matches,res):m[3]["residual_A"]=float(r)
          valid=bool(rms<.6 and holdrms<.9 and np.all(np.diff(np.polyval(coef,x))>0))
          sr={"raw":name,"target":star,"exp_s":exp,"side":side,"window":label,"status":"ok" if valid else "bad_arc",
              "n_fit":int(good.sum()),"n_holdout":int(hold.sum()),"rms_A":rms,"holdout_rms_A":holdrms,
              "source_minus_side_at5577_A":float(5577.338-np.interp(5577.338,wsrc,np.polyval(coef,x)))}
          siderows.append(sr)
          if not valid:continue
          w=np.polyval(coef,x)-old
          for k,ref in enumerate([5577.338,6300.304,6363.776]):
            fit,curve=peak(w,sky,ref,18,.9,8,threshold=5)
            rec={"raw":name,"target":star,"exp_s":exp,"side":side,"window":label,"ref_A":ref,"delivered_shift_A":old,**fit}
            if "offset" in fit:rec["inferred_shift_A"]=old+fit["offset"]
            skyrows.append(rec)
            if label=="full" and ref==5577.338 and fit["status"]=="accepted":sides.append(rec)
            ax=axes[k,j];sel=abs(w-ref)<22;ax.plot(w[sel],sky[sel],lw=.7,label=label)
            if curve is not None and label=="full":ax.plot(curve[0],curve[2],color="k",lw=1)
            ax.axvline(ref,color="gray",ls=":",lw=.7);ax.set_title(f"{ref:.1f} A, side {side}");ax.legend(fontsize=7)
      fig.suptitle(name+" | spatially matched arc, delivered zero point")
      fig.tight_layout();fig.savefig(plots/(f.stem+"_matched_sky.png"),dpi=120);plt.close(fig)
      ss=[r["offset"] for r in sides];agree=len(ss)==2 and abs(ss[0]-ss[1])<3
      exprows.append({"raw":name,"target":star,"exp_s":exp,"delivered_shift_A":old,"accepted_full_sides":len(ss),
          "two_sides_agree":agree,"mean_residual_A":float(np.mean(ss)) if ss else None,
          "side_difference_A":abs(ss[0]-ss[1]) if len(ss)==2 else None,
          "candidate_shift_A":old+float(np.mean(ss)) if agree else None,
          "decision":"candidate_only" if agree else "not_independently_validated"})
    except Exception as e:errors.append({"section":"sky","raw":name,"error":repr(e)});print("ERROR",repr(e),flush=True)
table("spatial_arc_lines.csv",arcrows);table("spatial_arc_summary.csv",siderows);table("matched_sky_lines.csv",skyrows);table("exposure_zero_points.csv",exprows)
# Independent cross-star response: train on GD71 alone, predict G191, and vice versa.
# This is a relative shape test, not absolute calibration; use original delivered wavelengths.
def air_to_vac(w):
    s=1e4/w
    return w*(1+8.34254e-5+.02406147/(130-s*s)+.00015998/(38.9-s*s))
models={"GD71":"gd71_mod_012.fits","G191-B2B":"g191b2b_mod_012.fits"}
refmanifest=json.loads((cal/"reference_sources.json").read_text())
hashes=[]
for r in refmanifest:
    file=cal/r["file"];actual=hashlib.sha256(file.read_bytes()).hexdigest()
    hashes.append({"file":file.name,"matches_group_hash":actual==r["sha256"],"sha256":actual})
table("model_hashes.csv",hashes)
excluded=[(4780,4940),(6480,6650),(6850,6970),(7160,7380),(7500,7750)]
grid=np.arange(4560.,7841.)
fits_by_star=defaultdict(list);specs=[];bands=[];cross=[];metrics=[]
for star,modelname in models.items():
    with fits.open(cal/modelname,memmap=False) as h:
        mw=np.asarray(h[1].data["WAVELENGTH"],float);mf=np.asarray(h[1].data["FLUX"],float)
    for f in sorted(one.glob("*"+star+"*_spectrum.fits")):
      try:
        with fits.open(f,memmap=False) as h:t=h["SPECTRUM"].data.copy()
        w=np.asarray(t["WAVELENGTH"],float);rate=np.asarray(t["RATE"],float);err=np.asarray(t["RATE_ERROR"],float)
        ref=np.interp(air_to_vac(w),mw,mf,left=np.nan,right=np.nan)
        ratio=rate/np.gradient(w)/ref
        good=(t["DQ"]==0)&np.isfinite(ratio)&np.isfinite(err)&(err>0)
        bx=[];by=[]
        for c in np.arange(4560,7880,80):
            if any(lo-40<c<hi+40 for lo,hi in excluded):continue
            ok=good&(abs(w-c)<40)
            if ok.sum()<20:continue
            med=np.median(ratio[ok])
            if med<=0:continue
            sn=np.median(rate[ok])/(np.sqrt(np.pi/2*np.sum(err[ok]**2))/ok.sum())
            if sn<5:continue
            bx.append(c);by.append(np.log(med));bands.append({"file":f.name,"star":star,"center_A":c,"log_response":np.log(med),"n":int(ok.sum()),"band_snr":sn})
        bx=np.asarray(bx,float);by=np.asarray(by,float)
        if len(bx)<15:raise RuntimeError("Insufficient continuum bins")
        fit=UnivariateSpline(bx,by,k=3,s=len(bx)*.05**2,ext=3)
        curve=np.exp(fit(grid)-fit(5500));curve[(grid<bx.min())|(grid>bx.max())]=np.nan
        fits_by_star[star].append(curve)
        specs.append((star,f.name,w,rate,ref,good,bx,by))
      except Exception as e:errors.append({"section":"response","file":f.name,"error":repr(e)})
curves={}
fig,ax=plt.subplots(figsize=(10,4))
for star,arr in fits_by_star.items():
    arr=np.asarray(arr);support=np.sum(np.isfinite(arr),axis=0)
    curve=np.nanmedian(arr,axis=0);curve[support<2]=np.nan;curves[star]=curve
    for v in arr:ax.plot(grid,v,lw=.6,alpha=.4)
    ax.plot(grid,curve,lw=2,label=star+" only")
ax.set(xlabel="Air wavelength (A)",ylabel="Response normalized at 5500 A");ax.legend();fig.tight_layout();fig.savefig(plots/"cross_star_response.png",dpi=150);plt.close(fig)
for star,name,w,rate,ref,good,bx,by in specs:
    train="GD71" if star=="G191-B2B" else "G191-B2B"
    if train not in curves:continue
    response=np.interp(w,grid,curves[train],left=np.nan,right=np.nan)
    flux=rate/np.gradient(w)/response
    mask=good&np.isfinite(flux)&np.isfinite(ref)&(ref>0)
    bresp=np.interp(bx,grid,curves[train],left=np.nan,right=np.nan)
    observed_ratio=np.exp(by)/bresp
    norm=np.nanmedian(observed_ratio)
    residual=observed_ratio/norm-1
    ok=np.isfinite(residual)
    if not ok.any() or not np.isfinite(norm) or norm<=0:continue
    for c,r in zip(bx,residual):
        cross.append({"file":name,"test_star":star,"training_star":train,"center_A":c,"fractional_residual":r})
    metrics.append({"file":name,"test_star":star,"training_star":train,"n_bands":int(ok.sum()),
                    "median_abs_shape_error":float(np.median(abs(residual[ok]))),
                    "p90_abs_shape_error":float(np.percentile(abs(residual[ok]),90)),
                    "scale_ADU_per_reference_flux":float(norm)})
    fig,ax=plt.subplots(2,1,figsize=(11,6))
    obs=np.where(mask,flux/norm,np.nan);scale=np.nanmedian(ref[(w>5450)&(w<5550)])
    ax[0].plot(w,obs/scale,lw=.65,label="Observed, response from "+train)
    ax[0].plot(w,ref/scale,lw=.8,alpha=.8,label="CALSPEC reference (unconvolved)")
    ax[0].set(xlim=(4560,7840),ylabel="Normalized flux");ax[0].legend(fontsize=8)
    ax[1].scatter(bx,100*residual,s=12);ax[1].axhline(0,color="k",lw=.7);ax[1].set(xlabel="Air wavelength (A)",ylabel="Band residual (%)",xlim=(4560,7840))
    fig.suptitle(name);fig.tight_layout();fig.savefig(plots/(Path(name).stem+"_cross_response.png"),dpi=130);plt.close(fig)
table("response_bands.csv",bands);table("cross_star_residuals.csv",cross);table("cross_star_metrics.csv",metrics);table("errors.csv",errors)
summary={"zero_point_exposures":len(exprows),"two_sides_agree":sum(r["two_sides_agree"] for r in exprows),
         "cross_star_exposures":len(metrics),"errors":errors,
         "limitations":"Same lamp and sky observations as original, independent fitting only. Weak sky lines or missing sides do not confirm zero point. No wavelength correction applied. Cross-star response checks relative continuum shape with original wavelengths and a fitted normalization; model not convolved, masked broad bands, not absolute flux validation. GD71 is a calibration control only."}
(out/"summary.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
archive=shutil.make_archive(str(out),"zip",root_dir=out)
print(json.dumps(summary,indent=2),flush=True);print("REVIEW ZIP:",archive,flush=True)
