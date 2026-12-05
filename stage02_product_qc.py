#!/usr/bin/env python3
"""Stage 02: independent checks of delivered Lulin products; no input writes."""
import argparse, csv, json, shutil, warnings
from pathlib import Path
from collections import Counter
from datetime import datetime, timezone
import numpy as np
from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--root",type=Path,required=True)
p.add_argument("--out",type=Path,required=True)
a=p.parse_args()
root=a.root.resolve(); out=a.out.resolve()
if not root.is_dir() or root==out or root in out.parents:
    raise SystemExit("Invalid input/output paths")
out.mkdir(parents=True,exist_ok=False)
plots=out/"plots"; plots.mkdir()
warnings.filterwarnings("ignore",message="All-NaN slice encountered")
def unique(paths, label):
    paths=list(paths)
    if len(paths)!=1: raise RuntimeError(f"{label}: expected one, got {paths}")
    return paths[0]
def byname(paths):
    d={}
    for path in paths:
        if path.name in d: raise RuntimeError("Duplicate filename: "+path.name)
        d[path.name]=path
    return d
def table(name, rows):
    fields=list(dict.fromkeys(k for r in rows for k in r)) or ["status"]
    with (out/name).open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=fields); w.writeheader(); w.writerows(rows)
def jwrite(name, val):
    (out/name).write_text(json.dumps(val,indent=2,default=str),encoding="utf-8")
def diff(x,y,atol=1e-6,rtol=1e-5):
    x=np.asarray(x,dtype=float); y=np.asarray(y,dtype=float)
    if x.shape!=y.shape: return {"shape_match":False,"match":False}
    f=np.isfinite(x)&np.isfinite(y)
    return {"shape_match":True,"finite_mask_match":bool(np.array_equal(np.isfinite(x),np.isfinite(y))),
            "match":bool(np.allclose(x,y,atol=atol,rtol=rtol,equal_nan=True)),
            "n_finite":int(f.sum()),"max_abs_diff":float(np.max(np.abs(x[f]-y[f]))) if f.any() else None}
def check_hdus(h):
    return ";".join(f"{i}:{x.verify_checksum()}/{x.verify_datasum()}" for i,x in enumerate(h))
def target(name):
    for t in ["IC351-BOTTOM","IC351-TOP","IC351","NGC1275","YZ-CMi","GD71","G191-B2B","2026sqf"]:
        if t in name: return t
    return "ARC"
def range_(x):
    x=np.asarray(x); x=x[np.isfinite(x)]
    return [float(x.min()),float(x.max())] if len(x) else [None,None]
cal=unique(root.glob("Calibrated_spectra_Lulin/**/calibration"),"calibration")
one=unique(root.glob("Calibrated_spectra_Lulin/**/calibrated_1D"),"1D")
two=unique(root.glob("Calibrated_spectra_Lulin/**/calibrated_2D"),"2D")
raw=byname((root/"Albert/LOT20261017/HBL").rglob("*.fit"))
darks=byname((root/"Albert/LOT20261017/bias-dark").rglob("*.fit"))
sols=json.loads((cal/"wavelength_solutions.json").read_text())
# Full-array checksums for delivered products. 1=valid, 0=invalid, 2=missing.
checks=[]
for folder in [cal,one,two]:
    for f in sorted(folder.glob("*.fits")):
        try:
            with fits.open(f,memmap=False) as h:
                checks.append({"file":f.name,"checksums":check_hdus(h)})
        except Exception as e: checks.append({"file":f.name,"error":repr(e)})
table("checksums.csv",checks)
# Independent sampled reconstruction of the bias and normalized flat inputs.
ref=fits.getheader(next(x for x in raw.values() if "300_GD71" in x.name))
camera_keys=["NAXIS1","NAXIS2","XBINNING","YBINNING","DETECTOR","CAMERA","GAIN","EGAIN","OFFSET","READOUTM","XORGSUBF","YORGSUBF","SET-TEMP"]
def compat(h):
    return all(str(h.get(k,"")).strip()==str(ref.get(k,"")).strip() for k in camera_keys) and abs(float(h.get("CCD-TEMP",99))+15)<=.7
bias_files=[]; dark300=[]
for f in darks.values():
    h=fits.getheader(f)
    if not compat(h): continue
    kind=str(h.get("IMAGETYP","")).lower().strip()
    if kind=="bias": bias_files.append(f)
    if kind=="dark" and h.get("EXPTIME")==300: dark300.append(f)
if not bias_files or not dark300: raise RuntimeError("No compatible bias or 300s dark")
B=fits.getdata(cal/"master_bias.fits").astype(np.float32)
D=fits.getdata(cal/"dark300_minus_bias_diagnostic.fits").astype(np.float32)
bad=fits.getdata(cal/"bad_detector_mask.fits").astype(bool)
step=8
def median_sample(files):
    stack=np.array([fits.getdata(f)[::step,::step].astype(np.float32) for f in files])
    stack[stack>=65000]=np.nan
    return np.nanmedian(stack,axis=0)
bnew=median_sample(bias_files); dnew=median_sample(dark300)-bnew
ordinary=dnew[~bad[::step,::step]&np.isfinite(dnew)]
detector={"raw_HBL_count":len(raw),"raw_bias_dark_count":len(darks),"compatible_bias_n":len(bias_files),"compatible_300s_dark_n":len(dark300),
          "sample_step":step,"master_bias_comparison":diff(bnew,B[::step,::step]),"dark300_comparison":diff(dnew,D[::step,::step]),
          "sample_dark_mean_ADU":float(np.mean(ordinary)),"sample_dark_p99_ADU":float(np.percentile(ordinary,99)),"bad_fraction":float(bad.mean())}
jwrite("detector_check.json",detector)
with fits.open(cal/"normalized_flat.fits",memmap=False) as h:
    flat=h[0].data.copy(); fv=h["VARIANCE"].data.copy(); fm=h["MASK"].data.astype(bool); ylo=int(h[0].header["YLOW"]); yhi=int(h[0].header["YHIGH"])
fig,ax=plt.subplots(1,2,figsize=(11,4))
ax[0].hist(ordinary,bins=np.arange(-20,22),histtype="step");ax[0].set(xlabel="300 s dark minus bias (ADU)",ylabel="Sampled pixels")
ax[1].imshow(flat[ylo:yhi,::3],origin="lower",aspect="auto",vmin=.85,vmax=1.15,extent=[0,flat.shape[1],ylo,yhi]);ax[1].set(xlabel="Dispersion pixel",ylabel="Detector row",title="Delivered normalized flat")
fig.tight_layout();fig.savefig(plots/"detector_flat.png",dpi=120);plt.close(fig)
raw_qc=[]; spec_qc=[]; errors=[]; spectra={}
for f in sorted(two.glob("*_corrected.fits")):
    name=f.name.removesuffix("_corrected.fits")+".fit"
    print("CHECK",name,flush=True)
    try:
        rp=raw[name]
        r=fits.getdata(rp).astype(np.float32); rh=fits.getheader(rp)
        with fits.open(f,memmap=False) as h:
            im=h[0].data; var=h["VARIANCE"].data; dq=h["DQ"].data
            expected_dq=np.zeros(r.shape,np.uint8)
            expected_dq[fm]|=1; expected_dq[bad]|=2;expected_dq[r>=65000]|=4
            good=expected_dq==0
            recon=np.full(r.shape,np.nan,np.float32)
            np.divide(r-B,flat,out=recon,where=good)
            raw_qc.append({"raw":name,"target":target(name),"exptime_s":rh["EXPTIME"],"date_obs":rh.get("DATE-OBS"),"dq_match":bool(np.array_equal(expected_dq,dq)),
                           **diff(recon,im,atol=1e-4),"nonfinite_unflagged":int(np.sum((dq==0)&(~np.isfinite(im)|~np.isfinite(var)))),
                           "nonpositive_variance_unflagged":int(np.sum((dq==0)&(var<=0))),"saturated_slit":int(np.sum(r[ylo:yhi]>=65000))})
            del recon,expected_dq,good
            sf=one/(f.name.removesuffix("_corrected.fits")+"_spectrum.fits")
            if not sf.exists():
                if target(name)!="ARC": errors.append({"raw":name,"error":"missing 1D"})
                fig,ax=plt.subplots(figsize=(10,3))
                crop=im[ylo:yhi,::2]; ax.imshow(crop,origin="lower",aspect="auto",vmin=0,vmax=np.nanpercentile(crop,98),extent=[0,im.shape[1],ylo,yhi]);ax.set(title=name,xlabel="Pixel",ylabel="Row")
                fig.tight_layout();fig.savefig(plots/(f.stem+".png"),dpi=110);plt.close(fig)
                continue
            with fits.open(sf,memmap=False) as sh:
                t=sh["SPECTRUM"].data.copy(); header=sh[0].header.copy()
            cf=sf.with_suffix(".csv")
            c=np.genfromtxt(cf,delimiter=",",names=True,encoding="utf-8")
            mappings={"PIXEL":"pixel","WAVELENGTH":"wavelength_air_A","REL_FLUX":"relative_flux","REL_ERROR":"relative_error","RATE":"rate_ADU_s","RATE_ERROR":"rate_error_ADU_s","DQ":"dq"}
            cmp={k:diff(t[k],c[v],atol=1e-7,rtol=2e-6) for k,v in mappings.items()}
            extended=target(name).startswith("IC351")
            half=55 if extended else 18; near,far=(140,180) if extended else (80,120)
            x=np.arange(len(t)); trace=np.asarray(t["TRACE_Y"],float); y=np.rint(trace).astype(int)
            idx=y[None,:]+np.arange(-half,half+1)[:,None]
            # Stored trace is float32; integer rounding may differ at rare half-pixel boundaries.
            src=im[idx,x]; srcvar=var[idx,x]
            rate=(np.sum(src,axis=0)-(2*half+1)*t["SKY"])/rh["EXPTIME"]
            err=np.sqrt(np.sum(srcvar,axis=0)+(2*half+1)**2*t["SKY_ERROR"]**2)/rh["EXPTIME"]
            flag=np.asarray(t["DQ"],int)
            rate[(flag&15)!=0]=np.nan;err[(flag&15)!=0]=np.nan
            wave=np.asarray(t["WAVELENGTH"],float); rel=np.asarray(t["REL_FLUX"],float); re=np.asarray(t["REL_ERROR"],float)
            stored_rate=np.asarray(t["RATE"],float); stored_err=np.asarray(t["RATE_ERROR"],float)
            sol=sols[name]; pred=np.polyval(sol["coefficients_descending"],x)-sol["sky_shift_subtracted_A"]
            valid=(flag==0)&np.isfinite(rel)&np.isfinite(re)&(re>0)
            sn=np.full(len(t),np.nan);sn[valid]=rel[valid]/re[valid]
            spec_qc.append({"raw":name,"target":target(name),"exptime_s":rh["EXPTIME"],"date_obs":rh.get("DATE-OBS"),
                            "csv_fits_match":all(v["match"] for v in cmp.values()),"csv_comparison":json.dumps(cmp),
                            "wave_poly_match":diff(pred,wave,atol=.001,rtol=0)["match"],
                            "wave_monotonic":bool(np.all(np.diff(wave)>0)),"wave_min_A":range_(wave)[0],"wave_max_A":range_(wave)[1],
                            "wave_error_A":float(np.nanmedian(t["WAVE_ERROR"])),"sky_method":sol["method"],
                            "rate_reconstruction":json.dumps(diff(rate,stored_rate,atol=1e-3,rtol=1e-4)),
                            "error_reconstruction":json.dumps(diff(err,stored_err,atol=1e-3,rtol=1e-4)),
                            "finite_relative_fraction":float(np.isfinite(rel).mean()),"dq0_valid_fraction":float(valid.mean()),
                            "median_flux_snr_valid":float(np.nanmedian(sn)) if valid.any() else None,
                            "dq_counts":json.dumps(Counter(map(int,flag)))})
            # Compact per-exposure plot: data are not smoothed or interpolated.
            fig,ax=plt.subplots(3,1,figsize=(11,8),gridspec_kw={"height_ratios":[1.3,1,1]})
            yc=int(np.median(trace)); lo=max(0,yc-far-15); hi=min(im.shape[0],yc+far+16)
            crop=im[lo:hi,::2]; low,high=np.nanpercentile(crop,[10,98])
            ax[0].imshow(crop,origin="lower",aspect="auto",extent=[0,im.shape[1],lo,hi],vmin=low,vmax=max(high,low+1e-3))
            for off in [-far,-near,-half,0,half,near,far]: ax[0].plot(x,trace+off,lw=.5)
            ax[0].set(ylabel="Detector row",title=f"{target(name)} | {rh['EXPTIME']} s | {name}",xlabel="Dispersion pixel")
            rr=stored_rate.copy();rr[(flag&31)!=0]=np.nan
            ax[1].plot(wave,rr,lw=.55);ax[1].set(ylabel="Rate (ADU/s)",xlabel="Air wavelength (A)")
            rr=rel.copy();rr[~valid]=np.nan
            ax[2].plot(wave,rr,lw=.55);ax[2].set(ylabel="Relative flux",xlabel="Air wavelength (A)",xlim=(4500,7900))
            if np.isfinite(rr).any():
                yl,yh=np.nanpercentile(rr,[1,99.5])
                if yh>yl: ax[2].set_ylim(yl-.1*(yh-yl),yh+.1*(yh-yl))
            fig.tight_layout();fig.savefig(plots/(sf.stem+".png"),dpi=105);plt.close(fig)
            spectra.setdefault(target(name),[]).append((name,wave,rr,rh["EXPTIME"]))
    except Exception as e:
        errors.append({"raw":name,"error":repr(e)})
        print("ERROR",name,repr(e),flush=True)
table("raw_to_2d.csv",raw_qc);table("spectra_qc.csv",spec_qc);table("errors.csv",errors)
for key,items in spectra.items():
    fig,ax=plt.subplots(figsize=(11,4))
    for name,w,rr,exp in items:
        scale=np.nanmedian(np.abs(rr[(w>=5400)&(w<=5600)]))
        if not np.isfinite(scale) or scale<=0: scale=np.nanmedian(np.abs(rr))
        if np.isfinite(scale) and scale>0: ax.plot(w,rr/scale,lw=.6,alpha=.75,label=f"{exp}s {name.split('-')[-2]}")
    ax.set(xlim=(4500,7900),xlabel="Air wavelength (A)",ylabel="Relative flux / scale",title=key+" individual exposures (not coadded)")
    ax.legend(fontsize=6,ncol=2);fig.tight_layout();fig.savefig(plots/("compare_"+key+".png"),dpi=120);plt.close(fig)
summary={"utc":datetime.now(timezone.utc).isoformat(),"detector":detector,"checksums_n":len(checks),"2d_checked":len(raw_qc),"1d_checked":len(spec_qc),
         "csv_fits_matches":sum(r["csv_fits_match"] for r in spec_qc),"wave_poly_matches":sum(r["wave_poly_match"] for r in spec_qc),
         "raw_to_2d_matches":sum(r.get("match",False) for r in raw_qc),"errors":errors,
         "limitations":"Tests algebraic consistency, not independent wavelength/flux accuracy. Bias/dark independently reconstructed on sampled pixels; flat supplied by group, not independently rebuilt. No coaddition, line measurements or modification of raw products."}
jwrite("summary.json",summary)
archive=shutil.make_archive(str(out),"zip",root_dir=out)
shutil.copy2(archive,Path.home()/Path(archive).name)
print(json.dumps(summary,indent=2),flush=True)
print("REVIEW ZIP:",archive,"HOME COPY:",Path.home()/Path(archive).name,flush=True)
