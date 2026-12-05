#!/usr/bin/env python3
"""Stage 03: wavelength and repeatability diagnostics for G191-B2B and YZ-CMi."""
import argparse, csv, json, shutil
from pathlib import Path
import numpy as np
from scipy.optimize import curve_fit
from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--root",type=Path,required=True)
p.add_argument("--out",type=Path,required=True)
a=p.parse_args(); root=a.root.resolve(); out=a.out.resolve()
if not root.is_dir() or out==root or root in out.parents: raise SystemExit("Invalid paths")
out.mkdir(parents=True,exist_ok=False); plots=out/"plots"; plots.mkdir()
def unique(paths):
    paths=list(paths)
    if len(paths)!=1: raise RuntimeError(str(paths))
    return paths[0]
def table(name,rows):
    fields=list(dict.fromkeys(k for r in rows for k in r)) or ["status"]
    with (out/name).open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
def model(x,a,c,s,b,m):
    return a*np.exp(-.5*((x-c)/s)**2)+b+m*(x-c)
def fitline(w,y,center,window,sign=1,smin=.7,smax=9):
    w=np.asarray(w,float);y=np.asarray(y,float)
    ok=np.isfinite(w)&np.isfinite(y)&(np.abs(w-center)<=window)
    x=w[ok]-center; v=y[ok]
    if len(x)<12: return {"status":"insufficient pixels"},None
    scale=np.nanmedian(np.abs(v-np.nanmedian(v)))
    if not np.isfinite(scale) or scale<=0: scale=max(np.std(v),1e-12)
    # Center search uses a small smoothed peak but fits unsmoothed data.
    smooth=np.convolve(v,np.ones(3)/3,mode="same")
    interior=np.abs(x)<window*.7
    guess=x[np.argmax(np.where(interior,sign*(smooth-np.median(v)),-np.inf))]
    amp=max(scale,float(np.max(sign*(v-np.median(v)))))*sign
    try:
        q,cov=curve_fit(model,x,v,p0=[amp,guess,min(3.,smax*.8),np.median(v),0],
             bounds=([0 if sign==1 else -np.inf,-window*.75,smin,-np.inf,-np.inf],
                     [np.inf if sign==1 else 0,window*.75,smax,np.inf,np.inf]),maxfev=8000)
        res=v-model(x,*q);noise=1.4826*np.median(np.abs(res-np.median(res)))
        e=np.sqrt(np.maximum(np.diag(cov),0))
        significance=abs(q[0])/max(e[0],1e-30)
        accepted=bool(np.isfinite(significance) and significance>=5 and abs(q[1])<window*.65 and smin*1.03<q[2]<smax*.97 and e[1]<2)
        return {"status":"candidate" if accepted else "weak_or_boundary","center_A":float(center+q[1]),"offset_A":float(q[1]),
                "center_error_A":float(e[1]),"sigma_A":float(q[2]),"amplitude":float(q[0]),"amplitude_snr":float(significance),
                "residual_mad":float(noise),"n":len(x)},(x+center,v,model(x,*q))
    except Exception as exc: return {"status":"fit_failed","detail":str(exc)},None
cal=unique(root.glob("Calibrated_spectra_Lulin/**/calibration"))
one=unique(root.glob("Calibrated_spectra_Lulin/**/calibrated_1D"))
two=unique(root.glob("Calibrated_spectra_Lulin/**/calibrated_2D"))
sols=json.loads((cal/"wavelength_solutions.json").read_text())
with (cal/"arc_identifications.csv").open() as f: arc_rows=list(csv.DictReader(f))
with fits.open(unique(two.glob("*30_calibration_600-*_corrected.fits")),memmap=False) as h:
    arc=np.asarray(h[0].data,dtype=np.float32); arcdq=h["DQ"].data
sky_rows=[]; arc_results=[]; line_rows=[]; exposure_rows=[]; errs=[]
for star in ["G191-B2B","YZ-CMi"]:
    for sf in sorted(one.glob("*"+star+"*_spectrum.fits")):
        name=sf.name.removesuffix("_spectrum.fits")+".fit"
        print("CHECK",name,flush=True)
        try:
            with fits.open(sf,memmap=False) as h:
                t=h["SPECTRUM"].data.copy(); hdr=h[0].header.copy()
            imf=two/(sf.name.removesuffix("_spectrum.fits")+"_corrected.fits")
            with fits.open(imf,memmap=False) as h:
                im=h[0].data.copy(); dq=h["DQ"].data.copy(); exp=float(h[0].header["EXPTIME"])
            sol=sols[name]; w=np.asarray(t["WAVELENGTH"],float); x=np.arange(len(w))
            y=np.rint(t["TRACE_Y"]).astype(int); w0=np.polyval(sol["coefficients_descending"],x)
            flag=np.asarray(t["DQ"],int)
            exposure_rows.append({"raw":name,"target":star,"exp_s":exp,"applied_shift_A":sol["sky_shift_subtracted_A"],
                                  "method":sol["method"],"reported_wave_error_A":sol["wavelength_error_A"]})
            # Disjoint halves of the two original sky windows; reject all 2D DQ pixels.
            fig,axes=plt.subplots(3,2,figsize=(11,8),squeeze=False)
            for j,side in enumerate([-1,1]):
                for half,(near,far) in enumerate([(80,99),(100,120)]):
                    ix=y[None,:]+side*np.arange(near,far+1)[:,None]
                    vals=im[ix,x].astype(float); vals[dq[ix,x]!=0]=np.nan
                    sky=np.nanmedian(vals,axis=0)
                    for k,ref in enumerate([5577.338,6300.304,6363.776]):
                        fit,curve=fitline(w,sky,ref,15)
                        # Wide search is exploratory; not used to certify a line identity.
                        broad,_=fitline(w0,sky,ref,45,smax=10)
                        sky_rows.append({"raw":name,"target":star,"exp_s":exp,"side":side,"half":half,"reference_A":ref,
                                         **fit,"wide_raw_candidate_offset_A":broad.get("offset_A"),
                                         "wide_raw_status":broad["status"]})
                        ax=axes[k,j]; sel=np.abs(w-ref)<20
                        ax.plot(w[sel],sky[sel],lw=.7,label=f"half {half}")
                        if curve is not None: ax.plot(curve[0],curve[2],lw=1)
                        ax.axvline(ref,color="k",ls=":",lw=.8)
                        ax.set_title(f"{ref:.1f} A, side {side}");ax.legend(fontsize=7)
            fig.suptitle(name+" | independent sky subwindows")
            fig.tight_layout();fig.savefig(plots/(sf.stem+"_sky.png"),dpi=120);plt.close(fig)
            # Check actual 30s arc pixels at the science trace; no science sky shift on arc.
            ix=y[None,:]+np.arange(-18,19)[:,None]
            av=arc[ix,x].astype(float);av[arcdq[ix,x]!=0]=np.nan
            arc1=np.nanmedian(av,axis=0)
            for rr in arc_rows:
                if rr["raw"]!=name: continue
                ref=float(rr["reference_air_A"])
                fit,_=fitline(w0,arc1,ref,12,smax=8)
                arc_results.append({"raw":name,"target":star,"exp_s":exp,"reference_A":ref,"original_role":rr["role"],**fit})
            # Exploratory stellar lines: not a radial-velocity fit, not a flare claim.
            rate=np.asarray(t["RATE"],float).copy(); rate[(flag&15)!=0]=np.nan
            lines=[("Hbeta",4861.333),("Halpha",6562.8)]
            if star=="YZ-CMi": lines += [("HeI5876",5875.62),("HeI6678",6678.15),("NaD_blend",5892.9)]
            else: lines += [("Hgamma",4340.47)]
            fig,axes=plt.subplots(len(lines),1,figsize=(10,2.5*len(lines)),squeeze=False)
            for k,(label,ref) in enumerate(lines):
                sign=-1 if star=="G191-B2B" or label=="NaD_blend" else 1
                # Broad DA Balmer absorption is only plotted, not Gaussian-measured here.
                ax=axes[k,0]; win=100 if star=="G191-B2B" else 25
                sel=np.abs(w-ref)<win
                ax.plot(w[sel],rate[sel],lw=.8);ax.axvline(ref,ls=":",color="k");ax.set_title(label+" (air)")
                if star=="YZ-CMi" and label!="NaD_blend":
                    fit,curve=fitline(w,rate,ref,20,sign=sign)
                    line_rows.append({"raw":name,"target":star,"exp_s":exp,"line":label,"reference_A":ref,**fit})
                    if curve is not None: ax.plot(curve[0],curve[2],lw=1)
                else: line_rows.append({"raw":name,"target":star,"exp_s":exp,"line":label,"reference_A":ref,"status":"visual_only_broad_or_blended"})
                ax.set(xlabel="Air wavelength (A)",ylabel="ADU/s")
            fig.suptitle(name);fig.tight_layout();fig.savefig(plots/(sf.stem+"_stellar.png"),dpi=120);plt.close(fig)
        except Exception as exc:
            errs.append({"raw":name,"error":repr(exc)});print("ERROR",name,repr(exc),flush=True)
table("sky_subwindows.csv",sky_rows);table("arc_pixel_checks.csv",arc_results)
table("stellar_line_candidates.csv",line_rows);table("exposures.csv",exposure_rows);table("errors.csv",errs)
summary={"exposures":len(exposure_rows),"sky_fits":len(sky_rows),"arc_fits":len(arc_results),
         "stellar_rows":len(line_rows),"errors":errs,
         "limitations":"Sky windows are subsets of original windows, not independent observations. The 5577 line was used in original calibration; 6300/6364 are held-out sky checks. Arc fits use original line list and same arc, not external wavelength truth. Candidate fits require visual and cross-exposure confirmation. No velocity or physical flux claimed."}
(out/"summary.json").write_text(json.dumps(summary,indent=2))
archive=shutil.make_archive(str(out),"zip",root_dir=out)
shutil.copy2(archive,Path.home()/Path(archive).name)
print(json.dumps(summary,indent=2),flush=True);print("REVIEW ZIP:",Path.home()/Path(archive).name,flush=True)
