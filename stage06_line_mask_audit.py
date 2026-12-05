#!/usr/bin/env python3
"""Stage 06: diagnose H-alpha masking and test alternative extractions, without editing inputs."""
import argparse,csv,json,shutil,warnings
from pathlib import Path
import numpy as np
from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--root",type=Path,required=True)
p.add_argument("--out",type=Path,required=True)
a=p.parse_args();root=a.root.resolve();out=a.out.resolve()
if not root.is_dir() or out==root or root in out.parents:raise SystemExit("Invalid paths")
out.mkdir(parents=True,exist_ok=False);plots=out/"plots";plots.mkdir()
rng=np.random.default_rng(20261206)
warnings.filterwarnings("ignore",message="All-NaN slice encountered")
def unique(paths):
    paths=list(paths)
    if len(paths)!=1:raise RuntimeError(str(paths))
    return paths[0]
def table(name,rows):
    keys=list(dict.fromkeys(k for r in rows for k in r)) or ["status"]
    with (out/name).open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)
def measurement(w,f,e,center,half=14,inner=22,outer=42):
    dx=w-center
    good=np.isfinite(f)&np.isfinite(e)&(e>0)
    cont=good&(abs(dx)>=inner)&(abs(dx)<=outer)
    A=np.column_stack((np.ones(len(w)),dx/50))
    ed=np.r_[w[0]-(w[1]-w[0])/2,(w[:-1]+w[1:])/2,w[-1]+(w[-1]-w[-2])/2]
    width=np.maximum(0,np.minimum(ed[1:],center+half)-np.maximum(ed[:-1],center-half))
    line=good&(width>0)
    coverage=float(width[line].sum()/(2*half))
    missing=(width>0)&~good
    result={"coverage":coverage,"missing_core_pixels":int(np.sum(missing&(abs(dx)<5))),
            "missing_wavelengths_A":";".join(f"{x:.3f}" for x in w[missing])}
    if min(np.sum(cont&(dx<0)),np.sum(cont&(dx>0)))<6:return dict(result,status="insufficient_continuum"),None
    for _ in range(4):
        if min(np.sum(cont&(dx<0)),np.sum(cont&(dx>0)))<6:return dict(result,status="clip_failure"),None
        inv=np.linalg.pinv(A[cont]/e[cont,None])
        c=A@(inv@(f[cont]/e[cont]))
        resid=f-c;mad=1.4826*np.median(abs(resid[cont]-np.median(resid[cont])))
        new=cont&(abs(resid)<4*np.sqrt(e**2+mad**2))
        if np.array_equal(new,cont):break
        cont=new
    if min(np.sum(cont&(dx<0)),np.sum(cont&(dx>0)))<6:return dict(result,status="clip_failure"),None
    inv=np.linalg.pinv(A[cont]/e[cont,None]);c=A@(inv@(f[cont]/e[cont]))
    if not np.all(c[line]>0):return dict(result,status="nonpositive_continuum"),None
    partial=float(np.sum((f[line]/c[line]-1)*width[line]))
    result["valid_pixels_pEW_A"]=partial
    if coverage<.9 or result["missing_core_pixels"]>0:
        return dict(result,status="partial_only"),c
    co=((f[cont]+rng.normal(size=(1000,cont.sum()))*e[cont])/e[cont])@inv.T
    cc=co@A[line].T;ff=f[line]+rng.normal(size=(1000,line.sum()))*e[line]
    ok=np.all(cc>0,axis=1)
    if ok.sum()<900:return dict(result,status="unstable_continuum"),c
    sims=np.sum((ff[ok]/cc[ok]-1)*width[line],axis=1)
    q=np.percentile(sims,[16,84])
    return dict(result,status="candidate",pEW_A=partial,stat_sigma_A=float((q[1]-q[0])/2)),c
one=unique(root.glob("Calibrated_spectra_Lulin/**/calibrated_1D"))
two=unique(root.glob("Calibrated_spectra_Lulin/**/calibrated_2D"))
rows=[];pixels=[];tests=[];errors=[];profile_rows=[];curves={}
for sf in sorted(one.glob("*YZ-CMi*_spectrum.fits")):
    print("CHECK",sf.name,flush=True)
    try:
        with fits.open(sf,memmap=False) as h:t=h["SPECTRUM"].data.copy();hdr=h[0].header.copy()
        with fits.open(two/(sf.name.removesuffix("_spectrum.fits")+"_corrected.fits"),memmap=False) as h:
            im=h[0].data.copy();var=h["VARIANCE"].data.copy();dq=h["DQ"].data.copy()
        exp=float(hdr["EXPTIME"]);wave=np.asarray(t["WAVELENGTH"],float);dw=np.gradient(wave)
        rawflag=np.asarray(t["DQ"],int)
        x=np.arange(len(wave));y=np.rint(t["TRACE_Y"]).astype(int)
        for line,center in [("Halpha",6562.8),("Hbeta",4861.333)]:
            reg=abs(wave-center)<130
            w=wave[reg]; xx=x[reg];yy=y[reg]; widths=dw[reg]
            off=np.arange(-18,19);idx=yy[None,:]+off[:,None]
            src=im[idx,xx].astype(float);vv=var[idx,xx].astype(float);dd=dq[idx,xx]
            sky=np.asarray(t["SKY"][reg],float);se=np.asarray(t["SKY_ERROR"][reg],float)
            net=src-sky[None,:];flag=rawflag[reg]
            valid=(dd==0)&np.isfinite(net)&np.isfinite(vv)&(vv>0)
            valid &= ((flag&88)==0)[None,:] # invalid sky, wavelength or telluric
            for j in np.flatnonzero(abs(w-center)<=20):
                pixels.append({"file":sf.name,"exposure_s":exp,"line":line,"pixel":int(xx[j]),"wavelength_A":w[j],
                               "original_1d_dq":int(flag[j]),"n_bad_flat":int(np.sum((dd[:,j]&1)!=0)),
                               "n_bad_detector":int(np.sum((dd[:,j]&2)!=0)),"n_sat":int(np.sum((dd[:,j]&4)!=0)),
                               "bad_spatial_offsets":";".join(str(k) for k in off[~valid[:,j]]),
                               "original_rate":float(t["RATE"][reg][j])})
            alternatives={}
            good=(flag&95)==0
            f0=np.where(good,t["RATE"][reg]/widths,np.nan)
            e0=np.where(good,t["RATE_ERROR"][reg]/widths,np.nan)
            alternatives["original_boxcar18"]=(f0,e0)
            for half in [6,8,10,12,15,18]:
                sel=abs(off)<=half
                v=valid[sel];g=v.all(axis=0)&~np.any((dd[sel]&4)!=0,axis=0)
                f=np.sum(net[sel],axis=0)/exp/widths
                e=np.sqrt(np.sum(vv[sel],axis=0)+sel.sum()**2*se**2)/exp/widths
                alternatives[f"strict_boxcar{half}"]=(np.where(g,f,np.nan),np.where(g,e,np.nan))
            # Learn a nonnegative spatial profile from complete, positive continuum columns,
            # excluding all line and sideband windows used for pEW.
            total=np.sum(net,axis=0)
            train=valid.all(axis=0)&(abs(w-center)>=55)&(total>0)
            train &= total>5*np.sqrt(np.sum(vv,axis=0)+len(off)**2*se**2)
            profile=None
            if train.sum()>=12:
                profile=np.maximum(np.median(net[:,train]/total[train],axis=1),0)
                profile/=profile.sum()
                # Equal-weight profile least squares; propagate pixel variances and common sky error.
                # Masked spatial pixels are modeled, never replaced in the original image.
                def extract(mask,n,v,s):
                    denom=np.sum(np.where(mask,profile[:,None]**2,0),axis=0)
                    weight=np.divide(np.where(mask,profile[:,None],0),denom[None,:],
                                     out=np.zeros_like(n),where=denom[None,:]>0)
                    f=np.sum(weight*np.where(mask,n,0),axis=0)
                    e=np.sqrt(np.sum(weight**2*np.where(mask,v,0),axis=0)+np.sum(weight,axis=0)**2*s**2)
                    return f,e
                support=np.sum(profile[:,None]*valid,axis=0)
                ff,ee=extract(valid,net,vv,se)
                g=(support>=.85)&~np.any((dd&4)!=0,axis=0)
                alternatives["profile_masked"]=(np.where(g,ff/exp/widths,np.nan),np.where(g,ee/exp/widths,np.nan))
                # Held-out complete columns: impose actual bad-pixel patterns from the line.
                # Compare masked to complete profile estimator, not to assumed true source flux.
                evals=valid.all(axis=0)&(abs(w-center)<55)&(total>0)
                patterns={tuple(valid[:,j]) for j in np.flatnonzero((abs(w-center)<=14)&~valid.all(axis=0)&g)}
                for pat in patterns:
                    mask=np.array(pat,bool)
                    if evals.sum()<8:continue
                    n=net[:,evals];v=vv[:,evals];s=se[evals]
                    allgood=np.ones_like(n,bool);mask2=np.broadcast_to(mask[:,None],n.shape)
                    full,efull=extract(allgood,n,v,s);part,epart=extract(mask2,n,v,s)
                    ok=np.isfinite(full)&np.isfinite(part)&(full>5*efull)
                    frac=part[ok]/full[ok]-1
                    tests.append({"file":sf.name,"exposure_s":exp,"line":line,"masked_offsets":";".join(map(str,off[~mask])),
                                  "profile_support":float(profile[mask].sum()),"n_test":int(ok.sum()),
                                  "median_bias_fraction":float(np.median(frac)) if len(frac) else None,
                                  "p90_abs_error_fraction":float(np.percentile(abs(frac),90)) if len(frac) else None})
                for k,v in zip(off,profile):profile_rows.append({"file":sf.name,"line":line,"offset":k,"profile":v,"n_train":int(train.sum())})
            fig,axes=plt.subplots(3,1,figsize=(10,9))
            extent=[w[0],w[-1],off[0]-.5,off[-1]+.5]
            low,high=np.nanpercentile(net,[5,99])
            axes[0].imshow(net,aspect="auto",origin="lower",extent=extent,vmin=low,vmax=max(high,low+1e-6))
            axes[0].set(ylabel="Spatial offset (px)",title="Sky-subtracted 2D strip")
            axes[1].imshow(~valid,aspect="auto",origin="lower",extent=extent,cmap="gray_r",vmin=0,vmax=1)
            axes[1].set(ylabel="Spatial offset (px)",title="Black = invalid pixel")
            for method,(f,e) in alternatives.items():
                for half,inner,outer in [(14,22,42),(11,19,36),(18,26,50)]:
                    r,c=measurement(w,f,e,center,half,inner,outer)
                    rows.append({"file":sf.name,"exposure_s":exp,"line":line,"method":method,
                                 "halfwidth_A":half,"cont_inner_A":inner,"cont_outer_A":outer,**r})
                    if half==14 and c is not None and method in ["original_boxcar18","strict_boxcar8","strict_boxcar12","profile_masked"]:
                        axes[2].plot(w,f/c,lw=.9,label=method)
                        if method=="original_boxcar18":
                            curves[(exp,line)]=(w,f/c)
            for ax in axes:
                ax.axvline(center,color="gray",ls=":",lw=.8);ax.set_xlim(center-50,center+50)
                ax.axvspan(center-14,center+14,alpha=.1,color="tab:green")
            axes[2].axhline(1,color="gray",ls="--",lw=.7);axes[2].set(xlabel="Air wavelength (A)",ylabel="Local normalized flux")
            axes[2].legend(fontsize=8);fig.suptitle(f"YZ CMi {exp:g} s | {line}")
            fig.tight_layout();fig.savefig(plots/(sf.stem+"_"+line+"_mask_audit.png"),dpi=140);plt.close(fig)
    except Exception as exc:
        errors.append({"file":sf.name,"error":repr(exc)});print("ERROR",repr(exc),flush=True)
table("pixel_flags.csv",pixels);table("alternative_pew.csv",rows);table("profile_mask_holdout.csv",tests);table("spatial_profiles.csv",profile_rows);table("errors.csv",errors)
summary={"measurements":len(rows),"pixel_diagnostics":len(pixels),"mask_pattern_tests":len(tests),"errors":errors,
"limitations":"All candidate pEWs integrate valid wavelength pixels only. Missing core pixels or <90% coverage are partial-only. A masked spatial profile estimate is model dependent, requires holdout checks and agreement across aperture widths; no missing wavelength pixels interpolated. Formal errors omit profile and calibration covariance. No saturation recovery, no original files changed."}
(out/"summary.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
archive=shutil.make_archive(str(out),"zip",root_dir=out)
print(json.dumps(summary,indent=2),flush=True);print("REVIEW ZIP:",archive,flush=True)
