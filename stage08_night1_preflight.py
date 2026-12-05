#!/usr/bin/env python3
"""Night 1 imaging preflight and diagnostic plots, never modifies input data."""
import argparse,csv,json,shutil,subprocess,platform,sys
from pathlib import Path
from collections import Counter
import numpy as np
from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
p=argparse.ArgumentParser()
p.add_argument("--root",type=Path,required=True)
p.add_argument("--out",type=Path,required=True)
a=p.parse_args();root=a.root.resolve();out=a.out.resolve()
if not root.is_dir() or out==root or root in out.parents:raise SystemExit("Invalid paths")
out.mkdir(parents=True,exist_ok=False)
def run(args):
    try:
        r=subprocess.run(args,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=15)
        return {"returncode":r.returncode,"output":r.stdout[-4000:]}
    except Exception as e:return {"error":str(e)}
def files(path):
    return sorted(f for f in path.rglob("*") if f.is_file() and f.suffix.lower() in (".fit",".fits",".fts"))
def csvout(name,rows):
    fields=list(dict.fromkeys(k for r in rows for k in r)) or ["status"]
    with (out/name).open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
def load(f):return fits.getdata(f).astype(np.float32)
def qc(f,group):
    h=fits.getheader(f); d=load(f); v=d[::4,::4];q=np.nanpercentile(v,[1,50,95,99,99.9])
    return dict(path=str(f.relative_to(root)),group=group,object=h.get("OBJECT"),filter=h.get("FILTER"),
        kind=h.get("IMAGETYP"),date=h.get("DATE-OBS"),time=h.get("TIME-OBS"),jd=h.get("JD"),
        hjd=h.get("JD-HELIO"),exptime=h.get("EXPTIME"),airmass=h.get("AIRMASS"),
        ra=h.get("OBJCTRA"),dec=h.get("OBJCTDEC"),camera=h.get("CAMERA"),detector=h.get("DETECTOR"),
        xbin=h.get("XBINNING"),ybin=h.get("YBINNING"),temp=h.get("CCD-TEMP"),
        gain=h.get("GAIN"),rdnoise=h.get("RMSNOISE"),shape=str(d.shape),
        p01=q[0],median=q[1],p95=q[2],p99=q[3],p999=q[4],
        full_saturated_ge65000=int(np.sum(d>=65000)),has_wcs_matrix=bool(h.get("CRPIX1") is not None and h.get("CRVAL1") is not None and (h.get("CD1_1") is not None or h.get("CDELT1") is not None)))
night=root/"Albert/LOT20261016"
sources={"science":files(night/"Huy_Bahareh_Lin"),"bias_dark":files(night/"bias-dark"),"flat":files(root/"Albert/flat")}
rows=[];errors=[]
for group,ff in sources.items():
    for f in ff:
        try:rows.append(qc(f,group))
        except Exception as e:errors.append({"path":str(f),"error":repr(e)})
csvout("night1_inventory.csv",rows);csvout("errors.csv",errors)
s=sorted([r for r in rows if r["group"]=="science" and r["jd"] is not None],key=lambda r:r["jd"])
if not s:raise SystemExit("No science exposures")
t=(np.array([r["jd"] for r in s],float)-float(s[0]["jd"]))*1440
fig,ax=plt.subplots(3,1,figsize=(10,8),sharex=True)
ax[0].plot(t,[r["median"] for r in s],"o-",ms=3);ax[0].set(ylabel="Raw sampled median (ADU)",title="RAT J000147: imaging quality diagnostics, NOT a stellar light curve")
ax[1].plot(t,[r["full_saturated_ge65000"] for r in s],"o-",ms=3);ax[1].set_ylabel("Pixels >= 65000 ADU")
ax[2].plot(t,[float(r["airmass"]) if r["airmass"] is not None else np.nan for r in s],"o-",ms=3);ax[2].set(xlabel="Minutes from first exposure start (UTC)",ylabel="Airmass")
fig.tight_layout();fig.savefig(out/"night1_qc.png",dpi=140);plt.close(fig)
fig,ax=plt.subplots(1,3,figsize=(13,5))
for a0,r in zip(ax,[s[0],s[len(s)//2],s[-1]]):
    d=load(root/r["path"]);lo,hi=np.nanpercentile(d,[10,99.7]);a0.imshow(d,origin="lower",cmap="gray",vmin=lo,vmax=max(hi,lo+1))
    a0.set(title=str(r["time"])+" UTC",xlabel="Detector x",ylabel="Detector y")
fig.suptitle("RAT J000147 raw field; target position not yet astrometrically verified")
fig.tight_layout();fig.savefig(out/"night1_field.png",dpi=150);plt.close(fig)
# Inventory exact calibration compatibility; no guessed flat/dark matching or target identification.
ref=fits.getheader(root/s[0]["path"])
keys=["CAMERA","DETECTOR","NAXIS1","NAXIS2","XBINNING","YBINNING","XORGSUBF","YORGSUBF","GAIN"]
def compatible(h):
    return all(str(h.get(k,"")).strip()==str(ref.get(k,"")).strip() for k in keys) and abs(float(h.get("CCD-TEMP",999))-float(ref.get("CCD-TEMP",-999)))<=2
cals=[]
for g in ("bias_dark","flat"):
    for f in sources[g]:
        try:
            h=fits.getheader(f);cals.append({"path":str(f.relative_to(root)),"group":g,"compatible":compatible(h),"filter":h.get("FILTER"),"same_filter":str(h.get("FILTER","")).strip()==str(ref.get("FILTER","")).strip(),"exptime":h.get("EXPTIME"),"kind":h.get("IMAGETYP")})
        except Exception as e:errors.append({"path":str(f),"error":repr(e)})
csvout("calibration_compatibility.csv",cals)
status={"os":platform.platform(),"arch":platform.machine(),"python":sys.version,
 "executables":{k:shutil.which(k) for k in ["irafcl","cl","ecl","pyraf","conda","mamba","codex","node","npm","solve-field","make","gcc","gfortran","tmux"]},
 "apt_candidates":run(["apt-cache","policy","iraf","iraf-noao","python3-pyraf","astrometry.net"]),
 "python_imports":run([sys.executable,"-c","import importlib.util;print({x:importlib.util.find_spec(x) is not None for x in ['astropy','numpy','scipy','matplotlib','photutils','specreduce','pyraf']})"])}
(out/"software_preflight.json").write_text(json.dumps(status,indent=2))
summary={"science_frames":len(s),"span_minutes_start_to_start":float(t[-1]),"first_utc":s[0]["time"],"last_utc":s[-1]["time"],
 "flat_files":len(sources["flat"]),"compatible_r_flats":sum(r["group"]=="flat" and r["compatible"] and r["same_filter"] for r in cals),
 "compatible_90s_darks":sum(r["group"]=="bias_dark" and r["compatible"] and r["exptime"]==90 for r in cals),
 "wcs_matrix_frames":sum(r["has_wcs_matrix"] for r in s),"errors":errors,
 "limitations":"Raw QC only; not differential photometry. Target must be plate solved and matched to published coordinates, comparison stars verified, flat exposures and dark correction validated."}
(out/"summary.json").write_text(json.dumps(summary,indent=2))
archive=shutil.make_archive(str(out),"zip",root_dir=out)
print(json.dumps(summary,indent=2));print("REVIEW ZIP:",archive)
