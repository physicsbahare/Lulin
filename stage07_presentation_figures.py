#!/usr/bin/env python3
"""Stage 07: assemble presentation-ready figures and evidence from stage04--06 ZIPs."""
import argparse,csv,io,json,shutil,zipfile
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

p=argparse.ArgumentParser(description=__doc__)
for s in ("stage04","stage05","stage06","out"):
    p.add_argument("--"+s,type=Path,required=True)
a=p.parse_args()
out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
figs=out/"figures";figs.mkdir()
def read(z,name):
    with zipfile.ZipFile(z) as f:return list(csv.DictReader(io.StringIO(f.read(name).decode("utf-8"))))
def save(name,rows):
    keys=list(dict.fromkeys(k for row in rows for k in row))
    with (out/name).open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)
def copyplot(z,needle,dest):
    with zipfile.ZipFile(z) as f:
        found=[n for n in f.namelist() if n.startswith("plots/") and n.endswith(".png") and needle in n]
        if len(found)!=1:raise RuntimeError(f"{needle}: {found}")
        (figs/dest).write_bytes(f.read(found[0]))
for z in (a.stage04,a.stage05,a.stage06):
    with zipfile.ZipFile(z) as f:
        s=json.loads(f.read("summary.json"))
        if s.get("errors"):raise RuntimeError(f"Review errors before finalizing: {z}")
r=read(a.stage06,"alternative_pew.csv")
hold=read(a.stage06,"profile_mask_holdout.csv")
obs=read(a.stage05,"observations.csv")
g=read(a.stage05,"g191_balmer_profiles.csv")
cross=read(a.stage04,"cross_star_metrics.csv")
rows=[]
for exp in (60,90,300):
    for line in ("Halpha","Hbeta"):
        q=[x for x in r if float(x["exposure_s"])==exp and x["line"]==line and x["method"]=="profile_masked" and x["status"]=="candidate"]
        b=[x for x in q if float(x["halfwidth_A"])==14]
        if len(b)!=1 or len(q)!=3:raise RuntimeError("Missing profile measurement")
        b=b[0];v=float(b["pEW_A"]); vv=[float(x["pEW_A"]) for x in q]
        h=[x for x in hold if float(x["exposure_s"])==exp and x["line"]==line and x["p90_abs_error_fraction"]]
        rows.append({"exposure_s":exp,"line":line,"pEW_A":v,"formal_stat_sigma_A":float(b["stat_sigma_A"]),
          "window_min_A":min(vv),"window_max_A":max(vv),"coverage":float(b["coverage"]),
          "max_holdout_p90_abs_fraction":max(float(x["p90_abs_error_fraction"]) for x in h) if h else "",
          "method":"profile_masked","sign":"positive emission"})
save("YZ_CMi_final_measurements.csv",rows)
wg=[x for x in g if float(x["exposure_s"])==300]
save("G191_B2B_300s_balmer.csv",wg)
cg=[x for x in cross if x["test_star"]=="G191-B2B"]
save("G191_B2B_response_metrics.csv",cg)
save("observations.csv",obs)
plt.rcParams.update({"font.size":12,"axes.spines.top":False,"axes.spines.right":False,"savefig.bbox":"tight"})
fig,ax=plt.subplots(figsize=(8,4.5))
for line,dx,color,label in [("Halpha",-.12,"#187D70",r"H$\alpha$"),("Hbeta",.12,"#446EAA",r"H$\beta$")]:
    q=[x for x in rows if x["line"]==line]
    xx=np.arange(3)+dx;v=np.array([x["pEW_A"] for x in q]);e=np.array([x["formal_stat_sigma_A"] for x in q])
    lo=np.array([x["window_min_A"] for x in q]);hi=np.array([x["window_max_A"] for x in q])
    ax.vlines(xx,lo,hi,color=color,alpha=.30,lw=8)
    ax.errorbar(xx,v,yerr=e,fmt="o",capsize=4,color=color,label=label)
ax.set(xticks=range(3),xticklabels=["60 s","90 s","300 s"],ylabel="Emission-positive pEW (Å)",xlabel="Exposure duration",title="YZ CMi: Balmer emission")
ax.legend();ax.text(.02,.98,"Thin bars: formal statistical error\nWide bars: tested window range",transform=ax.transAxes,va="top",fontsize=9)
fig.tight_layout()
for ext in ("png","pdf"):fig.savefig(figs/("YZ_CMi_Balmer_pEW."+ext),dpi=220)
plt.close(fig)
fig,ax=plt.subplots(figsize=(8,4.5))
cg=sorted(cg,key=lambda x:float(x["file"].split("_")[1]))
xx=np.arange(len(cg));med=100*np.array([float(x["median_abs_shape_error"]) for x in cg]);p90=100*np.array([float(x["p90_abs_shape_error"]) for x in cg])
ax.bar(xx-.17,med,.34,label="Median absolute residual");ax.bar(xx+.17,p90,.34,label="90th percentile")
ax.set(xticks=xx,xticklabels=[x["file"].split("_")[1]+" s" for x in cg],ylabel="Absolute fractional residual (%)",xlabel="Exposure duration",title="G191-B2B: GD71-only response test")
ax.legend(fontsize=10);fig.tight_layout()
for ext in ("png","pdf"):fig.savefig(figs/("G191_B2B_response_QC."+ext),dpi=220)
plt.close(fig)
copyplot(a.stage05,"G191_B2B_overview.png","G191_B2B_overview.png")
copyplot(a.stage05,"YZ_CMi_overview.png","YZ_CMi_overview.png")
copyplot(a.stage05,"300_G191-B2B_600-0001-300s_spectrum_balmer.png","G191_B2B_300s_Balmer_profiles.png")
copyplot(a.stage06,"300_YZ-CMi_600-0001-300s_spectrum_Halpha_mask_audit.png","YZ_CMi_300s_Halpha_mask_audit.png")
copyplot(a.stage06,"300_YZ-CMi_600-0001-300s_spectrum_Hbeta_mask_audit.png","YZ_CMi_300s_Hbeta_mask_audit.png")
copyplot(a.stage04,"300_G191-B2B_600-0001-300s_spectrum_matched_sky.png","G191_B2B_300s_wavelength_QC.png")
(out/"interpretation.md").write_text("""# Presentation evidence
Observations: 2026-10-17 (FITS DATE-OBS); filename dates are not observation dates.
Primary exposure: 300 s per star; all three exposures retained separately.
YZ CMi: H-alpha and H-beta emission detected. Profile-masked extraction models missing spatial pixels, not missing spectral columns. Formal errors exclude profile/calibration covariance. Window ranges are sensitivity ranges, not confidence intervals. Exposure duration is not a time axis. No flare claim.
G191-B2B: GD71-only response compared with CALSPEC after arbitrary normalization. Continuum shape agreement is approximate. Fixed-window absorption pEW is not total Balmer EW. Model broadening is approximate; no atmosphere fit.
No absolute flux, luminosity, precise radial velocity, or stellar temperature inferred.
The copied overview plots show the original delivered products (YZ CMi) or independent GD71 response (G191); the final pEW chart uses stage06 profile extraction. Do not describe the overview as a newly reconstructed full spectrum.
""",encoding="utf-8")
(out/"provenance.json").write_text(json.dumps({"stage04":a.stage04.name,"stage05":a.stage05.name,"stage06":a.stage06.name,"selection":"300s primary, all exposures for repeatability","n_measurements":len(rows)},indent=2),encoding="utf-8")
archive=shutil.make_archive(str(out),"zip",root_dir=out)
print("REVIEW ZIP:",archive,flush=True)
