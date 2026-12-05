#!/usr/bin/env python3
"""Read-only inventory of the Lulin downloads; produces a small review ZIP."""
import argparse, csv, json, os, re, sys, warnings, zipfile, shutil
from collections import Counter, defaultdict
from pathlib import Path
from datetime import datetime, timezone
from astropy.io import fits
import astropy

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("--root", required=True, type=Path)
p.add_argument("--out", required=True, type=Path)
a = p.parse_args()
root = a.root.resolve()
out = a.out.resolve()
if not root.is_dir():
    sys.exit("Data root not found: " + str(root))
if out == root or root in out.parents:
    sys.exit("Use a separate output directory outside the data root.")
out.mkdir(parents=True, exist_ok=False)
# Counts and binary sizes checked against the Drive listing on 2026-12-05.
# Counts include only files directly in these source groups; gdown may add a wrapper folder.
expected = {
    "Calibrated_spectra_Lulin/calibration": (25, None),
    "Calibrated_spectra_Lulin/calibrated_1D": (60, None),
    "Calibrated_spectra_Lulin/calibrated_2D": (32, 32*81449280),
    "Albert/LOT20261016/Huy_Bahareh_Lin": (70, 587664000),
    "Albert/LOT20261016/bias-dark": (60, 503712000),
    "Albert/LOT20261016/gyver": (37, 310760640),
    "Albert/LOT20261017/bias-dark": (100, 1538899200),
}
def save_csv(name, rows, fields=None):
    if fields is None:
        fields = list(dict.fromkeys(k for row in rows for k in row))
    if not fields:
        fields = ["path"]
    with (out/name).open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
def dump(name, value):
    (out/name).write_text(json.dumps(value, indent=2, default=str, ensure_ascii=False), encoding="utf-8")
def group(rel):
    parts = rel.parts
    if parts[0] == "Calibrated_spectra_Lulin":
        for name in ("calibration", "calibrated_1D", "calibrated_2D"):
            if name in parts[:-1]:
                return "Calibrated_spectra_Lulin/" + name
        return "Calibrated_spectra_Lulin/root"
    for key in expected:
        if key.startswith("Albert/") and rel.as_posix().startswith(key + "/"):
            return key
    return "other"
keys = ("OBJECT", "DATE-OBS", "DATE", "EXPTIME", "EXPOSURE", "IMAGETYP", "INSTRUME",
        "TELESCOP", "FILTER", "GRATING", "SLIT", "GAIN", "EGAIN", "RMSNOISE", "RDNOISE",
        "CCD-TEMP", "SET-TEMP", "XBINNING", "YBINNING", "OFFSET", "READOUTM", "AIRMASS",
        "BUNIT", "DISPAXIS", "CTYPE1", "CTYPE2", "CUNIT1", "CUNIT2", "CRVAL1", "CRPIX1",
        "CDELT1", "CD1_1", "CRVAL2", "CRPIX2", "CDELT2", "CD2_2", "DC-FLAG",
        "WAT0_001", "WAT1_001", "WAT2_001", "CHECKSUM", "DATASUM", "BZERO", "BSCALE")
inventory, hdus, issues, csvs, zip_members = [], [], [], [], []
groups = defaultdict(list)
cal_products = defaultdict(lambda: defaultdict(list))
headerfile = (out/"fits_headers.txt").open("w", encoding="utf-8")
logfile = root/"download.log"
log_summary = {"exists": logfile.exists()}
if logfile.exists():
    log = logfile.read_text(encoding="utf-8", errors="replace")
    log_summary.update({"completion_markers":log.count("Download completed"),
                        "destination_markers":len(re.findall(r"(?m)^To:", log)),
                        "possible_errors":[line[:500] for line in log.splitlines()
                         if re.search(r"error|failed|traceback|permission denied|cannot retrieve|too many files|quota exceeded", line, re.I)][:100]})
    (out/"download_log_tail.txt").write_text("\n".join(log.splitlines()[-100:]), encoding="utf-8")
dump("download_log_summary.json",log_summary)
paths = sorted(x for x in root.rglob("*") if x.is_file() and not x.is_symlink())
for i, path in enumerate(paths, 1):
    rel = path.relative_to(root)
    rp = rel.as_posix()
    g = group(rel)
    size = path.stat().st_size
    name = path.name.lower()
    suffix = next((s for s in (".fits.gz",".fit.gz",".fts.gz",".fits.fz") if name.endswith(s)), path.suffix.lower())
    row = {"path":rp,"group":g,"extension":suffix,"bytes":size,"status":"listed"}
    inventory.append(row)
    groups[g].append(row)
    if i % 25 == 0:
        print(f"{i}/{len(paths)}: {rp}", flush=True)
    if size == 0 or name.endswith((".part",".partial",".tmp")):
        issues.append({"path":rp,"issue":"empty or possibly incomplete"})
    if suffix in (".fits",".fit",".fts",".fits.gz",".fit.gz",".fts.gz",".fz",".fits.fz"):
        try:
            with warnings.catch_warnings(record=True) as ww:
                warnings.simplefilter("always")
                # Header/structural check only; no full-pixel validation or reduction.
                with fits.open(path, mode="readonly", memmap=True, lazy_load_hdus=False) as h:
                    h.verify("warn")
                    row["status"] = "FITS structure readable"
                    for j, hdu in enumerate(h):
                        hdr = hdu.header
                        info = hdu.fileinfo()
                        if info and suffix in (".fits",".fit",".fts"):
                            end = info.get("datLoc", 0) + info.get("datSpan", 0)
                            if end > size:
                                issues.append({"path":rp,"issue":f"HDU {j}: expected end {end} beyond file size {size}"})
                        rr = {"path":rp,"group":g,"hdu":j,"hdu_type":type(hdu).__name__,
                              "extname":hdr.get("EXTNAME",""),"naxis":hdr.get("NAXIS",0),
                              "shape_fits_order":"x".join(str(hdr.get("NAXIS"+str(k),"")) for k in range(1,int(hdr.get("NAXIS",0))+1)),
                              "columns":";".join(getattr(getattr(hdu,"columns",None),"names",[]) or [])}
                        rr.update({key:hdr.get(key,"") for key in keys})
                        hdus.append(rr)
                        # Full headers for all files, without reading pixel arrays.
                        headerfile.write(f"\n### {rp} HDU {j}\n"+hdr.tostring(sep="\n",endcard=True,padding=False)+"\n")
                for w in ww:
                    issues.append({"path":rp,"issue":"FITS warning: "+str(w.message)[:500]})
        except Exception as exc:
            row["status"]="FITS error"
            issues.append({"path":rp,"issue":repr(exc)})
    elif suffix == ".csv":
        try:
            with path.open(encoding="utf-8-sig", errors="strict", newline="") as f:
                reader = csv.reader(f)
                cols = next(reader, [])
                preview, n, irregular = [], 0, 0
                for values in reader:
                    n += 1
                    irregular += len(values) != len(cols)
                    if len(preview)<3:
                        preview.append(values)
            csvs.append({"path":rp,"rows":n,"columns":json.dumps(cols),"preview":json.dumps(preview),"irregular_rows":irregular})
            row["status"]="CSV readable"
            if not cols or irregular:
                issues.append({"path":rp,"issue":f"CSV empty header or {irregular} irregular rows"})
        except Exception as exc:
            row["status"]="CSV error"
            issues.append({"path":rp,"issue":repr(exc)})
    elif suffix == ".zip":
        try:
            with zipfile.ZipFile(path) as z:
                for member in z.infolist():
                    zip_members.append({"archive":rp,"member":member.filename,"bytes":member.file_size,"crc32":f"{member.CRC:08x}"})
            row["status"]="ZIP directory readable"
        except Exception as exc:
            issues.append({"path":rp,"issue":repr(exc)})
    elif suffix == ".ipynb":
        try:
            nb = json.loads(path.read_text(encoding="utf-8"))
            cells = nb.get("cells",[])
            dst = out/"notebook_sources"
            dst.mkdir(exist_ok=True)
            # Source only; outputs deliberately omitted. Never execute downloaded code.
            text = "\n\n".join(f"# CELL {j} ({c.get('cell_type')})\n"+("".join(c.get("source",[]))) for j,c in enumerate(cells))
            (dst/(path.stem+"_source.txt")).write_text(text,encoding="utf-8")
            row["status"]="notebook JSON readable"
        except Exception as exc:
            issues.append({"path":rp,"issue":repr(exc)})
    if g == "Calibrated_spectra_Lulin/calibration" and suffix in (".csv",".json") and size < 2_000_000:
        dst=out/"existing_calibration_qc"
        dst.mkdir(exist_ok=True)
        shutil.copy2(path,dst/path.name)
    if g == "Calibrated_spectra_Lulin/calibrated_1D" and suffix in (".csv",".fits"):
        stem=path.stem.removesuffix("_spectrum")
        cal_products[stem][suffix].append(rp)
    if g == "Calibrated_spectra_Lulin/calibrated_2D" and suffix == ".fits":
        cal_products[path.stem.removesuffix("_corrected")]["2D"].append(rp)
headerfile.close()
save_csv("inventory.csv",inventory)
save_csv("fits_hdus.csv",hdus)
save_csv("csv_inventory.csv",csvs)
save_csv("issues.csv",issues,["path","issue"])
save_csv("zip_members.csv",zip_members,["archive","member","bytes","crc32"])
pairs=[]
for stem,v in sorted(cal_products.items()):
    pairs.append({"stem":stem,"csv_count":len(v[".csv"]),"fits_1d_count":len(v[".fits"]),"fits_2d_count":len(v["2D"]),
                  "csv":";".join(v[".csv"]),"fits_1d":";".join(v[".fits"]),"fits_2d":";".join(v["2D"])})
save_csv("spectrum_pairs.csv",pairs)
counts=[]
for g in sorted(set(expected)|set(groups)):
    rows=groups[g]
    n=len(rows); b=sum(r["bytes"] for r in rows)
    exp_n, exp_b=expected.get(g,(None,None))
    counts.append({"group":g,"files":n,"bytes":b,"expected_files":exp_n,"expected_bytes":exp_b,
                   "count_match":"" if exp_n is None else n==exp_n,
                   "bytes_match":"" if exp_b is None else b==exp_b,
                   "extensions":json.dumps(Counter(r["extension"] for r in rows))})
save_csv("folder_counts.csv",counts)
nb_rows=[r for r in inventory if r["group"]=="Calibrated_spectra_Lulin/root" and Path(r["path"]).name=="reduce_lulin.ipynb"]
summary={"utc":datetime.now(timezone.utc).isoformat(),"root":str(root),"python":sys.version,"astropy":astropy.__version__,
         "all_files":len(inventory),"fits_files":sum(r["extension"] in (".fits",".fit",".fts",".fits.gz",".fit.gz",".fts.gz",".fz",".fits.fz") for r in inventory),
         "issues":len(issues),"groups":counts,"notebook_expected_bytes":10672715,"notebook_found":[r["bytes"] for r in nb_rows],
         "download_log":log_summary,"limitations":"Count/size and FITS structural checks only; not a checksum comparison with Drive or a physical calibration validation. 2D-only arc files are expected."}
dump("summary.json",summary)
(out/"tree.txt").write_text("\n".join(r["path"] for r in inventory)+"\n",encoding="utf-8")
archive = shutil.make_archive(str(out), "zip", root_dir=out)
print(json.dumps(summary,indent=2,default=str),flush=True)
print("REVIEW ZIP:",archive,flush=True)
