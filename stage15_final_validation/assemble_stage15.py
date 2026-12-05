#!/usr/bin/env python3
"""Verify prior archives, combine numerical findings, and write the Stage 15 archive."""
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
import platform
from importlib.metadata import version
from zipfile import ZIP_DEFLATED, ZipFile

from PIL import Image

STAGE=Path(__file__).resolve().parent
WORK=STAGE.parent
ARCHIVE=WORK/'Lulin_FINAL_VALIDATED.zip'
COLUMNS=['quantity','target','measured_value','statistical_uncertainty','systematic_sensitivity',
         'measurement_method','provenance','status']
BASELINE_SHA='23719d252405c8afa91e9a7eada72f8dbf711ab33df7fb77bfbb7b74c6418901'
EXCLUDED={'.fit','.fits','.fts','.deb','.npy','.npz','.pyc','.zip'}

def digest(path):
    with path.open('rb') as src:
        return sha256(src.read()).hexdigest()

def json_read(path):
    return json.loads(path.read_text())

def register_archives():
    records={}
    archives=sorted(WORK.glob('stage*.zip'))+[WORK/'Lulin_FINAL_RESULTS.zip']
    for path in archives:
        with ZipFile(path) as z:
            if z.testzip() is not None:
                raise RuntimeError(f'CRC validation failed: {path}')
            records[path.name]={'sha256':digest(path),'members':len(z.namelist()),'crc':'PASS'}
    if records['Lulin_FINAL_RESULTS.zip']['sha256']!=BASELINE_SHA:
        raise RuntimeError('The preserved final results archive differs from its recorded SHA-256')
    return records

def figures():
    candidates=sorted(STAGE.rglob('*.png'))
    for path in candidates:
        with Image.open(path) as im:
            dpi=im.info.get('dpi',(0,0))
            if not all(abs(value-300)<.5 for value in dpi):
                raise RuntimeError(f'Expected a 300 DPI PNG: {path} has {dpi}')
            im.verify()
        pdf=path.with_suffix('.pdf')
        with pdf.open('rb') as src:
            if src.read(5)!=b'%PDF-':
                raise RuntimeError(f'Invalid PDF: {pdf}')
    if len(candidates)<15:
        raise RuntimeError('Figure inventory is incomplete')
    return [str(path.relative_to(STAGE)) for path in candidates]

def measurements():
    rows=[]
    for path in (STAGE/'night1_audit/night1_measurements.csv',STAGE/'period/period_measurements.csv',
                 STAGE/'night2/night2_measurements.csv'):
        with path.open(newline='') as stream:
            reader=csv.DictReader(stream)
            if set(reader.fieldnames)!=set(COLUMNS):
                raise ValueError(f'Invalid measurement columns in {path}')
            rows.extend(reader)
    if any(r['status'] not in {'PASS','PARTIAL','FAIL'} for r in rows):
        raise ValueError('Invalid validation status')
    if any(not r['provenance'] or not r['measured_value'] for r in rows):
        raise ValueError('Measurement missing provenance or value')
    with (STAGE/'FINAL_MEASUREMENTS.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    return rows

def validate_zip(path,files):
    lookup={str(p.relative_to(WORK)):p for p in files}
    with ZipFile(path) as z:
        if z.testzip() is not None or set(z.namelist())!=set(lookup):
            raise RuntimeError('ZIP content or CRC failed validation')
        for name,p in lookup.items():
            if sha256(z.read(name)).hexdigest()!=digest(p):
                raise RuntimeError(f'ZIP content differs from stage file: {name}')

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--github-commit',help='Verified publication commit SHA, if available')
    args=parser.parse_args()
    archives=register_archives()
    available_figures=figures()
    rows=measurements()
    for name in ('FINAL_VALIDATION_REPORT.md','PERIOD_DISCREPANCY_REPORT.md','FIGURE_INDEX.md',
                 'PRESENTATION_OUTLINE.md','PRESENTATION_SUMMARY.md','REFERENCES.md','REPRODUCIBILITY.md'):
        if not (STAGE/name).read_text().strip():
            raise ValueError(f'Empty required document: {name}')
    report=dict(stage=STAGE.name,host=platform.node(),github_commit=args.github_commit,
                original_final_archive_sha256=BASELINE_SHA,prior_archive_integrity='PASS',
                figures=available_figures,measurement_counts={s:sum(r['status']==s for r in rows)
                                                            for s in ('PASS','PARTIAL','FAIL')},
                software={p:version(p) for p in ('numpy','scipy','pandas','astropy','pyerfa','matplotlib','Pillow')},
                period=json_read(STAGE/'period/summary.json'),
                night1=json_read(STAGE/'night1_audit/summary.json'),
                night2=json_read(STAGE/'night2/summary.json'))
    (STAGE/'summary.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    (STAGE/'prior_archive_integrity.json').write_text(json.dumps(archives,indent=2)+'\n')
    files=sorted(p for p in STAGE.rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.suffix not in EXCLUDED)
    for path in (p for p in files if p.suffix=='.py'):
        compile(path.read_bytes(),str(path),'exec')
    candidate=ARCHIVE.with_name(ARCHIVE.name+'.candidate')
    with ZipFile(candidate,'w',compression=ZIP_DEFLATED,compresslevel=6) as z:
        for path in files:
            z.write(path,path.relative_to(WORK))
    validate_zip(candidate,files)
    candidate.replace(ARCHIVE)
    validate_zip(ARCHIVE,files)
    print(f'{len(archives)} prior ZIPs verified; {len(available_figures)} PNG/PDF pairs; {len(rows)} measurement rows')
    print(f'{ARCHIVE}: {len(files)} members, {ARCHIVE.stat().st_size} bytes, SHA-256 {digest(ARCHIVE)}')

if __name__=='__main__':
    main()
