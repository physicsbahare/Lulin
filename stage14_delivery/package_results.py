"""Assemble and validate compact stage archives and the final Lulin delivery."""
from hashlib import sha256
import json
from pathlib import Path
import shutil
from zipfile import ZIP_DEFLATED, ZipFile

from PIL import Image

ROOT=Path(__file__).resolve().parents[1]
FINAL=ROOT/'FINAL_RESULTS'
STAGES={
    'stage08_delivery': ('stage08_night1','stage08_preflight'),
    'stage09_software': ('stage09_software',),
    'stage12_imaging': ('stage12_imaging',),
    'stage13_photometry': ('stage13_photometry',),
    'stage14_delivery': ('stage14_delivery',),
}
COMPACT={'.md','.json','.csv','.ecsv','.hdr','.png','.pdf','.py','.sh','.cl','.txt','.log','.tsv'}

def compact(directory):
    return sorted(p for p in directory.iterdir() if p.is_file() and p.suffix in COMPACT)

def write_zip(path,files,base):
    # Write to a separate candidate before publishing a verified result.
    tmp=path.with_name(path.name+'.candidate')
    with ZipFile(tmp,'w',compression=ZIP_DEFLATED,compresslevel=6) as archive:
        for file in sorted(set(files)):
            archive.write(file,file.relative_to(base))
    with ZipFile(tmp) as archive:
        if archive.testzip() is not None:
            raise RuntimeError(f'Corrupt archive {tmp}')
    tmp.replace(path)

def copy(files,destination):
    destination.mkdir(parents=True,exist_ok=True)
    for path in files:
        shutil.copy2(path,destination/path.name)

def figure_pair(source,target):
    target.mkdir(parents=True,exist_ok=True)
    shutil.copy2(source,target/source.name)
    native_pdf=source.with_suffix('.pdf')
    if native_pdf.exists():
        shutil.copy2(native_pdf,target/native_pdf.name)
    else:
        # Preserve the baseline figure pixels in a matching PDF page.
        with Image.open(source) as image:
            image.convert('RGB').save(target/native_pdf.name,'PDF',resolution=175)

def main():
    for archive in sorted(ROOT.glob('stage0[1-7]_*.zip'))+[
        ROOT/'stage09_iraf_software.zip',ROOT/'stage10_iraf.zip',ROOT/'stage11_specreduce.zip'
    ]:
        with ZipFile(archive) as handle:
            if handle.testzip() is not None:
                raise RuntimeError(f'CRC failure: {archive}')
    base=ROOT/'stage07_20261205_073735'
    imaging=ROOT/'stage12_imaging'
    photo=ROOT/'stage13_photometry'
    iraf=ROOT/'stage10_iraf'
    spec=ROOT/'stage11_specreduce'/'run03'
    comparison=spec.parent/'comparison'
    delivery=ROOT/'stage14_delivery'
    night1,n2=FINAL/'night1',FINAL/'night2'
    stage4=ROOT/'stage04_20261205_071234'
    for source in sorted(imaging.glob('*.png'))+sorted(photo.glob('*.png')):
        figure_pair(source,night1/'figures')
    for source in (sorted((base/'figures').glob('*.png'))+sorted((iraf/'figures').glob('*.png'))
                   +sorted(spec.glob('*.png'))+sorted(delivery.glob('*.png'))
                   +sorted(comparison.glob('three_method*.png'))
                   +sorted((stage4/'plots').glob('*300_G191*cross_response.png'))):
        figure_pair(source,n2/'figures')
    copy([*photo.glob('*.csv'),*imaging.glob('*qc.csv'),imaging/'calibration_manifest.csv',
          imaging/'astrometry_matches.csv',imaging/'reference_wcs.hdr'],night1/'tables')
    copy([*base.glob('*.csv'),stage4/'model_hashes.csv',stage4/'cross_star_residuals.csv',
          comparison/'three_method_common_grid_pew.csv',comparison/'three_method_trace_and_wavelength.csv'],n2/'tables')
    for source,target in [(iraf,n2/'iraf'),(spec,n2/'specreduce')]:
        copy([*source.glob('*.csv'),source/'summary.json'],target)
    for source,target in [(imaging,night1/'calibration'),(photo,night1/'photometry')]:
        copy([source/'summary.json',source/'METHODS.md'],target)
    copy([imaging/'astrometry_summary.json'],night1/'calibration')
    copy([photo/'iraf_phot_summary.json'],night1/'photometry')
    copy([comparison/'METHODS.md'],n2/'comparison')
    copy([base/'interpretation.md',base/'provenance.json',iraf/'README.md',spec/'METHODS.md'],n2/'methods')
    copy([*delivery.glob('*.md'),delivery/'summary.json',ROOT/'PROGRESS.md'],FINAL)
    manifest={}
    for label,folders in STAGES.items():
        files=[file for folder in folders for file in compact(ROOT/folder)]
        if label=='stage08_delivery':
            files.append(ROOT/'lulin_delivery_repo'/'stage08_night1_preflight.py')
        archive=ROOT/(label+'.zip')
        write_zip(archive,files,ROOT)
        manifest[archive.name]=sha256(archive.read_bytes()).hexdigest()
    for label in ('stage09_iraf_software','stage10_iraf','stage11_specreduce'):
        archive=ROOT/(label+'.zip')
        manifest[archive.name]=sha256(archive.read_bytes()).hexdigest()
    (FINAL/'stage_archive_sha256.json').write_text(json.dumps(manifest,indent=2)+'\n')
    files=[file for file in FINAL.rglob('*') if file.is_file()]
    write_zip(ROOT/'Lulin_FINAL_RESULTS.zip',files,ROOT)
    print(f'Final archive contains {len(files)} files')

if __name__=='__main__':
    main()
