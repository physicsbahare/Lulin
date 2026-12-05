from collections import Counter
import csv
import json
from pathlib import Path
import platform
import shutil
from zipfile import ZipFile
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS

out = Path(__file__).resolve().parent
root = Path('/mnt/E_202/lulin data')
keys = 'OBJECT IMAGETYP INSTRUME CCD-TEMP SET-TEMP EXPTIME FILTER NAXIS1 NAXIS2 XBINNING YBINNING DATE-OBS TIME-OBS DATE-END TIMESYS RA DEC GAIN EGAIN RDNOISE'.split()
rows, errors = [], []
for directory in ('Albert/LOT20261016', 'Albert/flat'):
    for path in sorted((root / directory).rglob('*')):
        if path.suffix.lower() not in ('.fits', '.fts', '.fit'):
            continue
        try:
            header = fits.getheader(path)
            wcs = WCS(header).has_celestial if all(k in header for k in ('CRPIX1','CRPIX2','CRVAL1','CRVAL2')) and ('CD1_1' in header or 'CDELT1' in header) else False
            rows.append(dict(path=str(path.relative_to(root)), wcs=wcs,
                             **{key: header.get(key) for key in keys}))
        except Exception as exc:
            errors.append(dict(path=str(path), error=repr(exc)))
with (out / 'input_manifest.csv').open('w') as stream:
    writer = csv.DictWriter(stream, ['path', 'wcs', *keys])
    writer.writeheader()
    writer.writerows(rows)
science = [row for row in rows if '/Huy_Bahareh_Lin/' in row['path']]
times = sorted(Time(row['DATE-OBS']+'T'+row['TIME-OBS'], scale='utc') for row in science)
archives = {}
for path in sorted(out.parent.glob('stage0[1-7]_*.zip')):
    with ZipFile(path) as archive:
        archives[path.name] = archive.testzip()
configs = Counter(tuple(row[key] for key in keys[:11]) for row in rows)
summary = dict(host=platform.node(), free_bytes=shutil.disk_usage(out).free,
               science=len(science), science_with_wcs=sum(row['wcs'] for row in science),
               start_span_min=(times[-1]-times[0]).to_value('min'),
               local_flat_directory=(root/'Albert/flat').is_dir(),
               archive_bad_members=archives, header_errors=len(errors),
               configurations=[dict(zip(keys[:11], config), count=count) for config, count in configs.items()])
(out/'summary.json').write_text(json.dumps(summary, indent=2)+'\n')
(out/'errors.json').write_text(json.dumps(errors, indent=2)+'\n')
print({key: value for key, value in summary.items() if key != 'configurations'})
