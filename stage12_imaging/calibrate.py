"""Calibrate LOT frames with exposure-matched raw darks and normalized flats."""
import csv
import json
from pathlib import Path
from collections import Counter

from astropy.io import fits
from astropy.stats import sigma_clipped_stats
from astropy.time import Time
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from photutils.detection import DAOStarFinder

OUT = Path(__file__).resolve().parent
NIGHT = Path('/mnt/E_202/lulin data/Albert/LOT20261016')
CONFIG = ('CAMERA', 'DETECTOR', 'NAXIS1', 'NAXIS2', 'XBINNING', 'YBINNING',
          'XORGSUBF', 'YORGSUBF', 'GAIN')

def write_csv(path, rows):
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

def load(path):
    return fits.getdata(path).astype(np.float32)

def robust_scale(data):
    return float(1.4826*np.median(np.abs(data-np.median(data))))

def main():
    science = sorted((NIGHT/'Huy_Bahareh_Lin').rglob('*.fits'))
    ref = fits.getheader(science[0])
    out_frames = OUT/'calibrated'
    out_frames.mkdir(exist_ok=True)
    manifest, errors = [], []
    def compatible(h, allow_missing_temp=False):
        temperature = h.get('CCD-TEMP', h.get('SET-TEMP'))
        return (all(h.get(key) == ref.get(key) for key in CONFIG)
                and (allow_missing_temp if temperature is None else abs(temperature-ref['CCD-TEMP']) <= 2))
    groups = {'bias': [], 'dark5': [], 'dark90': [], 'flat': []}
    candidates = list((NIGHT/'bias-dark').rglob('*.fts')) + list((OUT/'inputs').rglob('*.fts'))
    for path in sorted(candidates):
        header = fits.getheader(path)
        kind, exp = header['IMAGETYP'], header['EXPTIME']
        group = {('BIAS', 0): 'bias', ('DARK', 5): 'dark5', ('DARK', 90): 'dark90'}.get((kind, exp))
        if kind == 'FLAT' and exp == 5 and header.get('FILTER') == ref['FILTER']:
            group = 'flat'
        used = group is not None and compatible(header)
        if used:
            groups[group].append(path)
        manifest.append(dict(path=str(path), kind=kind, exptime=exp, filter=header.get('FILTER'),
                             temperature=header.get('CCD-TEMP'), compatible=compatible(header),
                             used=used, group=group))
    write_csv(OUT/'calibration_manifest.csv', manifest)
    bias, dark5, dark90 = (np.median(np.stack([load(path) for path in groups[key]]), axis=0)
                           for key in ('bias', 'dark5', 'dark90'))
    flat_stack, flat_rows = [], []
    for path in groups['flat']:
        raw = load(path)
        flat = raw-dark5
        normalization = float(np.median(flat))
        flat_rows.append(dict(path=path.name, corrected_median=normalization,
                              saturated_pixels=int((raw >= 65000).sum())))
        if normalization <= 0 or (raw >= 65000).mean() > .001:
            errors.append(f'Flat excluded: {path.name}')
            continue
        flat_stack.append(np.where(raw < 65000, flat/normalization, np.nan))
    flat = np.nanmedian(np.stack(flat_stack), axis=0)
    dark_signal = dark90-bias
    hot = dark_signal > np.median(dark_signal)+max(25, 10*robust_scale(dark_signal))
    bad = hot | ~np.isfinite(flat) | (flat < .5) | (flat > 1.5)
    for name, array in [('bias',bias),('dark5_raw',dark5),('dark90_raw',dark90),('flat',flat),('bad_pixel',bad.astype('uint8'))]:
        fits.writeto(OUT/f'master_{name}.fits', array, overwrite=True)
    write_csv(OUT/'flat_qc.csv', flat_rows)
    frame_rows = []
    for path in science:
        raw, header = fits.getdata(path, header=True)
        if (not compatible(header, allow_missing_temp=True) or header['EXPTIME'] != 90 or header['FILTER'] != ref['FILTER']):
            errors.append(f'Science excluded: {path.name}')
            continue
        data = np.full(raw.shape, np.nan, dtype='float32')
        np.divide(raw-dark90, flat, out=data, where=~bad & (raw < 65000))
        start = Time(header['DATE-OBS']+'T'+header['TIME-OBS'], scale='utc').jd
        if abs(start-header['JD'])*86400 > 1:
            errors.append(f'JD inconsistent: {path.name}')
            continue
        _, sky, rms = sigma_clipped_stats(data[::4,::4], mask=~np.isfinite(data[::4,::4]))
        frame_rows.append(dict(path=path.name, jd_start_utc=start, jd_mid_utc=start+45/86400,
                               sky_adu=float(sky), sky_rms_adu=float(rms), airmass=header['AIRMASS'],
                               saturated_pixels=int((raw >= 65000).sum()),
                               temperature=header.get('CCD-TEMP'), setpoint=header.get('SET-TEMP')))
        fits.writeto(out_frames/path.name, data, header=header, overwrite=True)
    write_csv(OUT/'frame_qc.csv', frame_rows)
    fig, axes = plt.subplots(1, 3, figsize=(12, 4), layout='constrained')
    for axis, name, array in zip(axes, ['Master bias (ADU)','90 s dark minus bias (ADU)','Normalized r′ flat'],
                                 [bias,dark_signal,flat]):
        image=axis.imshow(array, origin='lower', cmap='gray', vmin=np.nanpercentile(array,2), vmax=np.nanpercentile(array,98))
        axis.set(title=name, xlabel='Detector x (px)')
        fig.colorbar(image, ax=axis, shrink=.7)
    for ext in ('pdf','png'):
        fig.savefig(OUT/f'master_diagnostics.{ext}', dpi=180)
    plt.close(fig)
    # Select a reference using sky and source quality, independent of target variability.
    references = sorted(frame_rows, key=lambda row: row['sky_adu'])
    if not references:
        raise RuntimeError('No calibrated science images')
    ref_row = references[len(references)//4]
    data = fits.getdata(out_frames/ref_row['path'])
    sky, rms = ref_row['sky_adu'], ref_row['sky_rms_adu']
    sources = DAOStarFinder(8*rms, 4, exclude_border=True)(np.nan_to_num(data-sky))
    sources.sort('flux', reverse=True)
    sources.write(OUT/'reference_sources.ecsv', overwrite=True)
    fig, axes = plt.subplots(1, 2, figsize=(10, 5), layout='constrained')
    for axis, name, array in zip(axes, ['Raw (ADU)','Dark- and flat-corrected (ADU)'],
                                 [load(science[0].parent/ref_row['path']), data]):
        axis.imshow(array, origin='lower', cmap='gray', vmin=np.nanpercentile(array,10), vmax=np.nanpercentile(array,99.8))
        axis.set(title=name, xlabel='Detector x (px)', ylabel='Detector y (px)')
    for ext in ('pdf','png'):
        fig.savefig(OUT/f'raw_calibrated.{ext}', dpi=180)
    plt.close(fig)
    summary = dict(status='PASS' if len(frame_rows)==len(science) else 'PARTIAL',
                   calibrated=len(frame_rows), reference=ref_row['path'], source_count=len(sources),
                   masters={key: len(value) for key,value in groups.items()},
                   dark_signal_median_adu=float(np.median(dark_signal)),
                   hot_pixels=int(hot.sum()), bad_pixels=int(bad.sum()),
                   median_flat=float(np.nanmedian(flat)),
                   missing_science_temperature=sum(row['temperature'] is None for row in frame_rows),
                   errors=errors)
    (OUT/'summary.json').write_text(json.dumps(summary, indent=2)+'\n')
    print(summary)

if __name__ == '__main__':
    main()
