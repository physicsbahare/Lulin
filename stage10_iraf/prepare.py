"""Stage 10 preparation. All IRAF work takes place on derived scratch FITS copies."""
import csv
import json
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits

DATA = Path('/mnt/E_202/lulin data')
HERE = Path(__file__).resolve().parent
WORK = HERE / 'scratch'
CROP = (1300, 1651)
TARGETS = {'g191': 'G191-B2B', 'yz': 'YZ-CMi'}

def unique(directory, pattern):
    result = list(directory.glob(pattern))
    if len(result) != 1:
        raise ValueError((pattern, result))
    return result[0]

def prepare(path, output, sky_fill):
    with fits.open(path) as hdus:
        header = hdus[0].header.copy()
        image = hdus[0].data[slice(*CROP)].copy()
        dq = hdus['DQ'].data[slice(*CROP)]
        header['DISPAXIS'] = 1
        header['LTV2'] = 0.0
        header['HISTORY'] = f'Rows {CROP[0]}:{CROP[1]} of delivered corrected image, zero indexed.'
        valid = np.isfinite(image) & (dq == 0)
        # IRAF cannot trace or sum undefined pixels. The scratch fill is a
        # numerical placeholder. Apertures intersecting these pixels are flagged
        # independently from the source DQ and excluded from strict science.
        with np.errstate(invalid='ignore'):
            filler = np.nanmedian(np.where(valid, image, np.nan), axis=0)
        filler = np.nan_to_num(filler, nan=0.0)
        image = np.where(valid, image, filler if sky_fill else 0.0)
        fits.writeto(output, image, header, overwrite=True)
        return {key: header.get(key) for key in
                ('DATE-OBS','TIME-OBS','EXPTIME','INSTRUME','DETECTOR','CAMERA','XBINNING',
                 'YBINNING','CCD-TEMP','GAIN','EGAIN','RDNOISE','DISPAXIS')}

def main():
    WORK.mkdir(exist_ok=True)
    for directory in ('database', 'uparm'):
        (WORK / directory).mkdir(exist_ok=True)
    two = unique(DATA, 'Calibrated_spectra_Lulin/**/calibrated_2D')
    one = two.parent / 'calibrated_1D'
    cal = two.parent / 'calibration'
    raw_root = DATA / 'Albert/LOT20261017/HBL'
    inputs = []
    arc = unique(two, '*30_calibration_600-*_corrected.fits')
    inputs.append(dict(kind='arc', path=str(arc), header=prepare(arc, WORK/'lamp.fits', True)))
    raw_arc = unique(raw_root, '**/'+arc.name.replace('_corrected.fits','.fit'))
    raw_data = fits.getdata(raw_arc)
    inputs[-1].update(raw_path=str(raw_arc), raw_saturated_pixels_full=int(np.sum(raw_data>=65000)),
                      raw_peak_adu_crop=int(np.max(raw_data[slice(*CROP)])))
    with fits.open(arc) as hdus:
        arc_dq = hdus['DQ'].data[slice(*CROP)]
        inputs[-1]['saturated_pixels_crop'] = int(np.count_nonzero(arc_dq & 4))
    arc_rows = list(csv.DictReader((cal/'arc_identifications.csv').open()))
    for short, target in TARGETS.items():
        path = unique(two, f'*300_{target}_*300s_corrected.fits')
        delivered = unique(one, f'*300_{target}_*300s_spectrum.fits')
        raw_path = unique(raw_root, '**/'+path.name.replace('_corrected.fits','.fit'))
        inputs.append(dict(kind='science', target=target, path=str(path), raw_path=str(raw_path), delivered=str(delivered),
                           header=prepare(path, WORK/f'{short}.fits', True)))
        name = path.name.replace('_corrected.fits', '.fit')
        refs = [row for row in arc_rows if row['raw'] == name]
        if len(refs) < 20:
            raise RuntimeError(f'{target} arc references unavailable')
        (WORK/f'{short}_fit_lines.dat').write_text(''.join(
            f'{row["reference_air_A"]}\n' for row in refs if row['role'] == 'fit'))
    (HERE/'input_manifest.json').write_text(json.dumps(inputs, indent=2)+'\n')

if __name__ == '__main__':
    main()
