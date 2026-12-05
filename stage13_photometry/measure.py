"""Register calibrated frames and measure multi-aperture stellar photometry."""
import csv
import json
from pathlib import Path

from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.stats import sigma_clip
from astropy.table import Table
from astropy.wcs import WCS
import astropy.units as u
import numpy as np
from photutils.aperture import CircularAperture, CircularAnnulus
from photutils.detection import DAOStarFinder
from scipy.optimize import least_squares
from scipy.spatial import cKDTree

OUT = Path(__file__).resolve().parent
CAL = OUT.parent/'stage12_imaging'
TARGET = SkyCoord('00h01m47.5s +53d23m18.7s', frame='icrs')
APERTURES = (1.0, 1.3, 1.6, 1.9)
GAIN, READ_NOISE = .92, 7.27

def write_csv(name, rows):
    with (OUT/name).open('w', newline='') as stream:
        writer = csv.DictWriter(stream, list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

def positions(table):
    return np.column_stack([table['x_centroid'], table['y_centroid']])

def registration(ref, measured):
    offsets = (measured[:80,None,:]-ref[None,:80,:]).reshape(-1,2)
    bins = np.round(offsets/4).astype(int)
    unique, counts = np.unique(bins, axis=0, return_counts=True)
    shift = 4*unique[np.argmax(counts)]
    basis = np.column_stack([ref, np.ones(len(ref))])
    tree = cKDTree(measured)
    xy = ref + shift
    for radius in (7, 3, 1.5):
        distance, index = tree.query(xy)
        used = distance < radius
        if used.sum() < 25:
            raise ValueError(f'Only {used.sum()} registration matches at radius {radius}')
        transform = np.linalg.lstsq(basis[used], measured[index[used]], rcond=None)[0]
        xy = basis@transform
    rms = float(np.sqrt(np.mean(np.sum((xy[used]-measured[index[used]])**2, axis=1))))
    return transform, int(used.sum()), rms

def psf_width(data, x, y):
    ix, iy = map(round, (x,y))
    patch = data[iy-6:iy+7,ix-6:ix+7]
    if patch.shape != (13,13) or not np.isfinite(patch).all():
        return np.nan
    yy, xx = np.mgrid[-6:7,-6:7]
    sky = np.median(patch)
    def residual(par):
        amp, cx, cy, sx, sy, bg = par
        return (amp*np.exp(-.5*((xx-cx)/sx)**2-.5*((yy-cy)/sy)**2)+bg-patch).ravel()
    if patch.max() <= sky:
        return np.nan
    par = least_squares(residual, [patch.max()-sky, 0, 0, 1.7, 1.7, sky],
                        bounds=([0,-2,-2,.6,.6,-np.inf],[np.inf,2,2,5,5,np.inf])).x
    return 2.355*np.sqrt(par[3]*par[4])

def aperture(data, flat, x, y, radius, inner, outer):
    annulus = CircularAnnulus((x,y), inner, outer).to_mask(method='center')
    sky_data = annulus.get_values(data)
    sky_data = sky_data[np.isfinite(sky_data)]
    sky = sigma_clip(sky_data, sigma=3, maxiters=5, masked=True).compressed()
    mask = CircularAperture((x,y), radius).to_mask(method='exact')
    area = float(mask.data.sum())
    patch = mask.cutout(data, fill_value=np.nan)
    flat_patch = mask.cutout(flat, fill_value=np.nan)
    active = mask.data > 0
    if patch is None or len(sky) < .5*annulus.data.sum() or not np.isfinite(patch[active]).all():
        return np.nan, np.nan
    pixels, weights = patch[active], mask.data[active]
    background = np.median(sky)
    flux = np.dot(weights,pixels-background)
    sky_var = np.var(sky, ddof=1)
    source_var = np.maximum(0,pixels-background)/(GAIN*flat_patch[active])
    variance = np.dot(weights**2, sky_var+source_var) + area**2*np.pi/2*sky_var/len(sky)
    return float(flux), float(np.sqrt(variance))

def main():
    ref_name = json.loads((CAL/'summary.json').read_text())['reference']
    ref = Table.read(CAL/'reference_sources.ecsv')
    xy = positions(ref)
    header = fits.Header.fromtextfile(CAL/'reference_wcs.hdr')
    wcs = WCS(header)
    skycoord = wcs.pixel_to_world(*xy.T)
    sep = skycoord.separation(TARGET).arcsec
    target = int(np.argmin(sep))
    if sep[target] > 1.25 or np.sum(sep < 2.0) != 1:
        raise RuntimeError(f'Target identification ambiguous: nearest is {sep[target]:.3f} arcsec')
    nearest = cKDTree(xy).query(xy, k=2)[0][:,1]
    candidates = np.flatnonzero((nearest >= 18) & (xy.min(axis=1)>80) & (xy.max(axis=1)<1968)
                  & (ref['flux'] > 0.55*ref['flux'][target]) & (ref['flux'] < 8*ref['flux'][target]))
    candidates = candidates[candidates != target][:65]
    selected = np.r_[target,candidates]
    width_sample = np.flatnonzero((nearest > 18) & (xy.min(axis=1)>75) & (xy.max(axis=1)<1973))[:32]
    flat = fits.getdata(CAL/'master_flat.fits')
    frame_rows = list(csv.DictReader((CAL/'frame_qc.csv').open()))
    measurements = []
    for row in frame_rows:
        data = fits.getdata(CAL/'calibrated'/row['path'])
        sky, rms = map(float,(row['sky_adu'],row['sky_rms_adu']))
        try:
            stars = DAOStarFinder(9*rms, 4, exclude_border=True)(np.nan_to_num(data-sky))
            stars.sort('flux', reverse=True)
            transform, count, astrom_rms = registration(xy[:180], positions(stars[:400]))
        except (ValueError, AttributeError) as exc:
            row.update(status=str(exc), ncrossmatch=0, registration_rms=np.nan, fwhm=np.nan, dx=np.nan, dy=np.nan)
            continue
        newxy = np.column_stack([xy,np.ones(len(xy))])@transform
        widths = np.array([psf_width(data,*newxy[i]) for i in width_sample])
        fwhm = float(np.nanmedian(widths))
        shift = np.median(newxy-xy,axis=0)
        usable = np.isfinite(fwhm) and 1.5 < fwhm < 9.5 and astrom_rms < .9
        row.update(status='ok' if usable else 'PSF or registration QC', ncrossmatch=count,
                   registration_rms=astrom_rms, fwhm=fwhm, dx=shift[0], dy=shift[1])
        if not usable:
            continue
        for i in selected:
            x,y = newxy[i]
            inner,outer = max(12,2.7*fwhm),max(18,3.8*fwhm)
            if min(x,y) < outer+1 or max(x,y)>2046-outer:
                continue
            for factor in APERTURES:
                flux, error = aperture(data,flat,x,y,factor*fwhm,inner,outer)
                measurements.append(dict(path=row['path'], source=i, x=x,y=y, factor=factor,
                                         radius=factor*fwhm, annulus_inner=inner, annulus_outer=outer,
                                         flux=flux, flux_error=error))
    write_csv('registration_qc.csv',frame_rows)
    write_csv('aperture_measurements.csv',measurements)
    write_csv('sources.csv',[dict(source=i, target=i==target, x=xy[i,0],y=xy[i,1],
                                  ra=skycoord[i].ra.deg,dec=skycoord[i].dec.deg,
                                  literature_sep_arcsec=sep[i],neighbor_px=nearest[i]) for i in selected])
    print(dict(target=target, match_sep_arcsec=sep[target], target_nearest_neighbor_px=nearest[target],
               reference=ref_name, good_registrations=sum(row['status']=='ok' for row in frame_rows),
               candidate_comparisons=len(candidates)))

if __name__ == '__main__':
    main()
