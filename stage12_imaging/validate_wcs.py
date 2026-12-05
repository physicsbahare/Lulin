"""Refine the local index solution with Gaia DR3 and validate on reserved stars."""
import csv
import json
from pathlib import Path
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table
from astropy.wcs.utils import fit_wcs_from_points, proj_plane_pixel_scales
import numpy as np
from gaia_pattern import initial_wcs

OUT = Path(__file__).resolve().parent

def main():
    sources = Table.read(OUT/'reference_sources.ecsv')
    x,y = sources['x_centroid'],sources['y_centroid']
    with (OUT/'gaia_dr3.tsv').open() as handle:
        rows = list(csv.DictReader((row for row in handle if row.strip() and not row.startswith('#')), delimiter='\t'))[2:]
    rows = [row for row in rows if row['Source'].strip().isdigit()]
    def values(key):
        return np.array([float(row[key]) if row[key].strip() else np.nan for row in rows])
    ra,dec,pmra,pmdec = map(values,('RA_ICRS','DE_ICRS','pmRA','pmDE'))
    dt = 2026.79 - 2016.
    motion = np.isfinite(pmra)&np.isfinite(pmdec)
    ra[motion] += dt*pmra[motion]/(3.6e6*np.cos(np.deg2rad(dec[motion])))
    dec[motion] += dt*pmdec[motion]/3.6e6
    catalog = SkyCoord(ra*u.deg,dec*u.deg)
    initial = initial_wcs(x,y,catalog,values('Gmag'))
    positions = initial.pixel_to_world(x,y)
    index,sep,_ = positions.match_to_catalog_sky(catalog)
    reverse,_,_ = catalog.match_to_catalog_sky(positions)
    matched = np.flatnonzero((sep.arcsec<2.0)&(reverse[index]==np.arange(len(x)))&motion[index])
    if len(matched)<40:
        raise RuntimeError(f'Only {len(matched)} mutual Gaia matches')
    rng=np.random.default_rng(631)
    # The first 100 detections contributed to the triangle seed and are ineligible for holdout.
    eligible = rng.permutation(matched[matched >= 100])
    reserved = eligible[:len(matched)//4]
    training = matched[~np.isin(matched, reserved)]
    kept=training
    for _ in range(3):
        fit = fit_wcs_from_points((x[kept],y[kept]),catalog[index[kept]],sip_degree=2)
        residual=fit.pixel_to_world(x[kept],y[kept]).separation(catalog[index[kept]]).arcsec
        kept=kept[residual<max(.25,5*np.median(residual))]
    fit = fit_wcs_from_points((x[kept],y[kept]),catalog[index[kept]],sip_degree=2)
    residual = fit.pixel_to_world(x[reserved],y[reserved]).separation(catalog[index[reserved]]).arcsec
    if np.median(residual)>.4 or np.percentile(residual,90)>.85:
        raise RuntimeError('The reference WCS failed Gaia holdout thresholds')
    header = fit.to_header(relax=True)
    header.totextfile(OUT/'reference_wcs.hdr',overwrite=True)
    with (OUT/'astrometry_matches.csv').open('w',newline='') as stream:
        writer=csv.writer(stream)
        writer.writerow(['role','gaia_dr3_source','x_pixel','y_pixel','residual_arcsec'])
        for role, subset in [('fit', kept),('holdout',reserved)]:
            resid=fit.pixel_to_world(x[subset],y[subset]).separation(catalog[index[subset]]).arcsec
            writer.writerows((role,rows[index[i]]['Source'],x[i],y[i],r) for i,r in zip(subset,resid))
    summary=dict(initial_method='Gaia triangle pattern matching',
                 fit_stars=len(kept),holdout_stars=len(reserved),holdout_median_arcsec=np.median(residual),
                 holdout_p90_arcsec=np.percentile(residual,90),pixel_scales_arcsec=list(proj_plane_pixel_scales(fit)*3600))
    (OUT/'astrometry_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(summary)

if __name__=='__main__':
    main()
