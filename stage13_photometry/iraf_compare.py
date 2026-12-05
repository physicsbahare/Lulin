"""Cross-check accepted light-curve apertures with IRAF apphot phot."""
import json
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd

OUT=Path(__file__).resolve().parent
CAL=OUT.parent/'stage12_imaging'
IRAF=OUT.parent/'stage09_software/irafcl_local.sh'

def main():
    summary=json.loads((OUT/'summary.json').read_text())
    source_ids=[summary['target'],summary['checks'],*summary['comparison_stars']]
    lightcurve=pd.read_csv(OUT/'light_curve.csv').set_index('path')
    points=pd.read_csv(OUT/'aperture_measurements.csv')
    points=points[(points.factor==summary['aperture_fwhm_factor'])&points.path.isin(lightcurve.index)]
    data=OUT/'iraf_measurements_validated'
    data.mkdir(exist_ok=False)
    commands=['digiphot','apphot','datapars.epadu=0.92','datapars.readnoise=7.27',
              'datapars.exposure="EXPTIME"','centerpars.calgorithm="none"',
              'fitskypars.salgorithm="median"','fitskypars.snreject=5']
    for i,(file,rows) in enumerate(points.groupby('path')):
        rows=rows.set_index('source').loc[source_ids]
        coords=data/f'coords_{i:03d}.txt'
        np.savetxt(coords,rows[['x','y']].to_numpy()+1,fmt='%.7f')
        first=rows.iloc[0]
        commands.extend([
            f'fitskypars.annulus={first.annulus_inner:.7f}',
            f'fitskypars.dannulus={first.annulus_outer-first.annulus_inner:.7f}',
            f'photpars.apertures="{first.radius:.7f}"',
            f'phot("{CAL}/calibrated/{file}", coords="{coords.name}", output="phot_{i:03d}.mag", interactive=no, verify=no, update=no, verbose=no)',
            f'txdump("phot_{i:03d}.mag", "ID,FLUX,PIER,SIER", "yes", headers=no, parameters=no, > "flux_{i:03d}.txt")'
        ])
    run=data/'phot.cl'
    run.write_text('\n'.join([*commands,'logout','']))
    with (OUT/'iraf_phot.log').open('w') as log:
        subprocess.run([str(IRAF),'-f',run.name],cwd=data,stdout=log,stderr=subprocess.STDOUT,timeout=240,check=True)
    results=[]
    for i,(file,rows) in enumerate(points.groupby('path')):
        dump=data/f'flux_{i:03d}.txt'
        if not dump.exists():
            continue
        python_flux=rows.set_index('source').flux
        for line in dump.read_text().splitlines():
            index,flux,phot_error,sky_error=line.split()
            source=source_ids[int(index)-1]
            results.append(dict(path=file,source=source,iraf_flux=np.nan if flux=='INDEF' else float(flux),
                                iraf_phot_error=int(phot_error) if phot_error.isdigit() else -1,
                                iraf_sky_error=int(sky_error) if sky_error.isdigit() else -1,photutils_flux=python_flux[source]))
    result=pd.DataFrame(results)
    if result.empty:
        raise RuntimeError('IRAF phot returned no photometry. Inspect iraf_phot.log.')
    result.to_csv(OUT/'iraf_aperture_comparison.csv',index=False)
    valid=result[(result.iraf_phot_error==0)&(result.iraf_sky_error==0)&(result.iraf_flux>0)]
    fluxes=valid.pivot(index='path',columns='source',values='iraf_flux').dropna()
    mags=-2.5*np.log10(fluxes)
    diff=mags[summary['target']]-mags[summary['comparison_stars']].mean(axis=1)
    python=lightcurve.loc[diff.index,'target_mag']
    delta=diff-python
    delta-=delta.median()
    pd.DataFrame({'iraf_differential_mag':diff-diff.median(),'photutils_differential_mag':python-python.median(),
                  'iraf_minus_photutils_centered_mag':delta}).to_csv(OUT/'iraf_light_curve_check.csv')
    report=dict(complete_frames=len(delta),rms_differential_mag=float(np.sqrt(np.mean(delta**2))),
                p90_absolute_differential_mag=float(np.percentile(abs(delta),90)))
    (OUT/'iraf_phot_summary.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report)

if __name__=='__main__':
    main()
