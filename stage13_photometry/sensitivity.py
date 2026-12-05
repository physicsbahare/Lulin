"""Test the target peak against aperture radius, night halves, and harmonic model."""
import json
from pathlib import Path
from astropy.timeseries import LombScargle
import numpy as np
import pandas as pd

out=Path(__file__).resolve().parent
summary=json.loads((out/'summary.json').read_text())
light=pd.read_csv(out/'light_curve.csv').set_index('path')
measurement=pd.read_csv(out/'aperture_measurements.csv')
target=summary['target']
comparisons=summary['comparison_stars']
freq=np.linspace(1/(2*light.minutes.max()),1/8,6500)
rows=[]
for factor,block in measurement.groupby('factor'):
    flux=block.pivot(index='path',columns='source',values='flux').reindex(light.index)[[target,*comparisons]]
    valid=(flux>0).all(axis=1)
    mags=-2.5*np.log10(flux[valid])
    y=mags[target]-mags[comparisons].mean(axis=1)
    t=light.loc[valid,'minutes'].to_numpy()
    e=light.loc[valid,'target_error'].to_numpy()
    ls=LombScargle(t,y,e)
    peak=1/freq[np.argmax(ls.power(freq,method='cython'))]
    rows.append(dict(scenario=f'aperture {factor:.1f} FWHM',frames=len(y),peak_min=peak,
                     residual_rms_mag=np.std(y-ls.model(t,1/peak))))
for scenario,df in [('omit first fifth',light.iloc[len(light)//5:]),
                    ('omit last fifth',light.iloc[:-len(light)//5]),('two harmonics',light)]:
    t,y,e=(df[column].to_numpy() for column in ('minutes','target_mag','target_error'))
    ls=LombScargle(t,y,e,nterms=2 if scenario=='two harmonics' else 1)
    peak=1/freq[np.argmax(ls.power(freq))]
    rows.append(dict(scenario=scenario,frames=len(df),peak_min=peak,residual_rms_mag=np.std(y-ls.model(t,1/peak))))
pd.DataFrame(rows).to_csv(out/'period_sensitivity.csv',index=False)
print(pd.DataFrame(rows).to_string(index=False))
