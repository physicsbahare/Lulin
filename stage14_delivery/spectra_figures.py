"""Create final two-star detector comparison and pEW summary figures."""
from collections import defaultdict
import csv
from pathlib import Path
from astropy.io import fits
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

OUT=Path(__file__).resolve().parent
WORK=OUT.parent
DATA=Path('/mnt/E_202/lulin data')
BASE=WORK/'stage07_20261205_073735'

def save(fig,name):
    for extension in ('pdf','png'):
        fig.savefig(OUT/f'{name}.{extension}',dpi=200)
    plt.close(fig)

def main():
    raw_root=DATA/'Albert/LOT20261017/HBL'
    corrected_root=DATA/'Calibrated_spectra_Lulin/Calibrated_spectra_Lulin/calibrated_2D'
    fig,axes=plt.subplots(2,2,figsize=(11,6),layout='constrained')
    for label,axs in zip(('G191-B2B','YZ-CMi'),axes):
        base=f'LOT20260911_300_{label}_600-0001-300s'
        raw=fits.getdata(next(raw_root.rglob(base+'.fit')))
        corrected=fits.getdata(corrected_root/(base+'_corrected.fits'))
        trace=np.genfromtxt(WORK/'stage10_iraf'/f'{label}_spectrum.csv',names=True,delimiter=',')
        center=int(np.median(trace['trace_y']))
        low,high=center-130,center+130
        for axis,name,image in zip(axs,['Raw','Detector corrected'],[raw,corrected]):
            cut=image[low:high]
            p1,p2=np.nanpercentile(cut,[8,99.5])
            artist=axis.imshow(cut,origin='lower',aspect='auto',extent=(0,cut.shape[1],low,high),
                               cmap='gray',vmin=p1,vmax=p2)
            axis.set(title=f'{label} · {name}',xlabel='Dispersion pixel',ylabel='Spatial pixel')
            fig.colorbar(artist,ax=axis,label='ADU',shrink=.8)
    save(fig,'raw_corrected_2d')
    baseline=[]
    for row in csv.DictReader((BASE/'G191_B2B_300s_balmer.csv').open()):
        baseline.append(('G191-B2B',row['line'],float(row['pEW_A']),float(row['stat_sigma_A'])))
    for row in csv.DictReader((BASE/'YZ_CMi_final_measurements.csv').open()):
        if row['exposure_s']=='300':
            baseline.append(('YZ CMi',row['line'],float(row['pEW_A']),float(row['formal_stat_sigma_A'])))
    sensitivity=defaultdict(list)
    for row in csv.DictReader((WORK/'stage10_iraf/matched_window_pew.csv').open()):
        # Only complete IRAF estimates define an IRAF window sensitivity range.
        if row['method']=='IRAF_apall_strict' and row['status']=='ok':
            sensitivity[(row['target'],row['line'])].append((float(row['line_halfwidth_A']),float(row['pEW_A'])))
    yz={(row['line']):(float(row['window_min_A']),float(row['window_max_A']))
        for row in csv.DictReader((BASE/'YZ_CMi_final_measurements.csv').open()) if row['exposure_s']=='300'}
    fig,ax=plt.subplots(figsize=(9,4.6),layout='constrained')
    for i,(star,line,ew,error) in enumerate(baseline):
        ax.errorbar(i-.13,ew,yerr=error,fmt='o',capsize=4,color='#173e74',label='Stage 07 ± formal error' if i==0 else None)
        if star=='YZ CMi':
            lo,hi=yz[line]
            ax.vlines(i+.05,lo,hi,color='#173e74',alpha=.6,label='Stage 07 window range' if line=='Halpha' else None)
        ira=sensitivity.get((star.replace(' ','-'),line),[])
        if ira:
            values=[v for _,v in ira]
            ax.vlines(i+.18,min(values),max(values),color='#a63920',lw=2,
                      label='IRAF window range' if i==0 else None)
    labels=[star+'\n'+line.replace('Halpha','Hα').replace('Hbeta','Hβ') for star,line,*_ in baseline]
    ax.axhline(0,color='.65',lw=.8)
    ax.set(xticks=range(len(labels)),xticklabels=labels,ylabel='Emission-positive pEW (Å)',title='Primary 300 s Balmer measurements')
    ax.legend()
    save(fig,'primary_pew')

if __name__=='__main__':
    main()
