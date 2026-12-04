"""Reproduce MSD tutorial diagnostics from the saved molecular-example curves."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from msd_blocks import checked_diffusion_fit


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    if args.output.exists():parser.error('Choose a fresh output directory')
    windows=[(20,100),(100,250),(250,500),(20,500)]
    datasets=[('bulk_water','Bulk water',ROOT/'examples/tip3p_1ns/sampling_results/msd_comparison.csv'),
              ('cellulose_water','Water in cellulose',ROOT/'examples/cellulose_water_10wt/sampling_results/msd_comparison.csv')]
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    rows=[];sources={}
    fig,axes=plt.subplots(3,2,figsize=(11,10),layout='constrained')
    for column,(name,label,path) in enumerate(datasets):
        data=np.genfromtxt(path,delimiter=',',names=True)
        sources[str(path.relative_to(ROOT))]=hashlib.sha256(path.read_bytes()).hexdigest()
        time=data['lag_ps'];positive=time>0
        for method,key,color,offset in [('all_origins','all_half_msd_angstrom2','#bf6a19',-.12),
                                        ('fixed_origins','fixed_half_msd_angstrom2','#007f73',.12)]:
            keep=np.isfinite(data[key])
            axes[0,column].loglog(time[keep & positive],data[key][keep & positive],color=color,label=method.replace('_',' '))
            for index,window in enumerate(windows):
                stop = window[1]
                last = float(time[keep][-1])
                if stop > last:
                    # DCD header precision puts the nominal 500 ps endpoint slightly below 500.
                    if stop - last > max(1e-8, float(np.diff(time).mean()) * 1e-3):
                        raise ValueError("Requested window exceeds retained lag range")
                    stop = last
                fit=checked_diffusion_fit(time[keep],data[key][keep],'xyz',(window[0], stop))
                rows.append({'dataset':name,'method':method,'requested_start_ps':window[0],
                             'requested_stop_ps':window[1],**fit})
                local=fit['local_loglog_slopes']
                axes[1,column].plot([index+offset]*2,[min(local),max(local)],color=color,lw=2)
                axes[1,column].scatter(index+offset,fit['loglog_slope'],color=color,s=22)
        axes[0,column].set(title=label,xlabel='Lag (ps)',ylabel='MSD (Å²)')
        axes[0,column].legend(fontsize=8)
        axes[1,column].axhspan(.9,1.1,color='gray',alpha=.15)
        axes[1,column].axhline(1,color='gray',ls='--',lw=1)
        axes[1,column].set(xticks=range(4),xticklabels=['20–100','100–250','250–500','20–500'],
                           xlabel='Requested window (ps)',ylabel='Log–log slope α',
                           title='Global slope (dots), local slope range (lines)')
        axes[2,column].semilogy(time,data['all_origins_per_atom'],color='#bf6a19',label='all origins')
        keep=np.isfinite(data['fixed_origins_per_atom'])
        axes[2,column].semilogy(time[keep],data['fixed_origins_per_atom'][keep],color='#007f73',label='fixed origins')
        axes[2,column].set(xlabel='Lag (ps)',ylabel='Origins per oxygen',title='Counts describe sampling support, not independence')
        axes[2,column].legend(fontsize=8)
    fig.suptitle('MSD tutorial: compute → inspect sampling → screen the regime → report or withhold D')
    args.output.mkdir(parents=True)
    for suffix in ('png','pdf'):fig.savefig(args.output/f'tutorial_diagnostics.{suffix}',dpi=180)
    plt.close(fig)
    summary={'scope':'molecular examples only; saved-curve reanalysis, no new trajectory simulation',
             'source_csv_sha256':sources,
             'implementation_sha256':hashlib.sha256((ROOT/'msd_blocks.py').read_bytes()).hexdigest(),
             'tutorial_script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
             'numpy_version':np.__version__,'matplotlib_version':matplotlib.__version__,
             'criterion':'global and three local log-log slopes in [0.9,1.1]; at least nine points',
             'fits':rows}
    (args.output/'tutorial_summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    with (args.output/'tutorial_fits.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader()
        writer.writerows({k:json.dumps(v) if isinstance(v,list) else v for k,v in row.items()} for row in rows)
    table=[r'\begin{table}[ht]',r'\centering',r'\small',
           r'\caption{Fixed-origin tutorial fits. R-squared describes a linear-MSD fit; the slope screen also checks three local intervals. Withheld means the configured criterion fails in that requested window.}',
           r'\label{tab:tutorial}',r'\begin{tabular}{llrrl}',r'\toprule',
           r'System & Window (ps) & $\alpha$ & $R^2$ & $D$ (cm$^2$/s) \\',r'\midrule']
    for row in rows:
        if row['method']!='fixed_origins':continue
        label='Bulk water' if row['dataset']=='bulk_water' else 'Cellulose--water'
        d=row['D_cm2_per_s']
        coefficient='Withheld' if d is None else f'${d/1e-5:.4f}\\times10^{{-5}}$'
        alpha='--' if row['loglog_slope'] is None else f"{row['loglog_slope']:.3f}"
        r2='--' if row['r_squared'] is None else f"{row['r_squared']:.5f}"
        table.append(f"{label} & {row['requested_start_ps']}--{row['requested_stop_ps']} & {alpha} & {r2} & {coefficient}"+r' \\')
    table += [r'\bottomrule',r'\end{tabular}',r'\end{table}']
    (args.output/'tutorial_table.tex').write_text('\n'.join(table)+'\n')
    for name,_,_ in datasets:
        selected=[row for row in rows if row['dataset']==name]
        print(name,':',sum(row['D_cm2_per_s'] is not None for row in selected),'of',len(selected),'windows pass')


if __name__=='__main__':main()
