"""Reproduce MSD tutorial diagnostics from the saved water and ethanol curves."""
import csv
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
OUTPUT_DIR = ROOT / "reader-results"
sys.path.insert(0,str(ROOT))
from msd_fitting import checked_diffusion_fit


TABLE_LAGS = (100, 250, None, 750, None)  # ps; the first None is the shared endpoint L, the second is N-1
FULL, STOPPED, FIXED = '#8c8c8c', '#1f5fa8', '#e07b00'


def origin_sets(data):
    """Check two origin modes plus a full-range diagnostic, using frame counts rather than nominal times.

    All origins: full-range diagnostic: N-lag origins at each lag 0..N-1.
    All origins: to maximum lag: the same values and the same N-lag counts, for lags 0..L.
    Fixed origins: to maximum lag: the same first K=N-L origins at every lag 0..L.
    """
    n = len(data)
    lag = np.arange(n)
    kept = np.isfinite(data['fixed_half_msd_angstrom2'])
    last = int(np.flatnonzero(kept)[-1])
    k = n - last
    full, cropped, fixed = (data[key] for key in ('all_full_msd_angstrom2', 'all_half_msd_angstrom2',
                                                 'fixed_half_msd_angstrom2'))
    if last != n // 2 or not np.array_equal(kept, lag <= last) or not np.array_equal(np.isfinite(cropped), kept):
        raise ValueError('Retained lags must be 0..L with L = N//2')
    if not np.array_equal(data['all_origins_per_atom'], n - lag):
        raise ValueError('All-origin counts must be N-lag')
    if not np.all(data['fixed_origins_per_atom'][kept] == k):
        raise ValueError('Fixed-origin counts must all be K=N-L')
    if not np.array_equal(cropped[kept], full[kept]):
        raise ValueError('Stopping at half must not change a retained value')
    if not np.isclose(fixed[last], full[last], rtol=1e-10, atol=0):
        raise ValueError('Both estimators use identical origins at lag L and must agree')
    percent = 100 * (fixed[1:last + 1] / full[1:last + 1] - 1)
    largest = int(np.argmax(np.abs(percent)))
    return {'frames_N': n, 'maximum_lag_frames_L': last, 'fixed_origins_K': k,
            'maximum_lag_ps': float(data['lag_ps'][last]), 'longest_possible_lag_ps': float(data['lag_ps'][-1]),
            'all_origins_at_first_positive_lag': n - 1, 'all_origins_at_L': n - last,
            'cropped_minus_full_max_abs_angstrom2': float(np.max(np.abs(cropped[kept] - full[kept]))),
            'fixed_minus_all_at_L_angstrom2': float(fixed[last] - full[last]),
            'largest_fixed_minus_all_percent': float(percent[largest]),
            'lag_of_largest_difference_ps': float(data['lag_ps'][1 + largest])}


def draw_origin_sets(plt, loaded, output):
    """One row per system: MSD on the left, contributing origins on the right."""
    fig, axes = plt.subplots(2, 2, figsize=(10, 7.4), layout='constrained')
    for (ax, counts), (name, label, data) in zip(axes, loaded):
        kept = np.isfinite(data['fixed_half_msd_angstrom2'])
        last = int(np.flatnonzero(kept)[-1])
        time, origins = data['lag_ps'], data['all_origins_per_atom']
        for panel, full, fixed in ((ax, data['all_full_msd_angstrom2'], data['fixed_half_msd_angstrom2']),
                                   (counts, origins, data['fixed_origins_per_atom'])):
            # The full-range all-origin diagnostic coincides with retained all-origin values.
            panel.plot(time, full, color=FULL, lw=2, label='All origins: full-range diagnostic')
            panel.plot(time[kept], full[kept], color=STOPPED, lw=2, label='All origins: to maximum lag')
            panel.plot(time[kept], fixed[kept], color=FIXED, lw=2, ls=(0, (4, 2)), label='Fixed origins: to maximum lag')
            panel.plot(time[last], full[last], 'o', color='black', ms=5, zorder=5, label='Lag L: both modes agree')
            panel.set(xlabel='Lag (ps)', xlim=(0, 1010), ylim=(0, None))
        ax.set(title=f'{label}: MSD', ylabel='MSD (Å²)')
        counts.set(title=f'{label}: origins used at each lag', ylabel='Time origins per molecule')
    axes[0, 0].legend(fontsize=8, loc='upper left', frameon=False)
    for suffix in ('png', 'pdf'):
        fig.savefig(output / f'origin_sets.{suffix}', dpi=180)
    plt.close(fig)


def origin_table(loaded):
    table = [r'\begin{table}[ht]', r'\centering', r'\small',
             r'\caption{Two origin modes plus a full-range diagnostic at selected lags: time origins per molecule and MSD in \AA$^2$. '
             r'Retaining fewer all-origin lags changes no retained values. Both modes agree at lag $L$, '
             r'where their origins are identical.}',
             r'\label{tab:origins}', r'\begin{tabular}{llrrrrrr}', r'\toprule',
             r' & & \multicolumn{2}{c}{All, diagnostic} & \multicolumn{2}{c}{All, to half} & \multicolumn{2}{c}{Fixed, to half} \\',
             r'System & Lag (ps) & Origins & MSD & Origins & MSD & Origins & MSD \\', r'\midrule']
    for name, label, data in loaded:
        n = len(data)
        last = int(np.flatnonzero(np.isfinite(data['fixed_half_msd_angstrom2']))[-1])
        ends = iter((last, n - 1))
        for value in TABLE_LAGS:
            k = next(ends) if value is None else int(np.argmin(np.abs(data['lag_ps'] - value)))
            cells = [f"{int(data['all_origins_per_atom'][k])}", f"{data['all_full_msd_angstrom2'][k]:.1f}"]
            if k <= last:
                cells += [cells[0], f"{data['all_half_msd_angstrom2'][k]:.1f}",
                          f"{int(data['fixed_origins_per_atom'][k])}", f"{data['fixed_half_msd_angstrom2'][k]:.1f}"]
            else:
                cells += ['--'] * 4
            note = ' ($L$)' if k == last else ''
            table.append(f"{'Water' if name == 'bulk_water' else 'Ethanol'} & {data['lag_ps'][k]:.1f}{note} & " + ' & '.join(cells) + r' \\')
    return table + [r'\bottomrule', r'\end{tabular}', r'\end{table}']


def main():
    if OUTPUT_DIR.exists():raise SystemExit("Choose a new OUTPUT_DIR; existing results are preserved")
    windows=[(20,100),(100,250),(250,500),(20,500)]
    datasets=[('bulk_water','Bulk water',ROOT/'examples/tip3p_1ns/sampling_results/msd_comparison.csv'),
              ('ethanol_water','Ethanol in water',ROOT/'examples/ethanol_water_1ns/sampling_results/msd_comparison.csv')]
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    rows=[];sources={};loaded=[];origins={}
    fig,axes=plt.subplots(1,2,figsize=(10,3.9),layout='constrained')
    for column,(name,label,path) in enumerate(datasets):
        data=np.genfromtxt(path,delimiter=',',names=True)
        sources[str(path.relative_to(ROOT))]=hashlib.sha256(path.read_bytes()).hexdigest()
        time=data['lag_ps']
        loaded.append((name,label,data));origins[name]=origin_sets(data)
        for method,key,color,offset in [('all_origins','all_half_msd_angstrom2','#bf6a19',-.12),
                                        ('fixed_origins','fixed_half_msd_angstrom2','#007f73',.12)]:
            keep=np.isfinite(data[key])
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
                axes[column].plot([index+offset]*2,[min(local),max(local)],color=color,lw=2)
                axes[column].scatter(index+offset,fit['loglog_slope'],color=color,s=22,
                                     label=method.replace('_',' ') if index==0 else None)
        axes[column].axhspan(.9,1.1,color='gray',alpha=.15)
        axes[column].axhline(1,color='gray',ls='--',lw=1)
        axes[column].set(xticks=range(4),xticklabels=['20–100','100–250','250–500','20–500'],
                           xlabel='Requested window (ps)',ylabel='Log–log slope α',
                           title=label)
        axes[column].legend(fontsize=8)
    OUTPUT_DIR.mkdir(parents=True)
    for suffix in ('png','pdf'):fig.savefig(OUTPUT_DIR/f'tutorial_diagnostics.{suffix}',dpi=180)
    plt.close(fig)
    draw_origin_sets(plt,loaded,OUTPUT_DIR)
    (OUTPUT_DIR/'origin_sets_table.tex').write_text('\n'.join(origin_table(loaded))+'\n')
    summary={'scope':'bulk-water and ethanol examples; saved-curve reanalysis, no new trajectory simulation',
             'source_csv_sha256':sources,
             'implementation_sha256':hashlib.sha256((ROOT/'msd_blocks.py').read_bytes()).hexdigest(),
             'fitting_implementation_sha256':hashlib.sha256((ROOT/'msd_fitting.py').read_bytes()).hexdigest(),
             'memory_implementation_sha256':hashlib.sha256((ROOT/'msd_memory.py').read_bytes()).hexdigest(),
             'tutorial_script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
             'numpy_version':np.__version__,'matplotlib_version':matplotlib.__version__,
             'criterion':'global and three local log-log slopes in [0.9,1.1]; at least nine points',
             'origin_sets':origins,'fits':rows}
    (OUTPUT_DIR/'tutorial_summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    with (OUTPUT_DIR/'tutorial_fits.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader()
        writer.writerows({k:json.dumps(v) if isinstance(v,list) else v for k,v in row.items()} for row in rows)
    table=[r'\begin{table}[ht]',r'\centering',r'\small',
           r'\caption{Fixed-origin fits. R-squared describes a linear-MSD fit; the slope screen also checks three local intervals. Withheld means that the check fails in that window.}',
           r'\label{tab:tutorial}',r'\begin{tabular}{llrrl}',r'\toprule',
           r'System & Window (ps) & $\alpha$ & $R^2$ & $D$ (cm$^2$/s) \\',r'\midrule']
    for row in rows:
        if row['method']!='fixed_origins':continue
        label='Water' if row['dataset']=='bulk_water' else 'Ethanol'
        d=row['D_cm2_per_s']
        coefficient='Withheld' if d is None else f'${d/1e-5:.4f}\\times10^{{-5}}$'
        alpha='--' if row['loglog_slope'] is None else f"{row['loglog_slope']:.3f}"
        r2='--' if row['r_squared'] is None else f"{row['r_squared']:.5f}"
        table.append(f"{label} & {row['requested_start_ps']}--{row['requested_stop_ps']} & {alpha} & {r2} & {coefficient}"+r' \\')
    table += [r'\bottomrule',r'\end{tabular}',r'\end{table}']
    (OUTPUT_DIR/'tutorial_table.tex').write_text('\n'.join(table)+'\n')
    for name,_,_ in datasets:
        selected=[row for row in rows if row['dataset']==name]
        print(name,':',sum(row['D_cm2_per_s'] is not None for row in selected),'of',len(selected),'windows pass')
        o=origins[name]
        print(f"  N={o['frames_N']} frames; all-origin count falls from {o['all_origins_at_first_positive_lag']} to 1, "
              f"or to {o['all_origins_at_L']} if stopped at L={o['maximum_lag_frames_L']}; "
              f"fixed-origin count is K={o['fixed_origins_K']} at every lag")


if __name__=='__main__':main()
