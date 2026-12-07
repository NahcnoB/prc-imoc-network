#!/usr/bin/env python3
"""Independent comparison; this script cannot alter the hydraulic simulation."""
from pathlib import Path
import csv
import hashlib
import json

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
EVENTS = [(6, 'load_rejection', 'Load rejection'),
          (7, 'emergency_shutdown', 'Emergency shutdown'),
          (8, 'quick_stop', 'Quick stop')]


def read(path):
    return np.genfromtxt(path, delimiter=',', names=True)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    out = ROOT/'assessment'
    out.mkdir(exist_ok=True)
    inputs = {}
    def tracked(path):
        inputs[str(path.relative_to(ROOT))] = digest(path)
        return read(path)
    results = []
    plt.rcParams.update({'font.family': 'serif', 'font.serif': ['DejaVu Serif'],
                         'font.size': 10, 'axes.labelsize': 10, 'axes.titlesize': 10,
                         'xtick.labelsize': 9, 'ytick.labelsize': 9,
                         'legend.fontsize': 9, 'axes.linewidth': .7,
                         'svg.fonttype': 'none'})
    fig, axes = plt.subplots(3, 1, figsize=(7.05, 7.35), layout='constrained')
    for ax, (number, event, title) in zip(axes, EVENTS):
        prefix = ROOT/'event_digitization'/f'fig{number}_{event}'
        measured = tracked(Path(str(prefix)+'_pressure_measured.csv'))
        published = {method: tracked(Path(str(prefix)+f'_pressure_{method}.csv'))
                     for method in ['vgmoc', 'interpolated_fgmoc', 'simple_fgmoc']}
        model = {grid: tracked(ROOT/'runs'/f'{event}_{grid}'/'history.csv')
                 for grid in ['base', 'time_half', 'fine']}
        all_data = [measured, *published.values(), *model.values()]
        lo = max(a['time_s'][0] for a in all_data)
        hi = min(a['time_s'][-1] for a in all_data)
        t = np.arange(np.ceil(lo/.01)*.01, np.floor(hi/.01)*.01+.001, .01)
        obs = np.interp(t, measured['time_s'], measured['pressure_head_m'])
        pobs = float(max(measured['pressure_head_m']))
        hobs0 = float(measured['pressure_head_m'][0])
        row = {'event': event, 'comparison_interval_s': [float(t[0]), float(t[-1])],
               'comparison_uniform_dt_s': .01, 'comparison_count': len(t),
               'measured_graphic_peak_m': pobs,
               'measured_graphic_initial_m': hobs0,
               'measured_graphic_peak_time_s': float(measured['time_s'][np.argmax(measured['pressure_head_m'])]),
               'methods': {}}
        for method, data in {**model, **published}.items():
            val = np.interp(t, data['time_s'], data['pressure_head_m'])
            err = val-obs
            peak = float(max(data['pressure_head_m']))
            metrics = {'rmse_m': float(np.sqrt(np.mean(err**2))),
                       'mae_m': float(np.mean(abs(err))),
                       'max_absolute_m': float(max(abs(err))),
                       'bias_m': float(np.mean(err)), 'peak_m': peak,
                       'peak_time_s': float(data['time_s'][np.argmax(data['pressure_head_m'])]),
                       'peak_error_m': peak-pobs,
                       'peak_error_percent_of_measured_peak': 100*(peak/pobs-1),
                       'peak_error_percent_of_measured_rise': 100*(peak-pobs)/(pobs-hobs0),
                       'rmse_percent_of_measured_rise': 100*np.sqrt(np.mean(err**2))/(pobs-hobs0)}
            row['methods'][method] = metrics
        base = np.interp(t, model['base']['time_s'], model['base']['pressure_head_m'])
        row['refinement'] = {}
        for grid in ['time_half', 'fine']:
            v = np.interp(t, model[grid]['time_s'], model[grid]['pressure_head_m'])
            row['refinement'][f'base_vs_{grid}'] = {
                'rms_difference_m': float(np.sqrt(np.mean((base-v)**2))),
                'max_absolute_difference_m': float(max(abs(base-v)))}
        # The displayed reference is VGMOC; all three source methods are scored.
        ax.plot(measured['time_s'], measured['pressure_head_m'], color='black', lw=1.5,
                label='Measured (published curve)', zorder=3)
        ref = published['vgmoc']
        ax.plot(ref['time_s'], ref['pressure_head_m'], color='#808080', lw=1.1,
                ls='--', label='Published VGMOC', zorder=1)
        fine = model['fine']
        ax.plot(fine['time_s'], fine['pressure_head_m'], color='#0072B2', lw=1.25,
                label='PRC-iMOC (5 m, 0.005 s)', zorder=2)
        ax.set_title(f'({chr(97+len(results))}) {title}', loc='left', fontweight='bold')
        ax.set_ylabel('Pressure head (m)')
        ax.set_xlabel('Time (s)')
        ax.set_xlim(t[0], np.ceil(hi))
        ax.set_ylim(49, 103 if number>6 else 92)
        ax.grid(axis='y', color='#dddddd', lw=.5)
        ax.tick_params(direction='in')
        if number == 6:
            ax.legend(loc='upper right', frameon=False)
        results.append(row)
    fig.savefig(out/'catalan_pressure_validation.png', dpi=220)
    fig.savefig(out/'catalan_pressure_validation.svg')
    plt.close(fig)
    payload = {'source_doi': '10.1139/l03-071',
               'source_measurements_are_digitized_published_curves': True,
               'no_pressure_offset_or_time_alignment_or_parameter_fit': True,
               'metric_note': 'Uniform-time graphical comparison on the intersection of all published and computed time domains. PDF curve vertices are not sensor sample times. Peak metrics use native full curves; no count-weighted vertex RMSE.',
               'cases': results, 'input_sha256': inputs,
               'scoring_source_sha256': digest(Path(__file__))}
    (out/'metrics.json').write_text(json.dumps(payload, indent=2)+'\n')
    with (out/'metrics.csv').open('w') as f:
        keys = ['event', 'method', *results[0]['methods']['fine'].keys()]
        writer = csv.DictWriter(f, fieldnames=keys)
        writer.writeheader()
        for r in results:
            for method, values in r['methods'].items():
                writer.writerow({'event': r['event'], 'method': method, **values})
    print(json.dumps([{k:r[k] for k in ['event', 'comparison_interval_s', 'measured_graphic_peak_m', 'methods', 'refinement']} for r in results], indent=2))


if __name__ == '__main__':
    main()
