"""Draw the grid comparisons and the signed two-sphere angular-momentum budget."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from audit import load_trace
from launch import recordings


def plot(output):
    rows = recordings()
    fig, axes = plt.subplots(1, 3, figsize=(14.3, 4.8))
    fig.subplots_adjust(left=.062, right=.985, bottom=.25, top=.77, wspace=.34)
    fig.text(.062, .92, 'Angular momentum in an isolated oscillon', size=20, weight='bold')
    fig.text(.062, .852, 'Two independent evolutions of the same rotating perturbation', size=12)
    styles = [('Primary 112³', '#242033', '-', 2.1), ('19-point 112³', '#987350', '--', 1.6),
              ('144³', '#65719b', '-.', 1.7), ('192³', '#047773', '-', 1.9),
              ('256³', '#a03758', '-', 2.2)]
    for ax, tag, title, reference in zip(axes[:2], ('m13','m12'), ('α = ⅓','α = ½'),
                                         ('lone3d_m13_sat_T4500','lone3d_m12_A130_m012')):
        for key, (label, color, style, weight) in zip(
                (reference, tag+'_full', tag+'_n144', tag+'_n192', tag+'_n256'), styles):
            d = load_trace(rows[key])
            y = d['L15']/d['L15'][0]
            smooth = np.convolve(y, np.ones(21)/21, mode='valid')
            ax.plot(np.r_[0,d['t'][10:-10],d['t'][-1]], np.r_[1,smooth,y[-1]],
                    label=label, color=color, linestyle=style, linewidth=weight)
        ax.set_title(title, loc='left', weight='bold')
        ax.set_ylabel('Spin inside R = 15 / initial spin')
        ax.axhline(1, color='#829099', linewidth=.65, linestyle=':')
    ax = axes[2]
    d = load_trace(rows['lone3d_m13_m012'])
    for radius, color in ((15, '#895b36'), (22, '#176b8c')):
        t, flux = d['t'], d[f'F{radius}']
        outward = np.r_[0, np.cumsum((flux[1:]+flux[:-1])*.5*np.diff(t))]
        ax.plot(t, d[f'L{radius}']-d[f'L{radius}'][0], color=color, lw=1.8,
                label=f'R = {radius}: enclosed gain')
        ax.plot(t, outward, color=color, lw=1.7, ls='--', label=f'R = {radius}: outward')
    ax.set_title('α = ⅓, primary 112³', loc='left', weight='bold')
    ax.set_ylabel('Signed angular momentum')
    ax.legend(loc='upper left', fontsize=8, frameon=False)
    for ax in axes:
        ax.spines[['top','right']].set_visible(False)
        ax.axhline(0, color='#869096', lw=.7)
        ax.set_xlim(left=0)
        ax.grid(axis='y', alpha=.16)
        ax.set_xlabel('Simulation time')
        ax.tick_params(labelsize=9)
    fig.legend(*axes[0].get_legend_handles_labels(), loc='lower left',
               bbox_to_anchor=(.052,.035), ncol=5, frameon=False, fontsize=10)
    fig.savefig(output, dpi=150, facecolor='white')
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    plot(args.output)
