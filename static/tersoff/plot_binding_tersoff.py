#!/usr/bin/env python3
"""Plot actual calculated points; lines are guides, not fitted curves."""
import argparse
import csv
from pathlib import Path

def plot(csv_path,out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator
    with Path(csv_path).open() as f:
        rows=sorted(csv.DictReader(f),key=lambda r:float(r['gap_A']))
    x=[float(r['gap_A']) for r in rows]
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.linewidth':1,
                         'xtick.direction':'in','ytick.direction':'in','pdf.fonttype':42,'svg.fonttype':'none'})
    fig,ax=plt.subplots(figsize=(5.4,4.2),layout='constrained')
    ax.axhline(0,color='0.8',lw=.8,zorder=0)
    ax.plot(x,[float(r['E_bind_DFT_J_m2']) for r in rows],'o-',color='#374151',mfc='white',
            ms=4.5,lw=1.3,label='DFT')
    ax.plot(x,[float(r['E_bind_Tersoff_interface_J_m2']) for r in rows],'s-',color='#237C91',
            ms=4,lw=1.5,label='Tersoff interface')
    ax.set_xlabel(r'Interface separation, $d$ ($\mathrm{\AA}$)')
    ax.set_ylabel(r'Binding energy (J m$^{-2}$)')
    ax.set_title('Si-terminated diamond/3C-SiC',fontsize=11,pad=10)
    ax.legend(frameon=False,loc='best')
    ax.yaxis.set_major_locator(MaxNLocator(6))
    ax.xaxis.set_major_locator(MaxNLocator(6))
    ax.tick_params(top=True,right=True)
    for extension in ['png','pdf','svg']:
        fig.savefig(Path(out)/f'Siterm_Tersoff_vs_DFT.{extension}',dpi=600)
    plt.close(fig)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('csv',type=Path,nargs='?',default=Path(__file__).resolve().parent/'results'/'binding_results_tersoff.csv')
    args=p.parse_args()
    plot(args.csv,args.csv.parent)
