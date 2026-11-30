"""Redraw the paper's A/B/C time responses from saved observations."""
from pathlib import Path
import argparse,sys,tomllib
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'src'))
from postprocess import verify,save_figure

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--results',type=Path,default=Path(__file__).parent/'data')
    p.add_argument('--output',type=Path,default=Path(__file__).parent/'outputs')
    a=p.parse_args();settings=tomllib.loads((Path(__file__).parent/'settings.toml').read_text())
    plt.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
    titles=[r'Droop, $\tau_p=0.02$ s',r'Droop, $\tau_p=1.00$ s',r'VSM, $H=2.5$ s']
    fig,axes=plt.subplots(1,3,figsize=(7.2,2.6),sharex=True,sharey=True)
    for ax,case,title in zip(axes,['A','B','C'],titles):
        folder=verify(a.results/case)
        data=pd.read_csv(folder/'observations.csv.gz')
        lo,hi=settings['short_time_s'];view=data[data.t_post_s.between(lo,hi)]
        for bus,color,style in zip([1,2,3,7],settings['machine_colors'],settings['machine_styles']):
            ax.plot(view.t_post_s,view[f'b{bus}_delta_rad']-data[f'b{bus}_delta_rad'].iloc[0],color=color,ls=style,lw=1.25,label=f'Bus {bus}')
        for t in [-.15,0]:ax.axvline(t,color='.65',ls=':',lw=.7)
        ax.set(title=f'({case.lower()}) {title}',xlabel='Time from clearing [s]',xlim=(lo,hi));ax.grid(alpha=.18)
        labels=pd.read_csv(folder/'machines.csv').classification
        outcome='Negative rotation' if 'negative_running' in labels.values else 'Recovery' if labels.isin(['recovery','recovery_after_slip']).all() else 'Unresolved'
        ax.text(.04,.06,outcome,transform=ax.transAxes,fontsize=8)
    axes[0].set_ylabel(r'$\delta_i(t)-\delta_i^{\mathrm{pre}}$ [rad]')
    fig.legend(*axes[0].get_legend_handles_labels(),loc='upper center',ncol=4,bbox_to_anchor=(.5,1.06),frameon=False)
    fig.subplots_adjust(wspace=.12,bottom=.22,top=.82)
    save_figure(fig,a.output/'time_response_ABC')
if __name__=='__main__':main()
