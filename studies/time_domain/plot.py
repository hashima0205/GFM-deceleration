"""Redraw the paper's A/B/C time responses from saved observations."""
from pathlib import Path
import argparse,csv,tomllib
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[2]
REFERENCE=ROOT/'studies/time_domain/data'
def case_info(tag,data=REFERENCE):
    folder=Path(data).resolve()/tag
    record=folder/'run_record.toml'
    if record.is_file():
        saved=tomllib.loads(record.read_text())
        return saved['case'],tomllib.loads(saved['config_text'])
    saved=tomllib.loads((REFERENCE/'manifest.toml').read_text())
    return saved['cases'][tag],tomllib.loads(saved['config_text'])
def safe_output(path):
    path=Path(path).resolve()
    protected=[ROOT/'models',ROOT/'docs',*[ROOT/'studies'/s/'data' for s in ['time_domain','basin']]]
    if any(path.is_relative_to(p) for p in protected):raise ValueError(f'Figure output cannot replace numerical data or source: {path}')
    path.parent.mkdir(parents=True,exist_ok=True);return path
def save_figure(fig,path):
    path=safe_output(path)
    for ext in ['pdf','png']:fig.savefig(path.with_suffix('.'+ext),dpi=300,bbox_inches='tight')
    plt.close(fig)

# Presentation settings: edit these here; numerical settings belong to cases.csv.
TIME_RANGE = (-0.2, 8.0)
MACHINE_COLORS = ("#202020", "#0072B2", "#D55E00", "#009E73")
MACHINE_STYLES = ("-", "--", ":", "-.")


def control_title(row):
    if row['control'] == 'Droop':
        return r'Droop, $\tau_p=' + f"{float(row['taup']):.2f}" + '$ s'
    if row['control'] == 'VSM':
        return r'VSM, $H=' + f"{float(row['H']):g}" + '$ s'
    raise ValueError(f"Unknown control: {row['control']}")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data',type=Path,default=Path(__file__).parent/'data')
    p.add_argument('--figures',type=Path,default=Path(__file__).parent/'figures')
    a=p.parse_args()
    with (Path(__file__).parent/'cases.csv').open() as f:
        cases=[row['case'] for row in csv.DictReader(f)]
    plt.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
    fig,axes=plt.subplots(1,len(cases),figsize=(7.2,2.6),sharex=True,sharey=True,squeeze=False)
    axes=axes[0]
    for ax,case in zip(axes,cases):
        folder=a.data/case
        row,config=case_info(case,a.data)
        title=control_title(row)
        buses=[int(m['bus']) for m in config['machines']]
        if len(buses)!=len(MACHINE_COLORS) or len(buses)!=len(MACHINE_STYLES):
            raise ValueError('Set one plotting color and line style per GFM')
        data=pd.read_csv(folder/'observations.csv.gz')
        lo,hi=TIME_RANGE;view=data[data.t_post_s.between(lo,hi)]
        for bus,color,style in zip(buses,MACHINE_COLORS,MACHINE_STYLES):
            ax.plot(view.t_post_s,view[f'b{bus}_delta_rad']-data[f'b{bus}_delta_rad'].iloc[0],color=color,ls=style,lw=1.25,label=f'Bus {bus}')
        for t in [config['fault_on']-config['clearing'],0]:ax.axvline(t,color='.65',ls=':',lw=.7)
        ax.set(title=f'({case.lower()}) {title}',xlabel='Time from clearing [s]',xlim=(lo,hi));ax.grid(alpha=.18)
        labels=pd.read_csv(folder/'machines.csv').classification
        outcome='Negative rotation' if 'negative_running' in labels.values else 'Recovery' if labels.isin(['recovery','recovery_after_slip']).all() else 'Unresolved'
        ax.text(.04,.06,outcome,transform=ax.transAxes,fontsize=8)
    axes[0].set_ylabel(r'$\delta_i(t)-\delta_i^{\mathrm{pre}}$ [rad]')
    fig.legend(*axes[0].get_legend_handles_labels(),loc='upper center',ncol=4,bbox_to_anchor=(.5,1.06),frameon=False)
    fig.subplots_adjust(wspace=.12,bottom=.22,top=.82)
    save_figure(fig,a.figures/'time_response_ABC')
if __name__=='__main__':main()
