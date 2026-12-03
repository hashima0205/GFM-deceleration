"""Redraw the paper's Droop/VSM time responses from saved observations."""
from pathlib import Path
import argparse,csv,tomllib,tempfile
from matplotlib.ticker import MultipleLocator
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
    # Finish each file before replacing a preview that may be open in a viewer.
    with tempfile.TemporaryDirectory(prefix='.plot-', dir=path.parent) as staging:
        for ext in ['pdf', 'png']:
            temporary = Path(staging)/(path.name + '.' + ext)
            fig.savefig(temporary, dpi=300, bbox_inches='tight', pad_inches=.02)
            temporary.replace(path.with_suffix('.' + ext))
    plt.close(fig)

# Paper presentation settings. Time is absolute, matching the upstream figures.
PLOT_STOP_S = 10.0
BUS_STYLES = {
    1: ("#202020", "-"),
    2: ("#005d91", "--"),
    3: ("#9c4300", ":"),
    7: ("#00634c", "-."),
}
REMOTE_BUSES = (2, 3, 7)
CASE_STYLES = {
    "droop_fast": ("#202020", "-"),
    "droop_slow": ("#005d91", "--"),
    "vsm": ("#9c4300", "-."),
}
ANGLE_HEIGHT = 1.20
AXES_BOTTOM = .28
AXES_TOP = .84
COLUMN_WIDTH = 3.50
WIDE_WIDTH = 7.16


def read_window(folder, stop):
    fields = ['t_absolute_s', *[f'b{b}_{field}' for b in BUS_STYLES
              for field in ['delta_rad', 'U_pu', 'Ig_pu', 'Pcap_pu']]]
    chunks = []
    for part in pd.read_csv(folder/'observations.csv.gz', usecols=fields, chunksize=2048,
                            float_precision='round_trip'):
        if part.t_absolute_s.iloc[-1] > stop:
            # Retain the first sample beyond the edge so the line reaches stop
            # even when stop lies between regular saved sampling instants.
            end = part.t_absolute_s.searchsorted(stop, side='right') + 1
            chunks.append(part.iloc[:end])
            break
        chunks.append(part)
    return pd.concat(chunks, ignore_index=True)


def setup_axis(ax, config, stop):
    ax.axvspan(config['fault_on'], config['clearing'], color='#e6e6e6', lw=0, zorder=0)
    for event in [config['fault_on'], config['clearing']]:
        ax.axvline(event, color='.48', ls=':', lw=.55, zorder=1)
    ax.set_xlim(0, stop)
    ax.xaxis.set_major_locator(MultipleLocator(1))
    ax.tick_params(axis='both', direction='in', top=True, right=True)
    ax.grid(axis='y', color='.86', lw=.4)
    ax.set_axisbelow(True)


def traces(ax, data, field):
    t = data.t_absolute_s.to_numpy()
    for bus, (color, style) in BUS_STYLES.items():
        values = data[f'b{bus}_{field}'].to_numpy()
        if field == 'delta_rad':
            values = values - values[0]
        ax.plot(t, values, color=color, ls=style, lw=.95,
                label=f'Bus {bus}', zorder=3)


def mean_angle_change(data):
    angles = data[[f'b{b}_delta_rad' for b in REMOTE_BUSES]]
    return (angles - angles.iloc[0]).mean(axis=1)


def phase_comparison(ax, rows, configs, data, stop):
    setup_axis(ax, configs['vsm'], stop)
    for case in ['droop_fast', 'droop_slow', 'vsm']:
        t = data[case].t_absolute_s.to_numpy()
        color, style = CASE_STYLES[case]
        ax.plot(t, mean_angle_change(data[case]), color=color, ls=style, lw=1.1,
                label=(f"Droop ({float(rows[case]['taup']):.2f} s)"
                       if float(rows[case]['taup']) < 1 else f"Droop ({float(rows[case]['taup']):.1f} s)")
                      if rows[case]['control'] == 'Droop' else 'VSM', zorder=3)
    ax.set_ylim(-20, 5)
    ax.yaxis.set_major_locator(MultipleLocator(5))
    ax.set_ylabel('Angle change / rad')
    ax.legend(loc='lower right', bbox_to_anchor=(1, 1.01), ncol=3,
              frameon=False, fontsize=7, borderaxespad=0,
              handlelength=1.5, handletextpad=.4, columnspacing=.8)


def electrical_panel(ax, field, config, data, stop):
    setup_axis(ax, config, stop)
    traces(ax, data, field)
    labels = {'U_pu': 'Voltage / pu', 'Ig_pu': 'Current / pu',
              'Pcap_pu': 'Active power / pu'}
    ax.set_ylabel(labels[field])
    # Fixed, evenly spaced ticks include both edges of every displayed range.
    limits, ticks = {
        'U_pu': ((.90, 1.15), [.90, .95, 1.00, 1.05, 1.10, 1.15]),
        'Ig_pu': ((0, 1.5), [0, .5, 1.0, 1.5]),
        'Pcap_pu': ((.2, 1.0), [.2, .4, .6, .8, 1.0]),
    }[field]
    ax.set_ylim(*limits)
    ax.set_yticks(ticks)
    if field == 'Ig_pu':
        for limit in sorted({m['vsrc₊I_max'] for m in config['machines']}):
            ax.axhline(limit, color='.4', lw=.7, ls='--', zorder=2)
            ax.text(.98, limit + .03, f'Current limit: {limit:g} pu',
                    transform=ax.get_yaxis_transform(), ha='right', va='bottom',
                    color='.3', fontsize=6.5)
    if field == 'Pcap_pu':
        for command in sorted({m['droop₊Pset'] for m in config['machines']}):
            ax.axhline(command, color='.6', lw=.55, ls=(0, (2, 3)), zorder=1)


def add_legend(ax):
    ax.legend(loc='lower right', bbox_to_anchor=(1, 1.01), ncol=4,
              frameon=False, fontsize=7.3, borderaxespad=0,
              handlelength=1.8, handletextpad=.4, columnspacing=.9)


def draw_columns(rows, configs, data, stop, output):
    fig, ax = plt.subplots(figsize=(COLUMN_WIDTH, ANGLE_HEIGHT))
    phase_comparison(ax, rows, configs, data, stop)
    ax.set_xlabel('Time / s')
    fig.subplots_adjust(left=.18, right=.995, bottom=AXES_BOTTOM, top=AXES_TOP)
    save_figure(fig, output/'time_response_angle')

    # Match every electrical plotting rectangle to the standalone angle plot.
    panel_height = ANGLE_HEIGHT * (AXES_TOP - AXES_BOTTOM)
    bottom_margin = ANGLE_HEIGHT * AXES_BOTTOM
    top_margin = ANGLE_HEIGHT * (1 - AXES_TOP)
    gap = .12
    height = 3 * panel_height + 2 * gap + bottom_margin + top_margin
    fig, axes = plt.subplots(3, 1, figsize=(COLUMN_WIDTH, height), sharex=True)
    for ax, field in zip(axes, ['U_pu', 'Ig_pu', 'Pcap_pu']):
        electrical_panel(ax, field, configs['vsm'], data['vsm'], stop)
    axes[-1].set_xlabel('Time / s')
    add_legend(axes[0])
    fig.subplots_adjust(left=.18, right=.995, bottom=bottom_margin/height,
                        top=1-top_margin/height, hspace=gap/panel_height)
    save_figure(fig, output/'vsm_electrical_response')


def draw_wide(rows, configs, data, stop, output):
    fig, axes = plt.subplots(2, 2, figsize=(WIDE_WIDTH, 3.8), sharex=True)
    phase_comparison(axes[0, 0], rows, configs, data, stop)
    for ax, field in zip([axes[0, 1], axes[1, 0], axes[1, 1]],
                         ['U_pu', 'Ig_pu', 'Pcap_pu']):
        electrical_panel(ax, field, configs['vsm'], data['vsm'], stop)
    for ax in axes[-1]:
        ax.set_xlabel('Time / s')
    add_legend(axes[0, 1])
    fig.subplots_adjust(left=.085, right=.99, bottom=.11, top=.88, hspace=.28, wspace=.27)
    save_figure(fig, output/'time_response_overview')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data', type=Path, default=Path(__file__).parent/'data')
    p.add_argument('--figures', type=Path, default=Path(__file__).parent/'figures')
    p.add_argument('--layout', choices=['column', 'wide', 'both'], default='column')
    a = p.parse_args()
    with (Path(__file__).parent/'cases.csv').open() as f:
        cases = [row['case'] for row in csv.DictReader(f)]
    if cases != ['droop_fast', 'droop_slow', 'vsm']:
        raise ValueError('The paper layout expects droop_fast, droop_slow and vsm in that order')
    rows, configs, data = {}, {}, {}
    for case in cases:
        rows[case], configs[case] = case_info(case, a.data)
    reference = configs['vsm']
    stop = PLOT_STOP_S
    for case in cases:
        if any(configs[case][k] != reference[k] for k in ['fault_on', 'clearing']):
            raise ValueError('The comparison expects the same fault times for all cases')
        if [int(m['bus']) for m in configs[case]['machines']] != list(BUS_STYLES):
            raise ValueError('Set plotting styles for each GFM bus')
        data[case] = read_window(a.data/case, stop)
        if data[case].t_absolute_s.iloc[-1] < stop - 1e-8:
            raise ValueError(f'{case}: need saved observations through {stop:g} s')
    plt.rcParams.update({'font.family': 'STIXGeneral', 'mathtext.fontset': 'stix',
                         'font.size': 8, 'legend.fontsize': 7.3, 'pdf.fonttype': 42,
                         'axes.spines.top': True, 'axes.spines.right': True,
                         'axes.linewidth': .65, 'axes.labelpad': 3,
                         'xtick.major.width': .65, 'ytick.major.width': .65,
                         'xtick.major.size': 3, 'ytick.major.size': 3,
                         'xtick.major.pad': 2.5, 'ytick.major.pad': 2.5})
    if a.layout in ['column', 'both']:
        draw_columns(rows, configs, data, stop, a.figures)
    if a.layout in ['wide', 'both']:
        draw_wide(rows, configs, data, stop, a.figures)


if __name__ == '__main__':
    main()
