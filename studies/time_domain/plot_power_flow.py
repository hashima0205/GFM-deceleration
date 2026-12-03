"""Compare stage-exact VSM power flows across fault clearing.

The network geometry and two-snapshot notation follow the upstream paper figure
at GFM-negative-rotation 08448ac. All quantities come from this study's data/.
"""
import argparse, tempfile, tomllib
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle, Polygon, FancyArrowPatch
from matplotlib.offsetbox import AnnotationBbox, HPacker, TextArea, VPacker
from matplotlib.transforms import Bbox
ROOT = Path(__file__).resolve().parents[2]


def load_run(data, case):
    record = Path(data)/case/"run_record.toml"
    if record.is_file():
        saved = tomllib.loads(record.read_text())
        row = saved["case"]
    else:
        saved = tomllib.loads((Path(data)/"manifest.toml").read_text())
        row = saved["cases"][case]
    config = tomllib.loads(saved["config_text"])
    settings = config if "network" in config else tomllib.loads(saved["study_text"])
    return row, config, settings["network"]


def safe_output(path):
    path=Path(path).resolve()
    protected=[ROOT/'models',ROOT/'docs',*[ROOT/'studies'/s/'data' for s in ['time_domain','basin']]]
    if any(path.is_relative_to(p) for p in protected):raise ValueError(f'Figure output cannot replace numerical data or source: {path}')
    path.parent.mkdir(parents=True,exist_ok=True);return path

STAGES = ("pre", "fault", "post")


def select_observations(path, buses, config):
    fields = ["stage", "t_absolute_s", "t_post_s",
              *[f"b{bus}_{key}" for bus in buses for key in
                ("Ig_r_pu", "Ig_i_pu", "U_r_pu", "U_i_pu", "Pterminal_pu", "Qterminal_pu", "Pcap_pu")]]
    # All three events lie in the first chunk. Keep reading only if a
    # differently sampled run has its first post-clearing record later.
    chunks = []
    for chunk in pd.read_csv(path, usecols=fields, chunksize=8192):
        chunks.append(chunk)
        if chunk.stage.eq("post").any():
            break
    data = pd.concat(chunks, ignore_index=True)
    chosen = {}
    for stage in STAGES:
        expected = config["fault_on"] if stage == "pre" else config["clearing"]
        subset = data[data.stage.eq(stage) & np.isclose(data.t_absolute_s, expected, rtol=0, atol=1e-10)]
        if len(subset) != 1:
            raise ValueError(f"Expected one {stage} sample at {expected} s, found {len(subset)}")
        chosen[stage] = subset.iloc[0]
    return chosen


def select_equilibria(folder, buses):
    """Read saved native equilibrium states, not late-time trajectory samples."""
    checks = pd.read_csv(folder/"equilibria.csv").set_index("stage")
    selected = {}
    for stage in ("pre", "post"):
        check = checks.loc[stage]
        if check.residual >= 1e-8 or check.max_real_eigen >= 0 or check.unstable_modes != 0:
            raise ValueError(f"{stage}: the saved point is not a verified stable equilibrium")
        state = np.loadtxt(folder/f"{stage}_root.csv", delimiter=",")
        if len(state) not in (52, 56) or len(buses) != 4:
            raise ValueError("Expected the native four-GFM equilibrium state layout")
        values = {}
        for j, bus in enumerate(buses):
            k = 13*j
            ig = complex(state[k+3], state[k+2])
            vc = complex(state[k+5], state[k+4])
            values[f"b{bus}_Ig_r_pu"] = ig.real
            values[f"b{bus}_Ig_i_pu"] = ig.imag
            values[f"b{bus}_Pcap_pu"] = (vc*ig.conjugate()).real
        selected[stage] = pd.Series(values)
        print(f"{stage} equilibrium: recorded residual {check.residual:.3g}, "
              f"max Re(eigenvalue) {check.max_real_eigen:.6g} / s")
    return selected


def calculate(config, params, sample, stage, *, check_observations=True):
    branches = params["branches"]
    machine_buses = params["gfm_buses"]
    slack, fault_bus, load_bus = (params[k] for k in ("slack_bus", "fault_bus", "load_bus"))
    non_slack = np.array([i for i in range(8) if i != slack-1])
    active = [stage != "post" or line not in params["opened_lines"]
              for line in range(1, len(branches)+1)]
    line_admittance = np.zeros((8,8), dtype=complex)
    for (a, b), (r, x), closed in zip(branches, config["lines"], active, strict=True):
        incidence = np.zeros(8)
        incidence[[a-1, b-1]] = (1, -1)
        if closed:
            line_admittance += np.outer(incidence, incidence) / complex(r, x)

    g_fault = config["fault_G"] if stage == "fault" else 0.
    y = line_admittance.copy()
    y[load_bus-1,load_bus-1] += complex(config["G"], config["B"])
    y[fault_bus-1,fault_bus-1] += g_fault
    injection = np.zeros(8, dtype=complex)
    for bus in machine_buses:
        injection[bus-1] = complex(sample[f"b{bus}_Ig_r_pu"], sample[f"b{bus}_Ig_i_pu"])
    voltage = np.ones(8, dtype=complex)
    voltage[non_slack] = np.linalg.solve(
        y[np.ix_(non_slack, non_slack)], injection[non_slack] - y[non_slack, slack-1])

    network_i = line_admittance @ voltage
    in_s = voltage * network_i.conj()
    expected_i = injection.copy()
    expected_i[load_bus-1] = -complex(config["G"], config["B"])*voltage[load_bus-1]
    expected_i[fault_bus-1] = -g_fault*voltage[fault_bus-1]
    expected_i[slack-1] = network_i[slack-1]

    line_rows = []
    branch_errors = []
    for line, ((a,b), (r,x), closed) in enumerate(zip(branches,config["lines"],active,strict=True),1):
        current = (voltage[a-1] - voltage[b-1])/complex(r,x) if closed else 0j
        s_i, s_j = voltage[a-1]*current.conjugate(), voltage[b-1]*(-current).conjugate()
        branch_errors.append(abs((s_i+s_j) - abs(current)**2 * complex(r,x)))
        line_rows.append(dict(stage=stage, line=line, from_bus=a, to_bus=b, active=closed,
                              P_i_pu=s_i.real, Q_i_pu=s_i.imag, P_j_pu=s_j.real, Q_j_pu=s_j.imag))
    branch_loss = sum(complex(r["P_i_pu"]+r["P_j_pu"], r["Q_i_pu"]+r["Q_j_pu"]) for r in line_rows)

    bus_rows = [dict(stage=stage,bus=i,V_pu=abs(v),angle_rad=np.angle(v),
                     P_injection_pu=s.real,Q_injection_pu=s.imag)
                for i,(v,s) in enumerate(zip(voltage,in_s),1)]
    errors = []
    if check_observations:
        for bus in machine_buses:
            saved_v = complex(sample[f"b{bus}_U_r_pu"], sample[f"b{bus}_U_i_pu"])
            saved_s = complex(sample[f"b{bus}_Pterminal_pu"], sample[f"b{bus}_Qterminal_pu"])
            errors.extend([abs(saved_v-voltage[bus-1]), abs(saved_s-in_s[bus-1])])
    audit = dict(max_observation_error=max(errors,default=0.0),max_current_balance_error=float(np.max(abs(network_i-expected_i))),
                 max_branch_power_balance_error=max(branch_errors),system_complex_balance_error=float(abs(sum(in_s)-branch_loss)))
    if max(audit.values()) > 1e-9:
        raise ValueError(f"Power balance or saved observation check failed for {stage}: {audit}")
    return line_rows, bus_rows, audit



INK = '#151515'
WIRE_WIDTH = .85
BUSBAR_WIDTH = 1.85
SYMBOL_WIDTH = .80


def polyline(ax, points, **kw):
    xy = np.array(points); ax.plot(xy[:,0], xy[:,1], solid_capstyle='butt', **kw)


def ground(ax, x, y):
    for k, w in enumerate([.32,.22,.11]):
        polyline(ax, [(x-w,y-.12*k),(x+w,y-.12*k)], color=INK, lw=SYMBOL_WIDTH)


def text(ax, x, y, label, size=7.5, **kw):
    return ax.text(x, y, label, fontsize=size, ha=kw.pop('ha', 'center'),
                   va=kw.pop('va', 'center'), color=INK, **kw)


def wire(ax, points, arrow=False, **kw):
    if arrow:
        if len(points) > 2:
            polyline(ax, points[:-1], color=INK, lw=WIRE_WIDTH, **kw)
        ax.add_patch(FancyArrowPatch(points[-2], points[-1], arrowstyle='-|>',
                                    mutation_scale=6, color=INK, lw=WIRE_WIDTH,
                                    shrinkA=0, shrinkB=0, zorder=6, **kw))
    else:
        polyline(ax, points, color=INK, lw=WIRE_WIDTH, **kw)


def converter(ax, x, y, w=1.6, h=1.3):
    """DC/AC converter icon. It does not introduce a modeled DC subsystem."""
    ax.add_patch(Rectangle((x-w/2, y-h/2), w, h, fc='white', ec=INK, lw=SYMBOL_WIDTH, zorder=5))
    wire(ax, [(x-w/2, y-h/2), (x+w/2, y+h/2)], zorder=6)
    # DC: solid line over a dashed line, in the upper-left triangle.
    wire(ax, [(x-.57,y+.34),(x-.13,y+.34)], zorder=6)
    for a,b in [(-.57,-.40),(-.30,-.13)]:
        wire(ax, [(x+a,y+.19),(x+b,y+.19)], zorder=6)
    xx=np.linspace(0,.5,40)
    ax.plot(x+.12+xx, y-.27+.12*np.sin(2*np.pi*xx/.5), color=INK, lw=SYMBOL_WIDTH, zorder=6)


# Fixed eight-bus layout. Lines from above and below Bus 5 are offset so none
# appears to pass through it; Bus 5 is long enough to carry the load and capacitor.
TOPOLOGY={1:(1,4),2:(4,6),3:(5,6),4:(3,5),5:(2,3),6:(2,5),7:(4,5),8:(2,8),9:(2,7),10:(7,8),11:(5,8)}
BARS={1:((5,11.7),(5,14.7)),4:((11,11.7),(11,14.7)),6:((17.5,15),(20.6,15)),
      7:((3.8,5.9),(3.8,9.6)),8:((8,9.5),(12.4,9.5)),2:((8,5.4),(12.4,5.4)),
      5:((16.6,9.5),(22.3,9.5)),3:((16.6,5.4),(21,5.4))}
PATHS={1:[(5,13),(11,13)],2:[(11,13.9),(18,13.9),(18,15)],3:[(19.0,9.5),(19.0,15)],
       4:[(19.6,5.4),(19.6,9.5)],5:[(12,5.4),(12,4.2),(17.2,4.2),(17.2,5.4)],
       6:[(11.6,5.4),(11.6,6.7),(17.8,6.7),(17.8,9.5)],7:[(11,12.2),(18.3,12.2),(18.3,9.5)],
       8:[(10.4,5.4),(10.4,9.5)],9:[(8.8,5.4),(8.8,7),(3.8,7)],
       10:[(3.8,8.3),(8.5,8.3),(8.5,9.5)],11:[(17.2,9.5),(17.2,8.35),(11.6,8.35),(11.6,9.5)]}
def network(ax, cfg, opened, show_fault, *, show_bus_labels=True, load_arrow=False):
    drawn = {j: tuple(b) for j, b in enumerate(cfg['network']['branches'], 1)}
    assert drawn == TOPOLOGY, 'Update the fixed eight-bus layout for changed topology'
    ax.set(xlim=NET_XLIM, ylim=NET_YLIM, aspect='equal'); ax.axis('off')
    for j, path in PATHS.items():
        if j not in opened:
            wire(ax, path)
            continue
        if j != 7:
            raise ValueError(f"No drawing geometry for open line L{j}")
        # L7 retains its original conductor route and opens at this switch.
        left, right = (14.05, 12.2), (15.02, 12.2)
        wire(ax, [path[0], left])
        wire(ax, [right, *path[1:]])
        wire(ax, [left, (14.92, 12.54)])
        for x, y in (left, right):
            ax.add_patch(Circle((x,y),.075,fc="white",ec=INK,lw=SYMBOL_WIDTH,zorder=7))
    for a,b in BARS.values():
        polyline(ax,[a,b],color=INK,lw=BUSBAR_WIDTH,zorder=3)
    for bus,x,y,port in [(1,2.7,13,(5,13)),(7,1.5,7.7,(3.8,7.7)),
                         (2,9.7,2.5,(9.7,5.4)),(3,19.4,2.5,(19.4,5.4))]:
        end=(x+.8,y) if bus in [1,7] else (x,y+.65)
        wire(ax,[end,port]); converter(ax,x,y)
        # Numbered by bus, as in the result plots; the lower two are labeled
        # beside the icon so the network needs no extra row below them.
        if bus in [1,7]:text(ax,x,y-1.12,f'GFM {bus}',6.9)
        elif bus==2:text(ax,x-1.05,y,f'GFM {bus}',6.9,ha='right')
        else:text(ax,x+1.05,y,f'GFM {bus}',6.9,ha='left')
    for x in [17.8,18.4,19,19.6,20.2]:
        wire(ax,[(x,15),(x+.32,15.55)])
    if show_bus_labels:
        # Each label sits at a bar end or centered above it, away from line labels.
        labels={1:(5,15.6,'center'),4:(11,15.6,'center'),6:(21.0,15,'left'),
                7:(3.8,10.08,'center'),8:(10.2,10.3,'center'),2:(7.75,5.4,'right'),
                3:(21.4,5.4,'left'),5:(22.3,10.3,'right')}
        for b,(x,y,ha) in labels.items():
            label='Bus 6\n(Infinite bus)' if b==6 else f'Bus {b}'
            text(ax,x,y,label,7.5,ha=ha,linespacing=1.0,bbox=dict(fc='white',ec='none',pad=.2),zorder=8)
    # Shunt capacitor (unlabeled; named in the caption) inside, load at the bar end.
    wire(ax,[(20.7,9.5),(20.7,8.45)])
    for y in [8.45,8.2]:wire(ax,[(20.28,y),(21.12,y)])
    wire(ax,[(20.7,8.2),(20.7,7.6)]);ground(ax,20.7,7.6)
    wire(ax,[(21.9,9.5),(21.9,7.9)],arrow=load_arrow)
    text(ax,22.25,8.45,'Load',6.9,ha='left')
    if show_fault:
        # The lightning mark identifies the Bus 4 fault location on L7.
        bolt=[(12.1,10.9),(11.65,11.55),(12.0,11.5),(11.35,12.2),(11.55,11.65),(11.2,11.7)]
        ax.add_patch(Polygon(bolt,closed=True,fc=INK,ec=INK,lw=.4,zorder=9))

NET_XLIM, NET_YLIM = (.1, 26.5), (0.85, 16.1)


INK = "#151515"
POWER_SIZE = 7.55
BUS_VALUE_SIZE = 6.7
LINE_BOXES = {
    1: (8.0,14.20,"center"), 2: (14.7,15.16,"center"),
    3: (19.48,12.78,"left"), 4: (19.87,6.62,"left"),
    5: (14.6,3.91,"center"), 6: (14.55,7.96,"center"),
    7: (14.65,13.45,"center"), 8: (10.04,8.05,"right"),
    9: (5.68,6.72,"center"), 10: (6.04,9.40,"center"),
    11: (14.60,9.60,"center"),
}
DEVICE_BOXES = {
    1:(2.7,11.53,"center"), 7:(1.55,6.22,"center"),
    2:(9.7,1.70,"center"), 3:(19.4,1.70,"center"),
    6:(21.15,14.25,"left"),
}
BUS_BOXES = {
    1:(5.,16.9,"center"), 4:(11.,16.9,"center"), 6:(21.15,16.92,"left"),
    7:(3.53,10.40,"right"), 8:(9.95,11.17,"center"), 5:(22.46,11.20,"center"),
    2:(7.72,5.49,"right"), 3:(21.55,5.24,"left"),
}
STAGE_LABELS = {
    "pre": ("Pre-fault","-"),
    "fault": ("Before clearing","-"),
    "post": ("After clearing","+"),
}


def stage_stamp(stage, meta):
    if meta.get("equilibria"):
        return "Pre-fault stable equilibrium" if stage == "pre" else "Post-fault stable equilibrium"
    label, side = STAGE_LABELS[stage]
    return rf"{label}  ($t={meta['samples'][stage]:.2f}^{{{side}}}$ s)"


def line_direction(line):
    """Return the sign of the i-to-j route on its longest straight segment."""
    segments = np.diff(np.asarray(PATHS[line]),axis=0)
    dx,dy = segments[np.argmax(np.linalg.norm(segments,axis=1))]
    return 1 if dx > 0 or dy < 0 else -1


def sending_values(row, line, kind, digits):
    if not row.active:
        return "Open"
    orientation = line_direction(line)
    threshold = .5 * 10**(-digits)
    values = []
    for side,direction in (("i",orientation),("j",-orientation)):
        power = row[f"{kind}_{side}_pu"]
        if power >= threshold:
            values.append(direction*power)
    # When Q is supplied at both ends, put the positive direction first.
    return "/".join(signed(value,digits) for value in sorted(values,reverse=True)) or signed(0,digits)


def signed(value, digits, *, positive_sign=True):
    if abs(value) < .5*10**(-digits):
        return f"{0:.{digits}f}"
    return format(value, f"{'+' if positive_sign else ''}.{digits}f").replace("-","−")


def text_area(label, size=POWER_SIZE, *, weight="normal", style="normal"):
    return TextArea(label,textprops=dict(color=INK,fontsize=size,fontweight=weight,fontstyle=style))


def time_row(symbol, before, after, *, size=POWER_SIZE):
    values = [text_area(symbol,size),text_area(before,size),
              text_area("→",.87*size),
              text_area(after,size,weight="bold" if after!="Open" else "normal",
                        style="italic" if after=="Open" else "normal")]
    return HPacker(children=values,align="center",pad=0,sep=2.0)


def mark(ax, anchor_point, rows, *, boxed=False, content_align=None):
    x,y,side = anchor_point
    alignment = {"left":(0,1),"center":(.5,1),"right":(1,1)}
    value = VPacker(children=rows,align=content_align or side,pad=0,sep=.85)
    ax.add_artist(AnnotationBbox(value,(x,y),box_alignment=alignment[side],
                    frameon=True,pad=.18 if boxed else .06,
                    bboxprops=dict(facecolor="white",edgecolor="#666666" if boxed else "none",
                                   linewidth=.5),zorder=8))


def draw_lines(ax, tables, flow, digits):
    for line,ends in TOPOLOGY.items():
        entries = [table.loc[line] for table in tables]
        if any((entry.from_bus,entry.to_bus)!=ends for entry in entries):
            raise ValueError(f"Unexpected bus endpoints for line {line}")
        rows = [time_row(f"${kind}$",*(sending_values(entry,line,kind,digits) for entry in entries))
                for kind in ("P","Q") if flow in (kind.lower(),"both")]
        mark(ax,LINE_BOXES[line],rows)


def draw_devices(ax, tables, pair, meta, flow, digits, *, show_fault=True,
                 positive_sign=True, show_slack=True, load_consumption=False,
                 power_size=POWER_SIZE):
    def device_row(bus, kind, *, consumption=False):
        sign = -1 if consumption else 1
        values = [signed(sign*table.loc[bus,f"{kind}_injection_pu"],digits,
                         positive_sign=positive_sign) for table in tables]
        return time_row(f"${kind}$",*values,size=power_size)

    for bus,box in DEVICE_BOXES.items():
        if bus == meta["network"]["slack_bus"] and not show_slack:
            continue
        rows = [device_row(bus,kind) for kind in ("P","Q") if flow in (kind.lower(),"both")]
        mark(ax,box,rows)
    load_bus = meta["network"]["load_bus"]
    fault_bus = meta["network"]["fault_bus"]
    devices = [(load_bus,"P",(22.3,8.02,"left")),
               (load_bus,"Q",(20.04,7.20,"left"))]
    if show_fault and "fault" in pair and flow in ("p","both"):
        ax.text(12.35,11.55,"Fault shunt",color=INK,fontsize=6.8,ha="left",va="top")
        devices.append((fault_bus,"P",(12.35,11.01,"left")))
    for bus,kind,box in devices:
        if flow in (kind.lower(),"both"):
            mark(ax,box,[device_row(bus,kind,
                 consumption=load_consumption and bus==load_bus and kind=="P")])


def draw_bus_voltages(ax, tables, slack_bus):
    for bus,box in BUS_BOXES.items():
        label = f"Bus {bus} (infinite bus)" if bus == slack_bus else f"Bus {bus}"
        volts = [f"{table.loc[bus,'V_pu']:.3f}" for table in tables]
        phases = [signed(np.degrees(table.loc[bus,'angle_rad']),1)+"°" for table in tables]
        rows = [text_area(label,7.2,weight="bold"),
                time_row(r"$|V|$",*volts,size=BUS_VALUE_SIZE),
                time_row(r"$\theta$",*phases,size=BUS_VALUE_SIZE)]
        mark(ax,box,rows)


def draw_pair(pair, line_table, bus_table, meta, flow, digits, output, name):
    plt.rcParams.update({"font.family":"STIXGeneral","mathtext.fontset":"stix","pdf.fonttype":42})
    fig = plt.figure(figsize=(7.10,4.98),facecolor="white")
    ax = fig.add_axes([.012,.112,.978,.801])
    lines = [line_table[line_table.stage.eq(stage)].set_index("line") for stage in pair]
    buses = [bus_table[bus_table.stage.eq(stage)].set_index("bus") for stage in pair]
    opened = set().union(*(set(table.loc[~table.active].index) for table in lines))
    network(ax,meta,opened,show_fault=("fault" in pair),show_bus_labels=False)
    ax.set(xlim=(-.85,26.2),ylim=(.45,17.12))
    draw_lines(ax,lines,flow,digits)
    draw_devices(ax,buses,pair,meta,flow,digits)
    draw_bus_voltages(ax,buses,meta["network"]["slack_bus"])

    comparison_note = ("Arrows compare equilibrium operating points." if meta.get("equilibria")
                       else "Arrows indicate time order.")
    timeline = f"{stage_stamp(pair[0],meta)}   →   {stage_stamp(pair[1],meta)}"
    fig.text(.5,.958,timeline,fontsize=9.6,color=INK,ha="center",va="center")
    fig.text(.04,.069,r"$P$, $Q$ and $|V|$ in pu. $\theta$ is relative to Bus 6. " + comparison_note,
             fontsize=7.2,color=INK)
    fig.text(.04,.042,r"Positive line flow is left to right or top to bottom. A slash denotes $Q$ supplied at both ends.",
             fontsize=7.2,color=INK)
    footer = "Device injection is positive."
    if opened:
        footer += " Open identifies the disconnected stage."
    fig.text(.04,.015,footer,fontsize=7.2,color=INK)

    with tempfile.TemporaryDirectory(prefix=".plot-", dir=output) as staging:
        for suffix in ("png", "pdf"):
            temporary = Path(staging)/f"{name}.{suffix}"
            fig.savefig(temporary, dpi=350, facecolor="white")
            temporary.replace(output/f"{name}.{suffix}")
    plt.close(fig)



# The compact view fixes the measurement end using the first snapshot's sender.
# The same physical end is retained after switching, so reversal stays negative.
SIMPLE_LINE_BOXES = {
    1: (5.5, 14.2, "left"), 2: (13.1, 15.1, "center"),
    3: (19.45, 12.4, "left"), 4: (20.0, 6.1, "left"),
    5: (13.1, 3.8, "center"), 6: (12.1, 7.5, "left"),
    7: (12.8, 13.1, "left"), 8: (11.9, 6.25, "left"),
    9: (8.45, 6.35, "right"), 10: (4.2, 9.2, "left"),
    11: (15.5, 8.0, "center"),
}

# Arrows run beside the conductors, with labels grouped at the same terminal.
# L7's reference end differs between equilibrium and clearing comparisons.
REFERENCE_LAYOUTS = {
    (1, "i"): ((5.28,13.25), (6.18,13.25), (5.40,14.05,"left")),
    (2, "j"): ((17.67,14.77), (17.67,14.17), (17.28,14.90,"right")),
    (3, "j"): ((19.33,14.48), (19.33,13.75), (19.75,14.65,"left")),
    (4, "i"): ((19.88,5.70), (19.88,6.45), (20.22,6.30,"left")),
    (5, "j"): ((15.40,3.96), (14.50,3.96), (14.95,3.62,"center")),
    (6, "i"): ((11.90,5.70), (11.90,6.40), (12.24,6.25,"left")),
    (7, "i"): ((11.28,12.46), (12.18,12.46), (11.40,13.20,"left")),
    (7, "j"): ((17.98,9.85), (17.98,10.70), (18.05,11.50,"right")),
    (8, "i"): ((10.08,7.35), (10.08,8.10), (9.70,8.00,"right")),
    (9, "j"): ((4.10,6.74), (4.95,6.74), (4.15,6.32,"left")),
    (10,"i"): ((4.10,8.56), (4.95,8.56), (4.15,9.28,"left")),
    (11,"j"): ((12.00,8.05), (12.85,8.05), (12.20,7.70,"left")),
}


def reference_sender(before):
    """Select the real-power sending end before the change, independent of bus numbering."""
    tolerance = 1e-10
    if before.P_i_pu > tolerance and before.P_j_pu > tolerance:
        raise ValueError("Both line ends inject real power; there is no unique sending end")
    return "j" if before.P_j_pu > before.P_i_pu else "i"


def draw_reference_arrow(ax, line, side):
    """Place an adjacent flow arrow and return the matching power-label anchor."""
    path = PATHS[line] if side == "i" else PATHS[line][::-1]
    start, end = np.asarray(path[:2], dtype=float)
    direction = (end-start)/np.linalg.norm(end-start)
    length = np.linalg.norm(end-start)
    a = start + min(.23, .15*length)*direction
    b = start + min(.96, .85*length)*direction
    normal = np.array([-direction[1], direction[0]])
    a, b = a+.28*normal, b+.28*normal
    a, b, label = REFERENCE_LAYOUTS.get((line, side), (a, b, SIMPLE_LINE_BOXES[line]))
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=8.5,
                                color=INK, lw=.8, shrinkA=0, shrinkB=0, zorder=6))
    return label


def draw_compact_voltages(ax, tables, slack_bus):
    for bus, box in BUS_BOXES.items():
        label = f"Bus {bus}"
        volts = [f"{table.loc[bus,'V_pu']:.3f}" for table in tables]
        phases = [signed(np.degrees(table.loc[bus,'angle_rad']), 1,
                         positive_sign=False) + "°" for table in tables]
        rows = [text_area(label, 8.3, weight="bold")]
        if bus == slack_bus:
            rows.extend([text_area(r"$|V|$ " + volts[0], 8.2),
                         text_area(r"$\theta$ " + phases[0], 8.2)])
        else:
            rows.extend([time_row(r"$|V|$", *volts, size=8.2),
                         time_row(r"$\theta$", *phases, size=8.2)])
        if bus in (5, 8):
            box = (box[0], box[1] + .20, box[2])
        mark(ax, box, rows, boxed=True, content_align="center")


def draw_compact_pair(pair, line_table, bus_table, meta, digits, output, name):
    plt.rcParams.update({"font.family":"STIXGeneral", "mathtext.fontset":"stix", "pdf.fonttype":42})
    fig = plt.figure(figsize=(7.10, 4.55), facecolor="white")
    ax = fig.add_axes([.012, .035, .978, .875])
    lines = [line_table[line_table.stage.eq(stage)].set_index("line") for stage in pair]
    buses = [bus_table[bus_table.stage.eq(stage)].set_index("bus") for stage in pair]
    opened = set().union(*(set(table.loc[~table.active].index) for table in lines))
    network(ax, meta, opened, show_fault=False, show_bus_labels=False, load_arrow=True)
    for label in ax.texts:
        label.set_fontsize(7.7)
    ax.set(xlim=(-.85, 26.2), ylim=(.45, 17.12))
    for line, (a, b) in TOPOLOGY.items():
        entries = [table.loc[line] for table in lines]
        side = reference_sender(entries[0])
        sender, receiver = (a, b) if side == "i" else (b, a)
        values = [signed(entry[f"P_{side}_pu"], digits, positive_sign=False) if entry.active else "0 (Open)"
                  for entry in entries]
        box = REFERENCE_LAYOUTS.get((line, side), (None, None, SIMPLE_LINE_BOXES[line]))[2]
        if entries[0].active and max(entries[0].P_i_pu, entries[0].P_j_pu) > 1e-10:
            box = draw_reference_arrow(ax, line, side)
        mark(ax, box,
             [time_row(rf"$P_{{{sender},{receiver}}}$", *values, size=9.2)])
    draw_devices(ax, buses, pair, meta, "p", digits, show_fault=False,
                 positive_sign=False, show_slack=False, load_consumption=True, power_size=8.7)
    draw_compact_voltages(ax, buses, meta["network"]["slack_bus"])
    clearing_comparison = tuple(pair) == ("fault", "post") and not meta.get("equilibria")
    if not clearing_comparison:
        timeline = f"{stage_stamp(pair[0],meta)}   →   {stage_stamp(pair[1],meta)}"
        fig.text(.5, .958, timeline, fontsize=9.6, color=INK, ha="center", va="center")
    crop = None
    if clearing_comparison:
        # Crop to visible diagram artists, not the larger invisible axes box.
        # Remove horizontal padding too, so column-width placement uses the diagram.
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        artists = [*ax.lines, *ax.patches, *ax.artists, *ax.texts]
        bounds = [artist.get_tightbbox(renderer) for artist in artists if artist.get_visible()]
        bounds = [box for box in bounds if box is not None and np.isfinite(box.extents).all()]
        content = Bbox.union(bounds).transformed(fig.dpi_scale_trans.inverted())
        crop = Bbox.from_extents(content.x0-.025, content.y0-.025,
                                content.x1+.025, content.y1+.025)
    with tempfile.TemporaryDirectory(prefix=".plot-", dir=output) as staging:
        for suffix in ("png", "pdf"):
            temporary = Path(staging)/f"{name}.{suffix}"
            fig.savefig(temporary, dpi=350, facecolor="white", bbox_inches=crop, pad_inches=0)
            temporary.replace(output/f"{name}.{suffix}")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path(__file__).parent/"data")
    parser.add_argument("--figures", type=Path, default=Path(__file__).parent/"figures")
    parser.add_argument("--case", default="vsm")
    pairs = {"fault_vs_post": ("fault", "post"),
             "pre_vs_post": ("pre", "post"), "pre_vs_fault": ("pre", "fault"),
             "equilibria": ("pre", "post")}
    parser.add_argument("--comparison", choices=pairs, default="fault_vs_post")
    parser.add_argument("--quantity", choices=("p", "q", "both"), default="both",
                        help="Quantities in the _full reference figure; the compact paper figure shows P only")
    parser.add_argument("--digits", type=int, choices=(2, 3), default=2)
    args = parser.parse_args()
    row, config, params = load_run(args.data, args.case)
    equilibria = args.comparison == "equilibria"
    if equilibria:
        selected = select_equilibria(args.data/args.case, params["gfm_buses"])
    else:
        selected = select_observations(args.data/args.case/"observations.csv.gz",
                                       params["gfm_buses"], config)
        fields = [f"b{bus}_{key}" for bus in params["gfm_buses"] for key in ["Ig_r_pu", "Ig_i_pu"]]
        jump = float(max(abs(selected["post"][fields]-selected["fault"][fields])))
        if jump > 1e-10:
            raise ValueError(f"Grid-side current must be continuous across clearing: {jump}")
    line_rows, bus_rows = [], []
    for stage, sample in selected.items():
        lines, buses, audit = calculate(config, params, sample, stage, check_observations=not equilibria)
        line_rows.extend(lines); bus_rows.extend(buses)
        print(f"{stage}: maximum balance/observation error {max(audit.values()):.3g} pu")
    meta = {"network": params, "equilibria": equilibria,
            "samples": {} if equilibria else {stage: float(s.t_absolute_s) for stage, s in selected.items()}}
    prefix = args.case.lower()
    name = f"power_flow_{prefix}_{args.comparison}"
    output = safe_output(args.figures/(name + ".pdf")).parent
    draw_pair(pairs[args.comparison], pd.DataFrame(line_rows), pd.DataFrame(bus_rows),
              meta, args.quantity, args.digits, output, name + "_full")
    draw_compact_pair(pairs[args.comparison], pd.DataFrame(line_rows), pd.DataFrame(bus_rows),
                      meta, args.digits, output, name)
    if not equilibria:
        print(f"{name}: grid-side-current jump {jump:.3g} pu")


if __name__ == "__main__":
    main()
