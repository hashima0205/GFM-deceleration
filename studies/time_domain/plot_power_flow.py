"""Draw pre-fault / post-clearing power flows directly from a time-domain run."""
from pathlib import Path
import argparse,tomllib,tempfile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch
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
    with tempfile.TemporaryDirectory(prefix='.plot-', dir=path.parent) as staging:
        for ext in ['pdf', 'png']:
            temporary = Path(staging)/(path.name + '.' + ext)
            fig.savefig(temporary, dpi=300, bbox_inches='tight')
            temporary.replace(path.with_suffix('.' + ext))
    plt.close(fig)

# The circuit is deliberately specific to the four-GFM/eight-bus study.
TOPOLOGY={j:tuple(p) for j,p in enumerate(tomllib.loads((ROOT/"models/parameters.toml").read_text())["network"]["branches"],1)}
BARS={1:((5,11.7),(5,14.7)),4:((11,11.7),(11,14.7)),6:((17.5,15),(20.6,15)),7:((3.8,5.9),(3.8,9.6)),8:((8,9.5),(12.4,9.5)),2:((8,5.4),(12.4,5.4)),5:((16.6,9.5),(21,9.5)),3:((16.6,5.4),(21,5.4))}
# Paths start at from_bus and end at to_bus, including the dogleg conductors.
PATHS={1:[(5,13),(11,13)],2:[(11,13.9),(18,13.9),(18,15)],3:[(19.4,9.5),(19.4,15)],4:[(19.4,5.4),(19.4,9.5)],5:[(12,5.4),(12,4.2),(17.2,4.2),(17.2,5.4)],6:[(11.6,5.4),(11.6,6.7),(17.8,6.7),(17.8,9.5)],7:[(11,12.2),(17.8,12.2),(17.8,9.5)],8:[(10.4,5.4),(10.4,9.5)],9:[(8.8,5.4),(8.8,7),(3.8,7)],10:[(3.8,8.3),(8.5,8.3),(8.5,9.5)],11:[(17.2,9.5),(17.2,8.35),(11.6,8.35),(11.6,9.5)]}
LINE_LABELS={1:(8,13.9),2:(14.7,14.65),3:(21.4,12.8),4:(20.75,6.6),5:(14.6,3.35),6:(14.6,7.4),7:(14.6,11.35),8:(11.05,7.65),9:(6.25,6.15),10:(6.2,8.95),11:(14.5,9.15)}
BUS_LABELS={1:(5,15.65,'center'),4:(11,15.65,'center'),6:(21.2,15.05,'left'),7:(3.8,10.35,'center'),8:(8.0,10.35,'left'),2:(7.7,5.45,'right'),3:(21.2,5.45,'left'),5:(22.8,9.5,'left')}
P_COLOR='#155d9c';Q_COLOR='#16806a';INK='#111111'


def audit_snapshot(voltages,branches,meta):
    """Audit and calculate bus/line powers from a reconstructed network snapshot."""
    v=voltages.set_index('bus')
    edges=branches.sort_values('line').copy()
    if set(v.index)!=set(range(1,9)) or len(v)!=8 or len(edges)!=11 or set(edges.line)!=set(TOPOLOGY):raise ValueError('Expected this study\'s eight buses and eleven branches')
    U={b:complex(v.loc[b,'U_r_pu'],v.loc[b,'U_i_pu']) for b in range(1,9)}
    if not all(np.isfinite([z.real,z.imag]).all() for z in U.values()):raise ValueError('Nonfinite bus voltages')
    if abs(U[6]-(1+0j))>1e-9:raise ValueError('This renderer expects the fixed Bus6 = 1 pu / 0 deg source')
    currents={b:0j for b in U};rows=[]
    for r in edges.itertuples(index=False):
        j=int(r.line);a=int(r.from_bus);b=int(r.to_bus)
        if j not in TOPOLOGY or TOPOLOGY[j]!=(a,b):raise ValueError(f'Unexpected topology for line {j}')
        if r.active not in [0,1] or r.R_pu<0 or r.X_pu<=0:raise ValueError(f'Invalid impedance/switch value for line {j}')
        z=complex(r.R_pu,r.X_pu);i=(U[a]-U[b])/z if r.active else 0j
        currents[a]+=i;currents[b]-=i
        sa=U[a]*np.conj(i);sb=U[b]*np.conj(-i)
        if abs(sa+sb-abs(i)**2*z)>1e-10:raise ValueError('Branch complex-power balance failed')
        rows.append(dict(line=j,from_bus=a,to_bus=b,active=bool(r.active),R_pu=r.R_pu,X_pu=r.X_pu,current_pu=abs(i),P_from_pu=sa.real,Q_from_pu=sa.imag,P_to_pu=sb.real,Q_to_pu=sb.imag,P_loss_pu=(sa+sb).real,Q_loss_pu=(sa+sb).imag))
    lines=pd.DataFrame(rows).set_index('line');busrows=[];errors=[]
    for b in range(1,9):
        net=U[b]*np.conj(currents[b]);ref=complex(v.loc[b,'reference_P_injection_pu'],v.loc[b,'reference_Q_injection_pu'])
        if b!=6:
            errors.append(abs(net-ref))
            if not np.isfinite(abs(ref)) or abs(net-ref)>1e-7:raise ValueError(f'KCL/model injection mismatch at Bus{b}: {net-ref}')
        busrows.append(dict(bus=b,V_pu=abs(U[b]),angle_rad=float(np.angle(U[b])),P_injection_pu=net.real,Q_injection_pu=net.imag))
    buses=pd.DataFrame(busrows).set_index('bus')
    G=float(meta['load_G_pu']);B=float(meta['capacitor_B_pu']);faultG=float(meta['fault_G_pu'])
    if min(G,B,faultG)<0:raise ValueError('Expected consuming conductances and capacitive Bus5 shunt')
    load=G*abs(U[5])**2;cap=B*abs(U[5])**2;fault=faultG*abs(U[4])**2
    if abs(buses.loc[5,'P_injection_pu']+load)>1e-7 or abs(buses.loc[5,'Q_injection_pu']-cap)>1e-7:raise ValueError('Bus5 load/shunt mismatch')
    if abs(buses.loc[4,'P_injection_pu']+fault)>1e-7:raise ValueError('Fault-shunt mismatch')
    gfm=buses.loc[[1,2,3,7],'P_injection_pu'].sum();slack=buses.loc[6,'P_injection_pu'];loss=lines.P_loss_pu.sum()
    error=gfm+slack-load-fault-loss
    if abs(error)>1e-7:raise ValueError('System active-power balance failed')
    summary=dict(GFM_terminal_P_pu=float(gfm),slack_P_pu=float(slack),load_P_pu=float(load),capacitor_Q_pu=float(cap),fault_P_pu=float(fault),line_P_loss_pu=float(loss),line_Q_loss_pu=float(lines.Q_loss_pu.sum()),P_balance_error_pu=float(error),max_nodal_power_error_pu=float(max(errors)))
    return buses,lines,meta,summary


def polyline(ax,points,**kwargs):
    xy=np.array(points);ax.plot(xy[:,0],xy[:,1],solid_capstyle='butt',**kwargs)


def ground(ax,x,y):
    for k,w in enumerate([.32,.22,.11]):polyline(ax,[(x-w,y-.12*k),(x+w,y-.12*k)],color=INK,lw=1.1)


def source(ax,b,x,y,port):
    radius=.63
    if b in [1,7]:polyline(ax,[(x+radius,y),port],color=INK,lw=1.5)
    else:polyline(ax,[(x,y+radius),port],color=INK,lw=1.5)
    ax.add_patch(Circle((x,y),radius,facecolor='white',edgecolor=INK,lw=1.6,zorder=4))
    xx=np.linspace(-.35,.35,70);ax.plot(x+xx,y+.14*np.sin(xx/.35*np.pi),color=INK,lw=1.7,zorder=5)


def along(path,frac):
    xy=np.array(path,float);lengths=np.linalg.norm(np.diff(xy,axis=0),axis=1);d=frac*lengths.sum()
    j=min(np.searchsorted(np.cumsum(lengths),d),len(lengths)-1)
    t=(d-(lengths[:j].sum()))/lengths[j];direction=(xy[j+1]-xy[j])/lengths[j]
    return xy[j]+t*(xy[j+1]-xy[j]),direction


def terminal_arrow(ax,path,at,power,kind):
    if abs(power)<5e-5:return
    point,direction=along(path,at)
    # At the far end positive power points back toward the line, from its bus.
    if at>.5:direction=-direction
    if power<0:direction=-direction
    # Use the path orientation for offsets, independent of the power sign.
    _,tangent=along(path,at);normal=np.array([-tangent[1],tangent[0]])
    point=point+(.14 if kind=='P' else -.14)*normal
    color=P_COLOR if kind=='P' else Q_COLOR
    ax.add_patch(FancyArrowPatch(point-.29*direction,point+.29*direction,arrowstyle='-|>',mutation_scale=10,lw=1.15,color=color,zorder=6))


def open_line(ax,j):
    # The interruption is drawn electrically open, never as a connected dashed edge.
    path=PATHS[j]
    if j!=7:raise ValueError('Only the study contingency line 4-5 is expected to be open')
    polyline(ax,[path[0],(14.1,12.2)],color=INK,lw=1.3)
    polyline(ax,[(15.0,12.2),*path[1:]],color=INK,lw=1.3)
    for x in [14.1,15.0]:ax.add_patch(Circle((x,12.2),.055,color='white',ec=INK,lw=1,zorder=6))
    polyline(ax,[(14.1,12.2),(14.88,12.65)],color=INK,lw=1.3)


def draw_single_line(buses,lines,meta,summary,*,schematic=False,flow='both',digits=3,title=None):
    """Return a Matplotlib Figure; this function writes no files."""
    plt.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,'svg.fonttype':'none'})
    fig,ax=plt.subplots(figsize=(7.2,4.9) if schematic else (16.5,11.5));fig.patch.set_facecolor('white')
    ax.set(xlim=(.1,26.4),ylim=(.2,17.1),aspect='equal');ax.axis('off')
    for j,r in lines.iterrows():
        if r.active:polyline(ax,PATHS[j],color=INK,lw=1.3,zorder=1)
        else:open_line(ax,j)
    for a,b in BARS.values():polyline(ax,[a,b],color=INK,lw=4,zorder=3)
    for b,x,y,port in [(1,2.7,13,(5,13)),(7,1.5,7.7,(3.8,7.7)),(2,9.7,2.5,(9.7,5.4)),(3,19.4,2.5,(19.4,5.4))]:
        source(ax,b,x,y,port)
        ax.text(x,y-.91,'GFM',ha='center',va='top',fontsize=10)
        if not schematic:
            r=buses.loc[b];ax.text(x,y-1.29,f'P {r.P_injection_pu:+.{digits}f}  Q {r.Q_injection_pu:+.{digits}f}',ha='center',va='top',fontsize=8.8)
    # The hatched infinite-bus termination follows the user's reference image.
    for x in np.linspace(17.8,20.2,5):polyline(ax,[(x,15),(x+.32,15.55)],color=INK,lw=2.1)
    ax.text(19.0,16.0,'Infinite grid / slack',ha='center',fontsize=10)
    if not schematic:
        r=buses.loc[6];ax.text(21.2,14.2,f'Grid injection\nP {r.P_injection_pu:+.{digits}f}\nQ {r.Q_injection_pu:+.{digits}f}',fontsize=9,ha='left',va='top')
    # Separate constant-impedance load and capacitive shunt at Bus5.
    polyline(ax,[(20.6,9.5),(20.6,10.8),(22.2,10.8)],color=INK,lw=1.3)
    ax.add_patch(FancyArrowPatch((22.1,10.8),(22.75,10.8),arrowstyle='-|>',mutation_scale=15,color=INK,lw=1.3))
    loadtext='Load' if schematic else f'Load\nP = {summary["load_P_pu"]:.{digits}f} pu'
    ax.text(23.0,10.8,loadtext,ha='left',va='center',fontsize=9.5)
    if float(meta['capacitor_B_pu'])>0:
        polyline(ax,[(20.9,9.5),(22.2,9.5),(22.2,8.1)],color=INK,lw=1.3)
        for y in [8.1,7.85]:polyline(ax,[(21.83,y),(22.57,y)],color=INK,lw=1.7)
        polyline(ax,[(22.2,7.85),(22.2,7.15)],color=INK,lw=1.3);ground(ax,22.2,7.15)
        captext='Shunt capacitor' if schematic else f'Shunt capacitor\nB = {float(meta["capacitor_B_pu"]):g} pu\nQ = +{summary["capacitor_Q_pu"]:.{digits}f} pu'
        ax.text(22.9,7.95,captext,ha='left',va='center',fontsize=9.2)
    if float(meta['fault_G_pu'])>0 or schematic:
        polyline(ax,[(11,11.7),(11,10.9)],color=INK,lw=1.3)
        polyline(ax,[(11.14,10.95),(10.89,10.6),(11.13,10.65),(10.91,10.25)],color='#b2182b',lw=1.8)
        ground(ax,11,10.2);ax.text(11.5,10.75,'Bus 4 fault\n1.00–1.15 s' if schematic else f'Fault shunt\nP = {summary["fault_P_pu"]:.{digits}f}',fontsize=8.5,va='top')
    for b,(x,y,ha) in BUS_LABELS.items():
        r=buses.loc[b]
        label=f'Bus {b}'
        if not schematic:label+=f'\n{r.V_pu:.{digits}f} pu  /  {r.angle_rad:+.4f} rad'
        ax.text(x,y,label,ha=ha,va='center',fontsize=8.2 if schematic else 10.2,linespacing=1.5,bbox=dict(facecolor='white',edgecolor='none',pad=1.5),zorder=7)
    if schematic:
        ax.text(14.6,11.5,'L7: opens at clearing',ha='center',fontsize=7.5,color='#a31a1a')
        for j,(xx,yy) in LINE_LABELS.items():
            if j!=7:ax.text(xx,yy,f'L{j}',ha='center',fontsize=6.5,bbox=dict(facecolor='white',edgecolor='none',pad=.2))
    if not schematic:
        for j,r in lines.iterrows():
            x,y=LINE_LABELS[j];a,b=TOPOLOGY[j]
            if not r.active:
                ax.text(x,y,f'L{j}  OPEN',ha='center',va='center',fontsize=9,color='#a31a1a',bbox=dict(facecolor='white',edgecolor='none',pad=1),zorder=8);continue
            ax.text(x,y+.34,f'L{j}  ({a} / {b})',fontsize=8.4,ha='center',va='center',bbox=dict(facecolor='white',edgecolor='none',pad=.6),zorder=8)
            for k,yy,color in [('P',y,P_COLOR),('Q',y-.32,Q_COLOR)]:
                if flow not in ['both',k.lower()]:continue
                va=float(r[f'{k}_from_pu']);vb=float(r[f'{k}_to_pu'])
                ax.text(x,yy,f'{k}  {va:+.{digits}f} / {vb:+.{digits}f}',fontsize=8.3,color=color,ha='center',va='center',bbox=dict(facecolor='white',edgecolor='none',pad=.6),zorder=8)
                for at,power in [(.16,va),(.84,vb)]:terminal_arrow(ax,PATHS[j],at,power,k)
    if title is None:title='Eight-bus four-GFM system' if schematic else str(meta['snapshot']).replace('_',' ')
    fig.suptitle(title,fontsize=10 if schematic else 15,y=.98)
    if not schematic:
        context='Equilibrium' if int(meta['is_equilibrium']) else f'Saved dynamic state, t = {float(meta["time_absolute_s"]):g} s'
        fig.text(.5,.945,f'{context}   |   {meta["control_conditions"]}   |   Bus6 = 1 pu ∠0°',ha='center',fontsize=10)
        fig.text(.5,.065,'P: blue arrows     Q: green arrows     Line labels (a / b): signed power from each bus into the line [pu].',ha='center',fontsize=9)
        fig.text(.5,.044,'Two positive terminal Q values mean reactive absorption along the line. Device P/Q: positive injection into the network.',ha='center',fontsize=8.5)
        fig.text(.5,.023,f'GFM {summary["GFM_terminal_P_pu"]:.{digits}f} + grid {summary["slack_P_pu"]:+.{digits}f} = load {summary["load_P_pu"]:.{digits}f} + fault {summary["fault_P_pu"]:.{digits}f} + line losses {summary["line_P_loss_pu"]:.{digits}f} pu',ha='center',fontsize=9)
    fig.subplots_adjust(left=.015,right=.985,bottom=.095 if not schematic else .03,top=.91)
    return fig



def snapshot(data,case,stage,post_time=1.0):
    folder=Path(data)/case
    row,cfg=case_info(case,data)
    record=folder/'run_record.toml'
    if 'network' in cfg:settings=cfg
    elif record.is_file():settings=tomllib.loads(tomllib.loads(record.read_text())['study_text'])
    else:settings=tomllib.loads(tomllib.loads((Path(data)/'manifest.toml').read_text())['study_text'])
    network=settings['network'];buses=network['gfm_buses']
    fields=['stage','t_absolute_s','t_post_s',*[f'b{b}_{key}' for b in buses for key in ['Ig_r_pu','Ig_i_pu','U_r_pu','U_i_pu']]]
    observations=pd.read_csv(folder/'observations.csv.gz',usecols=fields)
    if stage=='pre':sample=observations[observations.stage.eq('pre')].iloc[0]
    else:
        found=observations[observations.stage.eq('post') & np.isclose(observations.t_post_s,post_time,rtol=0,atol=1e-10)]
        if len(found)!=1:raise ValueError(f'{case}: need exactly one saved post-fault sample at {post_time:g} s; run a sufficiently long simulation')
        sample=found.iloc[0]
    n=max(max(edge) for edge in network['branches']);Y=np.zeros((n,n),complex);edges=[]
    for j,((a,b),(r,x)) in enumerate(zip(network['branches'],cfg['lines'],strict=True),1):
        active=not (stage=='post' and j in network['opened_lines'])
        admittance=1/complex(r,x) if active else 0j
        Y[a-1,a-1]+=admittance;Y[b-1,b-1]+=admittance;Y[a-1,b-1]-=admittance;Y[b-1,a-1]-=admittance
        edges.append(dict(line=j,from_bus=a,to_bus=b,active=int(active),R_pu=r,X_pu=x))
    line_Y=Y.copy();load=network['load_bus']-1;slack=network['slack_bus']-1
    Y[load,load]+=complex(cfg['G'],cfg['B'])
    injection=np.zeros(n,complex)
    for b in buses:injection[b-1]=complex(sample[f'b{b}_Ig_r_pu'],sample[f'b{b}_Ig_i_pu'])
    U=np.ones(n,complex);non=np.array([b for b in range(n) if b!=slack])
    U[non]=np.linalg.solve(Y[np.ix_(non,non)],injection[non]-Y[non,slack])
    saved=np.array([complex(sample[f'b{b}_U_r_pu'],sample[f'b{b}_U_i_pu']) for b in buses])
    error=np.max(np.abs(U[np.array(buses)-1]-saved))
    if error>1e-8:raise ValueError(f'Network voltages disagree with the saved simulation: {error}')
    reference=injection.copy();reference[load]=-complex(cfg['G'],cfg['B'])*U[load]
    reference[slack]=(line_Y@U)[slack]
    voltage_rows=[]
    for b in range(n):
        power=U[b]*np.conj(reference[b])
        voltage_rows.append(dict(bus=b+1,U_r_pu=U[b].real,U_i_pu=U[b].imag,reference_P_injection_pu=power.real,reference_Q_injection_pu=power.imag))
    if row['control']=='VSM':label=f"VSM: H={float(row['H']):g} s, mp={100*float(row['mp']):g}%, D1={row['D1']}, D2={row['D2']}"
    else:label=f"Droop: tau_p={float(row['taup']):g} s, mp={100*float(row['mp']):g}%"
    meta=dict(snapshot=f'{case}_{stage}',case=case,time_absolute_s=sample.t_absolute_s,t_post_s=sample.t_post_s,
              stage=stage,is_equilibrium=int(stage=='pre'),control_conditions=label,
              load_G_pu=cfg['G'],capacitor_B_pu=cfg['B'],fault_G_pu=0.0)
    return audit_snapshot(pd.DataFrame(voltage_rows),pd.DataFrame(edges),meta)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data',type=Path,default=Path(__file__).parent/'data')
    p.add_argument('--figures',type=Path,default=Path(__file__).parent/'figures')
    p.add_argument('--case',default='C')
    p.add_argument('--post-time',type=float,default=1.0)
    a=p.parse_args()
    for stage,name,title in [('pre',f'{a.case}_pre_equilibrium',f'Power flow: Case {a.case}, pre-fault equilibrium'),
                             ('post',f'{a.case}_post_{a.post_time:g}s',f'Power flow: Case {a.case}, {a.post_time:g} s after fault clearing')]:
        result=snapshot(a.data,a.case,stage,a.post_time)
        save_figure(draw_single_line(*result,title=title),a.figures/name)
        print(f"{name}: power-balance residual {result[3]['P_balance_error_pu']:.3g} pu")
if __name__=='__main__':main()
