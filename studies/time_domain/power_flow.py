"""Draw pre-fault / post-clearing power flows directly from a time-domain run."""
from pathlib import Path
import argparse,sys,tomllib
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'src'))
from network_plot import audit_snapshot,draw_single_line
from postprocess import verify,case_info,save_figure


def snapshot(data,case,stage,post_time=1.0):
    folder=verify(Path(data)/case)
    row,cfg=case_info(case,data)
    record=folder/'run_record.toml'
    if record.is_file():settings=tomllib.loads(tomllib.loads(record.read_text())['study_text'])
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
    for stage,name,title in [('pre',f'{a.case}_pre_equilibrium',f'Case {a.case}: pre-fault equilibrium'),
                             ('post',f'{a.case}_post_{a.post_time:g}s',f'Case {a.case}: {a.post_time:g} s after clearing')]:
        result=snapshot(a.data,a.case,stage,a.post_time)
        save_figure(draw_single_line(*result,title=title),a.figures/name)
        print(f"{name}: power-balance residual {result[3]['P_balance_error_pu']:.3g} pu")
if __name__=='__main__':main()
