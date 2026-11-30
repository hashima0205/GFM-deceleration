"""Import only the paper's point CSV and two trajectories from Hashima's archive."""
from pathlib import Path
import argparse,hashlib,json,zipfile
import pandas as pd
HERE=Path(__file__).resolve().parent
WANTED={'points.csv':'case_C_basin_points.csv',
        'recovery.csv':'trace_duration_0.500_20.0_strict.csv',
        'negative_rotation.csv':'trace_duration_0.150_20.0_strict.csv'}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('archive',type=Path,help='ZIP or extracted directory')
    a=p.parse_args();payload={}
    if a.archive.is_dir():
        for name,source in WANTED.items():
            found=list(a.archive.rglob(source))
            if len(found)!=1:raise ValueError(f'Expected one {source}, found {len(found)}')
            payload[name]=found[0].read_bytes()
    else:
        with zipfile.ZipFile(a.archive) as z:
            for name,source in WANTED.items():
                found=[n for n in z.namelist() if Path(n).name==source]
                if len(found)!=1:raise ValueError(f'Expected one {source}, found {len(found)}')
                payload[name]=z.read(found[0])
    from io import BytesIO
    points=pd.read_csv(BytesIO(payload['points.csv']))
    required={'case','angle_rad','frequency_deviation_hz','classification'}
    if not required.issubset(points.columns) or len(points.query("case == 'C'"))!=376:
        raise ValueError('Expected the publication 376-point Case C section')
    for name,duration in [('recovery.csv',.5),('negative_rotation.csv',.15)]:
        frame=pd.read_csv(BytesIO(payload[name]))
        if not {'stage','t_post_s','theta_rad','df_Hz','duration_s','fault_G_pu'}.issubset(frame.columns):
            raise ValueError(f'Incomplete trajectory: {name}')
        if set(frame.stage)!={'fault','post'} or not (frame.duration_s.eq(duration).all() and frame.fault_G_pu.eq(20).all()):
            raise ValueError(f'Wrong fault settings: {name}')
    data=HERE/'data';data.mkdir(exist_ok=True)
    for name,content in payload.items():
        dest=data/name
        if dest.exists() and dest.read_bytes()!=content:raise FileExistsError(f'Refusing to replace different data: {dest}')
    for name,content in payload.items():(data/name).write_bytes(content)
    (data/'import.json').write_text(json.dumps({'source':a.archive.name,'files':{k:hashlib.sha256(v).hexdigest() for k,v in payload.items()}},indent=2)+'\n')
    print('Imported 376 points and two fault trajectories into studies/basin/data/')
if __name__=='__main__':main()
