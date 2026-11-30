"""Read-only reference data and output helpers shared by figure renderers."""
from pathlib import Path
import csv, hashlib, sys, tomllib
ROOT=Path(__file__).resolve().parents[1]
REFERENCE=ROOT/'studies/time_domain/data'
_verified=set()
def option(name,default):
    return Path(sys.argv[sys.argv.index(name)+1]).resolve() if name in sys.argv else Path(default)
RESULTS=option('--results',REFERENCE)
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def verify(folder):
    folder=Path(folder).resolve()
    if folder in _verified:return folder
    if folder.is_relative_to(REFERENCE):
        manifest=tomllib.loads((REFERENCE/'manifest.toml').read_text())
        prefix=str(folder.relative_to(ROOT))+'/'
        files={k:v for k,v in manifest['files'].items() if k.startswith(prefix)}
        if not files:raise ValueError(f'No reference identity for {folder}')
        hashes={**manifest['model'],**files}
    else:
        record=tomllib.loads((folder/'run_record.toml').read_text())
        hashes={**record.get('code',{}),**record.get('inputs',{}),**record.get('files',{})}
        if not hashes:raise ValueError(f'Incomplete run: {folder}')
    for name,value in hashes.items():
        if sha(ROOT/name)!=value:raise ValueError(f'Changed saved data: {name}')
    _verified.add(folder);return folder
def case_info(tag):
    if RESULTS==REFERENCE:
        with (ROOT/'studies/time_domain/cases.csv').open() as f:
            row=next(r for r in csv.DictReader(f) if r['case']==tag)
        return row,tomllib.loads((ROOT/'src/parameters.toml').read_text())
    record=tomllib.loads((RESULTS/tag/'run_record.toml').read_text())
    return record['case'],tomllib.loads(record['config_text'])
def study():return tomllib.loads((ROOT/'src/settings.toml').read_text())
def main_cases():return study()['cases']['main']
def safe_output(path):
    path=Path(path).resolve()
    protected=[ROOT/'src',ROOT/'docs',*[ROOT/'studies'/s/p for s in ['time_domain','basin'] for p in ['data','figures']]]
    if any(path.is_relative_to(p) for p in protected):raise ValueError(f'Reference/source output forbidden: {path}')
    path.parent.mkdir(parents=True,exist_ok=True);return path
def save_figure(fig,path):
    import matplotlib.pyplot as plt
    path=safe_output(path)
    for ext in ['pdf','png']:fig.savefig(path.with_suffix('.'+ext),dpi=300,bbox_inches='tight')
    plt.close(fig)
