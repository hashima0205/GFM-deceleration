"""Read saved calculation data with its recorded settings, and write figures."""
from pathlib import Path
import tomllib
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
def study():return tomllib.loads((ROOT/'models/settings.toml').read_text())
def safe_output(path):
    path=Path(path).resolve()
    protected=[ROOT/'models',ROOT/'docs',*[ROOT/'studies'/s/'data' for s in ['time_domain','basin']]]
    if any(path.is_relative_to(p) for p in protected):raise ValueError(f'Figure output cannot replace numerical data or source: {path}')
    path.parent.mkdir(parents=True,exist_ok=True);return path
def save_figure(fig,path):
    import matplotlib.pyplot as plt
    path=safe_output(path)
    for ext in ['pdf','png']:fig.savefig(path.with_suffix('.'+ext),dpi=300,bbox_inches='tight')
    plt.close(fig)
