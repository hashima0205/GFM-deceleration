"""Redraw the paper's Case C pre-fault / clearing +1 s power-flow pair."""
from pathlib import Path
import argparse,sys
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'src'))
from network_plot import load_snapshot,draw_single_line
from postprocess import save_figure

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,default=Path(__file__).parent/'outputs')
    a=p.parse_args()
    for folder,name,title in [('pre','C_pre_equilibrium','Case C: pre-fault equilibrium'),('post_1s','C_post_1s','Case C: 1 s after clearing')]:
        data=load_snapshot(Path(__file__).parent/'data/flows'/folder)
        fig=draw_single_line(*data,title=title)
        save_figure(fig,a.output/name)
if __name__=='__main__':main()
