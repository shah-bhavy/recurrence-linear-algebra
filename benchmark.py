from time import perf_counter
from ds.methods import loop,dp
from math_engine.core import matrix_term
from db.store import connect,recurrence,save_benchmark,save_term
import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def run(c,s,ns):
    rows=[]; db=connect(); r=recurrence(db,c,s)
    for n in ns:
        values=[]
        for name,fn in [('Loop',loop),('DP',dp),('Matrix power',matrix_term)]:
            t=perf_counter(); v=fn(c,s,n); elapsed=perf_counter()-t
            values.append(v); rows.append((n,name,elapsed)); save_benchmark(db,r,n,name,elapsed)
        assert values[0]==values[1]==values[2]
        save_term(db,r,n,values[0])
    db.close(); return rows

def plot(rows):
    fig,ax=plt.subplots(figsize=(8,4.5))
    for name in ['Loop','DP','Matrix power']:
        points=[(n,t) for n,m,t in rows if m==name]; ax.plot(*zip(*points),marker='o',label=name)
    ax.set(xscale='log',yscale='log',xlabel='Term index n',ylabel='Seconds',title='Measured recurrence runtimes'); ax.grid(alpha=.25); ax.legend(); fig.tight_layout(); return fig
if __name__=='__main__':
    rows=run([1,1],[0,1],[100,1000,10000,100000,1000000]); p=Path('report')
    with (p/'benchmark.csv').open('w',newline='') as f:
        w=csv.writer(f); w.writerow(['n','method','seconds']); w.writerows(rows)
    plot(rows).savefig(p/'benchmark.png',dpi=160); print(rows)
