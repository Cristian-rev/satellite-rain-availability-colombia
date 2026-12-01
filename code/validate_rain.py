import json,numpy as np,warnings;warnings.filterwarnings("ignore")
import itur.models.itu837 as p837
from e2e_core import *
d=json.load(open('rq1_results.json')); P=np.array(d['p']); v=d['sites']['Montería']
prain=float(np.asarray(p837.rainfall_probability(v['lat'],v['lon']).value))
f=make_mapper(P,v['Ku DL 12 GHz'],prain); rng=np.random.default_rng(20261130)
x0=None; cnt={p:0 for p in [1,0.1,0.01,0.001]}; thr={p:np.interp(np.log10(p),np.log10(P),v['Ku DL 12 GHz']) for p in cnt}
Y=30; tot=0
for y in range(Y):
    x=gauss_markov(NY,rng,x0); x0=x[-1]; A=f(x); tot+=NY
    for p in cnt: cnt[p]+=(A>thr[p]).sum()
print('P_rain',round(prain,2))
for p in cnt: print(f'target {p}%  sim {cnt[p]/tot*100:.4f}%  (A={thr[p]:.1f} dB)')
