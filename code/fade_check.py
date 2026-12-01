import json,numpy as np,warnings;warnings.filterwarnings("ignore")
import itur.models.itu837 as p837, itur.models.itu1623 as t
from e2e_core import *
d=json.load(open('rq1_results.json')); P=np.array(d['p']); v=d['sites']['Montería']
prain=float(np.asarray(p837.rainfall_probability(v['lat'],v['lon']).value))
for k,f,M in [('Ku DL 12 GHz',12.0,7.4),('Ka DL 20 GHz',19.95,22.1)]:
    fm=make_mapper(P,v[k],prain); rng=np.random.default_rng(7); x0=None; durs=[]; tot=0; Y=20
    for y in range(Y):
        x=gauss_markov(NY,rng,x0); x0=x[-1]; r=fm(x)>M; tot+=r.sum()*TS; n,dd=events(r); durs+=list(dd)
    durs=np.array(durs); Ttot=tot/Y
    D=np.array([10,60,300,600,1800])
    Nsim=[(durs>=Dd).sum()/Y for Dd in D]
    N1623=np.asarray(t.fade_duration_number_fades(D,M,60,f,Ttot))
    print(k,'M',M,'T_tot s/yr',round(Ttot),'\n D',D,'\n sim N(d>D)/yr',np.round(Nsim,1),'\n P.1623      ',np.round(N1623,1))
