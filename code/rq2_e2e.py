"""RQ2 (rain part, time domain; equipment combined analytically in rq2_combine.py): end-to-end unavailability (rain + equipment) vs fade margin, 7 sites x 2 bands (+YLO sensitivity)."""
import json,numpy as np,warnings,time;warnings.filterwarnings("ignore")
import itur.models.itu837 as p837
from e2e_core import *
SEED=20261130; Y=30
EQ={'terminal':(50000.0,24.0),'gateway':(200000.0,4.0)}   # MTBF h, MTTR h (base case)
M={'Ku DL 12 GHz':np.arange(1,26,1.0),'Ka DL 20 GHz':np.arange(2,51,2.0)}
d=json.load(open('rq1_results.json')); P=np.array(d['p'])
res={}
runs=[(s,k,'ITU') for s in d['sites'] for k in M]+[(s,k,'YLO') for s in ['Montería','Barranquilla','Bogotá'] for k in M]
t0=time.time()
for i,(s,k,mod) in enumerate(runs):
    v=d['sites'][s]; prain=float(np.asarray(p837.rainfall_probability(v['lat'],v['lon']).value))
    Ag=np.array(v[k] if mod=='ITU' else v['YLO '+k]); pg=P
    if mod=='YLO':   # use YLO only where monotone (p>=0.005%); below, extend with ITU-R slope
        ok=P>=0.005; pg=P[ok]; Ag=Ag[ok]
    f=make_mapper(pg,Ag,prain)
    rng=np.random.default_rng([SEED,i])
    Mg=M[k]; ur=np.zeros(len(Mg)); ut=np.zeros(len(Mg)); nr=np.zeros(len(Mg)); dr=[[] for _ in Mg]
    ue=0; ne=0; de=[]; x0=None
    for y in range(Y):
        x=gauss_markov(NY,rng,x0); x0=x[-1]; A=f(x)
        for j,m in enumerate(Mg):
            r=A>m; ur[j]+=r.mean(); n,dd=events(r); nr[j]+=n; dr[j]+=list(dd)
    res[f'{s}|{k}|{mod}']={'margins':Mg.tolist(),'U_rain':(ur/Y).tolist(),
        'rain_events_per_yr':(nr/Y).tolist(),'rain_mean_dur_min':[float(np.mean(x)/60) if x else 0 for x in dr],
        'rain_p95_dur_min':[float(np.percentile(x,95)/60) if x else 0 for x in dr],'P_rain':prain}
    print(f'{i+1}/{len(runs)} {s} {k} {mod} Ur(M0)={ur[0]/Y*100:.3f}% t={time.time()-t0:.0f}s',flush=True)
json.dump({'Y':Y,'seed':SEED,'EQ':EQ,'TS':TS,'beta':BETA,'res':res},open('rq2_results.json','w'),indent=1)
