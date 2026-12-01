import json,numpy as np
from rq2_combine import need
r=json.load(open('rq2_results.json'))['res']; S=json.load(open('rq2_summary.json'))
GW=S['GW']; sat=S['SAT']['with in-orbit spare']
out={}
for band in ['Ku DL 12 GHz','Ka DL 20 GHz']:
    v=r[f'Montería|{band}|ITU']
    for mtbf in [20000,50000,100000]:
        for mttr in [4,24,72]:
            ut=mttr/(mtbf+mttr); Ueq=1-(1-ut)*(1-GW)*(1-sat)
            out[f'{band}|{mtbf}|{mttr}']={'Ueq_%':Ueq*100,'M99.9':need(v['margins'],v['U_rain'],Ueq,1e-3)}
            print(band,mtbf,mttr,round(Ueq*100,3),out[f'{band}|{mtbf}|{mttr}']['M99.9'])
    for sn,us in S['SAT'].items():
        Ueq=1-(1-50000 and 24/50024)*(1-GW)*(1-us)
        print(band,'sat',sn,round(Ueq*100,3),need(v['margins'],v['U_rain'],Ueq,1e-3))
json.dump(out,open('sens_results.json','w'),indent=1)
