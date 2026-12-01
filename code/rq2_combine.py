import json,numpy as np
r=json.load(open('rq2_results.json'))['res']
def U(mtbf,mttr): return mttr/(mtbf+mttr)
SAT={'with in-orbit spare':0.03/8766,'no spare':16.2/8766}     # article A, GEO U=15 y, p=0.95, M2
TERM={'single, MTTR 24 h':U(50000,24),'single, MTTR 4 h':U(50000,4),'1+1 ODU, MTTR 24 h':(U(50000,24))**2*2}  # approx parallel
GW=U(200000,4)
def need(Mg,Ur,Ueq,target):
    Ut=1-(1-np.array(Ur))*(1-Ueq)
    ok=np.where(Ut<=target)[0]
    if Ueq>=target or len(ok)==0: return None
    # interpolate in log U
    j=ok[0]
    if j==0: return Mg[0]
    x0,x1=Mg[j-1],Mg[j]; y0,y1=np.log10(Ut[j-1]),np.log10(Ut[j])
    return float(x0+(np.log10(target)-y0)*(x1-x0)/(y1-y0))
out={'TERM':TERM,'SAT':SAT,'GW':GW,'rows':[]}
print('Equipment unavailability (%):',{k:round(v*100,4) for k,v in TERM.items()},'GW',round(GW*100,4),{k:round(v*100,5) for k,v in SAT.items()})
for key,v in r.items():
    s,k,mod=key.split('|')
    for tn,ut in TERM.items():
        for sn,us in SAT.items():
            Ueq=1-(1-ut)*(1-GW)*(1-us)
            row={'site':s,'band':k,'model':mod,'terminal':tn,'sat':sn,'U_eq_%':Ueq*100,
                 'M_99.9':need(v['margins'],v['U_rain'],Ueq,1e-3),'M_99.99':need(v['margins'],v['U_rain'],Ueq,1e-4),
                 'M_cross':float(np.interp(-np.log10(Ueq),-np.log10(np.array(v['U_rain'])+1e-12),v['margins']))}
            out['rows'].append(row)
json.dump(out,open('rq2_summary.json','w'),indent=1)
print(f"{'site':13s}{'band':14s}{'mod':4s} M99.9  M99.99(4h) Mcross  ev/yr@M99.9 dur_min")
for key,v in r.items():
    s,k,mod=key.split('|')
    base=[x for x in out['rows'] if x['site']==s and x['band']==k and x['model']==mod and x['terminal']=='single, MTTR 24 h' and x['sat']=='with in-orbit spare'][0]
    b4=[x for x in out['rows'] if x['site']==s and x['band']==k and x['model']==mod and x['terminal']=='single, MTTR 4 h' and x['sat']=='with in-orbit spare'][0]
    m=base['M_99.9']; j=int(np.argmin(abs(np.array(v['margins'])-(m or 0))))
    f=lambda z: '  -- ' if z is None else f'{z:5.1f}'
    print(f"{s:13s}{k:14s}{mod:4s} {f(m)}  {f(b4['M_99.99'])}     {base['M_cross']:5.1f}  {v['rain_events_per_yr'][j]:6.1f}  {v['rain_mean_dur_min'][j]:6.1f}")
