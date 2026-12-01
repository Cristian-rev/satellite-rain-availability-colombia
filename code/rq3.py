import json,numpy as np,warnings;warnings.filterwarnings("ignore")
import itur.models.itu618 as p618
from scipy.optimize import brentq
r=json.load(open('rq2_results.json'))['res']; S=json.load(open('rq2_summary.json'))
d=json.load(open('rq1_results.json'))
out={'M_20ev':{},'M_9999_1p1':{},'diversity':{}}
# margin for outage intensity <= 20 events/yr (ITU-R S.1806)
for key,v in r.items():
    Mg=np.array(v['margins']); ev=np.array(v['rain_events_per_yr'])
    ok=np.where(ev<=20)[0]; out['M_20ev'][key]=float(Mg[ok[0]]) if len(ok) else None
for row in S['rows']:
    if row['terminal']=='1+1 ODU, MTTR 24 h' and row['sat']=='with in-orbit spare':
        out['M_9999_1p1'][f"{row['site']}|{row['band']}|{row['model']}"]=row['M_99.99']
# site diversity (ITU-R P.618 sect. 2.2.4.1), Montería Ka 20 GHz and Ku 12 GHz, second site due east
v=d['sites']['Montería']; la,lo,el=v['lat'],v['lon'],v['el']
for f,band in [(12.0,'Ku'),(19.95,'Ka')]:
    for dkm in [0,5,10,20]:
        lo2=lo+dkm/(111.32*np.cos(np.radians(la)))
        def g(a,target):
            if dkm==0: return float(np.asarray(p618.rain_attenuation(la,lo,f,el,p=target).value))-a
            return np.log10(float(np.asarray(p618.site_diversity_rain_outage_probability(la,lo,a,el,la,lo2,a,el,f,tau=45 if band=='Ka' else 0).value))+1e-12)-np.log10(target)
        res={}
        for target in [0.05,0.01]:
            try: res[target]=(float(np.asarray(p618.rain_attenuation(la,lo,f,el,p=target,tau=45 if band=='Ka' else 0).value)) if dkm==0 else brentq(g,0.2,80,args=(target,)))
            except Exception as e: res[target]=None
        out['diversity'][f'{band}|{dkm}km']=res; print(band,dkm,'km',{k:(round(x,1) if x else x) for k,x in res.items()})
json.dump(out,open('rq3_results.json','w'),indent=1)
print('M for <=20 events/yr:',{k:v for k,v in out['M_20ev'].items() if 'ITU' in k})
print('M 99.99 with 1+1:',{k:(round(v,1) if v else v) for k,v in out['M_9999_1p1'].items() if 'ITU' in k})
