import json,numpy as np,warnings;warnings.filterwarnings("ignore")
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Polygon
import itur.models.itu837 as p837, itur.models.itu1623 as t1623, itur.models.itu618 as p618
from e2e_core import *
from rq2_combine import need
plt.rcParams.update({'font.family':'serif','font.serif':['Times New Roman','Liberation Serif','DejaVu Serif'],'font.size':8})
OUT='../figures/'
# ---------- Fig. 1: model diagram ----------
fig,ax=plt.subplots(figsize=(3.3,2.6)); ax.set_xlim(0,10); ax.set_ylim(0,8); ax.axis('off')
def box(x,y,w,h,txt,fc='white'):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.08',fc=fc,ec='k',lw=0.8)); ax.text(x+w/2,y+h/2,txt,ha='center',va='center',fontsize=6.8)
box(3.6,6.4,2.8,1.1,'GEO satellite (61° W)\n$U_S$: in-orbit spare / none','0.92')
box(0.2,0.4,2.6,1.3,'Gateway\n$U_G$ (MTBF, MTTR)\nuplink protected','0.92')
box(7.2,0.4,2.6,1.3,'Remote terminal\n$U_T$ (MTBF, MTTR,\n1+1 option)','0.92')
for (x0,y0,x1,y1) in [(1.6,1.75,4.3,6.35),(5.7,6.35,8.4,1.75)]:
    ax.add_patch(FancyArrowPatch((x0,y0),(x1,y1),arrowstyle='-|>',mutation_scale=8,lw=0.9,color='k'))
ax.text(2.3,4.4,'uplink',rotation=63,fontsize=6.5); ax.text(7.25,4.6,'downlink\n12 / 20 GHz',rotation=-63,fontsize=6.5,ha='center')
# rain cloud
ax.add_patch(FancyBboxPatch((6.3,2.9),2.3,1.0,boxstyle='round,pad=0.15',fc='0.75',ec='k',lw=0.6))
ax.text(7.45,3.4,'rain fade $A_k$\n(P.618 / YLO, P.1853)',ha='center',va='center',fontsize=6.2)
for xx in [6.6,7.0,7.4,7.8,8.2]: ax.plot([xx,xx-0.15],[2.75,2.35],color='0.35',lw=0.6)
ax.text(5.0,0.25,'$U_{tot}=1-[1-U_{rain}(M)](1-U_T)(1-U_G)(1-U_S)$',ha='center',fontsize=6.8)
fig.tight_layout(); fig.savefig(OUT+'Fig1_model.png',dpi=300); fig.savefig(OUT+'Fig1_model.tiff',dpi=300); plt.close()
# ---------- Fig. 3: fade-duration validation ----------
d=json.load(open('rq1_results.json')); P=np.array(d['p']); v=d['sites']['Montería']
prain=float(np.asarray(p837.rainfall_probability(v['lat'],v['lon']).value))
D=np.array([10,20,30,60,120,300,600,1200,1800,3600])
fig,ax=plt.subplots(figsize=(3.3,2.4)); res={}
for (k,f,M,mk,ls) in [('Ku DL 12 GHz',12.0,7.4,'o','-'),('Ka DL 20 GHz',19.95,22.1,'s','--')]:
    fm=make_mapper(P,v[k],prain); rng=np.random.default_rng(7); x0=None; durs=[]; tot=0; Y=20
    for y in range(Y):
        x=gauss_markov(NY,rng,x0); x0=x[-1]; r=fm(x)>M; tot+=r.sum()*TS; n,dd=events(r); durs+=list(dd)
    durs=np.array(durs); Ns=np.array([(durs>=Dd).sum()/Y for Dd in D]); Np=np.asarray(t1623.fade_duration_number_fades(D,M,60,f,tot/Y))
    res[k]={'D':D.tolist(),'sim':Ns.tolist(),'p1623':Np.tolist()}
    b='Ku, 12 GHz' if 'Ku' in k else 'Ka, 20 GHz'
    ax.loglog(D,Ns,'k'+mk,ms=3.5,mfc='white',label=f'Simulation, {b}'); ax.loglog(D,Np,'k'+ls,lw=0.9,label=f'ITU-R P.1623, {b}')
ax.set_xlabel('Fade duration D (s)'); ax.set_ylabel('Fades per year longer than D'); ax.grid(True,which='major',color='0.88',lw=0.4)
ax.legend(fontsize=6,frameon=False); fig.tight_layout(); fig.savefig(OUT+'Fig2_fade_duration.png',dpi=300); fig.savefig(OUT+'Fig2_fade_duration.tiff',dpi=300); plt.close()
json.dump(res,open('fig3_fade_validation.json','w'),indent=1)
# ---------- Fig. 5: sensitivity map MTBF x MTTR (Ka, Montería) ----------
r=json.load(open('rq2_results.json'))['res']; S=json.load(open('rq2_summary.json'))
mtbf=np.array([10000,20000,30000,50000,75000,100000,150000]); mttr=np.array([2,4,8,12,24,48,72])
fig,axs=plt.subplots(1,2,figsize=(6.9,2.5)); sens={}
for ax,(b,lab) in zip(axs,[('Ku DL 12 GHz','(a) Ku band, 12 GHz'),('Ka DL 20 GHz','(b) Ka band, 20 GHz')]):
    v=r[f'Montería|{b}|ITU']; Z=np.full((len(mttr),len(mtbf)),np.nan)
    for i,tr in enumerate(mttr):
        for j,tb in enumerate(mtbf):
            ut=tr/(tb+tr); Ue=1-(1-ut)*(1-S['GW'])*(1-S['SAT']['with in-orbit spare'])
            m=need(v['margins'],v['U_rain'],Ue,1e-3); Z[i,j]=m if m is not None else np.nan
    sens[b]=Z.tolist()
    cm=matplotlib.colormaps['Greys'].copy(); cm.set_bad('k')
    im=ax.imshow(Z,origin='lower',cmap=cm,aspect='auto',vmin=np.nanmin(Z)-1,vmax=np.nanmax(Z)+3)
    for i in range(len(mttr)):
        for j in range(len(mtbf)):
            z=Z[i,j]; ax.text(j,i,'n/a' if np.isnan(z) else f'{z:.1f}',ha='center',va='center',fontsize=5.6,color='white' if (np.isnan(z) or z>np.nanmean(Z)+ (np.nanmax(Z)-np.nanmean(Z))*0.4) else 'k')
    ax.set_xticks(range(len(mtbf))); ax.set_xticklabels([f'{x//1000}k' for x in mtbf]); ax.set_yticks(range(len(mttr))); ax.set_yticklabels(mttr)
    ax.set_xlabel('Terminal MTBF (h)'); ax.set_ylabel('Terminal MTTR (h)'); ax.set_title(lab,fontsize=8,loc='left')
fig.tight_layout(); fig.savefig(OUT+'Fig5_sensitivity.png',dpi=300); fig.savefig(OUT+'Fig5_sensitivity.tiff',dpi=300); plt.close()
json.dump({'mtbf':mtbf.tolist(),'mttr':mttr.tolist(),'M999':sens},open('fig5_sensitivity.json','w'),indent=1)
# ---------- Fig. 6: site diversity vs separation ----------
vm=d['sites']['Montería']; la,lo,el=vm['lat'],vm['lon'],vm['el']; from scipy.optimize import brentq
seps=np.array([0,2,5,10,15,20,30]); fig,ax=plt.subplots(figsize=(3.3,2.4)); div={}
for f,band,tau,ls in [(12.0,'Ku, 12 GHz',0,'-'),(19.95,'Ka, 20 GHz',45,'--')]:
    for target,mk in [(0.01,'o'),(0.05,'s')]:
        ys=[]
        for dk in seps:
            if dk==0: ys.append(float(np.asarray(p618.rain_attenuation(la,lo,f,el,p=target,tau=tau).value))); continue
            lo2=lo+dk/(111.32*np.cos(np.radians(la)))
            g=lambda a: np.log10(float(np.asarray(p618.site_diversity_rain_outage_probability(la,lo,a,el,la,lo2,a,el,f,tau=tau).value))+1e-12)-np.log10(target)
            ys.append(brentq(g,0.2,80))
        div[f'{band}|{target}']=ys
        ax.plot(seps,ys,'k'+ls+mk,ms=3,mfc='white',lw=0.9,label=f'{band}, {target}%')
ax.set_xlabel('Site separation (km)'); ax.set_ylabel('Joint attenuation exceeded (dB)'); ax.grid(True,color='0.88',lw=0.4); ax.legend(fontsize=6,frameon=False)
fig.tight_layout(); fig.savefig(OUT+'Fig6_site_diversity.png',dpi=300); fig.savefig(OUT+'Fig6_site_diversity.tiff',dpi=300); plt.close()
json.dump({'seps':seps.tolist(),'div':div},open('fig6_diversity.json','w'),indent=1)
print(json.dumps(res)[:400]); print({k:[round(x,1) for x in y] for k,y in div.items()})
