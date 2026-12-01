import json,numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
r=json.load(open('rq2_results.json'))['res']; S=json.load(open('rq2_summary.json'))
T=S['TERM']; GW=S['GW']; sat=S['SAT']['with in-orbit spare']
plt.rcParams.update({'font.family':'serif','font.serif':['Times New Roman','Liberation Serif','DejaVu Serif'],'font.size':8})
fig,axs=plt.subplots(2,1,figsize=(3.3,4.8))
for ax,(k,lab) in zip(axs,[('Ku DL 12 GHz','(a) Montería, Ku band (12 GHz)'),('Ka DL 20 GHz','(b) Montería, Ka band (20 GHz)')]):
    v=r[f'Montería|{k}|ITU']; M=np.array(v['margins']); Ur=np.array(v['U_rain'])*100
    vy=r[f'Montería|{k}|YLO']; Uy=np.array(vy['U_rain'])*100
    ax.semilogy(M,Ur,'k-',lw=1.2,label='Rain only, ITU-R')
    ax.semilogy(M,Uy,'k-.',lw=1.0,label='Rain only, YLO')
    styles=[('single, MTTR 24 h','--'),('single, MTTR 4 h',':')]
    for tn,ls in styles:
        Ue=1-(1-T[tn])*(1-GW)*(1-sat)
        ax.semilogy(M,(1-(1-Ur/100)*(1-Ue))*100,'k'+ls,lw=1.0,label=f'Total, terminal {tn}')
    for y,t in [(0.1,'99.9%'),(0.01,'99.99%')]:
        ax.axhline(y,color='0.55',lw=0.6); ax.text(M[-1],y*1.12,t,ha='right',va='bottom',fontsize=6.5,color='0.3')
    ax.set_ylim(1e-3,2); ax.set_xlim(M[0],M[-1]); ax.set_ylabel('Annual unavailability (%)')
    ax.set_title(lab,fontsize=8,loc='left'); ax.grid(True,which='major',color='0.88',lw=0.4)
axs[1].set_xlabel('Fade margin (dB)'); axs[0].legend(fontsize=5.8,frameon=False,loc='upper right')
fig.tight_layout(); fig.savefig('../figures/Fig4_unavailability_margin.png',dpi=300); fig.savefig('../figures/Fig4_unavailability_margin.tiff',dpi=300)
