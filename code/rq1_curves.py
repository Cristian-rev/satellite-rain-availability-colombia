import itur, numpy as np, warnings, json, csv; warnings.filterwarnings("ignore")
import itur.models.itu837 as p837, itur.models.itu618 as p618
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
SITES={'Montería':(8.75,-75.88),'Sincelejo':(9.30,-75.40),'Cartagena':(10.39,-75.51),
'Barranquilla':(10.96,-74.80),'Santa Marta':(11.24,-74.20),'Riohacha':(11.54,-72.91),'Bogotá':(4.71,-74.07)}
SLON=-61.0
LINKS={'Ku DL 12 GHz':(12.0,0),'Ku UL 14 GHz':(14.25,0),'Ka DL 20 GHz':(19.95,45),'Ka UL 30 GHz':(29.75,45)}
P=np.logspace(-3,0,31)
out={}
for s,(la,lo) in SITES.items():
    el=float(np.asarray(itur.utils.elevation_angle(35786,0,SLON,la,lo)))
    h=float(np.asarray(itur.topographic_altitude(la,lo).value))
    R=float(np.asarray(p837.rainfall_rate(la,lo,0.01).value))
    d={'lat':la,'lon':lo,'el':el,'h_km':h,'R001':R}
    for k,(f,tau) in LINKS.items():
        d[k]=[float(np.asarray(p618.rain_attenuation(la,lo,f,el,hs=h,p=p,tau=tau).value)) for p in P]
    out[s]=d; print(s,round(el,1),round(R,1),[round(d[k][20],1) for k in LINKS])
json.dump({'p':P.tolist(),'sites':out,'slon':SLON,'links':LINKS},open('rq1_results.json','w'),indent=1)
# table
with open('rq1_table.csv','w',newline='') as fh:
    w=csv.writer(fh); w.writerow(['site','el_deg','R001_mmh']+[f'{k} A0.01' for k in LINKS]+[f'{k} A0.1' for k in LINKS])
    i01=int(np.argmin(abs(P-0.01))); i1=int(np.argmin(abs(P-0.1)))
    for s,d in out.items(): w.writerow([s,f"{d['el']:.1f}",f"{d['R001']:.1f}"]+[f"{d[k][i01]:.1f}" for k in LINKS]+[f"{d[k][i1]:.1f}" for k in LINKS])
# figure grayscale, one column 8.4 cm
plt.rcParams.update({'font.family':'serif','font.serif':['Times New Roman','Liberation Serif','DejaVu Serif'],'font.size':8})
fig,axs=plt.subplots(2,1,figsize=(3.3,4.6),sharex=True)
car=[s for s in SITES if s!='Bogotá']
for ax,(k,lab) in zip(axs,[('Ku DL 12 GHz','(a) Ku band, 12 GHz downlink'),('Ka DL 20 GHz','(b) Ka band, 20 GHz downlink')]):
    A=np.array([out[s][k] for s in car])
    ax.fill_between(P,A.min(0),A.max(0),color='0.82',lw=0,label='Caribbean sites (range)')
    ax.plot(P,out['Montería'][k],'k-',lw=1.2,label='Montería')
    ax.plot(P,out['Riohacha'][k],'k:',lw=1.0,label='Riohacha')
    ax.plot(P,out['Bogotá'][k],'k--',lw=1.0,label='Bogotá (reference)')
    ax.set_xscale('log'); ax.set_ylabel('Rain attenuation (dB)'); ax.set_title(lab,fontsize=8,loc='left')
    ax.grid(True,which='major',color='0.85',lw=0.4)
axs[1].set_xlabel('Percentage of time exceeded (%)'); axs[0].legend(fontsize=6.5,frameon=False)
fig.tight_layout(); fig.savefig('../figures/Fig3_rain_attenuation.png',dpi=300); fig.savefig('../figures/Fig3_rain_attenuation.tiff',dpi=300)
