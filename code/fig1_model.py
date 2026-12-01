import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
plt.rcParams.update({'font.family':'serif','font.serif':['Times New Roman','Liberation Serif','DejaVu Serif'],'font.size':8,'mathtext.fontset':'stix'})
fig,ax=plt.subplots(figsize=(3.3,2.9)); ax.set_xlim(0,10); ax.set_ylim(-1.3,8); ax.axis('off')
def box(x,y,w,h,txt,fc='0.93'):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.08',fc=fc,ec='k',lw=0.8)); ax.text(x+w/2,y+h/2,txt,ha='center',va='center',fontsize=6.6)
box(3.0,6.5,4.0,1.1,'GEO satellite at 61° W\n$U_S$: with or without in-orbit spare')
box(0.1,0.3,3.0,1.4,'Gateway\n$U_G$ (MTBF, MTTR)\nuplink protected')
box(6.9,0.3,3.0,1.4,'Remote terminal\n$U_T$ (MTBF, MTTR,\nsingle or 1+1)')
ax.add_patch(FancyArrowPatch((1.6,1.8),(4.0,6.4),arrowstyle='-|>',mutation_scale=8,lw=0.9,color='k'))
ax.add_patch(FancyArrowPatch((6.0,6.4),(8.4,1.8),arrowstyle='-|>',mutation_scale=8,lw=0.9,color='k'))
ax.text(2.25,4.3,'uplink',rotation=62,fontsize=6.4,ha='center')
ax.text(5.9,3.6,'downlink\n12 / 20 GHz',fontsize=6.4,ha='center',va='center')
ax.add_patch(FancyBboxPatch((7.65,3.55),2.15,1.05,boxstyle='round,pad=0.12',fc='0.72',ec='k',lw=0.6))
ax.text(8.72,4.07,'rain fade $A_k$\nP.618 / YLO\nP.1853 dynamics',ha='center',va='center',fontsize=5.9)
for xx in [7.9,8.3,8.7,9.1,9.5]: ax.plot([xx,xx-0.15],[3.35,2.95],color='0.35',lw=0.6)
ax.text(5.0,-0.75,r'$U_{tot}(M)=1-[1-U_{rain}(M)]\,(1-U_T)(1-U_G)(1-U_S)$',ha='center',fontsize=7)
fig.tight_layout(); fig.savefig('../figures/Fig1_model.png',dpi=300); fig.savefig('../figures/Fig1_model.tiff',dpi=300)
