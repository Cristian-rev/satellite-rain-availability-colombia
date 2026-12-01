"""End-to-end availability simulator (article B).
Rain: first-order Gauss-Markov process (ITU-R P.1853 dynamics, beta = 2e-4 1/s), marginal distribution
matched by quantile mapping to a target CCDF A(p) (ITU-R P.618 or YLO); A = 0 for p > P_rain (ITU-R P.837).
Equipment: alternating renewal (exponential up / exponential repair) for terminal, gateway and satellite.
"""
import numpy as np
from scipy.stats import norm
from scipy.signal import lfilter
TS=10.0                      # s
BETA=2e-4                    # 1/s, ITU-R P.1853
YEAR=365.25*86400
NY=int(YEAR/TS)

def make_mapper(p_grid, A_grid, p_rain):
    """returns f(x) mapping standard-normal samples to attenuation with CCDF A(p)."""
    lp=np.log10(np.asarray(p_grid)); A=np.maximum.accumulate(np.asarray(A_grid)[::-1])[::-1]  # monotone
    def f(x):
        p=norm.sf(x)*100.0
        out=np.zeros_like(x)
        m=p<p_rain
        lpp=np.log10(np.clip(p[m],1e-6,None))
        # inside grid: interpolate; below min p: extrapolate linearly in log p using last two points
        a=np.interp(lpp,lp,A)                    # np.interp clamps; handle tails
        lo=lpp<lp[0]
        if lo.any():
            s=(A[1]-A[0])/(lp[1]-lp[0]); a[lo]=A[0]+s*(lpp[lo]-lp[0])
        hi=lpp>lp[-1]
        if hi.any():                              # between last grid p and p_rain: linear to 0 at p_rain
            a[hi]=A[-1]*(np.log10(p_rain)-lpp[hi])/(np.log10(p_rain)-lp[-1])
        out[m]=np.maximum(a,0); return out
    return f

def gauss_markov(n, rng, x0=None):
    rho=np.exp(-BETA*TS); w=rng.standard_normal(n)*np.sqrt(1-rho**2)
    if x0 is None: x0=rng.standard_normal()
    y,_=lfilter([1.0],[1.0,-rho],w,zi=[rho*x0]); return y

def renewal_intervals(n_total, mtbf_h, mttr_h, rng):
    """down intervals (start,end) in samples over the whole horizon; exponential up/down times,
    process starts in the up state."""
    if mtbf_h is None: return np.zeros((0,2))
    up_s, dn_s = mtbf_h*3600/TS, mttr_h*3600/TS
    out=[]; t=rng.exponential(up_s)
    while t < n_total:
        d=rng.exponential(dn_s); out.append((t,t+d)); t+=d+rng.exponential(up_s)
    return np.array(out).reshape(-1,2)

def mask_year(iv, y, n=None):
    n=n or NY; m=np.zeros(n,bool); a0=y*n; a1=a0+n
    for s,e in iv[(iv[:,1]>a0)&(iv[:,0]<a1)]:
        m[max(0,int(s-a0)):min(n,int(np.ceil(e-a0)))]=True
    return m

def events(mask):
    """number of outage events and their durations (s)"""
    if not mask.any(): return 0, np.array([])
    d=np.diff(np.concatenate([[0],mask.view(np.int8),[0]]))
    st=np.where(d==1)[0]; en=np.where(d==-1)[0]
    return len(st), (en-st)*TS
