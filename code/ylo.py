"""Yeo-Lee-Ong (YLO) tropical rain attenuation model, as given in Pinto-Mangones et al., DYNA 86(209) 2019, Appendix 7.3.
Steps 1-5 identical to ITU-R P.618-13 (rain height, slant path, horizontal projection, R0.01, gamma0.01)."""
import numpy as np, itur
import itur.models.itu839 as p839, itur.models.itu837 as p837, itur.models.itu838 as p838
def ylo(lat,lon,f,el,hs,p,tau=45):
    hR=float(np.asarray(p839.rain_height(lat,lon).value))
    th=np.radians(el)
    Ls=(hR-hs)/np.sin(th)                      # el >= 5 deg
    R=float(np.asarray(p837.rainfall_rate(lat,lon,0.01).value))
    g=float(np.asarray(p838.rain_specific_attenuation(R,f,el,tau).value))
    r=1.0/(0.3979/np.sin(th)+0.0021*R*(hR-hs)-0.0185*f+0.2337)   # eq. (30)
    A001=g*Ls*r                                                   # eq. (31)
    phi=abs(lat)
    if p>=1 or phi>=36: b=0.0
    elif el>=25: b=-0.005*(phi-36)
    else: b=-0.005*(phi-36)+1.7-7.85*np.sin(th)                   # eq. (33)
    return A001*(p/0.01)**(-1.0063-0.0591*np.log(p)+0.1317*np.log(A001)+b*(1-p)*np.sin(th))  # eq. (32)
