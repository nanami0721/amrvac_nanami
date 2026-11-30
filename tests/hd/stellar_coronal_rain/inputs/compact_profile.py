"""Static constant-area half-loop. Integrate the thermal first integral in T,
then update hydrostatic pressure and repeat to convergence."""
from pathlib import Path
import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import PchipInterpolator

root=Path(__file__).resolve().parent
tab=np.loadtxt(root/'eqpeg_loss.dat',skiprows=1).T
k=1.380649e-16
mp=1.67262192369e-24
R=.409*6.957e10
GM=.43599*1.3271244e26
Ta=4e6
pref=2.3/1.2*k*3e6*1.35e11

def integ(y,x): return cumulative_trapezoid(y,x,initial=0)
def solve(Tb,qbase,n,save=False):
    u=np.linspace(0,np.pi,n)
    T=Tb+(Ta-Tb)*np.sin(u/2)**2
    dT=.5*(Ta-Tb)*np.sin(u)
    kap=1e-6*T**2.5
    p=np.full(n,pref)
    lam=10**np.interp(np.log10(T),*tab)
    for it in range(100):
        rad=1.2*(p/(2.3*k*T))**2*lam
        w=kap*dT
        H=(np.trapezoid(w*rad,u)+.5*qbase**2)/np.trapezoid(w,u)
        a=2*w*(rad-H)
        q2=qbase**2+integ(a,u)
        q2[n//2:]=integ(a[::-1],u[::-1])[::-1][n//2:]
        assert np.min(q2[1:-1])>0
        q=np.sqrt(np.maximum(q2,0))
        ds=np.empty(n)
        ds[1:-1]=w[1:-1]/q[1:-1]
        ds[0]=0 if qbase else np.sqrt((Ta-Tb)*kap[0]/(2*(rad[0]-H)))
        ds[-1]=np.sqrt((Ta-Tb)*kap[-1]/(2*(H-rad[-1])))
        s=integ(ds,u)
        radius=2*s[-1]/np.pi
        c=np.sqrt(R**2-radius**2)
        r=np.sqrt(R**2+2*c*radius*np.sin(s/radius))
        g=-GM*c*np.cos(s/radius)/r**3
        logp=integ(1.4*mp/(2.3*k*T)*g,s)
        new=pref*np.exp(logp-np.interp(3e6,T,logp))
        if np.max(abs(new/p-1))<1e-11:break
        p=new
    else: raise RuntimeError('hydrostatic iteration failed')
    nh=p/(2.3*k*T)
    if save:
        np.savetxt(root/'compact_leg.csv',np.c_[s/1e8,(r-R)/1e8,T,p,1.4*mp*nh,1.2*nh,nh,-q],delimiter=',',header='s_Mm,z_Mm,T_K,p_cgs,rho_cgs,ne_cm3,nH_cm3,F_cgs',comments='')
    print(Tb,qbase,n,s[-1]/1e8,H,np.interp(3e6,T,1.2*nh),np.trapezoid(rad,s)/(H*s[-1]-qbase),p[-1])
    return s[-1]/1e8,H

if __name__=='__main__':
    for tb,flux,n in [(1e5,0,4001),(1e5,0,8001),(1e5,1e8,8001),(2e5,0,8001)]:
        solve(tb,flux,n,save=(tb,flux,n)==(1e5,0,8001))
