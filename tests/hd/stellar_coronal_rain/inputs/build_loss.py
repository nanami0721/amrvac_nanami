"""Build the two EQ Peg A runtime tables from CHIANTI 11.0.2 unit-abundance rates."""
from pathlib import Path
import re
import numpy as np

here = Path(__file__).resolve().parent
rates = np.genfromtxt(here/'element_losses.csv', delimiter=',', names=True)
log_t = np.log10(rates['T_K'])
# Asplund et al. (2005), log epsilon from H through Zn.
epsilon = [12,10.93,1.05,1.38,2.70,8.39,7.78,8.66,4.56,7.84,
           6.17,7.53,6.37,7.51,5.36,7.14,5.50,6.18,5.08,6.31,
           3.05,4.90,4.00,5.64,5.39,7.45,4.92,6.23,4.21,4.60]
scale = dict(n=.42,o=.42,ne=1.14,mg=.22,si=.51,s=.64,fe=.19)
source = (here.parents[3]/'src/physics/mod_radloss_tables.t').read_text()

def jc_array(name):
    table = re.search(r'data\s+'+name+r'\s*/([^/]+)', source).group(1)
    return np.array([float(v.replace('d','e')) for v in re.findall(r'-?\d+\.\d+d0', table)])

jt, jl = jc_array('t_JCcorona'), jc_array('l_JCcorona')
nodes = np.unique(np.round(np.r_[jt[jt<5.4],np.linspace(5.4,5.65,7),log_t,
                                 np.linspace(6.65,6.9,7),jt[jt>6.9]],8))
w = np.clip(np.minimum((nodes-5.4)/.25,(6.9-nodes)/.25),0,1)
blend = w*w*(3-2*w)
for filename, default in [('eqpeg_loss.dat', np.mean(list(scale.values()))),
                          ('eqpeg_solar_unmeasured.dat', 1.)]:
    total = np.zeros_like(log_t)
    for el, eps in zip(rates.dtype.names[1:],epsilon,strict=True):
        factor = 1. if el in ('h','he') else scale.get(el,default)
        total += rates[el]*10**(eps-12)*factor
    correction = np.log10(total)-np.interp(log_t,jt,jl)
    loss = np.interp(nodes,jt,jl)+blend*np.interp(nodes,log_t,correction)
    np.savetxt(here/filename,np.c_[nodes,loss],header=str(len(nodes)),comments='')
