"""Run from either case directory: python3 ../history.py [relax|perturbed]."""
import argparse
from pathlib import Path
import runpy
import numpy as np

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('prefix', nargs='?', default='relax')
prefix = parser.parse_args().prefix
case = Path.cwd()
root = Path(__file__).resolve().parent
profiles = {'long_loop':'long_leg.csv','compact_loop':'compact_leg.csv'}
profile = np.loadtxt(root/'inputs'/profiles[case.name], delimiter=',', skiprows=1).T
reader = runpy.run_path(str(root.parents[2]/'tools/python/amrvac_pytools/datfiles/reading/datfile_utilities.py'))
snapshots = sorted(case.glob(prefix+'[0-9][0-9][0-9][0-9].dat'))
if not snapshots:
    raise SystemExit('No matching snapshots in '+str(case))
rows = []
for path in snapshots:
    with path.open('rb') as stream:
        h = reader['get_header'](stream)
        _, idx, offsets = reader['get_tree_info'](stream)
        shape = [int(h['block_nx'][0]),3]
        rho, mom, energy = np.concatenate([
            reader['get_single_block_data'](stream, offsets[i], shape)
            for i in np.argsort(idx[:,0])]).T
    xmin,xmax = float(h['xmin'][0]),float(h['xmax'][0])
    x = xmin + (np.arange(len(rho))+.5)*(xmax-xmin)/len(rho)
    leg = np.minimum(x,2*profile[0,-1]-x)
    T0,p0,rho0 = [np.exp(np.interp(leg,profile[0],np.log(profile[j]))) for j in [2,3,4]]
    T = (2/3)*(energy-.5*mom*mom/rho)*31.7549224/(rho*2.3416704878e-13)*rho0/p0*T0
    if not np.all(np.isfinite(T) & (T>0) & (rho>0)):
        raise ValueError('Invalid thermal state in '+path.name)
    mask=(T0>=1e6)&(x<profile[0,-1])
    j=np.flatnonzero(mask)[T[mask].argmin()]
    rows.append([h['time']*8.587314395,T[j],x[j],T[mask].mean(),T[len(x)//2],
                 rho[mask].sum()*2.3416704878e-13/rho0[mask].sum()])
a=np.array(rows)
np.savetxt(case/(prefix+'_history.csv'),a,delimiter=',',
           header='time_s,min_initial_corona_K,location_Mm,mean_initial_corona_K,apex_K,initial_corona_mass_ratio',comments='')
cold=np.flatnonzero(a[:,1]<1e5)
if len(cold):
    print('First saved cold cell [s,K,Mm]:',a[cold[0],:3])
print('Final [s,K,Mm,K,K,mass ratio]:',a[-1])
