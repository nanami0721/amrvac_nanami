"""Generate the two native CT patches and reference wall for char_reference.par."""
from pathlib import Path
import numpy as np

nr, nt, np_ = 32, 40, 100
rb, rmax = 1.8, 2.5
t0, t1 = np.pi/6, 5*np.pi/6
p0, p1 = -5*np.pi/6, 5*np.pi/6
rface = np.linspace(rb, rmax, nr+1)
theta = t0 + (np.arange(nt)+.5)*(t1-t0)/nt
phi = p0 + (np.arange(np_)+.5)*(p1-p0)/np_
theta, phi = np.meshgrid(theta, phi, indexing='ij')
for patch in ('yin','yang'):
    # Global z expressed in the patch frame. The signed radial field has
    # constant r^2 Br in each angular cell and zero tangential flux.
    z = np.cos(theta) if patch=='yin' else np.sin(theta)*np.sin(phi)
    br = .2*(rb/rface[:,None,None])**2*z
    with Path(patch+'.bin').open('xb') as f:
        np.array([nr,nt,np_],dtype='<i4').tofile(f)
        np.array([rb,rmax,t0,t1,p0,p1],dtype='<f8').tofile(f)
        for field in (br,np.zeros((nr,nt+1,np_)),np.zeros((nr,nt,np_+1))):
            f.write(field.astype('<f8').tobytes(order='F'))
    with Path(patch+'-wall.bin').open('xb') as f:
        np.zeros((nt+13,np_+13,2),dtype='<f8').tofile(f)
