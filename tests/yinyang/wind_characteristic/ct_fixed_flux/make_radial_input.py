"""Generate native synthetic inputs on the mesh in char_reference.par."""
import argparse
from pathlib import Path
import numpy as np

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--inclined', action='store_true',
                    help='add an azimuthal field about the common solar rotation axis')
args = parser.parse_args()
nr, nt, np_ = 32, 40, 100
rb, rmax = 1.8, 2.5
t0, t1 = np.pi/6, 5*np.pi/6
p0, p1 = -5*np.pi/6, 5*np.pi/6
dt, dp = (t1-t0)/nt, (p1-p0)/np_
rface = np.linspace(rb, rmax, nr+1)
theta, phi = np.meshgrid(t0+(np.arange(nt)+.5)*dt,
                         p0+(np.arange(np_)+.5)*dp, indexing='ij')
# Reference arrays include six halo cells and the upper face in each direction.
j = np.arange(-6,nt+7)[:,None]
k = np.arange(-6,np_+7)[None,:]
amplitude = .055 if args.inclined else 0.
for patch in ('yin','yang'):
    z = np.cos(theta) if patch=='yin' else np.sin(theta)*np.sin(phi)
    br = .2*(rb/rface[:,None,None])**2*z
    wall = np.zeros((nt+13,np_+13,2),dtype='<f8',order='F')
    # The angular stream function is global z on the unit sphere. Take
    # vertex differences to give equal and opposite fluxes around each cell.
    if patch=='yin':
        wall[:,:,1] = amplitude*np.sin(t0+(j+.5)*dt)*np.sinc(dt/(2*np.pi))
    else:
        wall[:,:,0] = amplitude*np.cos(p0+(k+.5)*dp)*np.sinc(dp/(2*np.pi))
        wall[:,:,1] = -amplitude*np.cos(t0+(j+.5)*dt)*np.sin(p0+(k+1)*dp)*np.sinc(dt/(2*np.pi))
    bt = np.broadcast_to(wall[5:6+nt,6:6+np_,0],(nr,nt+1,np_))
    bp = np.broadcast_to(wall[6:6+nt,5:6+np_,1],(nr,nt,np_+1))
    with Path(patch+'.bin').open('xb') as f:
        np.array([nr,nt,np_],dtype='<i4').tofile(f)
        np.array([rb,rmax,t0,t1,p0,p1],dtype='<f8').tofile(f)
        for field in (br,bt,bp):
            f.write(field.astype('<f8').tobytes(order='F'))
    with Path(patch+'-wall.bin').open('xb') as f:
        f.write(wall.tobytes(order='F'))
