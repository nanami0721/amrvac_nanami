"""First source shell on extended angular faces for inner-boundary ghosts."""
from prepare import BUNIT, NT, NP, dphi, raw, stencil, tf, pf
import numpy as np
shell=np.ascontiguousarray(raw[:,0].transpose(1,2,0))/BUNIT
for patch in ('yin','yang'):
    jj=np.arange(-6,NT+7)
    kk=np.arange(-6,NP+7)
    with open(patch+'-wall.bin','wb') as f:
        for axis in (1,2):
            t=tf[0]+(jj+(.5 if axis==2 else 1.))*dphi
            p=pf[0]+(kk+(.5 if axis==1 else 1.))*dphi
            stencil(t,p,patch,axis)(shell).T.astype('<f8').tofile(f)
