"""Small on-disk smoke checks. Run after run.py, with numpy installed."""
from pathlib import Path
import json,sys
import numpy as np

def read(where):
    c=json.loads((where/'run.json').read_text())
    parts=[]
    for file in sorted(where.glob('fields_*.bin')):
        raw=np.fromfile(file,dtype='=f8')
        n=round(raw[8])
        records=raw.reshape(-1,30+7*n)
        parts.append(records[:,30:].reshape(-1,n,7))
    assert len(parts)==c['ranks']
    u=np.concatenate(parts,axis=1)
    u=u[:,np.argsort(u[0,:,0])]
    t=records[:,0]
    assert u.shape[1]==c['cells'] and abs(t[-1]-c['seconds'])<1.e-7
    assert np.isfinite(u).all()
    x,rp,pp,ra,pa,en,ee=np.moveaxis(u,2,0)
    assert (rp>0).all() and (ra>0).all()
    thermal=en-.5*(pp**2/rp+pa**2/ra)
    assert np.all(thermal>ee)
    if c['two']:assert np.all(ee>0)
    for q in (rp,ra):
        mass=q.mean(axis=1)
        assert np.max(abs(mass/mass[0]-1.))<1.e-9
    length=1. if c['kind']=='column' else 2.*c['length']
    if c['kind']=='column':en=en+(rp+ra)*274*x/1.e4
    energy=en.mean(axis=1)*length
    inputs=records[:,17:20].sum(axis=1)-records[:,20]
    # External work (last column) is local to each rank.
    assert c['ranks']==1 or not c['accel']
    inputs+=records[:,29]
    assert np.max(abs(energy-energy[0]-inputs))<1.e-8*energy[0]
    if c['two']:
        heat=records[:,22:27].sum(axis=1)+c['fraction']*records[:,19]-records[:,20]
        assert np.max(abs((ee-ee[0]).mean(axis=1)*length-heat))<1.e-8*energy[0]
    if c['kind']=='periodic':
        w=2.e5*np.mean((pa/ra-pp/rp)*np.sin(np.pi*x/c['length']),axis=1)
        br=2.e6*np.mean(np.log(ra/(.32*rp))*np.cos(np.pi*x/c['length']),axis=1)
        if c['length']==1 and c['scale']==1 and c['ei']==1 and t[0]<4<t[-1]:
            j=np.argmin(abs(t-4))
            sign=1 if c['two'] else -1
            assert w[j]*sign>0 and br[j]*sign<0
            print(where.name,'4 s',w[j],'m/s',br[j],'ppm')
    return u

def main(root):
    paths=sorted(root.glob('*/run.json'))
    if not paths:raise SystemExit('no run.json files')
    for file in paths:
        if file.parent.name=='mismatch':
            assert 'HHe restart physics/model mismatch' in (file.parent/'run.log').read_text()
        else:
            read(file.parent)
    for a,b in [('p256','mpi2'),('p128','resume')]:
        if (root/a).exists() and (root/b).exists():
            y=read(root/b)
            assert np.max(abs(read(root/a)[-len(y):]-y))<1.e-9
    print(len(paths),'cases checked')

if __name__=='__main__':main(Path(sys.argv[1]))
