"""Map the author's 0415 OFF table onto the fixed CT mesh, in code units."""
from pathlib import Path
import json
import numpy as np

NR, NT, NP = 600, 96, 280
BUNIT = np.sqrt(4*np.pi*0.317538)
qr = 1.00385144640014334
rf = 1.8 + 18.2*np.expm1(np.arange(NR+1)*np.log(qr))/np.expm1(NR*np.log(qr))
rc = (rf[:-1]+rf[1:])/2
tf = np.deg2rad(np.arange(42, 139))
pf = np.deg2rad(np.arange(-140, 141))
width = np.r_[1.05**np.arange(19,-1,-1), np.ones(140), 1.05**np.arange(20)]
source_faces = np.r_[0, np.cumsum(width)] * np.pi / width.sum()
source_theta = (source_faces[1:]+source_faces[:-1])/2
dphi = np.pi/180
tc = (tf[:-1]+tf[1:])/2
pc = (pf[:-1]+pf[1:])/2
omega = (-np.diff(np.cos(tf))*dphi)[:,None]
raw = np.memmap('field.bin', dtype='<f8', offset=16, shape=(3, NR, 180, 360), order='F')
assert np.array_equal(np.fromfile('field.bin','<i4',4), [3,600,180,360])
assert Path('field.bin').stat().st_size == 16 + raw.nbytes

def frame(t,p):
    t,p = np.broadcast_arrays(t,p)
    s,c,a,b = np.sin(t),np.cos(t),np.cos(p),np.sin(p)
    return np.stack([np.stack(v,-1) for v in [(s*a,s*b,c),(c*a,c*b,-s),(-b,a,0*p)]],-2)

def stencil(t,p,patch,axis):
    f = frame(t[:,None],p[None,:])
    if patch == 'yang':
        f = f[..., [0,2,1]] * [-1,1,1]
    er = f[...,0,:]
    th = np.arctan2(np.hypot(er[...,0],er[...,1]),er[...,2])
    ph = np.arctan2(er[...,1],er[...,0])
    # Interpolate Cartesian vectors, periodic across the longitude cut.
    # Across a pole the reflected row has its longitude shifted by pi.
    extended = np.r_[-source_theta[0], source_theta, 2*np.pi-source_theta[-1]]
    ii = np.searchsorted(extended,th,side='right')-1
    wt = (th-extended[ii])/(extended[ii+1]-extended[ii])
    u = ph/dphi-.5
    jj = np.floor(u).astype(int)
    wp = u-jj
    entries=[]
    for row,weight in [(ii-1,1-wt),(ii,wt)]:
        shift = ((row<0)|(row>=180))*180
        row = np.clip(row,0,179)
        for col,w in [(jj,1-wp),(jj+1,wp)]:
            col = (col+shift)%360
            basis = frame(source_theta[row],(col+.5)*dphi)
            projection = (basis*f[...,axis,None,:]).sum(-1)
            entries.append((row,col,projection*(weight*w)[...,None]))
    def sample(shell):
        return sum((shell[i,j]*v).sum(-1) for i,j,v in entries)
    return sample

def prepare(patch):
    radial, theta, phi = [stencil(t,p,patch,a) for a,(t,p) in enumerate([(tc,pc),(tf,pc),(tc,pf)])]
    shp = [(NR+1,NT,NP),(NR,NT+1,NP),(NR,NT,NP+1)]
    path = Path(patch+'.bin')
    with path.open('wb') as f:
        np.array([NR,NT,NP],'<i4').tofile(f)
        np.array([rf[0],rf[-1],tf[0],tf[-1],pf[0],pf[-1]],'<f8').tofile(f)
        f.truncate(60+sum(np.prod(s)*8 for s in shp))
    arrays=[]
    offset=60
    for s in shp:
        arrays.append(np.memmap(path,mode='r+',dtype='<f8',shape=s,offset=offset,order='F'))
        offset += 8*np.prod(s)
    br,bt,bp=arrays
    errors=[]
    inclination=[]
    net=[]
    for i,r in enumerate(rc):
        shell = np.ascontiguousarray(raw[:,i].transpose(1,2,0))/BUNIT
        if not np.isfinite(shell).all(): raise ValueError('Nonfinite source')
        source_flux = shell[:,:,0]*(-np.diff(np.cos(source_faces)))[:,None]*dphi*r*r
        net.append([source_flux.sum(),abs(source_flux).sum()])
        target=radial(shell)
        bt[i]=theta(shell)
        bp[i]=phi(shell)
        halfdiff=(rf[i+1]**2-rf[i]**2)/2
        side=(np.diff(bt[i]*np.sin(tf)[:,None],axis=0)*dphi+
              np.diff(bp[i],axis=1)*np.diff(tf)[:,None])*halfdiff
        if i==0:
            flux=target*r*r*omega+.5*side
            br[0]=flux/(rf[0]**2*omega)
        flux=flux-side
        br[i+1]=flux/(rf[i+1]**2*omega)
        center=(br[i+1]*rf[i+1]**2+br[i]*rf[i]**2)/(2*r*r)
        errors.append(np.sqrt(np.sum(omega*(center-target)**2)/np.sum(omega*target**2)))
        if i==0:
            exact=np.stack([target,stencil(tc,pc,patch,1)(shell),stencil(tc,pc,patch,2)(shell)],-1)
            mapped=np.stack([center,(bt[i,1:]+bt[i,:-1])/2,(bp[i,:,1:]+bp[i,:,:-1])/2],-1)
            angle=np.rad2deg(np.arctan2(np.linalg.norm(np.cross(exact,mapped),axis=-1),
                                         (exact*mapped).sum(-1)))
            inclination=np.percentile(angle,[50,95,99]).tolist()
    for a in arrays: a.flush()
    net=np.array(net)
    report=dict(max_shell_relative_br_l2=max(errors),outer_relative_br_l2=errors[-1],
                inner_direction_degrees_p50_p95_p99=inclination,raw_max_net_over_unsigned=max(abs(net[:,0])/net[:,1]),
                raw_inner_outer_signed_flux=(net[[0,-1],0]*BUNIT).tolist(),
                raw_inner_outer_unsigned_flux=(net[[0,-1],1]*BUNIT).tolist())
    Path(patch+'-fidelity.json').write_text(json.dumps(report,indent=2))
    print(patch,report,flush=True)
    return report

if __name__ == '__main__':
    reports = [prepare(p) for p in ('yin','yang')]
    # Stop for inspection if the radially integrated field departs substantially.
    if any(r['max_shell_relative_br_l2']>.05 or r['inner_direction_degrees_p50_p95_p99'][1]>2 for r in reports):
        raise RuntimeError('Field fidelity requires inspection before launch')
