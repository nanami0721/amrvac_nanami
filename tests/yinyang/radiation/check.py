"""Run in a fresh external directory with the radiation fixture's ./amrvac."""
import json
import subprocess
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np

fixture = Path(__file__).resolve().parent
base = (fixture / 'amrvac.par').read_text()
exe = Path('amrvac').resolve(strict=True)
stats = {}


def run(name, text, ranks):
    par = Path(name+'.par')
    par.write_text(text)
    with open(name+'.log', 'w') as out:
        subprocess.run(['mpirun', '-np', str(ranks), str(exe), '-i', str(par)],
                       stdout=out, stderr=subprocess.STDOUT, check=True, timeout=150)
    print(name, flush=True)


def init(label, profile=0, levels=1, stretch=False, ct=False, internal=False, radial=16):
    config = base.replace("'shell'", repr(label)).replace('refine_max_level=1', f'refine_max_level={levels}')
    config = config.replace('domain_nx1=16', f'domain_nx1={radial}')
    config = config.replace('max_blocks=128', f'max_blocks={max(192, radial*6)}')
    if stretch:
        config = config.replace('&meshlist', "&meshlist\n stretch_dim(1)='uni'\n qstretch_baselevel(1)=1.04d0")
    if ct:
        config = config.replace("'glm'", "'ct'\n type_ct='uct_hll'\n boundary_divbfix=6*.false.")
    if ct and levels>1:
        config = config.replace('&mhd_list', '&mhd_list\n mhd_b1_split=T\n mhd_uct_beta_blend=T')
        config = config.replace('&methodlist', '&methodlist\n yy_ct_covariant_seam_emf=T')
    if profile==3:
        config = config.replace('domain_nx2=32','domain_nx2=16').replace('domain_nx3=80','domain_nx3=48')
        config = config.replace(f'max_blocks={max(192,radial*6)}','max_blocks=128')
    if internal:
        config = config.replace('&mhd_list', '&mhd_list\n mhd_internal_e=T')
    config += f'\n&radiation_test\n profile={profile}\n/\n'
    run(label, config, 2)
    if levels>1:
        # DAT v5 header starts with version, tree/data offsets, nw, ndir,
        # ndim, levmax, nleafs and nparents.
        info = np.fromfile(label+'_yin0000.dat', '<i4', 9)
        stats[label+'_level'] = int(info[6])
        assert info[6] == levels and info[8]>0, info
    return config


def image(cfg, name, channel=171, mode='', ranks=2, ref=False, view=(57,36,17),
          size=(65,59), field=3.1, extra='', vtu=False):
    white = isinstance(channel, str)
    ext = 'vtu' if vtu else 'vti'
    data = cfg.split("base_filename='")[1].split("'")[0]
    opt = f""" convert=T
 firstprocess=F
 restart_from_file='{data}_{{patch}}0000.dat'
 convert_type='{'WI' if white else 'EI'}{ext}CCmpi'
"""
    par = cfg.replace('&filelist\n', '&filelist\n'+opt)
    par += f"""&emissionlist
 LOS_theta={view[0]}
 LOS_phi={view[1]}
 image_rotate={view[2]}
 activate_unit_arcsec=F
 radsyn_fov_rsun=-{field},{field},-{field},{field}
 radsyn_npix={size[0]},{size[1]}
 ray_method='{'sph_intersection' if ref else 'auto'}'
"""
    if white:
        par += f" filename_whitelight='{name}_'\n whitelight_instrument='LASCO/{channel}'\n"
    else:
        par += f" filename_euv='{name}_'\n wavelength={channel}\n"
    if mode:
        par += " radiation_transfer='thick'\n output_tau=T\n output_absorption_fraction=T\n"
        if mode != 'default':
            par += f" radsyn_thick_scheme='{mode}'\n"
    run(name, par+extra+'\n/\n', ranks)
    root = ET.parse(name+'_0000.'+ext)
    names = ['B','pB'] if white else ['AIA'+str(channel)+('_thick' if mode else '')]
    if mode:
        names += ['tau', 'absorption_fraction']
    assert [a.get('Name') for a in root.find('.//CellData')] == names
    if vtu:
        assert sum(int(p.get('NumberOfCells')) for p in root.findall('.//Piece')) == np.prod(size)
        return
    nx,ny = np.fromstring(root.find('ImageData').get('WholeExtent'),sep=' ',dtype=int)[1:4:2]
    data = np.stack([np.fromstring(a.text, sep=' ').reshape(ny,nx) for a in root.find('.//CellData')])
    assert np.isfinite(data).all() and data.min()>=0
    if all(size):
        assert (nx,ny)==size
    if white:
        assert np.all(data[0]>=data[1])
    if mode:
        assert data[2].max()<=1
    return data


def err(name, actual, expected, limit=1e-10):
    stats[name] = float(np.max(abs(actual-expected))/max(1e-100,np.max(abs(expected))))
    print(name, stats[name], flush=True)
    assert stats[name]<limit, stats[name]


def impact(nx=65,ny=59,field=3.1):
    x,y = [(np.arange(n)+.5-n/2)*2*field/n for n in (nx,ny)]
    return np.hypot(x[None,:],y[:,None])


def chord(b, occult=1.25):
    # Only the near shell is visible on the disk. A larger opaque sphere
    # can cut through the emitting cells themselves.
    outer = np.sqrt(np.maximum(0, 9-b*b))
    inner = np.sqrt(np.maximum(0, max(1.25,occult)**2-b*b))
    return (1.+(b>=occult))*np.maximum(0, outer-inner)


cfg = init('uniform')
length = chord(impact())
for w in (171,94,131,193,211,304,335):
    a = image(cfg, 'band'+str(w), w)[0]
    assert a.max()>0
    factor = np.median(a[length>0]/length[length>0])
    err('chord'+str(w),a/factor,length)
    if w==171:
        base171 = a
        err('absolute171',a,length*1.2e18*6.957e10*9.71696981e-25)
# The model surface is independent of the physical photospheric radius.
b = impact()
err('explicit_inner',image(cfg,'inner',extra=' R_opt_thick=1.25d0')[0],base171)
old = image(cfg,'photosphere',extra=' R_opt_thick=1.d0')[0]
transparent = image(cfg,'transparent',extra=' R_opt_thick=0.d0')[0]
assert base171[29,32]>0
err('photosphere',old,base171*np.where((b>=1)&(b<1.25),2.,1.))
err('transparent',transparent,base171*np.where(b<1.25,2.,1.))
partial = image(cfg,'partial',extra=' R_opt_thick=1.57d0')[0]
err('partial',partial,chord(b,1.57)*1.2e18*6.957e10*9.71696981e-25)
err('reference',image(cfg,'reference',ref=True,extra=' R_opt_thick=-1.d0')[0],base171)
err('four_ranks',image(cfg,'four',ranks=4)[0],base171)
for i,view in enumerate([(0,0,0),(90,0,0),(90,90,0),(180,17,43),(45,0,0)]):
    err('angle'+str(i),image(cfg,'view'+str(i),view=view)[0],base171)
for wl,occ in [('C1',1.1),('C2',2.),('C3',3.7)]:
    im = image(cfg,'lasco'+wl,wl)
    assert np.all(im[:,impact()<occ]==0)
    if wl=='C1':
        unblocked = image(cfg,'two_sides',wl,extra=' R_opt_thick=0.d0')
        rim = (b>=occ)&(b<1.25)
        assert np.all(im[:,rim]>0)
        # Opposite views can split the Thomson quadrature differently.
        # Sum the two actual foreground integrals on the same lines of sight.
        far = image(cfg,'opposite',wl,view=(123,216,-17))[:,:,::-1]
        err('white_foreground',unblocked,im+far*rim)
        masked = image(cfg,'mask',wl,extra=' R_occultor=1.4d0')
        err('instrument_mask',masked,im*(b>=1.4))
    if occ<3:
        assert im.min(axis=0).max()>0
image(cfg,'unstructured','C1',vtu=True)
for mode in ('nominal','minimum'):
    im=image(cfg,mode,size=(0,0),extra=f" dat_resolution=T\n dat_resolution_mode='{mode}'")
    assert im.max()>0
im=image(cfg,'psf','C2',extra=' instrument_postprocess=T')
assert np.all(im[:,impact()<2]==0) and im.max()>0
im=image(cfg,'instrument',size=(0,0),field=.005)
assert im.shape[1:]==(16,16)
for label,levels,ct,internal in [('amr',3,False,False),('fixedct',1,True,True),('cttotal',1,True,False),
                                  ('amrct',2,True,True)]:
    mesh = init(label,levels=levels,stretch=True,ct=ct,internal=internal)
    err(label,image(mesh,label+'image',ranks=4)[0],base171)
cold = init('cold',profile=1)
thin = image(cold,'coldthin')[0]
fg = image(cold,'fg',mode='default')
exact = image(cold,'exact',mode='constant_source',ranks=4)
check = image(cold,'fgref',mode='foreground',ranks=4,ref=True,
              extra=' radsyn_pixel_batch=31\n radsyn_segment_comm_factor=1\n radsyn_segment_batch_factor=4')
err('foreground_mpi_ref',fg,check)
tau=exact[1]
assert thin.max()>0 and tau.max()>1
err('tau',tau,tau.max()*length/length.max())
ratio=np.divide(-np.expm1(-tau),tau,out=np.ones_like(tau),where=tau>0)
err('constant_source',exact[0],thin*ratio)
err('absorption',exact[2],1-ratio)
assert (fg[0]>=exact[0]-1.e-12*thin.max()).all()
# Equal-length cells on the central radial ray, 16 foreground steps.
dtau=fg[1,29,32]/16
err('foreground_center',fg[0,29,32],thin[29,32]*np.mean(np.exp(-dtau*np.arange(16))))
mixed = init('screen',profile=2)
for phi in (0,180):
    args=dict(view=(90,phi,0),extra=' R_opt_thick=0')
    lit=image(mixed,'lit'+str(phi),**args)[0,29,32]
    obs=image(mixed,'abs'+str(phi),mode='default',**args)[:,29,32]
    assert lit>0 and obs[1]>1
    err('screen'+str(phi),obs[0]/lit,np.exp(-obs[1]) if phi==0 else 1.,1e-8)
asym=init('asym',profile=4)
rot0=image(asym,'rot0',view=(90,0,0),size=(65,65))[0]
rot1=image(asym,'rot90',view=(90,0,90),size=(65,65))[0]
err('rot90',rot1,np.rot90(rot0,-1))
# Place angular faces exactly at 45 and 135 degrees.
# Include diagonal rays tangent to those faces where the two patches meet.
base=base.replace('0.109375d0','0.11666666666666667d0').replace('0.390625d0','0.38333333333333334d0')
base=base.replace('domain_nx2=32','domain_nx2=96').replace('domain_nx3=80','domain_nx3=48')
diag=init('diag',profile=4)
dargs=dict(view=(90,0,0),size=(64,64))
err('tangent',image(diag,'diag_dda',**dargs),image(diag,'diag_ref',ref=True,**dargs))
base=(fixture/'amrvac.par').read_text()


def brightness(b):
    # Line integral through n_e = 1.2e9/r**2, r in solar radii.
    z,w=np.polynomial.legendre.leggauss(80)
    outer=np.sqrt(np.maximum(0.,9-b*b))
    inner=np.sqrt(np.maximum(0.,1.25**2-b*b))
    dz=outer-inner
    t=inner[...,None]+.5*(z+1)*dz[...,None]
    r2=b[...,None]**2+t*t
    s=1/np.sqrt(r2)
    c=np.sqrt(1-s*s)
    L=np.arctanh(s)*c*c/s
    A=c*s*s
    B=(3*s*s-1+L*(1+3*s*s))/8
    C=4/3-c-c**3/3
    D=(5+s*s-L*(5-s*s))/8
    u=.63
    coeff=1.24878e-25/(1-u/3)*1.2e9*6.957e10*dz
    pol=b[...,None]**2/r2*((1-u)*A+u*B)
    return np.stack([coeff*((v/r2)@w) for v in [2*((1-u)*C+u*D)-pol,pol]])


b=impact()
reference=brightness(b)
reference[:,b<1.25]*=.5
reference[:,b<1.1]=0
previous=np.full(2,np.inf)
for nr in (16,32,64):
    model=init('radial'+str(nr),profile=3,radial=nr)
    actual=image(model,'scatter'+str(nr),'C1')
    rel=np.sum(abs(actual-reference),axis=(1,2))/np.sum(reference,axis=(1,2))
    stats['relative_L1_'+str(nr)]=rel.tolist()
    assert np.all(rel<previous),rel
    previous=rel
assert np.all(previous<1.e-3),previous
Path('metrics.json').write_text(json.dumps(stats,indent=2))
