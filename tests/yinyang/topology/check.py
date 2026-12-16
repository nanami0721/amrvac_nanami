"""Run from a disposable directory with the compiled fixture ./amrvac."""
import json
import re
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

fixture = Path(__file__).resolve().parent
base = (fixture / 'amrvac.par').read_text()
stats = {}


def run(tag, text, npes, bad=False):
    par = Path(tag+'.par')
    par.write_text(text)
    with open(tag+'.log','w') as log:
        r = subprocess.run(['mpirun','--bind-to','none','-np',str(npes),'./amrvac','-i',str(par)],
                           stdout=log, stderr=subprocess.STDOUT, timeout=300)
    print(tag, r.returncode, flush=True)
    assert (r.returncode != 0) == bad, tag
    if bad:
        message = 'Invalid Yin-Yang topology step/tolerance or blend width'
        assert message in Path(tag + '.log').read_text(errors='replace'), tag


def initial(tag, profile, nx=32, levels=1, ct=False, stretch=False):
    cfg = base.replace("'shell'",repr(tag)).replace('refine_max_level=1',f'refine_max_level={levels}')
    cfg = cfg.replace('domain_nx2=32',f'domain_nx2={nx}').replace('domain_nx3=80',f'domain_nx3={nx*5//2}')
    cfg = cfg.replace('max_blocks=128',f'max_blocks={nx**2*5//64+240}')
    if stretch:
        cfg = cfg.replace('&meshlist',"&meshlist\n stretch_dim(1)='uni',qstretch_baselevel(1)=1.04d0")
    if ct:
        cfg = cfg.replace("'glm'","'ct',type_ct='uct_hll',boundary_divbfix=6*.false.")
        if levels>1 or tag=="fixedsplit":
            cfg = cfg.replace('&mhd_list','&mhd_list\n mhd_b1_split=T, mhd_uct_beta_blend=T')
            cfg = cfg.replace('&methodlist','&methodlist\n yy_ct_covariant_seam_emf=T')
    cfg += f'\n&topology_test\n profile={profile}\n/\n'
    run(tag,cfg,2)
    if levels>1:
        assert np.fromfile(tag+'_yin0000.dat','<i4',9)[6] == levels
    return cfg


def trace(cfg, tag, ranks=4, extra='', surface='rmin', step=1., rk='rk45_spherical', mode='spherical_surface_products',
          flags='mt_compute_twist=T,mt_compute_q=T,mt_compute_qperp=T', bad=False):
    native='spherical_test=T' in cfg
    name=cfg.split("base_filename='")[1].split("'")[0]
    par=cfg.replace('&filelist',f"""&filelist
 convert=T,firstprocess=F,restart_from_file='{name}_{{patch}}0000.dat',convert_type='magnetic_topology'""")
    if native:
        par=par.replace('_{patch}','')
    integration = (f"mt_trace_integrator='{rk}',mt_step_control='cell_fraction',mt_step_fraction={step}"
                   if step is not None else '')
    par+=f"""
&magnetic_topology_list
 mt_mode='{mode}',mt_seed_surface='{surface}',mt_seed_layout='cell_centered'
 mt_n1=12,mt_n2=24,mt_n3=3,mt_seed_file='seeds.txt'
 {integration}
 {flags}
 mt_write_csv=T,mt_vtk_detail='full',mt_output_prefix='{tag}'
 {extra}
/
"""
    run(tag,par,ranks,bad)
    if bad:
        return
    vtu,=Path.cwd().glob(tag+'_*.vtu')
    tree=ET.parse(vtu)
    arrays={e.get('Name'):np.fromstring(e.text,sep=' ') for e in tree.findall('.//PointData/DataArray')}
    if mode=='spherical_cloud_products':
        assert len(arrays['valid'])==864
        return
    tab=np.genfromtxt(vtu.with_suffix('.csv'),names=True,delimiter=',',ndmin=1)
    if native:
        return tab
    for k,v in arrays.items():
        np.testing.assert_allclose(tab[k],v,rtol=1e-12)
    return tab


def xyz(r,t,p):
    return np.stack([r*np.sin(t)*np.cos(p),r*np.sin(t)*np.sin(p),r*np.cos(t)],axis=-1)


def check(a,kind,n):
    x=xyz(a['seed_r'],a['seed_theta'],a['seed_phi'])
    axis=np.array([.36,-.48,.8])
    z=x@axis
    if kind==2:
        z=x[:,2]
    rho=np.sqrt(np.maximum(1.25**2-z*z,0))
    sign=np.sign(z)
    z2=sign*np.sqrt(9-rho*rho)
    length=np.abs(z2-z)
    endpoint=x+(z2-z)[:,None]*axis
    factor=(np.abs(z)/1.25)/(np.abs(z2)/3)
    q=factor+1/factor
    tw=0.
    if kind==2:
        phi=a['seed_phi']+.7*(z2-z)
        endpoint=np.stack([rho*np.cos(phi),rho*np.sin(phi),z2],axis=1)
        length*=np.sqrt(1+.49*rho**2)
        tw=.7*length/(2*np.pi*(1+.49*rho**2))
    if kind==3:
        # Return to the inner sphere across the magnetic equator.
        endpoint=x-2*z[:,None]*axis
        q=np.full_like(z,2.)
    use=np.abs(z)>.25
    if kind==3:
        use &= (1.25**3/np.maximum(rho**2,1.e-12)<2.8)
    foot=np.where((z>0)[:,None],xyz(a['r_f'],a['theta_f'],a['phi_f']),xyz(a['r_b'],a['theta_b'],a['phi_b']))
    assert np.all(a['valid_Q'][use]==1) and np.all(a['valid_Qperp'][use]==1)
    err=np.linalg.norm(foot-endpoint,axis=1)
    rec=dict(samples=int(use.sum()),crossed=int(np.sum(a['crossings'][use]>0)),
             endpoint_max_cells=float(err[use].max()/(np.linalg.norm(endpoint[use][0])*np.pi*.5625/n)),
             Tw95=float(np.percentile(abs(a['twist_total']-tw)[use],95)))
    if kind!=2:
        rec['logQ95']=float(np.percentile(abs(a['logQ']-np.log10(q))[use],95))
        rec['logQperp95']=float(np.percentile(abs(a['logQperp']-np.log10(2))[use],95))
    if kind!=3:
        rec['length95']=float(np.percentile(abs(a['length_total']-length)[use],95))
    return rec


def record(tag,values):
    stats[tag]=values
    print(tag,values,flush=True)
    Path('metrics.json').write_text(json.dumps(stats,indent=2))


rad=initial('rad',0,stretch=True)
a=trace(rad,'rad4')
b=trace(rad,'rad2',2)
np.testing.assert_array_equal(a,b)
assert a['valid'].min()==1
for field,ref in [('length_total',1.75),('twist_total',0.),('q',2.),('qperp',2.)]:
    err=float(np.max(abs(a[field]-ref)))
    record(field,err)
    assert err<1.e-6
# The same radial field in the ordinary non-periodic spherical converter.
# Use points well inside the angular patch so all lines reach radial faces.
sph=rad.replace("'rad'","'native'").replace('profile=0','profile=0,spherical_test=T')
run('native',sph,1)
bounds="mt_s1min=1.d0,mt_s1max=2.d0,mt_s2min=-1.d0,mt_s2max=1.d0"
native=trace(sph,'nativecheck',1,extra=bounds)
paired=trace(rad,'pairedcheck',extra=bounds)
for key in ('length_total','twist_total','logQ','logQperp'):
    delta=float(abs(native[key]-paired[key]).max())
    record('native_'+key,delta)
    assert delta<1.e-6
for n in (32,48,64):
    for kind in (1,2,3):
        tag='p%dmesh%d'%(kind,n)
        cfg=initial(tag,kind,n)
        a=trace(cfg,tag+'std')
        b=trace(cfg,tag+'half',step=.5)
        record(tag,check(a,kind,n))
        record(tag+'half',check(b,kind,n))
        if n==32 and kind==1:
            trace(cfg,'cut',surface='theta_const',extra='mt_seed_coord=1.5d0')
            trace(cfg,'meridian',surface='phi_const',extra='mt_seed_coord=4.d0')
            trace(cfg,'tilt',surface='radial_plane',extra='mt_seed_theta0=1.d0,mt_seed_phi0=4.d0,mt_seed_alpha=0.8d0')
            trace(cfg,'sphere',surface='rconst',extra='mt_seed_coord=2.d0',rk='rk2')
            trace(cfg,'cloud',mode='spherical_cloud_products')
            np.savetxt('seeds.txt',[[1.25,0,0],[1.25,np.pi,0],[2,1,0],[2,1,2*np.pi],[4,1,1],[2,1,1]])
            s=trace(cfg,'seeds',mode='seed_products',step=None)
            assert s['valid'][4]==0 and np.all(s['valid'][:4])
            assert s['valid_Q'][2]==0 and s['valid_Qperp'][2]==1
            for key in ('length_total','twist_total','logQperp'):
                assert s[key][2]==s[key][3]
            for flag in ('q','qperp','twist','length'):
                single=trace(cfg,'only'+flag,flags='mt_compute_'+flag+'=T')
                key=dict(q='logQ',qperp='logQperp',twist='twist_total',length='length_total')[flag]
                optional = {'logQ', 'logQperp', 'twist_total'}
                assert optional.intersection(single.dtype.names) == optional.intersection({key})
                # Adaptive traces can take different steps when Q is omitted.
                np.testing.assert_allclose(single[key], a[key], rtol=0, atol=1e-5)
                record(flag+'_solo_delta',float(abs(a[key]-single[key]).max()))
# Exercise the public default without an integrator, step control, or tolerance
# in the input. Reuse the already generated finite-pitch helix snapshot.
helix = Path('p2mesh64.par').read_text()
default = trace(helix, 'helix_default', step=None)
log = Path('helix_default.log').read_text()
assert 'YY topology integrator=rk45_spherical, step control=cell_fraction' in log
assert 'YY topology RK45 atol/rtol/tangent rtol' in log
strict_settings = (
    "mt_trace_integrator='rk45_spherical',mt_step_control='cell_fraction',"
    "mt_step_fraction=0.25d0,mt_yy_blend_cells=2.d0,mt_rk45_atol=1.d-13,"
    "mt_rk45_rtol=1.d-12,mt_rk45_tangent_rtol=1.d-9")
strict = trace(helix, 'helix_strict', step=None, extra=strict_settings)
assert 'YY topology RK45 method=Cash-Karp 5(4)' in Path('helix_strict.log').read_text()
use = abs(default['seed_r'] * np.cos(default['seed_theta'])) > 0.25
for key in ('valid', 'valid_twist', 'valid_Q', 'valid_Qperp', 'face_forward', 'face_backward'):
    np.testing.assert_array_equal(default[key][use], strict[key][use])
for key, threshold in (('logQ', 0.05), ('logQperp', 0.05), ('twist_total', 0.01)):
    error = np.percentile(abs(default[key][use] - strict[key][use]), 95)
    assert error <= threshold, (key, error)
length_error = abs(default['length_total'][use] / strict['length_total'][use] - 1)
assert np.percentile(length_error, 95) <= 0.01
record('helix_default', check(default, 2, 64))

# On the inclined uniform field, the seed nearly perpendicular to the
# magnetic axis has a grazing radial-sphere mapping. The other seed has
# Q near two. Only the first trace needs refinement.
inclined = Path('p1mesh64.par').read_text()
theta = 1.02
phi = np.arccos((0.002 - 0.8*np.cos(theta))/(0.6*np.sin(theta))) - np.arctan2(0.48,0.36)
np.savetxt('seeds.txt', [[1.25,theta,phi],[1.25,0.25,0.5]], fmt='%.17g')
refined = trace(inclined, 'default_refines', step=None, mode='seed_products')
explicit = trace(inclined, 'strict_control', step=None, mode='seed_products', extra=strict_settings)
log = Path('default_refines.log').read_text()
assert 'YY topology RK45 method=Dormand-Prince 5(4)' in log
count = re.search(r'YY topology lines refined at strict tolerances=(\d+)', log)
assert count is not None and int(count[1]) == 1
assert np.all(refined['valid_Q'] == 1) and refined['logQ'][0] >= 2
for key in ('logQ','logQperp','twist_total','length_total'):
    np.testing.assert_allclose(refined[key][0], explicit[key][0], rtol=0, atol=1e-12)
record('automatic_refinement', int(count[1]))

# A well-conditioned dipole loop returns to its starting boundary.
# The default repeats it at intermediate precision before returning all products.
dipole = Path('p3mesh64.par').read_text()
np.savetxt('seeds.txt', [[1.25, 1.1780972450961724, 0.6544984694978736]], fmt='%.17g')
rechecked = trace(dipole, 'default_rechecks', step=None, mode='seed_products')
fixed_accuracy = trace(dipole, 'strict_same_face', step=None, mode='seed_products', extra=strict_settings)
log = Path('default_rechecks.log').read_text()
assert 'YY topology same-face lines rechecked=1' in log
assert 'YY topology lines refined at strict tolerances=0' in log
for key in ('face_forward','face_backward','valid','valid_twist','valid_Q','valid_Qperp'):
    assert np.all(rechecked[key] == 1) and np.all(fixed_accuracy[key] == 1)
for key in ('logQ','logQperp','twist_total','length_total'):
    np.testing.assert_allclose(rechecked[key], fixed_accuracy[key], rtol=0, atol=2e-4)
record('same_face_recheck', True)

fixed=initial("fixedsplit",1,ct=True,stretch=True)
a=trace(fixed,"fixedtwo",2)
b=trace(fixed,"fixedfour")
np.testing.assert_array_equal(a,b)
assert np.all(a['valid_Q'])
record("fixed_split",dict(valid=int(a['valid'].sum()),maxTw=float(np.max(abs(a['twist_total'])))))
for ct in (False,True):
    tag='amr'+str(int(ct))
    cfg=initial(tag,1,levels=3,ct=ct,stretch=True)
    # Include interior seeds in the level-three child, missed by coarse shell sampling.
    np.savetxt('seeds.txt',[[r,t,p] for r in (1.72,1.81,1.92) for t in (1.39,1.47) for p in (-.18,-.09)])
    interior=trace(cfg,tag+'probe',mode='seed_products')
    assert np.all(interior['max_level']==3) and np.all(interior['valid'])
    a=trace(cfg,tag+'two',2)
    b=trace(cfg,tag+'four')
    np.testing.assert_array_equal(a,b)
    record(tag,dict(valid=int(a['valid'].sum()),levels=np.unique(a['max_level'],return_counts=True)[1].tolist(),
                    maximum_level=float(interior['max_level'].max()),crossed=int((a['crossings']>0).sum())))
    assert a['max_level'].max()>=2
cfg=initial('zero',4)
assert np.all(trace(cfg,'weak')['status_forward']==2)
cfg=initial('ring',5)
a=trace(cfg,'closed',surface='rconst',extra='mt_seed_coord=2.d0,mt_max_steps=8')
assert not np.any(a['valid_Q']) and np.all(a['status_backward']==3)
trace(cfg,'bad',extra='mt_yy_blend_cells=0',bad=True)
for k in (1,2,3):
    rec=stats['p%dmesh64'%k]
    assert rec['endpoint_max_cells']<.1 and rec.get('logQ95',0)<.02 and rec.get('logQperp95',0)<.02
print('PASS')
