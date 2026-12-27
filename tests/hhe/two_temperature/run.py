"""External runs only. Every job writes to a new directory."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import argparse,subprocess,json,os,time
def case(cells=256,dt=.00125,method='sts',two=True,eps=.001,scale=1,ranks=1,sample=.005,
         length=1.,seconds=10.,ei=1.,work='kinetic',kind='periodic',wall='adiabatic',ti=1e6,te=1e6,
         w=0.,left=985000.,right=1015000.,heat=0.,fraction=1.,cool=False,accel=0.,parent='',reject=False,after=False):
    return locals()
def box(**k):
    return case(**(dict(cells=32,kind='box',method='off',seconds=40.,sample=.05,dt=.01)|k))
def column(**k):
    return case(**(dict(cells=64,kind='column',dt=.006,seconds=200.,sample=.1)|k))
cases=dict(
    small=box(ti=999950.,te=1000050.,seconds=60.),
    finite=box(ti=750000.,te=1250000.,seconds=100.),
    finite_rev=box(ti=1250000.,te=750000.,seconds=100.),
    stiff=box(ti=750000.,te=1250000.,ei=10000.,seconds=.1,dt=.02,sample=.02),
    drift=box(w=2e3,seconds=100.,sample=.01,dt=.002),
    early=box(w=2e3,seconds=.002,sample=1e-5,dt=1e-5),
    mass=box(w=2e3,work='mass',sample=.01,dt=.002),
    ions=box(w=2e3,work='ions',sample=.01,dt=.002),
    capacity=box(w=2e3,work='capacity',sample=.01,dt=.002),
    force=box(w=300.,accel=25.,seconds=3.,dt=.002),
    ionheat=box(heat=1.e-5,fraction=0.,ei=0.,seconds=3.),
    mixheat=box(heat=1.e-5,fraction=.35,ei=0.,seconds=3.),
    rad=box(ti=800000.,te=1200000.,cool=True,ei=0.,seconds=3.),
    combined=box(ti=800000.,te=1200000.,heat=1.e-5,cool=True,seconds=3.),
    smoke=case(64,seconds=.1),smokec=column(seconds=.2),
    p128=case(128),p256=case(),p512=case(512),fine=case(512,.000625),
    f256=case(dt=.000625),coarse=case(dt=.0025),coarser=case(dt=.005),
    half=case(eps=.0005),quarter=case(eps=.00025),mpi2=case(ranks=2),
    e128=case(128,method='explicit'),e256=case(method='explicit'),
    p1=case(two=False),fine1=case(512,.000625,two=False),
    dense=case(scale=30),dense1=case(scale=30,two=False),
    densefine=case(512,.000625,scale=30),densefine1=case(512,.000625,scale=30,two=False),
    length5=case(length=5.,seconds=50.,sample=.025,dt=.005),
    length5_1=case(length=5.,seconds=50.,sample=.025,dt=.005,two=False),
    length5f=case(512,.0025,length=5.,seconds=50.,sample=.025),
    length5f_1=case(512,.0025,length=5.,seconds=50.,sample=.025,two=False),
    ad=column(),fixed=column(wall='fixed'),ad1=column(two=False),fixed1=column(two=False,wall='fixed'),
    ad128=column(cells=128,dt=.003),fixed128=column(cells=128,dt=.003,wall='fixed'),
    ad128_1=column(cells=128,dt=.003,two=False),fixed128_1=column(cells=128,dt=.003,two=False,wall='fixed'),
    adtime=column(dt=.003,seconds=40.),fixedtime=column(dt=.003,seconds=40.,wall='fixed'),
    twins=column(wall='fixed',left=986000.,right=1014000.,seconds=4.,sample=.01,dt=.001),
    twins_exp=column(wall='fixed',left=986000.,right=1014000.,seconds=4.,sample=.01,dt=.001,method='explicit'),
    before=case(128,seconds=5.),resume=case(128,parent='before',ranks=2),
    mismatch=case(128,parent='before',two=False,reject=True),
    cadence=case(sample=.00125),joint=case(work='ions'),
    finite_half=box(ti=750000.,te=1250000.,seconds=100.,dt=.005),
    finite_big=box(ti=750000.,te=1250000.,seconds=100.,sample=.1,dt=.1),
    hotwall=column(wall='fixed',left=986000.,right=1014000.,seconds=4.,sample=.01,dt=.0005),
    p1post=case(two=False,after=True),zpost=case(128,dt=.005,two=False,after=True),
    zlimit=case(128,dt=.005,ei=1.e7),xlimit=case(ei=1.e7))
for fac in (10,100,1000,10000):
    cases['x'+str(fac)]=case(ei=fac)
    cases['z'+str(fac)]=case(128,dt=.005,ei=fac)
cases.update(z1=case(128,dt=.005),zref=case(128,dt=.005,two=False))
supplement=dict(
    revhalf=box(ti=1250000.,te=750000.,seconds=100.,dt=.005),
    bothhalf=box(ti=800000.,te=1200000.,heat=1.e-5,cool=True,seconds=3.,dt=.005))
for tag,h in [('a',.0025),('b',.00125),('c',.000625)]:
    supplement['post_'+tag]=case(128,dt=h,two=False,after=True)
    supplement['fast_'+tag]=case(128,dt=h,ei=1.e7)

def parameters(c):
    col=c['kind']=='column'
    nv=6 if c['two'] else 5
    b=("'symm','asymm','symm','asymm','symm'"+(",'symm'" if nv==6 else '')) if col else f"{nv}*'periodic'"
    rho=2.26368129070435536e-12 if col else 1.67262192369e-27*1e15*1.32*c['scale']
    return f"""&filelist
 base_filename='case'
 autoconvert=.false.
/
&stoplist
 time_max={c['seconds']/10:.17e}
 dtmin=1.0e-15
 final_dt_reduction=.true.
/
&methodlist
 time_stepper='onestep'
 time_integrator='Forward_Euler'
 flux_scheme=20*'hll'
 limiter=20*'minmod'
/
&boundlist
 typeboundary_min1={b}
 typeboundary_max1={b}
/
&meshlist
 refine_max_level=1
 block_nx1=16
 domain_nx1={c['cells']}
 xprobmin1=0.0
 xprobmax1={1. if col else 2*c['length']}
/
&paramlist
 courantpar=0.4
 dtpar=-1.0
 slowsteps=0
/
&hhe_list
 hhe_model='two_ion'
 hhe_energy=.true.
 hhe_two_temperature=.{str(c['two']).lower()}.
 hhe_work_mode='{c['work']}'
 hhe_transport='coulomb'
 hhe_thermal_force=.true.
 hhe_ln_lambda=20.0
 hhe_density_unit={rho:.17e}
 hhe_length_unit=1.0e6
 hhe_velocity_unit=1.0e5
 hhe_temperature={985000. if col else 1.e6}
 hhe_temperature_gradient={.03 if col else 0.}
 hhe_gravity={-274. if col else 0.}
 hhe_delta_acceleration={c['accel']}
 hhe_balance='{'uniform_y' if col else 'none'}'
 hhe_reference_density=1.0
 hhe_reference_y={8/33:.17e}
 hhe_probe_face={.5 if col else c['length']}
 hhe_probe_boundaries=.{str(col).lower()}.
 hhe_probe_write=.false.
/
&hhe_heat_list
 hhe_conduction='{c['method']}'
 hhe_wall='{c['wall']}'
 hhe_t_left=985000.0
 hhe_t_right=1015000.0
 hhe_te_left={c['left']}
 hhe_te_right={c['right']}
 hhe_exchange_scale={c['ei']}
 hhe_cooling=.{str(c['cool']).lower()}.
 hhe_heating='{'constant' if c['heat'] else 'off'}'
 hhe_heating_rate={c['heat']}
 hhe_electron_fraction={c['fraction']}
/
&mode_test
 problem='{c['kind']}'
 ti0={c['ti']}
 te0={c['te']}
 drift0={c['w']}
 eps_mode={c['eps']:.17e}
 step_s={c['dt']:.17e}
 sample_s={c['sample']:.17e}
/
"""

def run(name):
    c=cases[name]
    where=(args.dest/name).resolve()
    where.mkdir(parents=True,exist_ok=False)
    (where/'amrvac.par').write_text(parameters(c)+("&sts_list\n sourcetype_sts=1\n/\n" if c['after'] else ""))
    cmd=['mpirun','-n',str(c['ranks']),str(args.binary.resolve()),'-i','amrvac.par']
    if c['parent']:
        snap=sorted((where.parent/c['parent']).glob('case*.dat'))[-1]
        cmd+=['-if',os.path.relpath(snap,where)]
    (where/'run.json').write_text(json.dumps(dict(**c,cmd=cmd),indent=2)+'\n')
    print('Running',name,flush=True)
    start=time.monotonic()
    with (where/'run.log').open('w') as f:
        ret=subprocess.run(cmd,cwd=where,stdout=f,stderr=subprocess.STDOUT,timeout=2400)
    elapsed=time.monotonic()-start
    (where/'elapsed.json').write_text(json.dumps(dict(seconds=elapsed,rc=ret.returncode))+'\n')
    good=ret.returncode==0 and len(list(where.glob('fields_*.bin')))==c['ranks']
    if c['reject']:
        good=ret.returncode!=0 and 'HHe restart physics/model mismatch' in (where/'run.log').read_text()
    if not good:
        print(name,(where/'run.log').read_text()[-1400:],flush=True)
        return False
    print('Done',name,round(elapsed,2),'s',flush=True)
    return True
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--binary',type=Path,required=True)
    p.add_argument('--dest',type=Path,required=True)
    p.add_argument('-j',type=int,default=1)
    p.add_argument('--supplement',action='store_true',help='run additional fixed-mesh temporal checks')
    p.add_argument('names',nargs='*')
    args=p.parse_args()
    os.environ['OMP_NUM_THREADS']='1'
    if args.supplement: cases=supplement
    names=args.names or list(cases)
    with ThreadPoolExecutor(max_workers=args.j) as pool:
        status=list(pool.map(run,[k for k in names if not cases[k]['parent']]))
        status+=list(pool.map(run,[k for k in names if cases[k]['parent']]))
    if not all(status): raise SystemExit(1)
