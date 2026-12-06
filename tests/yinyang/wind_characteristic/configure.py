#!/usr/bin/env python3
"""Generate isolated matched spherical/Yin–Yang Parker, OFF and timing decks."""
import argparse
import itertools
import json
import math
from pathlib import Path
import re

MODES = ["legacy", "projected_ghost", "char_reference", "char_physical"]
GAMMA = 1.05
WIDTH = .20
CENTER = 1.3


def fp(x):
    return f"{float(x):.16e}".replace("e", "d")


def yn(value):
    return ".true." if value else ".false."


def settings(**opts):
    fields=[]
    for key,value in opts.items():
        if isinstance(value,bool):
            value=yn(value)
        elif isinstance(value,str):
            value=f"'{value}'"
        elif isinstance(value,tuple):
            value=",".join(map(fp,value))
        else:
            value=fp(value)
        fields.append(f"  {key}={value}")
    return "&wind_case\n"+"\n".join(fields)+"\n/\n"


def synthetic_deck(coordinate,mode,cells=16,quiet=True,extended=False,oblique=None,
                   timing=False,steps=None,duration=.72,ranks=8,angular_refine=1,
                   partition=False,weak_field=False,source_compat=False,acoustic=False,field_strength=None,
                   angular_match=False,cache_static=True,probe_anchor=None):
    lo=(.6 if angular_match else .8 if acoustic else .4) if extended else 1.
    hi=1.4 if acoustic and (coordinate=="yinyang" or angular_match) else 1.8
    width=.12 if acoustic else WIDTH
    center=1.12 if acoustic else CENTER
    nr=round((hi-lo)*cells/width)
    if coordinate=="spherical" and not angular_match:
        nt,np=8*angular_refine,16*angular_refine
        bt,bp=4,8
        theta=(75./360,105./360)
        phi=(-36./360,36./360)
        bphi="periodic"
        if acoustic:
            nt,np,bt,bp=8,8,8,4
            theta,phi=(.2,.3),(-.05,.05)
    else:
        nt,np=24*angular_refine,60*angular_refine
        bt,bp=12,12
        theta=(1./12,5./12)
        phi=(-5./12,5./12)
        bphi="cont"
        if coordinate=="spherical":
            bphi="periodic"
            bp=10
            shift=5./12 if oblique=="seam" else 0.
            phi=tuple(x+shift for x in phi)
    bn=20 if acoustic else 16
    total_blocks=(nr//bn)*(nt//bt)*(np//bp)*(2 if coordinate=="yinyang" else 1)
    nblocks=max(128,math.ceil(total_blocks/ranks)+16)
    it_max=steps or 10000000
    # Emit three snapshots at initial, midpoint and final when restart validation is requested.
    checkpoint=""
    if partition:
        checkpoint=f"\n tsave_dat(1)={fp(.35)}"
    diagnostics=not timing
    trace_end=.003 if steps else duration
    angle=math.radians(-30.) if oblique else 0.
    longitude=math.radians(147.) if oblique=="seam" else 0.
    position=probe_anchor or (math.cos(longitude),math.sin(longitude),0.)
    amplitude=0. if quiet else 1e-3 if oblique else 1e-4
    probe=1.055 if acoustic else 1.125
    field=.25 if acoustic else 1e-7 if weak_field else 1.5
    if field_strength is not None:
        field=field_strength
    nt_str=f"" if steps is None else f" it_max={it_max}"
    deck=f"""&filelist
 base_filename='wind'
 autoconvert=.false.
/
&savelist
 itsave(1,2)=0{checkpoint}
 ditsave_log=1000000
/
&stoplist
{nt_str}
 time_max={fp(duration)}
 final_dt_reduction=.true.
/
&methodlist
 time_stepper='threestep'
 time_integrator='ssprk3'
 flux_scheme=1*'hll'
 limiter=1*'minmod'
 dimsplit=.false.
 small_density=1d-10
 small_pressure=1d-10
 fix_small_values=.false.
 check_small_values=.true.
/
&meshlist
 refine_max_level=1
 block_nx1={bn}
 block_nx2={bt}
 block_nx3={bp}
 domain_nx1={nr}
 domain_nx2={nt}
 domain_nx3={np}
 xprobmin1={fp(lo)}
 xprobmax1={fp(hi)}
 xprobmin2={fp(theta[0])}
 xprobmax2={fp(theta[1])}
 xprobmin3={fp(phi[0])}
 xprobmax3={fp(phi[1])}
 max_blocks={nblocks}
/
&boundlist
 typeboundary_min1=8*'special'
 typeboundary_max1=8*'special'
 typeboundary_min2=8*'cont'
 typeboundary_max2=8*'cont'
 typeboundary_min3=8*'{bphi}'
 typeboundary_max3=8*'{bphi}'
/
&paramlist
 courantpar=0.40d0
 typecourant='maxsum'
/
&mhd_list
 typedivbfix='glm'
 mhd_gravity=.true.
 mhd_glm_alpha=0d0
 mhd_n_tracer={int(source_compat)}
 boundary_divbfix=.false.,.false.,.true.,.true.,.true.,.true.
 mhd_internal_e=.true.
/
&eos_list
 gamma={fp(GAMMA)}
/
"""
    deck+=settings(coordinate=coordinate,wind_inner_bc=mode,synthetic=True,
                   diagnostics=diagnostics,measure=timing,fix_face_br=True,cache_static=cache_static,
                   parker_br=field,pulse_center=center,pulse_width=width,source_compat=source_compat,
                   pulse_amplitude=amplitude,pulse_angle=angle,pulse_position=position,
                   probe_radius=probe,trace_interval=.12,trace_end=trace_end)
    return deck, dict(coordinate=coordinate,mode=mode,cells=cells,quiet=quiet,extended=extended,
                      oblique=oblique,timing=timing,steps=steps,duration=duration,theta=theta,phi=phi,
                      grid=[nr,nt,np],blocks=[bn,bt,bp],radial=[lo,hi],pulse_center=center,
                      source_compat=source_compat,pulse_width=width,pulse_position=position,pulse_angle_degrees=math.degrees(angle),
                      pulse_amplitude=amplitude,probe_radius=probe,parker_br=field,partition=partition)


def real_deck(path,mode,start,delta,measure=False,cache_static=True,stop_it=None):
    text=path.read_text()
    text=re.sub(r"(?ms)^&wind_case\b.*?^/\s*","",text)
    text=re.sub(r"(?m)^(\s*base_filename\s*=).*$",r"\1'wind'",text)
    text=re.sub(r"(?m)^\s*dtsave_dat\s*=.*$","",text)
    text=re.sub(r"(?m)^(\s*time_max\s*=).*$",r"\g<1>"+fp(start+delta),text)
    if stop_it is not None:
        text=text.replace("&stoplist",f"&stoplist\n it_max={stop_it}")
        text=re.sub(r"(?m)^(\s*ditsave_log\s*=).*$",r"\g<1>1000000",text)
    if mode.startswith("char_"):
        text=re.sub("&mhd_list", "&mhd_list\n boundary_divbfix=.false.,5*.true.",text)
    text+=settings(coordinate="yinyang",wind_inner_bc=mode,synthetic=False,
                   diagnostics=not measure,measure=measure,fix_face_br=True,trace_interval=.002,cache_static=cache_static,
                   trace_end=start+delta+1.e-11)
    return text, dict(mode=mode,coordinate="yinyang",synthetic=False,
                      start=start,duration=delta,end=start+delta,measure=measure,timing=measure,
                      stop_it=stop_it,cache_static=cache_static)


def emit(out, name, deck, meta):
    path=out/name
    path.mkdir(parents=True,exist_ok=True)
    (path/"amrvac.par").write_text(deck)
    (path/"case.json").write_text(json.dumps(meta,indent=2)+"\n")


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory",type=Path)
    ap.add_argument("profile",choices=["smoke","radial","radial_compat","acoustic","yy_acoustic","oblique","oblique_match","oblique_extended","acoustic_constraints","timing","threshold","restart","real","real_timing"])
    ap.add_argument("--ranks",type=int,default=8)
    ap.add_argument("--source-deck",type=Path)
    ap.add_argument("--start",type=float,default=.1)
    ap.add_argument("--duration",type=float)
    ap.add_argument("--cache-control",action="store_true")
    ap.add_argument("--angle-snapshots",action="store_true")
    ap.add_argument("--start-it",type=int)
    ap.add_argument("--steps",type=int,default=56)
    ap.add_argument("--probe-yang",action="store_true")
    a=ap.parse_args()
    duration=a.duration or .72
    if a.profile=="smoke":
        for geom,mode in itertools.product(["spherical","yinyang"],["legacy","char_reference","char_physical"]):
            name=f"{geom}-{mode}"
            emit(a.directory,name,*synthetic_deck(geom,mode,steps=3,duration=.04,ranks=a.ranks))
        emit(a.directory,"spherical-weak-field",*synthetic_deck("spherical","char_physical",steps=3,ranks=a.ranks,weak_field=True))
    elif a.profile in ("radial","radial_compat"):
        enabled=a.profile=="radial_compat"
        resolutions=[32,64] if enabled else [16,32,64]
        for geom,cells,quiet,extended in itertools.product(["spherical","yinyang"],resolutions,[True,False],[False,True]):
            name=f"{geom}-n{cells}-{'quiet' if quiet else 'pulse'}-{'ext' if extended else 'face'}"
            emit(a.directory,name,*synthetic_deck(geom,"char_reference",cells,quiet,extended,duration=duration,
                                                  ranks=a.ranks,source_compat=enabled))
    elif a.profile=="acoustic":
        for cells,enabled,quiet,extended in itertools.product([24,48],[False,True],[True,False],[False,True]):
            name=f"spherical-{'compat' if enabled else 'local'}-n{cells}-{'quiet' if quiet else 'pulse'}-{'ext' if extended else 'face'}"
            emit(a.directory,name,*synthetic_deck("spherical","char_reference",cells,quiet,extended,
                 duration=a.duration or .35,ranks=a.ranks,source_compat=enabled,acoustic=True))
    elif a.profile=="yy_acoustic":
        for quiet,extended in itertools.product([True,False],[False,True]):
            name=f"yinyang-compat-n48-{'quiet' if quiet else 'pulse'}-{'ext' if extended else 'face'}"
            emit(a.directory,name,*synthetic_deck("yinyang","char_reference",48,quiet,extended,
                 duration=a.duration or .35,ranks=a.ranks,source_compat=True,acoustic=True,
                 probe_anchor=(-1.,0.,0.) if a.probe_yang else None))
    elif a.profile=="acoustic_constraints":
        for mode,quiet,extended in itertools.product(["char_reference","char_physical"],[True,False],[False,True]):
            name=f"spherical-{mode}-n48-{'quiet' if quiet else 'pulse'}-{'ext' if extended else 'face'}"
            emit(a.directory,name,*synthetic_deck("spherical",mode,48,quiet,extended,
                 duration=a.duration or .35,ranks=a.ranks,acoustic=True,field_strength=.5))
    elif a.profile in ("oblique_match","oblique_extended"):
        extended=a.profile=="oblique_extended"
        geometry=["yinyang"] if extended else ["spherical","yinyang"]
        for geom,location,level,quiet in itertools.product(geometry,["center","seam"],[1,2],[True,False]):
            suffix="-ext" if extended else ""
            name=f"{geom}-angle-{location}-a{level}-{'quiet' if quiet else 'pulse'}{suffix}"
            deck,meta=synthetic_deck(geom,"char_reference",24*level,quiet,extended,location,
                 duration=a.duration or .30,ranks=a.ranks,angular_refine=level,
                 acoustic=True,angular_match=True,field_strength=1.5)
            schedule=[t for t in [.06,.12,.18,.24] if t<meta["duration"]]
            if schedule and a.angle_snapshots:
                deck=deck.replace("itsave(1,2)=0","itsave(1,2)=0\n tsave_dat(1)="+",".join(map(fp,schedule)))
            emit(a.directory,name,deck,meta)
    elif a.profile=="oblique":
        for location,level,quiet,extended in itertools.product(["center","seam"],[1,2],[True,False],[False,True]):
            name=f"yy-oblique-{location}-a{level}-{'quiet' if quiet else 'pulse'}-{'ext' if extended else 'face'}"
            emit(a.directory,name,*synthetic_deck("yinyang","char_reference",16*level,quiet,extended,location,
                 duration=duration,ranks=a.ranks,angular_refine=level))
    elif a.profile=="timing":
        for rep in range(4):
            for offset in range(4):
                mode=MODES[(rep+offset)%len(MODES)]
                name=f"{rep+1}-{offset+1}-{mode}"
                emit(a.directory,name,*synthetic_deck("yinyang",mode,timing=True,steps=100,
                     duration=10.,ranks=a.ranks))
    elif a.profile=="threshold":
        estimated_threshold=.25249278648918966
        for number,offset in enumerate([-3.,-.02,.02,.8,1.,1.02,2.,4.,8.,12.,16.]):
            field=estimated_threshold+offset*1.33e-7
            emit(a.directory,f"grazing-{number:02d}",*synthetic_deck("spherical","char_physical",
                 steps=3,ranks=a.ranks,field_strength=field))
    elif a.profile=="restart":
        for geom,part in itertools.product(["spherical","yinyang"],[True,False]):
            name=f"{geom}-{'repartition' if part else 'continuous'}"
            deck,meta=synthetic_deck(geom,"char_reference",16,False,ranks=a.ranks,duration=duration,
                                     partition=part,source_compat=True)
            if not part:
                deck=deck.replace("itsave(1,2)=0","itsave(1,2)=0\n tsave_dat(1)=0.35d0")
            emit(a.directory,name,deck,meta)
    else:
        if not a.source_deck:
            ap.error("real profile requires --source-deck from the checkpoint run")
        if a.profile=="real_timing":
            if a.start_it is None or a.steps<30:
                ap.error("real_timing requires checkpoint --start-it and at least 30 steps")
            methods=[(m,True) for m in MODES]+[(m,False) for m in ["char_reference","char_physical"]]
            for rep in range(3):
                for offset in range(len(methods)):
                    mode,cached=methods[(rep+offset)%len(methods)]
                    variant=mode if cached else mode+"-uncached"
                    deck,meta=real_deck(a.source_deck,mode,a.start,a.duration or 8.,True,cached,a.start_it+a.steps)
                    meta["mode"]=variant
                    emit(a.directory,f"{rep+1}-{offset+1}-{variant}",deck,meta)
            return
        for mode in MODES:
            emit(a.directory,mode,*real_deck(a.source_deck,mode,a.start,a.duration or .02))
        if a.cache_control:
            for mode in ["char_reference","char_physical"]:
                emit(a.directory,mode+"-uncached",*real_deck(a.source_deck,mode,a.start,a.duration or .02,
                                                           cache_static=False))


if __name__=="__main__":
    main()
