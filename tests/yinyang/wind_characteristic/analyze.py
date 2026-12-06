#!/usr/bin/env python3
"""Reduce matched Parker probe data, spherical face records and rank timing."""
import argparse
import csv
import gzip
import json
from pathlib import Path
import re

import numpy as np

FACE_COLUMNS=50
PROBE_COLUMNS=29
GAMMA=1.05
REASONS={0:"ok",1:"wave_count_or_grazing",2:"condition",3:"positivity",4:"weak_field",5:"blended"}


def stream(path,name,columns):
    rows=[]
    files={}
    for candidate in sorted(path.glob(name)):
        key=candidate.name.removesuffix(".gz")
        if key not in files or candidate.suffix==".gz":
            files[key]=candidate
    for file in files.values():
        if file.suffix==".gz":
            with gzip.open(file,"rb") as handle:
                data=np.frombuffer(handle.read(),dtype="<f8")
        else:
            data=np.fromfile(file,dtype="<f8")
        if len(data):
            rows.append(data.reshape((-1,columns)))
    if not rows:
        return np.empty((0,columns))
    return np.concatenate(rows)


def guards(case):
    marker=(case/"PASSED").read_text().splitlines()[0]
    folder=case/marker
    return json.loads((folder/"summary.json").read_text()),(folder/"command.log").read_text()


def peak(x):
    return float(np.max(np.abs(x))) if len(x) else None


def patch_weights(a):
    """Area quadrature over overlap with a half weight on both chart copies."""
    if len(np.unique(a[:,4]))<2:
        return np.ones(len(a))
    answer=np.ones(len(a))
    nodes=(np.arange(8)+.5)/8
    for patch in [0,1]:
        wh=np.flatnonzero(a[:,4]==patch)
        theta,phi=a[wh,6],a[wh,7]
        # Some grids reproduce the same coordinate to an ulp across blocks.
        dt=float(np.median(np.diff(np.unique(np.round(theta,12)))))
        dp=float(np.median(np.diff(np.unique(np.round(phi,12)))))
        mu_lo,mu_hi=np.cos(theta+.5*dt),np.cos(theta-.5*dt)
        outside=np.zeros(len(wh))
        for t in nodes:
            mu=mu_lo+t*(mu_hi-mu_lo)
            s=np.sqrt(1-mu**2)
            for p in nodes:
                af=phi+(p-.5)*dp
                local_x,local_y=s*np.cos(af),s*np.sin(af)
                other_theta=np.arccos(np.clip(local_y,-1,1))
                other_phi=np.arctan2(mu,-local_x)
                inside=(np.pi/6<=other_theta)&(other_theta<=5*np.pi/6)&(np.abs(other_phi)<=5*np.pi/6)
                outside+=inside
        answer[wh]=1.-.5*outside/(len(nodes)**2)
    return answer


def faces_report(case,mode):
    a=stream(case,"faces-*.bin*",FACE_COLUMNS)
    if not len(a):
        return []
    matches=[]
    for phase in range(4):
        rows=a[a[:,2]==phase]
        order=np.lexsort((rows[:,7],rows[:,6],rows[:,5],rows[:,4],rows[:,3],rows[:,1],rows[:,0]))
        matches.append(rows[order])
    key=[0,1,3,4,5,6,7,8,9]
    if not all(np.array_equal(rows[:,key],matches[0][:,key]) for rows in matches):
        raise ValueError(f"{case}: incompatible boundary stage keys")
    raw,adjusted,common,hll=matches
    del raw
    ans=[]
    for side in [1,2]:
        rows=np.flatnonzero(common[:,3]==side)
        if not rows.size:
            continue
        exterior=common[rows,32:41]
        geom=common[rows]
        flux=hll[rows,41:50]
        target=adjusted[rows,23:32]
        inside=adjusted[rows,14:23]
        patch=geom[:,4]
        reason=adjusted[rows,11].astype(int)
        weight=adjusted[rows,13]
        nin=adjusted[rows,10].astype(int)
        active=(weight==1.)&(reason==0)
        cross=np.linalg.norm(np.cross(exterior[:,1:4],exterior[:,5:8]),axis=1)
        stage_keys=np.unique(geom[:,:2],axis=0)
        # SSPRK can evaluate the same physical time on adjacent numbered steps.
        stage_keys=stage_keys[np.lexsort((stage_keys[:,0],stage_keys[:,1]))]
        group=dict(case=case.name,mode=mode,side=side,stage_rows=int(len(rows)),
                   stage_count=len(stage_keys),
                   patch_counts={str(int(p)):int(np.count_nonzero(patch==p)) for p in np.unique(patch)},
                   glm_common_Br=peak(geom[:,19]-geom[:,37]),
                   glm_common_psi=peak(geom[:,22]-geom[:,40]),
                   HLL_Br_error=peak(flux[:,5]-exterior[:,8]),
                   HLL_psi_error=peak(flux[:,8]-geom[:,9]**2*exterior[:,5]),
                   fixed_Br_error=peak(exterior[:,5]-target[:,5]),
                   pure_constraint_count=int(active.sum()),
                   pure_rho_error=peak((exterior[:,0]-target[:,0])[active]),
                   pure_temperature_error=peak((exterior[:,4]/exterior[:,0]-target[:,4]/target[:,0])[active]),
                   pure_v_cross_B_error=peak(cross[active]))
        for which,(iteration,tval) in [("first",stage_keys[0]),("last",stage_keys[-1])]:
            sample=(geom[:,0]==iteration)&(geom[:,1]==tval)
            area=geom[sample,8]*patch_weights(geom[sample])
            mass=flux[sample,0]*area
            area_sum=float(area.sum())
            mass_abs=float(np.abs(mass).sum())
            cross_sample=cross[sample]
            ff=flux[sample,6:8]
            categories={}
            for code,label in REASONS.items():
                where=reason[sample]==code
                categories[label]={"area_fraction":float(area[where].sum()/area_sum),
                                   "absolute_mass_fraction":float(np.abs(mass[where]).sum()/mass_abs)}
            group[which]=dict(time=float(tval),iteration=int(iteration),samples=int(sample.sum()),area=area_sum,
                              area_over_4pi_r2=area_sum/(4*np.pi*float(geom[sample,5][0])**2),
                              mass_flux=float(mass.sum()),absolute_mass_flux=mass_abs,
                              outward_mass_flux=float(mass[mass>0].sum()),
                              inward_mass_flux=float(mass[mass<0].sum()),
                              backflow_area_fraction=float(area[mass<0].sum()/area_sum),
                              four_incoming_area_fraction=float(area[nin[sample]==4].sum()/area_sum),
                              v_cross_B_area_rms=float(np.sqrt(np.sum(cross_sample**2*area)/area_sum)),
                              tangential_induction_area_rms=float(np.sqrt(np.sum(np.sum(ff**2,axis=1)*area)/area_sum)),
                              pos_rho_min=float(exterior[sample,0].min()),pos_pressure_min=float(exterior[sample,4].min()),
                              counted_reasons=categories)
        ans.append(group)
    return ans


def shell_basis(theta,phi):
    st,ct,sp,cp=np.sin(theta),np.cos(theta),np.sin(phi),np.cos(phi)
    r=np.column_stack((st*cp,st*sp,ct))
    t=np.column_stack((ct*cp,ct*sp,-st))
    p=np.column_stack((-sp,cp,np.zeros_like(sp)))
    return np.stack((r,t,p),axis=2)


def probes(case,target_radius,patch=None):
    a=stream(case,"probes-*.bin*",PROBE_COLUMNS)
    if patch is not None:
        a=a[a[:,2]==patch]
    if not len(a):
        return None
    radii=np.unique(np.round(a[:,3],12))
    r=radii[np.argmin(np.round(np.abs(radii-target_radius),12))]
    a=a[np.isclose(a[:,3],r,rtol=0,atol=1e-12)].copy()
    geometry=shell_basis(a[:,4],a[:,5])
    yang=a[:,2]==1
    geometry[yang]=geometry[yang][:,[0,2,1],:]
    geometry[yang,0,:]*=-1
    common=shell_basis(np.arccos(np.clip(a[:,8],-1,1)),np.arctan2(a[:,7],a[:,6]))
    rot=np.einsum("nji,njk->nik",common,geometry)
    for col in (10,14,19,23):
        a[:,col:col+3]=np.einsum("nij,nj->ni",rot,a[:,col:col+3])
    t,idx=np.unique(a[:,1],return_inverse=True)
    counts=np.bincount(idx)
    data=np.array([np.bincount(idx,weights=a[:,k])/counts for k in range(9,29)]).T
    return r,t,data


def radial_comparison(cases,metadata,patch=None):
    # cases must be ordered bounded pulse, bounded quiet, extended pulse, extended quiet.
    rr=metadata["probe_radius"]
    traces=[probes(case,rr,patch) for case in cases]
    if any(tr is None for tr in traces):
        return None
    r,t,_=traces[0]
    if max(abs(r-tr[0]) for tr in traces)>1e-12:
        raise ValueError(f"Unmatched radii {[tr[0] for tr in traces]}")
    t=t[(t>=max(tr[1][0] for tr in traces))&(t<=min(tr[1][-1] for tr in traces))]
    fields=[np.array([np.interp(t,tt,q) for q in a.T]).T for _,tt,a in traces]
    qref=fields[3][0,9:18]
    rho=qref[0]; a=np.sqrt(GAMMA*qref[4]/rho)
    v=qref[1]
    width=metadata["pulse_width"]; center=metadata["pulse_center"]
    distance=r-metadata["radial"][0]
    t_return=max(0.,(center-.5*width-metadata["radial"][0])/abs(v-a))+max(0.,distance)/abs(v+a)
    wave_bounded=fields[0]-fields[1]
    wave_extended=fields[2]-fields[3]
    differential=wave_bounded-wave_extended
    incident=peak(wave_extended[:,1]-wave_extended[:,4]/(rho*a))
    returning=differential[:,1]+differential[:,4]/(rho*a)
    # The estimated characteristic window starts before the nominal peak.
    window=t>=.8*t_return
    quiet_extra=(fields[1][-1,:9]-fields[3][-1,:9])
    quiet_base=(fields[3][-1,:9]-qref)
    r2m=lambda q:r*r*q[0]*q[1]
    return dict(case=cases[0].name,coordinate=metadata["coordinate"],cells=metadata["cells"],
                location=metadata.get("oblique"),patch=patch,radius=float(r),t_final=float(t[-1]),samples=int(len(t)),
                approx_first_return_time=float(t_return),incident=incident,
                radial_acoustic_return_fraction=peak(returning[window])/incident,
                pre_edge_defect_fraction=peak(returning[t<.35*t_return])/incident,
                full_state_differential_max=peak(differential[window,:9]),
                quiet_extra_l1=float(np.sum(np.abs(quiet_extra))),
                quiet_reference_l1=float(np.sum(np.abs(quiet_base))),
                quiet_radial_mass_flux_code=r2m(fields[1][-1]),
                parker_radial_mass_flux_code=r2m(qref),
                quiet_radial_B_flux_code=r*r*fields[1][-1,5],
                parker_radial_B_flux_code=r*r*qref[5],
                normalized_divB_max=peak(fields[0][:,18]))


def reason_counts(case):
    data=[]
    for file in sorted(case.glob("timing-*.dat*")):
        rows=np.loadtxt(file,ndmin=2)
        if rows.size:
            data.append(rows)
    if not data:
        return None
    joined=np.concatenate(data)
    if joined.shape[1]!=19:
        raise ValueError(f"{case}: unsupported reason tally format")
    total=np.sum(joined[:,7:],axis=0).astype(int)
    return dict(case=case.name,rank_step_rows=len(joined),
                ghost={label:int(total[code]) for code,label in REASONS.items()},
                face={label:int(total[6+code]) for code,label in REASONS.items()})


def performance(case,meta):
    data=[]
    dt=[]
    for file in sorted(case.glob("timing-*.dat*")):
        a=np.loadtxt(file,ndmin=2)
        if len(a)>20:
            data.append(a[20:])
            dt.append(a[20:,1]-a[19:-1,1])
    if not data:
        return {}
    a=np.array(data)
    if not np.array_equal(np.array(dt),np.broadcast_to(dt[0],(len(dt),len(dt[0])))):
        raise ValueError(f"{case}: rank timing records disagree on the physical steps")
    slowest=a[:,:,2].max(axis=0)
    guard,log=guards(case)
    wall=re.search(r"Finished AMRVAC in\s*:\s*([0-9.]+) sec",log)
    return dict(case=case.name,mode=meta["mode"],rep=int(case.name.split("-",1)[0]),ranks=len(a),
                timed_steps=a.shape[1],solver_wall=float(wall[1]),peak_rss_mib=guard["peak_rss_mib"],
                whole_ms=float(1e3*np.median(slowest)),dt_median=float(np.median(dt[0])),
                wall_per_simulated_time=float(slowest.sum()/dt[0].sum()),
                ghost_ms=float(1e3*np.median(a[:,:,3].max(axis=0))),
                face_ms=float(1e3*np.median(a[:,:,4].max(axis=0))),
                waitall_ms=float(1e3*np.median(a[:,:,5].max(axis=0))),
                ghost_cells=float(np.median(a[:,:,6].sum(axis=0))))


def save_csv(path,rows):
    if not rows:
        return
    with path.open("w",newline="") as handle:
        writer=csv.DictWriter(handle,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory",type=Path)
    parser.add_argument("--out",type=Path)
    args=parser.parse_args()
    index={p.name:(p,json.loads((p/"case.json").read_text())) for p in sorted(args.directory.iterdir())
           if (p/"PASSED").is_file()}
    faces=[]
    reasons=[]
    radial=[]
    perf=[]
    out=args.out or args.directory/"analysis"
    out.mkdir(exist_ok=True)
    for name,(path,meta) in index.items():
        if meta.get("timing"):
            perf.append(performance(path,meta))
            continue
        if meta.get("oblique") or meta.get("cells") and "-pulse-" in name:
            if name.endswith("-pulse-face"):
                stem=name.removesuffix("-pulse-face")
                matches=[stem+"-"+x for x in ("pulse-face","quiet-face","pulse-ext","quiet-ext")]
                if all(n in index for n in matches):
                    paths=[index[n][0] for n in matches]
                    patches=[None,0,1] if meta["coordinate"]=="yinyang" else [None]
                    radial.extend(row for patch in patches if (row:=radial_comparison(paths,meta,patch)) is not None)
        if not meta.get("cells") or name.endswith("-face") or len(index)<=8:
            faces+=faces_report(path,meta["mode"])
        tally=reason_counts(path)
        if tally is not None:
            reasons.append(tally)
    (out/"reason_counts.json").write_text(json.dumps(reasons,indent=2)+"\n")
    (out/"faces.json").write_text(json.dumps(faces,indent=2)+"\n")
    save_csv(out/"radial.csv",radial)
    if perf:
        save_csv(out/"timing.csv",perf)
        summary=[]
        baseline=np.median([r["whole_ms"] for r in perf if r["mode"]=="legacy"])
        physical_baseline={r["rep"]:r["wall_per_simulated_time"] for r in perf if r["mode"]=="legacy"}
        for mode in sorted({r["mode"] for r in perf}):
            rows=[r for r in perf if r["mode"]==mode]
            step=np.array([r["whole_ms"] for r in rows])
            summary.append(dict(mode=mode,repeats=len(rows),whole_ms=np.median(step),range_ms=np.ptp(step),
                                overhead_percent=100*(np.median(step)/baseline-1),
                                dt_median=np.median([r["dt_median"] for r in rows]),
                                wall_per_simulated_time_ratio=np.median([
                                    r["wall_per_simulated_time"]/physical_baseline[r["rep"]] for r in rows]),
                                ghost_ms=np.median([r["ghost_ms"] for r in rows]),face_ms=np.median([r["face_ms"] for r in rows]),
                                waitall_ms=np.median([r["waitall_ms"] for r in rows])))
        save_csv(out/"timing_summary.csv",summary)
    print(json.dumps(dict(cases=len(index),face_groups=len(faces),radial=len(radial),timings=len(perf))))


if __name__=="__main__":
    main()
