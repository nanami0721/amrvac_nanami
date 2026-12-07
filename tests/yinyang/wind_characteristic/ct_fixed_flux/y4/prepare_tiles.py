"""Build the 0415 CT hierarchy in independent longitude slabs on Whale."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "off_amr"))
from prepare import (BITS, Geometry, PATCHES, RawField, constrain, face_area, native_fields,
                     net_flux, raw_flux, shape_for, write_wall)


def grid(geometry, level, radial_cells):
    scale = 2**(level - 1)
    full = tuple(n * scale for n in geometry.patch_shape)
    edges = geometry.axes(full, geometry.radial_ratio**(1/scale))
    nr = radial_cells * scale if level == 3 else full[0]
    return (nr, *full[1:]), (edges[0][:nr+1], *edges[1:])


def setup(args, raw):
    geometry = raw.geometry
    args.output.mkdir()
    (args.output / 'checks').mkdir()
    bounds = [v for axis in geometry.axes() for v in (axis[0], axis[-1])]
    for patch in PATCHES:
        layout = []
        for lev in (1, 2, 3):
            dims, edges = grid(geometry, lev, args.radial_cells)
            layout.append(' '.join(map(str, (lev, 0, 0, 0, *dims))))
            path = args.output / f'{patch}-l{lev}.bin'
            if lev == 1:
                anchor = args.anchor / f'{patch}.bin'
                list(native_fields(anchor, dims))
                np.testing.assert_allclose(np.fromfile(anchor, '<f8', 6, offset=12), bounds, atol=2e-14, rtol=0)
                path.symlink_to(anchor.resolve(strict=True))
            else:
                with path.open('xb') as file:
                    np.asarray(dims, '<i4').tofile(file)
                    np.asarray(bounds, '<f8').tofile(file)
                    file.truncate(60 + 8 * sum(int(np.prod(shape_for(dims,d))) for d in range(3)))
            write_wall(args.output / f'{patch}-wall-l{lev}.bin', raw, patch, dims, edges,
                       args.anchor / f'{patch}-wall.bin', lev)
        geometry.write_metadata(args.output, patch, geometry.patch_shape, geometry.radial_ratio, bounds)
        (args.output / f'{patch}-layout.txt').write_text('\n'.join(layout)+'\n')


def slab(geometry, lev, nr, k):
    dims, edges = grid(geometry, lev, nr)
    scale = 2**(lev-1)
    return dims, (*edges[:2], edges[2][scale*k:scale*(k+1)+1])


def write_slab(path, dims, edges, phi_start, flux):
    offset = 60
    fd = os.open(path, os.O_WRONLY)
    try:
        for d, component in enumerate(flux):
            shape = shape_for(dims,d)
            values = component / face_area(edges,d)
            if d == 2 and phi_start + values.shape[2] < shape[2]:
                values = values[:,:,:-1]
            data = memoryview(np.ascontiguousarray(values.T,dtype='<f8')).cast('B')
            position = offset + 8 * shape[0] * shape[1] * phi_start
            while data:
                count = os.pwrite(fd, data, position)
                if count <= 0:
                    raise IOError('Incomplete face-table write')
                position += count
                data = data[count:]
            offset += 8 * int(np.prod(shape))
    finally:
        os.close(fd)


def read_slab(args, geometry, patch, lev, k):
    dims, edges = slab(geometry, lev, args.radial_cells, k)
    width = 2**(lev-1)
    path = args.output / f'{patch}-l{lev}.bin'
    return [field[:,:,width*k:width*(k+1)+(d==2)]*face_area(edges,d)
            for d, field in enumerate(native_fields(path,dims))]


def task(args, raw, patch, k):
    geo = raw.geometry
    coarse = read_slab(args, geo, patch, 1, k)
    for lev in (2,3):
        dims, edges = slab(geo, lev, args.radial_cells, k)
        fine = [raw_flux(raw, patch, edges, d, 3, 16000) for d in range(3)]
        coarse = [c[:dims[0]//2+(d==0)] for d,c in enumerate(coarse)]
        report = constrain(fine, coarse, edges)
        if not np.isfinite(report['child_max_net_flux_residual']):
            raise ValueError((patch,lev,k,report))
        write_slab(args.output / f'{patch}-l{lev}.bin',dims,edges,k*2**(lev-1),fine)
        coarse = fine


def check(args, raw, patch, k):
    # Re-read the files, including the shared face written by the next slab.
    geo = raw.geometry
    peak = 0.0
    coarse = read_slab(args, geo, patch, 1, k)
    for lev in (2,3):
        fine = read_slab(args, geo, patch, lev, k)
        nr = (fine[0].shape[0]-1)//2
        coarse = [c[:nr+(d==0)] for d,c in enumerate(coarse)]
        scale = max(float(np.max(np.abs(c))) for c in coarse)
        errors = []
        for d in range(3):
            summed = sum(fine[d][tuple(slice(v,None,2) for v in offset)] for offset in BITS if offset[d]==0)
            errors.append(np.max(np.abs(summed-coarse[d])))
        divergence = net_flux(fine)
        target = net_flux(coarse)/8
        errors.extend(np.max(np.abs(divergence[tuple(slice(v,None,2) for v in offset)]-target)) for offset in BITS)
        error = np.max(errors) / max(scale, np.finfo(float).tiny)
        if not np.isfinite(error) or error > 1e-11:
            raise ValueError((patch,lev,k,error))
        peak = max(peak,error)
        coarse = fine
    (args.output / 'checks' / f'{patch}-{k}.json').write_text(json.dumps(peak))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['setup','fill','check','finish'])
    p.add_argument('anchor',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--raw',type=Path)
    p.add_argument('--geometry',type=Path)
    p.add_argument('--radial-cells',type=int,default=160,help='radial extent of L3 in root-grid cells')
    a = p.parse_args()
    g = Geometry.load(a.geometry)
    if not 1 <= a.radial_cells <= g.patch_shape[0]:
        p.error('L3 extent outside root grid')
    field = a.raw or a.anchor / 'field.bin'
    raw = RawField(field,g)
    if a.action == 'setup':
        setup(a,raw)
    elif a.action == 'finish':
        checks = [json.loads((a.output/'checks'/f'{patch}-{k}.json').read_text())
                  for patch in PATCHES for k in range(g.patch_shape[2])]
        with field.open('rb') as data:
            digest = hashlib.file_digest(data,'sha256').hexdigest()
        (a.output/'verified.json').write_text(json.dumps(dict(slabs=len(checks),max_relative_error=max(checks),
            raw_sha256=digest,l3_root_radial_cells=a.radial_cells,gauss_order=3),indent=2)+'\n')
    else:
        if 'OMPI_COMM_WORLD_SIZE' in os.environ:
            rank = int(os.environ['OMPI_COMM_WORLD_RANK'])
            size = int(os.environ['OMPI_COMM_WORLD_SIZE'])
        else:
            rank = int(os.environ.get('PMI_RANK', 0))
            size = int(os.environ.get('PMI_SIZE', 1))
        if 'LSB_DJOB_NUMPROC' in os.environ and size != int(os.environ['LSB_DJOB_NUMPROC']):
            raise RuntimeError('MPI workers do not match the LSF allocation')
        tasks = [(patch,k) for k in range(g.patch_shape[2]) for patch in PATCHES]
        for patch,k in tasks[rank::size]:
            (task if a.action=='fill' else check)(a,raw,patch,k)
            if rank==0:
                print(a.action,patch,k,flush=True)


if __name__ == '__main__':
    main()
