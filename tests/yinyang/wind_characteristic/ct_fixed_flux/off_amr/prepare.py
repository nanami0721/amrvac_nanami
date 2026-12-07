#!/usr/bin/env python3
"""Prepare conservative CT-AMR face fluxes from a three-component OFF field."""
import argparse
from itertools import product
import hashlib
import json
from math import prod
import shutil
from pathlib import Path
import sys

import numpy as np


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "off_input"))
from geometry import Geometry

PATCHES = ("yin", "yang")
BITS = list(product((0, 1), repeat=3))
INTERNAL = [
    (direction, offset) for direction in range(3) for offset in BITS if not offset[direction]
]


def basis(theta, phi):
    st, ct = np.sin(theta), np.cos(theta)
    sp, cp = np.sin(phi), np.cos(phi)
    return np.stack([np.stack(row, axis=-1) for row in
                     ((st * cp, st * sp, ct), (ct * cp, ct * sp, -st), (-sp, cp, 0 * sp))], axis=-2)


class RawField:
    def __init__(self, path, geometry):
        self.geometry = geometry
        _, self.ntheta, self.nphi = geometry.raw_shape
        self.data = geometry.read_raw(path).transpose(1, 2, 3, 0)
        rf = geometry.axes()[0]
        self.rc = (rf[:-1] + rf[1:]) / 2
        theta = geometry.source_theta_faces()
        self.tc = (theta[:-1] + theta[1:]) / 2
        self.theta_with_poles = np.r_[-self.tc[0], self.tc, 2 * np.pi - self.tc[-1]]

    def normal(self, patch, direction, coordinates, wall=False):
        r, theta, phi = coordinates.T
        frame = basis(theta, phi)
        if patch == "yang":
            frame = frame[..., [0, 2, 1]] * [-1.0, 1.0, 1.0]
        x, y, z = frame[:, 0].T
        t = np.arctan2(np.hypot(x, y), z)
        p = np.rad2deg(np.arctan2(y, x)) * (self.nphi / 360) - 0.5
        tj = np.searchsorted(self.theta_with_poles, t, side="right") - 1
        pj = np.floor(p).astype(int)
        frac_t = (t - self.theta_with_poles[tj]) / (self.theta_with_poles[tj + 1] - self.theta_with_poles[tj])
        frac_p = p - pj
        ri = np.clip(np.searchsorted(self.rc, r) - 1, 0, len(self.rc) - 2)
        frac_r = np.clip((r - self.rc[ri]) / (self.rc[ri + 1] - self.rc[ri]), 0.0, 1.0)
        value = np.zeros(len(r))
        for dt, dp in product((0, 1), repeat=2):
            it = tj - 1 + dt
            ip = (pj + dp + (self.nphi // 2) * ((it < 0) | (it >= self.ntheta))) % self.nphi
            it = np.clip(it, 0, self.ntheta - 1)
            source = basis(self.tc[it], np.deg2rad((ip + 0.5) * (360 / self.nphi)))
            projection = np.einsum("ncd,nd->nc", source, frame[:, direction])
            if wall:
                vectors = self.data[0, it, ip]
            else:
                vectors = (1 - frac_r[:, None]) * self.data[ri, it, ip] + frac_r[:, None] * self.data[ri + 1, it, ip]
            weight = (frac_t if dt else 1 - frac_t) * (frac_p if dp else 1 - frac_p)
            value += weight * np.einsum("nc,nc->n", vectors, projection)
        return value / self.geometry.magnetic_unit


def shape_for(dimensions, direction):
    return tuple(n + (axis == direction) for axis, n in enumerate(dimensions))


def native_fields(path, dimensions):
    header = np.fromfile(path, "<i4", 3)
    expected = 60 + 8 * sum(np.prod(shape_for(dimensions, d)) for d in range(3))
    if tuple(header) != dimensions or path.stat().st_size != expected:
        raise ValueError(f"Unexpected native face file {path}")
    offset = 60
    for direction in range(3):
        array = np.memmap(path, "<f8", "r", offset=offset, shape=shape_for(dimensions, direction), order="F")
        yield array
        offset += array.nbytes


def face_area(edges, direction):
    r, t, p = edges
    dr2 = np.diff(r ** 2) / 2
    dt, dp = np.diff(t), np.diff(p)
    if direction == 0:
        return r[:, None, None] ** 2 * (-np.diff(np.cos(t)))[None, :, None] * dp
    if direction == 1:
        return dr2[:, None, None] * np.sin(t)[None, :, None] * dp
    return dr2[:, None, None] * dt[None, :, None] * np.ones(len(p))


def root_flux(reference, dimensions, edges, geometry):
    original_edges = geometry.axes()
    strides = [n // m for n, m in zip(geometry.patch_shape, dimensions)]
    for direction, field in enumerate(native_fields(reference, geometry.patch_shape)):
        thin = [slice(None)] * 3
        thin[direction] = slice(None, None, strides[direction])
        reduced_edges = list(original_edges)
        reduced_edges[direction] = original_edges[direction][::strides[direction]]
        flux = field[tuple(thin)] * face_area(reduced_edges, direction)
        for axis in range(3):
            if axis != direction:
                first = np.arange(dimensions[axis]) * strides[axis]
                flux = np.add.reduceat(flux, first, axis=axis)
        yield flux


def raw_flux(raw, patch, edges, direction, order, batch):
    dimensions = [len(a) - 1 for a in edges]
    shape = shape_for(dimensions, direction)
    output = np.empty(np.prod(shape))
    nodes, weights = np.polynomial.legendre.leggauss(order)
    nodes = (nodes + 1) / 2
    weights = weights / 2
    a, b = [j for j in range(3) if j != direction]
    for begin in range(0, len(output), batch):
        end = min(begin + batch, len(output))
        ijk = np.unravel_index(np.arange(begin, end), shape)
        lower = np.column_stack([edge[index] for edge, index in zip(edges, ijk)])
        da = edges[a][ijk[a] + 1] - lower[:, a]
        db = edges[b][ijk[b] + 1] - lower[:, b]
        total = np.zeros(len(lower))
        for u, v in product(range(order), repeat=2):
            points = lower.copy()
            points[:, a] += da * nodes[u]
            points[:, b] += db * nodes[v]
            r, theta, _ = points.T
            metric = (r * r * np.sin(theta), r * np.sin(theta), r)[direction]
            total += weights[u] * weights[v] * metric * raw.normal(patch, direction, points)
        output[begin:end] = total * da * db
    return output.reshape(shape)


def net_flux(flux):
    return sum(np.diff(component, axis=d) for d, component in enumerate(flux))


def constrain(fine, coarse, edges):
    report = {}
    for d in range(3):
        groups = [offset for offset in BITS if offset[d] == 0]
        selectors = [tuple(slice(k, None, 2) for k in offset) for offset in groups]
        areas = face_area(edges, d)
        total_flux = sum(fine[d][index] for index in selectors)
        total_area = sum(areas[index] for index in selectors)
        difference = coarse[d] - total_flux
        norm = np.linalg.norm(coarse[d].ravel())
        report[f"axis{d + 1}_boundary_relative_flux_correction"] = float(np.linalg.norm(difference.ravel()) / norm)
        report[f"axis{d + 1}_boundary_max_flux_correction"] = float(np.max(np.abs(difference)))
        for index in selectors[:-1]:
            fine[d][index] += difference * (areas[index] / total_area)
        # Give the last subface the rounding residual of the parent sum.
        fine[d][selectors[-1]] = coarse[d] - sum(fine[d][index] for index in selectors[:-1])

    incidence = np.zeros((8, 12))
    for index, (direction, low) in enumerate(INTERNAL):
        high = list(low)
        high[direction] = 1
        incidence[BITS.index(low), index] = 1
        incidence[BITS.index(tuple(high)), index] = -1
    balance = net_flux(fine)
    target = net_flux(coarse) / 8
    discrepancy = np.stack([target - balance[tuple(slice(k, None, 2) for k in offset)] for offset in BITS])
    correction = np.tensordot(np.linalg.pinv(incidence), discrepancy, axes=1)
    for col, (direction, offset) in enumerate(INTERNAL):
        selector = [slice(k, None, 2) for k in offset]
        selector[direction] = slice(1, None, 2)
        fine[direction][tuple(selector)] += correction[col]
    report["interior_max_flux_correction"] = float(np.max(np.abs(correction)))
    corrected = net_flux(fine)
    report["child_max_abs_net_flux"] = float(np.max(np.abs(corrected)))
    report["child_max_net_flux_residual"] = float(max(
        np.max(np.abs(corrected[tuple(slice(k, None, 2) for k in offset)] - target)) for offset in BITS))
    return report


def write_native(path, flux, edges, full_bounds):
    with path.open("wb") as file:
        np.asarray([len(a) - 1 for a in edges], "<i4").tofile(file)
        np.asarray(full_bounds, "<f8").tofile(file)
        for d, component in enumerate(flux):
            (component / face_area(edges, d)).astype("<f8", copy=False).T.tofile(file)


def write_wall(path, raw, patch, dims, edges, reference, level):
    # Retain the original fixed-wall values on the original L1 grid.
    if level == 1 and dims == raw.geometry.patch_shape:
        path.symlink_to(reference.resolve(strict=True))
        return
    with path.open("wb") as file:
        theta = np.arange(-6, dims[1] + 7)
        phi = np.arange(-6, dims[2] + 7)
        for d in (1, 2):
            coordinates = []
            for a, index in ((1, theta), (2, phi)):
                dx = (edges[a][-1] - edges[a][0]) / dims[a]
                coordinates.append(edges[a][0] + (index + (1 if a == d else 0.5)) * dx)
            t, p = np.meshgrid(*coordinates, indexing="ij")
            pts = np.column_stack([np.full(t.size, raw.rc[0]), t.ravel(), p.ravel()])
            value = raw.normal(patch, d, pts, wall=True).reshape(t.shape)
            value.astype("<f8", copy=False).T.tofile(file)


def prepare_patch(args, raw, patch, root, q):
    geometry = raw.geometry
    reference = args.anchor / f"{patch}.bin"
    edges = geometry.axes(root, q)
    bounds = [x for a in edges for x in (a[0], a[-1])]
    reference_bounds = np.fromfile(reference, "<f8", count=6, offset=12)
    np.testing.assert_allclose(reference_bounds, bounds, rtol=0, atol=2e-14)
    anchor_geometry = args.anchor / f"{patch}-geometry.txt"
    if anchor_geometry.is_file():
        version, nr, nt, np_, *metadata = anchor_geometry.read_text().split()
        if version != "1" or tuple(map(int, (nr, nt, np_))) != geometry.patch_shape:
            raise ValueError(f"Unexpected native anchor geometry in {anchor_geometry}")
        expected = (geometry.radial_ratio, *bounds)
        np.testing.assert_allclose(list(map(float, metadata)), expected, rtol=0, atol=2e-14)
    box = getattr(args, f"{patch}_box") or [0, root[0], 0, root[1], 0, root[2]]
    lo, hi = np.array(box[::2]), np.array(box[1::2])
    if np.any(lo < 0) or np.any(hi > root) or np.any(hi <= lo):
        raise ValueError(f"Invalid level-one {patch} refinement box {box}")
    dimensions = np.array(root)
    layout = [(1, 0, 0, 0, *root)]
    original_wall = args.anchor / f"{patch}-wall.bin"
    rootpath = args.out / f"{patch}-l1.bin"
    if root == geometry.patch_shape:
        rootpath.symlink_to(reference.resolve(strict=True))
    else:
        write_native(rootpath, root_flux(reference, root, edges, geometry), edges, bounds)
    write_wall(args.out / f"{patch}-wall-l1.bin", raw, patch, root, edges, original_wall, 1)
    report = {"root_box": box}
    child_edges = tuple(a[i:j + 1] for a, i, j in zip(edges, lo, hi))
    flux = []
    if args.levels > 1:
        for d, arr in enumerate(native_fields(rootpath, root)):
            region = tuple(slice(i, j + (a == d)) for a, (i, j) in enumerate(zip(lo, hi)))
            flux.append(arr[region] * face_area(child_edges, d))
    for level in range(2, args.levels + 1):
        scale = 2 ** (level - 1)
        full = tuple(dimensions * scale)
        edges = geometry.axes(full, q ** (1 / scale))
        shift = lo * scale
        child_edges = tuple(a[i:j + 1] for a, i, j in zip(edges, shift, hi * scale))
        fine = [raw_flux(raw, patch, child_edges, d, args.order, args.batch) for d in range(3)]
        report[str(level)] = constrain(fine, flux, child_edges)
        filename = args.out / f"{patch}-l{level}.bin"
        write_native(filename, fine, child_edges, bounds)
        write_wall(args.out / f"{patch}-wall-l{level}.bin", raw, patch, full, edges, original_wall, level)
        layout.append((level, *shift, *((hi - lo) * scale)))
        flux = fine
        print(patch, level, report[str(level)], flush=True)
    with (args.out / f"{patch}-layout.txt").open("w") as file:
        for item in layout:
            file.write(" ".join(map(str, item)) + "\n")
    geometry.write_metadata(args.out, patch, root, q, bounds)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    parser.add_argument("anchor", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--geometry", type=Path, help="JSON source and fixed anchor geometry")
    parser.add_argument("--root", type=int, nargs=3)
    parser.add_argument("--levels", type=int, default=1, help="Highest prepared AMRVAC level, default 1")
    parser.add_argument("--order", type=int, choices=(2, 3, 4), default=3)
    parser.add_argument("--batch", type=int, default=16000)
    for patch in PATCHES:
        parser.add_argument(f"--{patch}-box", type=int, nargs=6,
                            help="Root cell index pairs, zero-based and upper-exclusive")
    args = parser.parse_args()
    geometry = Geometry.load(args.geometry)
    root = tuple(args.root) if args.root else geometry.patch_shape
    if any(n < 1 or original % n for n, original in zip(root, geometry.patch_shape)):
        parser.error("Root cells must be positive integer divisors of the fixed anchor cell counts")
    if args.batch < 1 or not 1 <= args.levels <= 20:
        parser.error("Use a positive batch and an AMRVAC level from 1 to 20")
    planned_bytes = 0
    largest_level = 0
    for patch in PATCHES:
        box = getattr(args, f"{patch}_box") or [0, root[0], 0, root[1], 0, root[2]]
        if any(a < 0 or b > n or a >= b for a, b, n in zip(box[::2], box[1::2], root)):
            parser.error(f"Invalid level-one {patch} refinement box {box}")
        for level in range(1, args.levels+1):
            if level == 1 and root == geometry.patch_shape:
                continue
            cells = root if level == 1 else tuple((b-a)*2**(level-1) for a,b in zip(box[::2],box[1::2]))
            volume = sum(prod(shape_for(cells, d)) for d in range(3))
            largest_level = max(largest_level, 8*volume)
            planned_bytes += 60 + 8*volume
            planned_bytes += 16*(root[1]*2**(level-1)+13)*(root[2]*2**(level-1)+13)
    if shutil.disk_usage(args.out.resolve().parent).free < planned_bytes:
        parser.error(f"Prepared face tables need at least {planned_bytes / 2**30:.1f} GiB of disk")
    print(f"Planned output {planned_bytes / 2**30:.3f} GiB; "
          f"largest face-flux level alone {largest_level / 2**30:.3f} GiB", flush=True)
    args.out.mkdir()
    raw = RawField(args.raw, geometry)
    q = geometry.radial_ratio ** (geometry.patch_shape[0] // root[0])
    reports = {patch: prepare_patch(args, raw, patch, root, q) for patch in PATCHES}
    with args.raw.open("rb") as source:
        checksum = hashlib.file_digest(source, "sha256").hexdigest()
    mesh_bounds = (*geometry.radius, *(x / 360 for x in (*geometry.theta_degrees, *geometry.phi_degrees)))
    (args.out / "preparation.json").write_text(json.dumps(
        {"raw_sha256": checksum, "root": root, "qstretch_baselevel": q,
         "mesh_bounds": mesh_bounds, "level_count": args.levels, "gauss_order": args.order, "patches": reports}, indent=2) + "\n")


if __name__ == "__main__":
    main()
