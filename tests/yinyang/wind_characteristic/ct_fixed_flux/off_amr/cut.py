#!/usr/bin/env python3
"""Trace the 5 R_sun Figure 2 cut directly through paired native CT leaves."""
import argparse
import csv
from functools import lru_cache
from itertools import product
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[5]
sys.path.insert(0, str(ROOT / "tools/python/amrvac_pytools/datfiles/reading"))
from datfile_utilities import get_header, get_tree_info

RADIUS = 5.0
LONGITUDE = 338.5
DISTANCE = np.linspace(-20, 20, 401)
FIELDS = ("Br_code", "ne_cm3", "T_MK", "Vr_kms")
SPEED = 1e-5 * np.sqrt(2.3e9 * 1.3806e-16 * 1e6 / (1.4 * 1.67262e-24 * 1e9))


def read_floats(stream, shape):
    return np.fromfile(stream, "<f8", int(np.prod(shape))).reshape(shape, order="F")


def cell_number(faces, point):
    return int(np.clip(np.searchsorted(faces, point, side="right") - 1, 0, len(faces) - 2))


class NativePatch:
    def __init__(self, file, patch, q):
        self.file = Path(file)
        self.patch = patch
        self.q = float(q)
        self.stream = self.file.open("rb")
        self.header = h = get_header(self.stream)
        levels, indices, offsets = get_tree_info(self.stream)
        expected = h["it"], h["time"], self.file.stat().st_size
        sidecar = Path(f"{self.file}.yy").read_text().splitlines()
        version, side, *_ = map(int, sidecar[0].split())
        if version != 2 or side != int(patch == "yang"):
            raise ValueError(f"Invalid {patch} sidecar in {file}")
        marker = Path(f"{self.file}.yy.complete").read_text().split()
        for stamp in (sidecar[-1].split(), marker):
            if (int(stamp[0]), float(stamp[1]), int(stamp[2])) != expected:
                raise ValueError(f"Checkpoint completion stamp differs from the DAT header in {file}")
        if (h["ndim"] != 3 or not h["staggered"] or not h["b1_split"] or
                h["w_names"][:8] != ["rho", "m1", "m2", "m3", "e", "b1", "b2", "b3"]):
            raise ValueError(f"Unexpected native CT split fields in {file}")
        self.tree = {(int(lv), *map(int, ind)): int(off) for lv, ind, off in zip(levels, indices, offsets)}
        self.levels = sorted(set(map(int, levels)))
        self.blocks_read = set()

    @lru_cache(maxsize=None)
    def geometry(self, level):
        scale = 2 ** (level - 1)
        h = self.header
        count = h["domain_nx"] * scale
        faces = [np.linspace(lo, hi, int(n) + 1) for lo, hi, n in zip(h["xmin"], h["xmax"], count)]
        if self.q != 1:
            lo, hi = h["xmin"][0], h["xmax"][0]
            faces[0] = lo + (hi - lo) * np.expm1(np.arange(count[0] + 1) * np.log(self.q) / scale) / np.expm1(
                int(h["domain_nx"][0]) * np.log(self.q))
        centers = [(this[:-1] + this[1:]) * 0.5 for this in faces]
        return faces, centers

    def hit(self, point):
        block_nx = self.header["block_nx"]
        for level in self.levels:
            faces, _ = self.geometry(level)
            cells = np.array([cell_number(axis, value) for axis, value in zip(faces, point)])
            key = (level, *(cells // block_nx + 1).tolist())
            if key in self.tree:
                return key, cells
        raise ValueError(f"No leaf in {self.file} contains point {point}")

    @lru_cache(maxsize=96)
    def read(self, key):
        h = self.header
        block = h["block_nx"]
        off = self.tree[key]
        self.stream.seek(off - 24)
        if np.any(np.fromfile(self.stream, "<i4", 6)):
            raise ValueError(f"Unexpected active cell layout in {self.file}, {key}")
        w = read_floats(self.stream, (*block, h["nw"]))
        self.stream.seek(off + 8 * (int(np.prod(block)) * h["nw"] + 3 * int(np.prod(block + 1))))
        ng = int(h["b1_split_nghost"])
        frozen_br = read_floats(self.stream, tuple(block + 2 * ng))[ng:-ng, ng:-ng, ng:-ng]
        rho = w[..., 0]
        thermal = w[..., 4]
        if h["b1_split_total_e"]:
            thermal = thermal - 0.5 * (np.sum(w[..., 1:4] ** 2, axis=-1) / rho + np.sum(w[..., 5:8] ** 2, axis=-1))
        fields = np.stack((w[..., 5] + frozen_br, 1.2e9 * rho,
                           (h["gamma"] - 1) * thermal / rho, SPEED * w[..., 1] / rho), axis=-1)
        if not np.isfinite(fields).all() or np.any(rho <= 0) or np.any(thermal <= 0):
            raise ValueError(f"Invalid active state in {self.file}, {key}")
        self.blocks_read.add(key)
        return fields

    def angular_coordinates(self, xyz):
        x, y, z = xyz if self.patch == "yin" else np.array([-xyz[0], xyz[2], xyz[1]])
        theta, phi = np.arctan2(np.hypot(x, y), z), np.arctan2(y, x)
        lo, hi = self.header["xmin"], self.header["xmax"]
        margin = min(theta - lo[1], hi[1] - theta, (phi - lo[2]) * np.sin(theta), (hi[2] - phi) * np.sin(theta))
        return margin, np.array([RADIUS, theta, phi])

    def sample(self, point):
        key, cells = self.hit(point)
        faces, centers = self.geometry(key[0])
        # Bracket on the containing leaf's level. Each virtual center samples
        # the actual cell containing it, so the same weights also cover level interfaces.
        stencil = []
        for x, axis in zip(point, centers):
            upper = int(np.searchsorted(axis, x, side="right"))
            if upper == 0 or upper == len(axis):
                stencil.append([(axis[min(upper, len(axis) - 1)], 1.0)])
            else:
                a, b = axis[upper - 1:upper + 1]
                weight = (x - a) / (b - a)
                stencil.append([(a, 1 - weight), (b, weight)])
        weights = {}
        for entries in product(*stencil):
            positions, fractions = zip(*entries)
            weight = float(np.prod(fractions))
            if weight > 0:
                donor, global_cells = self.hit(positions)
                local_cells = tuple((global_cells % self.header["block_nx"]).tolist())
                weights[donor, local_cells] = weights.get((donor, local_cells), 0.) + weight
        values = sum(weight * self.read(donor)[local] for (donor, local), weight in weights.items())
        cell_edges = [axis[i:i+2] for axis, i in zip(faces, cells)]
        if not all(lo <= x <= hi for (lo, hi), x in zip(cell_edges, point)):
            raise ValueError(f"Native face bounds do not contain sample {point} in {self.file}")
        return values, key, cells, cell_edges, weights


def vector(lon, lat):
    phi, lam = np.deg2rad([lon, lat])
    return np.array([np.cos(lam) * np.cos(phi), np.cos(lam) * np.sin(phi), np.sin(lam)])


def sample(pair, position):
    candidates = [(p.angular_coordinates(position), p) for p in pair]
    (margin, point), patch = max(candidates, key=lambda candidate: candidate[0][0])
    if margin < 0:
        raise ValueError(f"Point outside both Yin–Yang patches: {position}")
    return patch, point, patch.sample(point)


class UndefinedSheet(ValueError):
    """A physically identifiable cut cannot be constructed for this snapshot."""


def cut_basis(pair):
    def br(lon, lat):
        return sample(pair, vector(lon, lat))[2][0][0]

    latitude = np.arange(-89.5, 90., 1.)
    profile = [br(LONGITUDE, lat) for lat in latitude]
    crossings = np.flatnonzero(np.diff(np.signbit(profile)))
    if len(crossings) != 1:
        raise UndefinedSheet(f"Expected one radial-field reversal at longitude {LONGITUDE}°, found {len(crossings)}")
    i = crossings[0]
    center = brentq(lambda lat: br(LONGITUDE, lat), *latitude[i:i+2], xtol=1e-11)
    residual = br(LONGITUDE, center)
    if abs(residual) > 1e-9:
        raise UndefinedSheet(f"The radial-field sign change jumps across native cells (residual {residual:g})")
    phi, lam = np.deg2rad([LONGITUDE, center])
    east = np.array([-np.sin(phi), np.cos(phi), 0])
    north = np.array([-np.sin(lam) * np.cos(phi), -np.sin(lam) * np.sin(phi), np.cos(lam)])
    slope_e = (br(LONGITUDE + 1, center) - br(LONGITUDE - 1, center)) / np.cos(lam)
    slope_n = br(LONGITUDE, center + 1) - br(LONGITUDE, center - 1)
    normal = east * slope_e + north * slope_n
    norm = np.linalg.norm(normal)
    if not np.isfinite(norm) or norm == 0:
        raise UndefinedSheet("The radial-field gradient does not determine a local current-sheet normal")
    return center, vector(LONGITUDE, center), normal / norm


def profile(pair, center, normal):
    rows, donors = [], []
    for signed_distance in DISTANCE:
        s = np.deg2rad(signed_distance)
        xyz = np.cos(s) * center + np.sin(s) * normal
        tangent = -np.sin(s) * center + np.cos(s) * normal
        patch, point, (values, key, cells, edges, weights) = sample(pair, xyz)
        if patch.patch == "yang":
            tangent = np.array([-tangent[0], tangent[2], tangent[1]])
        _, theta, phi = point
        e_theta = np.array([np.cos(theta)*np.cos(phi), np.cos(theta)*np.sin(phi), -np.sin(theta)])
        e_phi = np.array([-np.sin(phi), np.cos(phi), 0.])
        dtheta = np.diff(edges[1])[0]
        dphi = np.diff(edges[2])[0]
        ds = 1 / np.hypot(np.dot(tangent, e_theta)/dtheta, np.dot(tangent, e_phi)/(np.sin(theta)*dphi))
        rows.append(dict(s_deg=signed_distance, lon_deg=np.rad2deg(np.arctan2(xyz[1], xyz[0])) % 360,
                         lat_deg=np.rad2deg(np.arcsin(xyz[2])), patch=patch.patch, level=key[0],
                         block_r=key[1], block_theta=key[2], block_phi=key[3],
                         cell_r=cells[0] + 1, cell_theta=cells[1] + 1, cell_phi=cells[2] + 1,
                         r_lower=edges[0][0], r_upper=edges[0][1],
                         theta_lower_deg=np.rad2deg(edges[1][0]), theta_upper_deg=np.rad2deg(edges[1][1]),
                         phi_lower_deg=np.rad2deg(edges[2][0]), phi_upper_deg=np.rad2deg(edges[2][1]),
                         delta_theta_deg=np.rad2deg(dtheta), delta_phi_deg=np.rad2deg(dphi),
                         delta_along_cut_deg=np.rad2deg(ds), **dict(zip(FIELDS, values))))
        assert abs(sum(weights.values()) - 1) <= 1e-14
        donors.extend(dict(s_deg=signed_distance, patch=patch.patch, level=donor[0], block_r=donor[1],
                           block_theta=donor[2], block_phi=donor[3], local_cell_r=local[0] + 1,
                           local_cell_theta=local[1] + 1, local_cell_phi=local[2] + 1, weight=w)
                      for (donor, local), w in weights.items())
    return rows, donors


def width(rows):
    y = np.array([row["ne_cm3"] for row in rows])
    ends = np.abs(DISTANCE) >= 12
    background = np.polyval(np.polyfit(DISTANCE[ends], y[ends], 1), DISTANCE)
    signal = y - background
    peak = int(np.argmax(signal))
    residual = signal - signal[peak] / 2
    signs = np.flatnonzero(np.diff(np.signbit(residual)))
    lhs, rhs = signs[signs < peak], signs[signs >= peak]
    for row, value in zip(rows, background):
        row["ne_background_cm3"] = value
    scale = rows[peak]["delta_along_cut_deg"]
    output = dict(contrast_peak_cm3=signal[peak], contrast_peak_relative=signal[peak]/background[peak],
                  contrast_peak_s_deg=DISTANCE[peak], angular_resolution_at_peak_deg=scale,
                  fwhm_deg=None, half_peak_s_deg=None, contains_br_zero=False, resolved_fwhm=False)
    reasons = []
    if signal[peak] <= 0:
        reasons.append("No positive density enhancement above the fitted background")
    elif not len(lhs) or not len(rhs):
        reasons.append("The density enhancement has no two bounded half-height crossings")
    else:
        a, b = (DISTANCE[i] - 0.1 * residual[i] / (residual[i+1] - residual[i]) for i in (lhs[-1], rhs[0]))
        output.update(fwhm_deg=b-a, half_peak_s_deg=[a, b], contains_br_zero=bool(a<=0<=b),
                      resolved_fwhm=bool(b-a>=scale))
        if not output["contains_br_zero"]:
            reasons.append("The density half-height interval excludes the radial-field reversal")
        if not output["resolved_fwhm"]:
            reasons.append("The interval is narrower than the local angular resolution")
    output["current_sheet_fwhm_deg"] = None if reasons else output["fwhm_deg"]
    output["no_current_sheet_fwhm_reasons"] = reasons
    return output


def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def plot(out, data, reports):
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
                         "font.size": 8, "pdf.fonttype": 42, "svg.fonttype": "none", "axes.spines.top": False,
                         "axes.spines.right": False, "legend.frameon": False, "axes.linewidth": 0.7})
    fig, grid = plt.subplots(3, 2, sharex=True, figsize=(7.2, 5.15), layout="constrained",
                             gridspec_kw={"height_ratios": [1, 1, 0.7]})
    axes = list(grid.flat)
    colors = ["#236693", "#C36327", "#6B7280", "#39796F", "#774387", "#895B23"]
    styles = ["-", "--", ":", "-."]
    labels = [r"$B_r$ (code units)", r"$n_e$ ($10^5$ cm$^{-3}$)", r"$T$ (MK)", r"$V_r$ (km s$^{-1}$)",
              "Native AMR level", "Angular resolution (°)"]
    fields = (*FIELDS, "level", "delta_along_cut_deg")
    for i, (axis, field, label) in enumerate(zip(axes, fields, labels)):
        for j, (name, rows) in enumerate(data.items()):
            scale = 1e-5 if field == "ne_cm3" else 1
            axis.plot(DISTANCE, [row[field] * scale for row in rows], lw=1.1,
                      ls=styles[j % len(styles)], color=colors[j % len(colors)],
                      label=f"{name}  ($t={reports[name]['time']:g}$)",
                      drawstyle="steps-mid" if field == "level" else "default")
            if field == "ne_cm3" and reports[name]["resolved_fwhm"] and reports[name]["contains_br_zero"]:
                endpoints = reports[name]["half_peak_s_deg"]
                axis.plot(endpoints, np.interp(endpoints, DISTANCE, [row[field] * scale for row in rows]),
                          linestyle="none", marker="o", mfc="white", mec=colors[j % len(colors)], ms=3)
        axis.set(ylabel=label, xlim=(-20, 20))
        axis.axvline(0, color="0.75", lw=.65, zorder=0)
        axis.text(0.01, 1.025, "abcdef"[i], transform=axis.transAxes, fontweight="bold")
        axis.grid(axis="y", color="0.89", lw=.55)
    axes[0].legend(loc="best", fontsize=7)
    axes[4].set_yticks(sorted({row["level"] for rows in data.values() for row in rows}))
    for axis in grid[-1]:
        axis.set_xlabel("Current-sheet-normal distance (°)")
    fig.suptitle(r"Native current-sheet cut at $5\,R_\odot$, simulation longitude $338.5^\circ$", fontsize=11)
    for extension in ("pdf", "svg", "png"):
        fig.savefig(out / f"figure2-native.{extension}", dpi=240)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--case", nargs=4, action="append", required=True, metavar=("LABEL", "YIN", "YANG", "Q"))
    args = parser.parse_args()
    args.out.mkdir()
    data, reports = {}, {}
    reference = None
    same_time = None
    for label, yin, yang, q in args.case:
        if label in reports or label == "same_time_comparison" or Path(label).name != label:
            parser.error("Use distinct simple labels for each case")
        pair = [NativePatch(file, name, q) for file, name in ((yin, "yin"), (yang, "yang"))]
        try:
            a, b = [patch.header for patch in pair]
            if (a["time"], a["it"]) != (b["time"], b["it"]):
                raise ValueError(f"The patch times differ in {label}")
            record = dict(step=a["it"], time=a["time"], source_dat=[str(p.file.resolve()) for p in pair], q=float(q))
            reports[label] = record
            try:
                latitude, center, normal = cut_basis(pair)
            except UndefinedSheet as error:
                record.update(center_lat_deg=None, current_sheet_fwhm_deg=None, cut_status="unmeasurable",
                              no_current_sheet_fwhm_reasons=[str(error)])
                continue
            rows, donors = profile(pair, center, normal)
            data[label] = rows
            if reference is None:
                reference = (label, a["time"], center, normal)
            elif len(data) == 2 and a["time"] == reference[1]:
                matched_rows, _ = profile(pair, reference[2], reference[3])
                original_rows = data[reference[0]]
                same_time = dict(max_abs_shared_coordinates_difference={
                    field: max(abs(x[field]-y[field]) for x,y in zip(original_rows,matched_rows)) for field in FIELDS})
            levels = [row["level"] for row in rows]
            transitions = [float((DISTANCE[i-1]+DISTANCE[i])/2) for i in range(1, len(levels)) if levels[i-1] != levels[i]]
            record.update(cut_status="measured", center_lat_deg=latitude, normal_cartesian=normal.tolist(),
                          blocks_read={p.patch: len(p.blocks_read) for p in pair},
                          levels=sorted(set(levels)), transitions_s_deg=transitions, **width(rows))
            write_csv(args.out / f"{label}-samples.csv", rows)
            write_csv(args.out / f"{label}-donors.csv", donors)
        finally:
            for patch in pair:
                patch.stream.close()
    if same_time is not None:
        first, second = list(data)[:2]
        a, b = data[first], data[second]
        wa, wb = reports[first]["current_sheet_fwhm_deg"], reports[second]["current_sheet_fwhm_deg"]
        reports["same_time_comparison"] = dict(**same_time, labels=[first, second],
            current_sheet_fwhm_difference_deg=None if wa is None or wb is None else wb-wa,
            max_abs_profile_difference={field: max(abs(x[field]-y[field]) for x,y in zip(a,b)) for field in FIELDS},
            identical_containing_leaf_keys=all(all(x[k]==y[k] for k in ("patch","level","block_r","block_theta","block_phi"))
                                                 for x,y in zip(a,b)))
    (args.out / "metrics.json").write_text(json.dumps(reports, indent=2, allow_nan=False) + "\n")
    if data:
        plot(args.out, data, reports)


if __name__ == "__main__":
    main()
