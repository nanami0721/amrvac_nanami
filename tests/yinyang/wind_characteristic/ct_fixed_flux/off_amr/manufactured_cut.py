#!/usr/bin/env python3
"""Check recovery of a prescribed current-sheet width on a real mixed DAT tree."""
import argparse
import json
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np

from cut import LONGITUDE, NativePatch, SPEED, read_floats

LATITUDE = 7.6
FWHM_DEG = 8.0


def write_native_field(source, target, patch, q):
    shutil.copyfile(source, target)
    for suffix in (".yy", ".yy.complete"):
        shutil.copyfile(f"{source}{suffix}", f"{target}{suffix}")
    dat = NativePatch(source, patch, q)
    h = dat.header
    phi, lam = np.deg2rad([LONGITUDE, LATITUDE])
    east = np.array([-np.sin(phi), np.cos(phi), 0.])
    north = np.array([-np.sin(lam)*np.cos(phi), -np.sin(lam)*np.sin(phi), np.cos(lam)])
    normal = -(east + north) / np.sqrt(2)
    support = FWHM_DEG / (2 * np.sqrt(1-1/np.sqrt(2)))
    size = h["block_nx"]
    ng = int(h["b1_split_nghost"])
    with target.open("r+b") as stream:
        for (level, ir, itheta, iphi), offset in dat.tree.items():
            _, centers = dat.geometry(level)
            start = (np.array([ir, itheta, iphi])-1) * size
            theta, azimuth = np.meshgrid(centers[1][start[1]:start[1]+size[1]],
                                         centers[2][start[2]:start[2]+size[2]], indexing="ij")
            xyz = np.array([np.sin(theta)*np.cos(azimuth), np.sin(theta)*np.sin(azimuth), np.cos(theta)])
            if patch == "yang":
                xyz = np.array([-xyz[0], xyz[2], xyz[1]])
            signed_distance = np.rad2deg(np.arcsin(np.clip(np.einsum("d,dij->ij", normal, xyz), -1., 1.)))
            ne = 3.5e5 + 125*signed_distance + 1e5 * np.maximum(0., 1-(signed_distance/support)**2)**2
            stream.seek(offset)
            w = read_floats(stream, (*size, h["nw"]))
            stream.seek(offset + 8 * (int(np.prod(size))*h["nw"] + 3*int(np.prod(size+1))))
            frozen_br = read_floats(stream, tuple(size + 2*ng))[ng:-ng, ng:-ng, ng:-ng]
            w[..., 0] = ne / 1.2e9
            w[..., 1] = w[..., 0] * 210 / SPEED
            w[..., 2:4] = 0
            w[..., 4] = 1.7*w[..., 0]/(h["gamma"]-1)
            w[..., 5] = .002*signed_distance - frozen_br
            if h["b1_split_total_e"]:
                w[..., 4] += .5 * (w[..., 1]**2 / w[..., 0] + np.sum(w[..., 5:8]**2, axis=-1))
            stream.seek(offset)
            stream.write(w.tobytes(order="F"))
    dat.stream.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("yin", type=Path)
    parser.add_argument("yang", type=Path)
    parser.add_argument("q", type=float)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir()
    patches = []
    for patch in ("yin", "yang"):
        target = args.out / f"manufactured_{patch}.dat"
        write_native_field(getattr(args, patch), target, patch, args.q)
        patches.append(str(target))
    subprocess.run([sys.executable, str(Path(__file__).with_name("cut.py")), str(args.out/"cut"),
                    "--case", "Manufactured", *patches, str(args.q)], check=True)
    result = json.loads((args.out/"cut/metrics.json").read_text())["Manufactured"]
    measured = result["current_sheet_fwhm_deg"]
    if measured is None or abs(measured-FWHM_DEG)>.25:
        raise AssertionError(f"Measured width outside sampling tolerance: {result}")
    if len(result["levels"])<2 or abs(result["center_lat_deg"]-LATITUDE)>.05:
        raise AssertionError(f"Expected a mixed cut through the known reversal: {result}")
    result.update(analytic_latitude_deg=LATITUDE, analytic_fwhm_deg=FWHM_DEG,
                  width_error_deg=measured-FWHM_DEG)
    (args.out/"manufactured-evidence.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__ == "__main__":
    main()
