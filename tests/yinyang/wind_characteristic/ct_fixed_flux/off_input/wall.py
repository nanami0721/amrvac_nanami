"""Map the first OFF source shell onto extended angular CT wall faces."""
import argparse
from pathlib import Path

import numpy as np

from geometry import Geometry
from prepare import stencil


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, default=Path("field.bin"))
    parser.add_argument("--out", type=Path, default=Path("."))
    parser.add_argument("--geometry", type=Path)
    args = parser.parse_args()
    geometry = Geometry.load(args.geometry)
    raw = geometry.read_raw(args.raw)
    shell = np.ascontiguousarray(raw[:,0].transpose(1,2,0))/geometry.magnetic_unit
    _, nt, np_ = geometry.patch_shape
    _, tf, pf = geometry.axes()
    dt = np.deg2rad((geometry.theta_degrees[1]-geometry.theta_degrees[0])/nt)
    dp = np.deg2rad((geometry.phi_degrees[1]-geometry.phi_degrees[0])/np_)
    source_faces = geometry.source_theta_faces()
    source_theta = (source_faces[1:]+source_faces[:-1])/2
    jj = np.arange(-6,nt+7)
    kk = np.arange(-6,np_+7)
    for patch in ("yin","yang"):
        with (args.out / f"{patch}-wall.bin").open("wb") as f:
            for axis in (1,2):
                t = tf[0]+(jj+(.5 if axis==2 else 1.))*dt
                p = pf[0]+(kk+(.5 if axis==1 else 1.))*dp
                stencil(t,p,patch,axis,source_theta,geometry.raw_shape[2])(shell).T.astype("<f8").tofile(f)


if __name__ == "__main__":
    main()
