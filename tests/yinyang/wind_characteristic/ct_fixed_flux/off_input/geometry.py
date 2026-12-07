"""Grid conventions for the three-component, cell-centered OFF format."""
from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np


@dataclass(frozen=True)
class Geometry:
    raw_shape: tuple = (600, 180, 360)
    patch_shape: tuple = (600, 96, 280)
    radius: tuple = (1.8, 20.0)
    theta_degrees: tuple = (42.0, 138.0)
    phi_degrees: tuple = (-140.0, 140.0)
    radial_ratio: float = 1.00385144640014334
    polar_cells: int = 20
    polar_ratio: float = 1.05
    magnetic_unit: float = np.sqrt(4 * np.pi * 0.317538)

    @classmethod
    def load(cls, path):
        values = json.loads(Path(path).read_text()) if path else {}
        for name in ("raw_shape", "patch_shape", "radius", "theta_degrees", "phi_degrees"):
            if name in values:
                values[name] = tuple(values[name])
        geometry = cls(**values)
        geometry.validate()
        return geometry

    def validate(self):
        for shape in (self.raw_shape, self.patch_shape):
            if len(shape) != 3 or any(not isinstance(n, int) or n < 2 for n in shape):
                raise ValueError("OFF source and patch shapes need three integer cell counts >= 2")
        if self.raw_shape[0] != self.patch_shape[0] or self.raw_shape[2] % 2:
            raise ValueError("The fixed OFF source and patch must share radial faces, with even source longitude count")
        if not isinstance(self.polar_cells, int) or not 0 <= 2 * self.polar_cells <= self.raw_shape[1]:
            raise ValueError("Invalid number of stretched source cells at each pole")
        ratios = (self.radial_ratio, self.polar_ratio, self.magnetic_unit)
        if not np.isfinite(ratios).all() or min(ratios[:2]) < 1 or self.magnetic_unit <= 0:
            raise ValueError("Invalid OFF stretching ratios or code magnetic unit")
        for bounds in (self.radius, self.theta_degrees, self.phi_degrees):
            if len(bounds) != 2 or not np.isfinite(bounds).all() or bounds[0] >= bounds[1]:
                raise ValueError("OFF grid bounds must be increasing and finite")
        if self.radius[0] <= 0 or not 0 < self.theta_degrees[0] < self.theta_degrees[1] < 180:
            raise ValueError("Invalid OFF radial or patch colatitude limits")
        if self.phi_degrees[1] - self.phi_degrees[0] >= 360:
            raise ValueError("A patch must cover less than a full longitude circle")

    def axes(self, shape=None, q=None):
        nr, nt, np_ = self.patch_shape if shape is None else shape
        q = self.radial_ratio if q is None else q
        if q == 1:
            r = np.linspace(*self.radius, nr + 1)
        else:
            r = (self.radius[0] + np.diff(self.radius)[0] * np.expm1(np.arange(nr + 1) * np.log(q))
                 / np.expm1(nr * np.log(q)))
        return r, np.deg2rad(np.linspace(*self.theta_degrees, nt + 1)), np.deg2rad(np.linspace(*self.phi_degrees, np_ + 1))

    def source_theta_faces(self):
        ntheta = self.raw_shape[1]
        n = self.polar_cells
        width = np.r_[self.polar_ratio ** np.arange(n - 1, -1, -1),
                      np.ones(ntheta - 2 * n), self.polar_ratio ** np.arange(n)]
        return np.r_[0, np.cumsum(width)] * np.pi / width.sum()

    def read_raw(self, path):
        expected_bytes = 16 + 8 * 3 * np.prod(self.raw_shape)
        if list(np.fromfile(path, "<i4", 4)) != [3, *self.raw_shape] or path.stat().st_size != expected_bytes:
            raise ValueError(f"Unexpected OFF input header or length in {path}")
        return np.memmap(path, "<f8", "r", offset=16, shape=(3, *self.raw_shape), order="F")

    def write_metadata(self, output, patch, shape, q, bounds):
        values = (1, *shape, q, *bounds)
        (output / f"{patch}-geometry.txt").write_text(" ".join(map(str, values)) + "\n")
