"""Independent finite-volume divergence and active face comparison from DAT snapshots."""

import numpy as np


def read_faces(util, path):
    with path.open("rb") as stream:
        header = util.get_header(stream)
        if not header["staggered"] or header["ndim"] != 3:
            raise ValueError(f"expected a 3D CT snapshot in {path}")
        levels, indices, offsets = util.get_tree_info(stream)
        shape = header["block_nx"]
        data = {}
        for level, index, offset in zip(levels, indices, offsets):
            stream.seek(offset - 6 * util.SIZE_INT)
            if np.any(np.fromfile(stream, dtype=np.int32, count=6)):
                raise ValueError(f"expected an active-cell snapshot in {path}")
            face_offset = offset + np.prod(shape) * header["nw"] * util.SIZE_DOUBLE
            ws = util.get_single_block_data(stream, face_offset, (*tuple(shape + 1), 3))
            # The transverse lower planes are not active normal faces.
            faces = (ws[:, 1:, 1:, 0], ws[1:, :, 1:, 1], ws[1:, 1:, :, 2])
            if not all(np.isfinite(face).all() for face in faces):
                raise ValueError(f"nonfinite staggered field in {path}")
            data[(int(level), *map(int, index))] = faces
    return header, data


def load(util, directory, restart=None):
    starts, finals = [], []
    for name in ("yin", "yang"):
        paths = sorted(directory.glob(f"sts_{name}[0-9][0-9][0-9][0-9].dat"))
        start = paths[0] if restart is None else restart.with_name(restart.name.replace("{patch}", name))
        starts.append(read_faces(util, start))
        finals.append(read_faces(util, paths[-1]))
    return starts, finals


def divergence(snapshot, axes):
    maximum = 0.0
    for header, blocks in snapshot:
        for key, faces in blocks.items():
            (r, theta, _), (dr, dtheta, dphi) = axes(header, key)
            radius = r[0] + (np.arange(len(r) + 1) - 0.5) * dr
            angle = theta[0] + (np.arange(len(theta) + 1) - 0.5) * dtheta
            dcos = np.cos(angle[:-1]) - np.cos(angle[1:])
            area_r = radius[:, None, None]**2 * dcos[None, :, None] * dphi
            area_theta = (r * dr)[:, None, None] * np.sin(angle)[None, :, None] * dphi
            area_phi = (r * dr)[:, None, None] * dtheta
            volume = np.diff(radius**3)[:, None, None] * dcos[None, :, None] * (dphi / 3)
            flux = sum(np.diff(field * area, axis=dim)
                       for dim, (field, area) in enumerate(zip(faces, (area_r, area_theta, area_phi))))
            maximum = max(maximum, float(np.max(np.abs(flux / volume))))
    return maximum


def difference(left, right):
    maxima = []
    for (_, a), (_, b) in zip(left, right):
        if a.keys() != b.keys():
            raise ValueError("different CT AMR leaf layouts")
        maxima.extend(np.max(np.abs(f - g)) for key in a for f, g in zip(a[key], b[key]))
    return float(max(maxima))
