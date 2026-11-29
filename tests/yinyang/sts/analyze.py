"""Read final native AMRVAC leaves and measure temperature and energy on both patches."""

import importlib.util
from pathlib import Path

import numpy as np


def reader(source):
    path = source / "tools/python/amrvac_pytools/datfiles/reading/datfile_utilities.py"
    spec = importlib.util.spec_from_file_location("datfile_utilities", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def read_patch(util, path, internal):
    with path.open("rb") as stream:
        header = util.get_header(stream)
        levels, indices, offsets = util.get_tree_info(stream)
        shape = tuple(header["block_nx"])
        cells = {}
        for level, index, offset in zip(levels, indices, offsets):
            state = util.get_single_block_data(stream, offset, (*shape, header["nw"]))
            rho, energy = state[..., 0], state[..., 4]
            if internal:
                eint = energy
            else:
                eint = energy - 0.5 * (np.sum(state[..., 1:4]**2, axis=-1) / rho
                                      + np.sum(state[..., 5:8]**2, axis=-1))
            if not np.isfinite(state).all() or np.min(rho) <= 0 or np.min(eint) <= 0:
                raise ValueError(f"invalid state at {path}, leaf {level}, {index}")
            temp = (header.get("gamma", 5 / 3) - 1) * eint / rho
            cells[(int(level), *map(int, index))] = (state, temp)
    return header, cells


def load(util, directory, native=False, internal=False, restart=None):
    tags = ("sts",) if native else ("sts_yin", "sts_yang")
    paths = [sorted(directory.glob(f"{tag}[0-9][0-9][0-9][0-9].dat")) for tag in tags]
    if not all(paths):
        raise ValueError(f"snapshots missing in {directory}")
    starts = [files[0] for files in paths]
    if restart is not None:
        starts = [restart] if native else [Path(str(restart).replace("{patch}", patch)) for patch in ("yin", "yang")]
    first = [read_patch(util, path, internal) for path in starts]
    final = [read_patch(util, files[-1], internal) for files in paths]
    for snapshot in (first, final):
        if len({(head["it"], head["time"]) for head, _ in snapshot}) != 1:
            raise ValueError(f"patch snapshot times disagree in {directory}")
    return first, final


def state_axes(head, key):
    level, *index = key
    block = head["block_nx"]
    step = (head["xmax"] - head["xmin"]) / (head["domain_nx"] * 2**(level - 1))
    first = head["xmin"] + (np.array(index) - 1) * block * step
    axes = [x + (np.arange(n) + 0.5) * dx for x, n, dx in zip(first, block, step)]
    return axes, step


def peer_angles(theta, phi):
    """Apply the Yin–Yang rotation to angular coordinates in either patch."""
    x = np.sin(theta) * np.cos(phi)
    y = np.sin(theta) * np.sin(phi)
    z = np.broadcast_to(np.cos(theta), x.shape)
    return np.arccos(np.clip(y, -1, 1)), np.arctan2(z, -x)


def cells_in_patch(head, theta, phi):
    mn, mx = head["xmin"], head["xmax"]
    return ((theta >= mn[1]) & (theta < mx[1]) & (phi >= mn[2]) & (phi < mx[2]))


def volume(head, key, overlap=False):
    (r, theta, phi), dx = state_axes(head, key)
    radial = ((r + dx[0] / 2)**3 - (r - dx[0] / 2)**3) / 3
    if not overlap:
        angular = (np.cos(theta - dx[1] / 2) - np.cos(theta + dx[1] / 2))[:, None] * dx[2]
        return np.broadcast_to(radial[:, None, None] * angular, tuple(head["block_nx"]))
    # Half-weight the common area. Subcell quadrature gives a mesh-aware budget,
    # with a small residual quadrature error across an actual regrid.
    subdivisions = 8
    angular = np.zeros((len(theta), len(phi)))
    for theta_offset in (np.arange(subdivisions) + 0.5) / subdivisions - 0.5:
        t = theta[:, None] + theta_offset * dx[1]
        area = np.cos(t - dx[1] / (2 * subdivisions)) - np.cos(t + dx[1] / (2 * subdivisions))
        for phi_offset in (np.arange(subdivisions) + 0.5) / subdivisions - 0.5:
            p = phi[None, :] + phi_offset * dx[2]
            is_overlap = cells_in_patch(head, *peer_angles(t, p))
            angular += area * dx[2] / subdivisions * np.where(is_overlap, 0.5, 1.0)
    return radial[:, None, None] * angular


def integral(snapshot, internal=False):
    totals = np.zeros(3)
    for head, cells in snapshot:
        for key, (state, _) in cells.items():
            weights = volume(head, key, overlap=len(snapshot) == 2)
            rho, energy = state[..., 0], state[..., 4]
            if internal:
                energy = energy + 0.5 * (np.sum(state[..., 1:4]**2, axis=-1) / rho
                                         + np.sum(state[..., 5:8]**2, axis=-1))
            totals += [weights.sum(), np.sum(weights * rho), np.sum(weights * energy)]
    return dict(zip(("volume", "mass", "energy"), map(float, totals)))


def seam_mask(head, key):
    axes, dx = state_axes(head, key)
    theta, phi = axes[1][:, None], axes[2][None, :]
    edge = ((theta - head["xmin"][1] <= 2 * dx[1])
            | (head["xmax"][1] - theta <= 2 * dx[1])
            | (phi - head["xmin"][2] <= 2 * dx[2])
            | (head["xmax"][2] - phi <= 2 * dx[2]))
    return np.broadcast_to(edge, tuple(head["block_nx"]))


def differences(left, right, field="temperature"):
    if len(left) != len(right):
        raise ValueError("snapshots have different patch counts")
    maximum = seam_max = sum_squared = sum_volume = 0.0
    for (head, a), (other, b) in zip(left, right):
        for name in ("xmin", "xmax", "domain_nx", "block_nx"):
            if not np.array_equal(head[name], other[name]):
                raise ValueError(f"incompatible meshes ({name})")
        if a.keys() != b.keys():
            raise ValueError("different AMR leaf layouts")
        for key in a:
            if field == "temperature":
                difference = a[key][1] - b[key][1]
            elif field == "state":
                difference = np.max(np.abs(a[key][0] - b[key][0]), axis=-1)
            else:
                raise ValueError(f"unknown comparison field {field}")
            weight = volume(head, key)
            maximum = max(maximum, np.max(np.abs(difference)))
            seam_max = max(seam_max, np.max(np.abs(difference[seam_mask(head, key)]), initial=0.0))
            sum_squared += np.sum(difference**2 * weight)
            sum_volume += weight.sum()
    return {"max": float(maximum), "rms": float(np.sqrt(sum_squared / sum_volume)),
            "seam_max": float(seam_max)}


def radial_profile(snapshot, nr):
    """Volume-weight native leaves onto shared radial bins."""
    weighted = np.zeros(nr)
    weights = np.zeros(nr)
    for head, cells in snapshot:
        dr = (head["xmax"][0] - head["xmin"][0]) / nr
        for key, (_, temperature) in cells.items():
            axes, step = state_axes(head, key)
            if step[0] > dr * (1 + 1e-10):
                raise ValueError("radial bins are finer than the mesh")
            bins = np.floor((axes[0] - head["xmin"][0]) / dr).astype(int)
            vol = volume(head, key, overlap=len(snapshot) == 2)
            np.add.at(weighted, bins, np.sum(vol * temperature, axis=(1, 2)))
            np.add.at(weights, bins, np.sum(vol, axis=(1, 2)))
    if np.any(weights == 0):
        raise ValueError("empty radial bin")
    return weighted / weights


def seam_coverage(snapshot):
    """Count seam-face samples joining different levels in each direction."""
    base = snapshot[0][0]["domain_nx"]
    level = max(key[0] for _, cells in snapshot for key in cells)
    cover = np.zeros((2, *(base * 2**(level - 1))), dtype=np.int8)
    for patch, (head, cells) in enumerate(snapshot):
        for key in cells:
            factor = 2**(level - key[0])
            block = head["block_nx"] * factor
            start = (np.array(key[1:]) - 1) * block
            cover[(patch, *[slice(a, a + b) for a, b in zip(start, block)])] = key[0]
    counts = np.zeros((2, 2), dtype=int)
    peer_dx = (head["xmax"] - head["xmin"]) / cover.shape[1:]
    if np.min(cover) == 0:
        raise ValueError("uncovered cells in the AMR leaf map")
    for patch, (head, cells) in enumerate(snapshot):
        for key in cells:
            axes, step = state_axes(head, key)
            mn, mx = head["xmin"], head["xmax"]
            for dim, side in ((1, -1), (1, 1), (2, -1), (2, 1)):
                boundary = mn[dim] if side < 0 else mx[dim]
                candidate = axes[dim][0 if side < 0 else -1] + side * step[dim] / 2
                if abs(candidate - boundary) > 1e-10:
                    continue
                receiver = list(axes)
                receiver[dim] = [boundary + side * step[dim] / 2]
                radius, theta, phi = np.meshgrid(*receiver, indexing="ij")
                theta, phi = peer_angles(theta, phi)
                valid = cells_in_patch(head, theta, phi)
                coords = np.column_stack((radius[valid], theta[valid], phi[valid]))
                index = np.floor((coords - mn) / peer_dx).astype(int)
                donor = cover[(1 - patch, *index.T)]
                counts[patch, 0] += np.count_nonzero(donor < key[0])
                counts[patch, 1] += np.count_nonzero(donor > key[0])
    return counts.tolist()


def uniform_temperature(snapshot):
    fields = []
    for head, leaves in snapshot:
        shape = head["domain_nx"]
        width = head["block_nx"]
        dense = np.full(shape, np.nan)
        for key, (_, temperature) in leaves.items():
            if key[0] != 1:
                raise ValueError("seam quadrature requires uniform snapshots")
            start = (np.array(key[1:]) - 1) * width
            sl = tuple(slice(x, x + n) for x, n in zip(start, width))
            dense[sl] = temperature
        if not np.isfinite(dense).all():
            raise ValueError("incomplete uniform grid")
        fields.append(dense)
    return fields


def interpolate(head, field, coords):
    step = (head["xmax"] - head["xmin"]) / head["domain_nx"]
    position = (coords - head["xmin"]) / step - 0.5
    lo = np.floor(position).astype(int)
    valid = np.all((lo >= 0) & (lo + 1 < head["domain_nx"]), axis=1)
    fraction = position[valid] - lo[valid]
    values = np.full(len(coords), np.nan)
    values[valid] = 0.0
    for corner in np.ndindex(2, 2, 2):
        indices = lo[valid] + corner
        weight = np.prod(np.where(corner, fraction, 1 - fraction), axis=1)
        values[valid] += weight * field[tuple(indices.T)]
    return values


def overlap_seam_jump(reference_mesh, snapshot):
    """Reconstruct both patches at fixed coarse-mesh physical seam probes."""
    fields = uniform_temperature(snapshot)
    head = reference_mesh[0][0]
    mn, mx = head["xmin"], head["xmax"]
    dx = (mx - mn) / head["domain_nx"]
    radius = mn[0] + (mx[0] - mn[0]) * np.linspace(0.15, 0.85, 7)
    jumps = []
    for dim, boundary in ((1, mn[1] + dx[1]), (1, mx[1] - dx[1]),
                          (2, mn[2] + dx[2]), (2, mx[2] - dx[2])):
        transverse = 3 - dim
        side = np.linspace(mn[transverse] + dx[transverse], mx[transverse] - dx[transverse], 96)
        theta, phi = ([boundary], side) if dim == 1 else (side, [boundary])
        r, t, p = np.meshgrid(radius, theta, phi, indexing="ij")
        t, p, r = t.ravel(), p.ravel(), r.ravel()
        other_t, other_p = peer_angles(t, p)
        # Use the coarse all-interior stencil mask for both resolutions.
        other = np.column_stack((r, other_t, other_p))
        lo = np.floor((other - mn) / dx - 0.5).astype(int)
        valid = np.all((lo >= 0) & (lo + 1 < head["domain_nx"]), axis=1)
        own = np.column_stack((r, t, p))[valid]
        other = other[valid]
        for patch in (0, 1):
            left = interpolate(snapshot[patch][0], fields[patch], own)
            right = interpolate(snapshot[1 - patch][0], fields[1 - patch], other)
            jumps.extend(left - right)
    difference = np.asarray(jumps)
    if not len(difference) or not np.isfinite(difference).all():
        raise ValueError("invalid common physical seam probes")
    return dict(samples=len(difference), max=float(np.max(np.abs(difference))),
                rms=float(np.sqrt(np.mean(difference**2))))
