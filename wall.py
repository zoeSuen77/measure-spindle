"""Estimate a single Actin lumen and local directions in calibrated coordinates."""
import numpy as np
from scipy import ndimage as ndi


def _smooth(plane, sy, sx):
    return ndi.gaussian_filter(plane, (.3 / sy, .3 / sx))


def _path(signal):
    # Follow the ring twice and take the middle circuit to reduce the seam.
    nphi, nr = signal.shape
    radii = np.arange(nr)
    offsets = np.arange(-4, 5)[:, None]
    choices = radii + offsets
    penalties = np.where((choices < 0) | (choices >= nr), np.inf, .05 * abs(offsets))
    choices = choices.clip(0, nr - 1)
    back = np.zeros((2 * nphi, nr), int)
    cost = -signal[0]
    for i in range(1, 2 * nphi):
        candidates = cost[choices] + penalties
        j = candidates.argmin(axis=0)
        cost = candidates[j, radii] - signal[i % nphi]
        back[i] = choices[j, radii]
    path = np.zeros(2 * nphi, int)
    k = int(cost.argmin())
    for i in range(2 * nphi - 1, -1, -1):
        path[i] = k
        k = back[i, k]
    return np.roll(path[nphi // 2: nphi + nphi // 2], nphi // 2)


def trace_wall(actin, vox, center=None, radius=(5., 30.)):
    """Return supported wall samples. Center override uses zero-based X,Y pixels."""
    sz, sy, sx = vox
    nz, ny, nx = actin.shape
    if center is None:
        proj = _smooth(actin[0], sy, sx)
        for a in actin[1:]:
            np.maximum(proj, _smooth(a, sy, sx), out=proj)
        ring = proj > np.percentile(proj, 99)
        labels, n = ndi.label(ring)
        if not n:
            return None
        sizes = np.bincount(labels.ravel())[1:]
        if sizes.max() < 10:
            return None
        cy, cx = ndi.center_of_mass(ring, labels, 1 + int(sizes.argmax()))
    else:
        cx, cy = center
        if not (0 <= cx < nx and 0 <= cy < ny):
            raise ValueError("Lumen center outside the image.")
    if not (0 < radius[0] < radius[1] and radius[1] - radius[0] >= 1):
        raise ValueError("Expected positive --radii MIN MAX with at least 1 µm span.")
    r = np.arange(*radius, .25)
    phi = np.linspace(0, 2 * np.pi, 180, endpoint=False)
    yy = cy + np.outer(np.sin(phi), r) / sy
    xx = cx + np.outer(np.cos(phi), r) / sx
    ii = np.arange(len(phi))
    points = []
    for z, plane in enumerate(actin):
        pol = ndi.map_coordinates(_smooth(plane, sy, sx), [yy, xx], order=1, mode="constant")
        scale = np.percentile(pol, 98)
        if scale <= 0:
            continue
        path = _path(np.clip(pol / scale, 0, 1.5))
        # Reject empty rays and paths pinned to a search boundary.
        med = np.median(pol, axis=1)
        mad = np.median(abs(pol - med[:, None]), axis=1)
        valid = ((path > 0) & (path < len(r) - 1) &
                 (pol[ii, path] > med + np.maximum(2 * mad, .05 * scale)))
        if valid.sum() >= len(phi) // 4:
            points.append(np.c_[np.full(len(phi), z * sz), yy[ii, path] * sy,
                                xx[ii, path] * sx][valid])
    if not points:
        return None
    return {"points": np.vstack(points), "center": (cy * sy, cx * sx)}


def local_wall(wall, x, y, z, vox, patch_um=5.):
    """Use a same-slice tangent for XY and a separate multi-slice plane for 3D."""
    if wall is None:
        return {}, None, None
    sz, sy, sx = vox
    q = np.array([(z - 1) * sz, y * sy, x * sx])
    points = wall["points"]
    same = points[np.isclose(points[:, 0], q[0])]
    if not len(same):
        return {}, None, None
    near = same[np.linalg.norm(same - q, axis=1).argmin()]
    delta = np.linalg.norm(near - q)
    center = wall["center"]
    sign = 1 if np.linalg.norm(q[1:] - center) >= np.linalg.norm(near[1:] - center) else -1
    patch = points[np.linalg.norm(points - near, axis=1) <= patch_um]
    plane = None
    if len(patch) >= 6 and np.ptp(patch[:, 0]) > 0:
        _, s, v = np.linalg.svd(patch - patch.mean(0), full_matrices=False)
        if s[1] > 1e-6 and s[2] < .65 * s[1]:
            plane = v[-1]
    local = same[np.linalg.norm(same - near, axis=1) <= patch_um, 1:]
    if len(local) < 5:
        return {}, sign * delta, plane
    _, s, v = np.linalg.svd(local - local.mean(0), full_matrices=False)
    span = (local - near[1:]) @ v[0]
    if s[1] > .4 * s[0] or span.min() > -1 or span.max() < 1:
        return {}, sign * delta, plane
    a, b = (near[1:] + t * v[0] for t in (max(-3., span.min()), min(3., span.max())))
    tangent = dict(tangent_x1=a[1]/sx, tangent_y1=a[0]/sy, tangent_x2=b[1]/sx,
                   tangent_y2=b[0]/sy, tangent_z=z)
    return tangent, sign * delta, plane

