"""TPX2 peak detection and one-to-one pairing, adapted from spindle_connect.

Volumes, internal indices and physical coordinates use Z,Y,X order. Only the
output tables from detect() convert slice numbers to the one-based Fiji Z.
The 3D connectivity test allows curved paths through a hollow spindle.
"""
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from scipy.spatial import cKDTree


@dataclass
class Params:
    smooth_um: float = 0.30
    peak_sep_um: float = 0.9
    peak_snr: float = 5.0
    peak_rel: float = 0.25
    d_min_um: float = 2.0
    d_max_um: float = 14.0
    c_min: float = 0.15
    c_merge: float = 0.80
    dna_floor: float = 0.30
    detour: float = 1.5
    ambiguous_ratio: float = 0.80
    ambiguous_deg: float = 20.0
    max_wall_um: float = 30.0
    loc_err_xy_um: float = 0.30


_UM = ["z_um", "y_um", "x_um"]
_IDX = ["z", "y", "x"]
_PAIR = ["i", "j", "dist_um", "C", "dna_mid", "pole_ratio", "score"]
_SPINDLE = [
    "i", "j", "x_px", "y_px", "z", "p1_x", "p1_y", "p1_z", "p2_x", "p2_y",
    "p2_z", "pole_dist_um", "connectivity", "pole_ratio", "alt_axis_deg",
    "angle_err_deg", "dna_mid", "stage_hint", "flags", "use",
]


def _peak_roi(shape, vox, wall, margin):
    """Bound the original radial search mask to save work on large fields."""
    if wall is None or not len(wall["points"]):
        return (slice(None), slice(None)), None
    center = np.asarray(wall["center"], float)
    radius = np.linalg.norm(np.asarray(wall["points"])[:, 1:] - center, axis=1).max() + margin
    low = np.maximum(0, np.floor((center - radius) / vox[1:]).astype(int))
    high = np.minimum(shape[1:], np.ceil((center + radius) / vox[1:]).astype(int) + 1)
    ys, xs = [slice(a, b) for a, b in zip(low, high)]
    y, x = np.ogrid[ys, xs]
    mask = np.hypot(y * vox[1] - center[0], x * vox[2] - center[1]) < radius
    return (ys, xs), mask


def find_peaks(tpx2, vox, p, wall=None, saturation=None, seeds=None):
    """Filter XY-smoothed 3D peaks by local MAD and relative signal strength."""
    _, vy, vx = vox
    sm = ndi.gaussian_filter(tpx2, (0, p.smooth_um / vy, p.smooth_um / vx), output=np.float32)
    half = [max(1, round(p.peak_sep_um / (2 * v))) for v in (vy, vx)]
    size = tuple(2 * h + 1 for h in half)
    threshold = np.percentile(sm, 90) if seeds is None else None
    (ys, xs), mask = _peak_roi(sm.shape, vox, wall, p.max_wall_um)
    if seeds is not None:
        # Picked pole coordinates are zero-based ZYX here. Keep even faint
        # seeds for audit. Edges still have to pass the connectivity gates.
        seeds = np.asarray(seeds)
        if (seeds.ndim != 2 or seeds.shape[1] != 3 or not len(seeds)
                or not np.isfinite(seeds).all() or np.any(seeds != np.floor(seeds))
                or np.any(seeds < 0) or np.any(seeds >= sm.shape)):
            raise ValueError("Check picked pole coordinates. Expected integer pixels inside the stack.")
        if len(np.unique(seeds, axis=0)) != len(seeds):
            raise ValueError("Repeated pole in --poles table.")
        seeds = seeds.astype(int)
    hy, hx = [int(8 / v) for v in (vy, vx)]
    rows = []
    def maxima(z, image):
        if seeds is not None:
            return seeds[seeds[:, 0] == z, 1:]
        # Keep only a slice of local maxima in memory. Include the filter halo
        # so that cropping around the lumen does not create edge maxima.
        ry, rx = [
            slice(max(0, (s.start or 0) - h), (s.stop or n) + h)
            for s, h, n in zip((ys, xs), half, sm.shape[1:])
        ]
        sy, sx = (ys.start or 0) - ry.start, (xs.start or 0) - rx.start
        section = image[ys, xs]
        if not section.size or section.max() <= threshold:
            return []
        top = sm[max(0, z - 1):z + 2, ry, rx].max(axis=0)
        local = ndi.maximum_filter(top, size=size)
        keep = (section > threshold) & (section == local[sy:sy + section.shape[0], sx:sx + section.shape[1]])
        if mask is not None:
            keep &= mask
        # A flat maximum (e.g. clipping) contributes only one seed per slice.
        labels, count = ndi.label(keep, structure=np.ones((3, 3), bool))
        if not count:
            return []
        coords = np.argwhere(keep)
        if count < len(coords):
            coords = coords[np.unique(labels[keep], return_index=True)[1]]
        return coords + np.array([ys.start or 0, xs.start or 0])

    for z, image in enumerate(sm):
        for y, x in maxima(z, image):
            box = image[max(0, y - hy):y + hy + 1, max(0, x - hx):x + hx + 1]
            bg = float(np.median(box))
            noise = 1.4826 * float(np.median(np.abs(box - bg))) + 1e-6
            peak = float(image[y, x])
            clipped = saturation is not None and tpx2[z, y, x] >= saturation
            rows.append((z * vox[0], y * vy, x * vx, z, y, x, peak, bg, (peak - bg) / noise, clipped))
    pk = pd.DataFrame(rows, columns=_UM + _IDX + ["peak", "bg", "snr", "saturated"])
    pk["signal"] = pk.peak - pk.bg
    if seeds is not None and (pk.signal <= 0).any():
        bad = pk.loc[pk.signal <= 0, ["x", "y", "z"]].iloc[0]
        raise ValueError(f"Picked TPX2 pole ({bad.x}, {bad.y}, Z{bad.z+1}) is at or below background.")
    if seeds is None and len(pk):
        floor = p.peak_rel * pk.signal.nlargest(10).median()
        pk = pk[(pk.snr > p.peak_snr) & (pk.signal > floor)]
    return pk.reset_index(drop=True), sm


def connectivity(sm, a, b, vox, bg, detour=1.5, n_iter=8):
    """Find the highest threshold joining two ZYX indices by a 26-neighbor path.

    Return the saddle signal divided by the weaker peak signal, both above
    background. Constrain the search to an ellipsoid with the peaks as foci.
    """
    a, b, v = np.asarray(a, int), np.asarray(b, int), np.asarray(vox, float)
    weak = min(sm[tuple(a)], sm[tuple(b)])
    if weak <= bg:
        return 0.0
    d = np.linalg.norm((a - b) * v)
    pad = np.ceil(max(d * detour / 2, 0.8) / v).astype(int)
    low = np.maximum(np.minimum(a, b) - pad, 0)
    high = np.minimum(np.maximum(a, b) + pad + 1, sm.shape)
    crop = sm[tuple(slice(l, h) for l, h in zip(low, high))]
    ia, ib = tuple(a - low), tuple(b - low)
    # Broadcast 1D coordinate vectors instead of making a dense 3D mesh.
    grid = np.ogrid[tuple(slice(l, h) for l, h in zip(low, high))]

    def distance(index):
        return np.sqrt(sum(((g - k) * step) ** 2 for g, k, step in zip(grid, index, v)))

    inside = distance(a) + distance(b) <= d * detour + 0.4
    neighborhood = np.ones((3, 3, 3), bool)

    def joined(level):
        mask = inside & (crop >= bg + level * (weak - bg))
        labels, _ = ndi.label(mask, structure=neighborhood)
        return labels[ia] != 0 and labels[ia] == labels[ib]

    lo, hi = 0.03, 1.0
    if not joined(lo):
        return 0.0
    for _ in range(n_iter):
        mid = (lo + hi) / 2
        if joined(mid):
            lo = mid
        else:
            hi = mid
    return lo


def merge_peaks(pk, sm, vox, p, near_um=3.0):
    """Keep the stronger peak when nearby maxima share a high saddle."""
    pk = pk.sort_values("signal", ascending=False, kind="stable").reset_index(drop=True)
    if len(pk) < 2:
        return pk
    u, idx = pk[_UM].to_numpy(float), pk[_IDX].to_numpy(int)
    tree = cKDTree(u)
    keep = np.zeros(len(pk), bool)
    for i, pos in enumerate(u):
        neighbors = tree.query_ball_point(pos, near_um)
        keep[i] = not any(
            keep[k] and np.linalg.norm(pos - u[k]) < near_um
            and connectivity(sm, idx[i], idx[k], vox, max(pk.bg[i], pk.bg[k]), p.detour) >= p.c_merge
            for k in neighbors
        )
    return pk.loc[keep].reset_index(drop=True)


def dna_line(sd, a, b, vox, smooth_um=0.0):
    """49 interpolated DNA samples, normalized by the midpoint slice's local P10/P95.

    Endpoints are physical ZYX positions. Smoothing is XY-only, with enough
    halo for the Gaussian kernel. No extra full-size DNA volume is needed.
    """
    v = np.asarray(vox)
    a, b = np.asarray(a), np.asarray(b)
    coords = np.linspace(a, b, 49) / v
    center = np.rint((a + b) / (2 * v)).astype(int)
    half = np.maximum(1, (12 / v[1:]).astype(int))
    lower, upper = np.maximum(0, center[1:] - half), center[1:] + half
    sigma = np.r_[0, smooth_um / v[1:]]
    pad = np.ceil(4 * sigma).astype(int)
    low = np.maximum(0, np.minimum(np.floor(coords.min(0)).astype(int), np.r_[center[0], lower]) - pad)
    high = np.maximum(np.ceil(coords.max(0)).astype(int) + 1, np.r_[center[0] + 1, upper]) + pad
    crop = sd[tuple(slice(l, h) for l, h in zip(low, high))]
    if smooth_um > 0:
        crop = ndi.gaussian_filter(crop, sigma, output=np.float32)
    profile = ndi.map_coordinates(crop, (coords - low).T, order=1, mode="nearest")
    y, x = lower - low[1:]
    y_end, x_end = upper - low[1:]
    q10, q95 = np.percentile(crop[center[0] - low[0], y:y_end, x:x_end], [10, 95])
    return (profile - q10) / max(q95 - q10, 1e-6)


def _via_other(edge, neighbors, signals, p):
    """Reject support that could be explained by a path through a third pole."""
    left, right = neighbors[edge.i], neighbors[edge.j]
    for k in left.keys() & right.keys():
        a, b = left[k], right[k]
        if (signals[k] >= min(signals[edge.i], signals[edge.j])
                and a.dist_um + b.dist_um <= 1.5 * edge.dist_um
                and p.d_min_um <= min(a.dist_um, b.dist_um)
                and max(a.dist_um, b.dist_um) < edge.dist_um
                and min(a.C, b.C) >= 0.6 * edge.C
                and edge.C - 0.02 <= max(a.C, b.C) < p.c_merge):
            return True
    return False


def pair_poles(pk, sm, vox, p, dna=None):
    """Compute candidate links, then assign each peak at most once."""
    u, idx = pk[_UM].to_numpy(float), pk[_IDX].to_numpy(int)
    signals, bg = pk.signal.to_numpy(float), pk.bg.to_numpy(float)
    rows = []
    for i, j in sorted(cKDTree(u).query_pairs(p.d_max_um)):
        d = np.linalg.norm(u[i] - u[j])
        c = connectivity(sm, idx[i], idx[j], vox, max(bg[i], bg[j]), p.detour)
        s1, s2 = sorted((signals[i], signals[j]))
        mid = np.nan
        if dna is not None and c >= p.c_min:
            mid = float(dna_line(dna, u[i], u[j], vox, 0.6)[16:33].mean())
        weight = 1.0 if np.isnan(mid) else max(p.dna_floor, min(1.0, mid))
        score = np.sqrt(s1 * s2) * min(d, 4) / 4 * weight
        rows.append((i, j, d, c, mid, s1 / s2, score))
    pairs = pd.DataFrame(rows, columns=_PAIR)
    neighbors = [dict() for _ in range(len(pk))]
    for r in pairs.itertuples():
        neighbors[r.i][r.j] = neighbors[r.j][r.i] = r
    pairs["via_other"] = np.array([_via_other(r, neighbors, signals, p) for r in pairs.itertuples()], bool)
    pairs["selected"] = False
    ok = pairs[(pairs.dist_um >= p.d_min_um) & (pairs.C >= p.c_min)
               & (pairs.C < p.c_merge) & ~pairs.via_other]
    options = list(ok.sort_values("score", ascending=False, kind="stable").itertuples())
    used, chosen = set(), []
    for r in options:
        i, j = r.i, r.j
        if i in used or j in used:
            continue
        axis = (u[i] - u[j]) / r.dist_um
        alt = 0.0
        for other in options:
            if other.score < p.ambiguous_ratio * r.score:
                break
            endpoints = {other.i, other.j}
            if other.Index == r.Index or endpoints & used or not endpoints & {i, j}:
                continue
            cos = abs(np.dot(axis, u[other.i] - u[other.j])) / other.dist_um
            alt = max(alt, float(np.degrees(np.arccos(np.clip(cos, 0, 1)))))
        pairs.at[r.Index, "selected"] = True
        chosen.append(dict(i=i, j=j, dist_um=r.dist_um, C=r.C, pole_ratio=r.pole_ratio,
                           dna_mid=r.dna_mid, alt_axis_deg=alt))
        used.update((i, j))
        # Suppress internal peaks of the selected spindle only when linked.
        for k in (neighbors[i].keys() | neighbors[j].keys()) - used:
            if not any(k in neighbors[m] and neighbors[m][k].C >= p.c_min for m in (i, j)):
                continue
            if np.linalg.norm(u[k] - u[i]) + np.linalg.norm(u[k] - u[j]) <= 1.35 * r.dist_um + 0.5:
                used.add(k)
    return pairs, chosen


def detect(tpx2, dna, vox, params, wall=None, saturation=None, seeds=None):
    """Return peaks, candidate pairs, and provisional spindles with QC flags.

    Pole IDs i and j are zero-based. Z is one-based, X and Y zero-based.
    Supply the instrument's saturation threshold when known. The brightest
    voxel in an image need not be saturated. No manual stages are inferred.
    """
    p = params
    vox = np.asarray(vox, float)
    if vox.shape != (3,) or not np.isfinite(vox).all() or np.any(vox <= 0):
        raise ValueError("Expected positive finite voxel sizes in ZYX order")
    if tpx2.ndim != 3 or not tpx2.size or (dna is not None and dna.shape != tpx2.shape):
        raise ValueError("Expected nonempty ZYX volumes of the same shape")
    if not (0 < p.d_min_um <= p.d_max_um and 0 < p.c_min < p.c_merge <= 1 and p.detour >= 1):
        raise ValueError("Invalid pair distance, connectivity or detour thresholds")
    pk, sm = find_peaks(tpx2, vox, p, wall, saturation, seeds)
    pk = merge_peaks(pk, sm, vox, p)
    pairs, chosen = pair_poles(pk, sm, vox, p, dna)
    del sm
    pk.insert(0, "pole_id", np.arange(len(pk)))
    pk["z"] += 1
    pk["paired"] = pk.pole_id.isin({k for r in chosen for k in (r["i"], r["j"])})
    u, idx = pk[_UM].to_numpy(float), pk[_IDX].to_numpy(int)
    nz = tpx2.shape[0]
    rows = []
    for c in chosen:
        i, j = c["i"], c["j"]
        a, b = u[i], u[j]
        z, y, x = (idx[i] + idx[j]) / 2
        tilt = min(1.0, abs(a[0] - b[0]) / c["dist_um"])
        ez = vox[0] / 2 if nz > 1 else 0.0
        error = np.hypot(np.sqrt(2) * p.loc_err_xy_um, ez * np.sqrt(1 - tilt ** 2))
        flags = []
        if c["C"] < p.c_min + 0.03:
            flags.append("weak_link")
        if c["alt_axis_deg"] > p.ambiguous_deg:
            flags.append("ambiguous_poles")
        if c["pole_ratio"] < 0.25:
            flags.append("unequal_poles")
        if tilt > 0.77:
            flags.append("end_on")
        if nz > 1 and ({idx[i, 0], idx[j, 0]} & {1, nz}):
            flags.append("z_edge")
        if pk.saturated[i] or pk.saturated[j]:
            flags.append("saturated")
        hint = "unclear"
        if dna is not None:
            q = dna_line(dna, a, b, vox, 0.4)
            side = min(q[:20].max(), q[29:].max())
            if q[20:29].mean() < 0.6 * side and side > 0.5:
                hint = "two DNA masses?"
            elif c["dna_mid"] >= 0.5:
                hint = "one DNA mass"
            if c["dna_mid"] < 0.5:
                flags.append("little_dna_between")
        rows.append((i, j, x, y, z, *idx[i, ::-1], *idx[j, ::-1], c["dist_um"], c["C"],
                     c["pole_ratio"], c["alt_axis_deg"], np.degrees(np.arctan2(error, c["dist_um"])),
                     c["dna_mid"], hint, ";".join(flags), not (set(flags) - {"saturated"})))
    sp = pd.DataFrame(rows, columns=_SPINDLE).sort_values(["z", "y_px"]).reset_index(drop=True)
    sp.insert(0, "spindle", np.arange(1, len(sp) + 1))
    return pk, pairs, sp
