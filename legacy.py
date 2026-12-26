"""Legacy pixel-window checks for review, independent of 3D spindle pairing.

The original pixel thresholds assume similar sampling. Projections preserve
only XY. Neither projection endpoints nor their radial angles identify cells
or establish the Z coordinates needed for manual review.
"""
from itertools import combinations
from math import atan2, degrees, hypot

import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from scipy.spatial import cKDTree


_CAND = "cand z_first z_last z_best x_px y_px n_layers n_det max_intensity".split()
_MEASURES = "x1 y1 x2 y2 dist_px dist_um axis_deg radial_angle_deg".split()
_ALT = (
    "cell_id x_px y_px z_best projection_z_first projection_z_last".split()
    + [f"{source}_{key}" for source in ("tpx2", "dna", "tight") for key in _MEASURES]
    + ["tight_peak_ratio"]
)


def _largest(mask):
    labels, n = ndi.label(mask)
    if not n:
        return None
    return labels == np.bincount(labels.ravel())[1:].argmax() + 1


def _components(image, mask):
    labels, _ = ndi.label(mask, structure=np.ones((3, 3), bool))
    for idx, sl in enumerate(ndi.find_objects(labels), 1):
        y, x = np.nonzero(labels[sl] == idx)
        yield y + sl[0].start, x + sl[1].start, image[sl][y, x]


def _clusters(detections):
    """Link detections less than 45 px apart and at most three slices apart."""
    detections.sort()
    parent = list(range(len(detections)))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    xy = np.array([d[1:3] for d in detections])
    tree = cKDTree(xy)
    for i, pos in enumerate(xy):
        for j in tree.query_ball_point(pos, 45):
            if j > i and detections[j][0] - detections[i][0] <= 3 and np.linalg.norm(pos - xy[j]) < 45:
                parent[root(i)] = root(j)
    grouped = {}
    for i, d in enumerate(detections):
        grouped.setdefault(root(i), []).append(d)
    return grouped.values()


def candidates(vol):
    """Reproduce pass 1 on all valid slices, keeping the candidate CSV schema."""
    dna = vol["DNA"].max(axis=0)
    mask = _largest(ndi.binary_closing(dna > 1.5 * np.median(dna), structure=np.ones((15, 15), bool)))
    if mask is None:
        return pd.DataFrame(columns=_CAND)
    mask = ndi.binary_dilation(ndi.binary_fill_holes(mask), iterations=20)
    ys, xs = ndi.find_objects(mask.view(np.uint8), max_label=1)[0]
    mask = mask[ys, xs]
    detections = []
    for z, image in enumerate(vol["TPX2"][:, ys, xs], 1):
        threshold = np.percentile(image[mask], 99.5)
        for y, x, w in _components(image, mask & (image > threshold)):
            if 15 <= len(w) <= 3000:
                detections.append((z, y.mean() + ys.start, x.mean() + xs.start, len(w), float(w.mean())))
    if not detections:
        return pd.DataFrame(columns=_CAND)
    records = []
    for group in _clusters(detections):
        z, y, x, area, signal = map(np.asarray, zip(*group))
        best = signal.argmax()
        weights = area * signal
        if weights.sum() <= 0:
            continue
        records.append((z.min(), z.max(), z[best], round(np.average(x, weights=weights), 1),
                        round(np.average(y, weights=weights), 1), len(set(z)), len(group),
                        round(signal[best], 0)))
    df = pd.DataFrame(records, columns=_CAND[1:]).sort_values(["z_first", "y_px", "x_px"])
    df.insert(0, "cand", np.arange(1, len(df) + 1))
    return df.reset_index(drop=True)


def _spots(image, percentile):
    """Return (integrated intensity, y, x) in descending intensity order."""
    spots = []
    for y, x, w in _components(image, image > np.percentile(image, percentile)):
        if len(w) >= 8 and w.sum() > 0:
            spots.append((float(w.sum()), np.average(y, weights=w), np.average(x, weights=w)))
    return sorted(spots, key=lambda p: -p[0])


def _tight_peaks(image):
    mask = (image == ndi.maximum_filter(image, size=9)) & (image > np.percentile(image, 88))
    return sorted(((float(image[y, x]), y, x) for y, x in np.argwhere(mask)), reverse=True)[:8]


def _best_pair(points, lower, upper):
    valid = ((a, b) for a, b in combinations(points, 2)
             if lower <= hypot(a[1] - b[1], a[2] - b[2]) <= upper)
    return max(valid, key=lambda pair: pair[0][0] + pair[1][0], default=None)


def alternatives(vol, rows):
    """Compare pass 2's 120 px blob windows and 70 px TPX2 peak windows.

    Angles use calibrated Fiji XY directions. The radial reference is
    perpendicular to the line from the Actin projection center to the locator.
    """
    if not rows:
        return pd.DataFrame(columns=_ALT)
    _, sy, sx = vol["voxel"]
    nz, ny, nx = vol["TPX2"].shape
    actin = vol["Actin"].max(axis=0)
    ring = _largest(actin > np.percentile(actin, 99))
    center = ndi.center_of_mass(ring) if ring is not None else None
    records = []
    for row in rows:
        x, y, z = [int(float(row[key])) for key in ("x_px", "y_px", "z_best")]
        if not (0 <= x < nx and 0 <= y < ny and 1 <= z <= nz):
            raise ValueError(f"{row['cell_id']}: locator outside image")
        first, last = max(1, z - 1), min(nz, z + 1)
        out = dict(cell_id=row["cell_id"], x_px=x, y_px=y, z_best=z,
                   projection_z_first=first, projection_z_last=last)
        for name, channel, half in (("tpx2", "TPX2", 60), ("dna", "DNA", 60), ("tight", "TPX2", 35)):
            x0, y0 = max(0, x - half), max(0, y - half)
            image = vol[channel][first - 1:last, y0:y + half, x0:x + half].max(axis=0)
            if name == "tight":
                pair = _best_pair(_tight_peaks(image), 8, 40)
            elif name == "dna":
                pair = _best_pair(_spots(image, 85), 12, 70)
            else:
                pair = _best_pair(_spots(image, 80), 10, 70)
            if pair is None:
                continue
            (w1, y1, x1), (w2, y2, x2) = pair
            dx, dy = x2 - x1, y2 - y1
            axis = degrees(atan2(-dy * sy, dx * sx))
            angle = None
            if center is not None and (y, x) != center:
                tangent = degrees(atan2(-(y - center[0]) * sy, (x - center[1]) * sx)) + 90
                angle = abs((axis - tangent + 90) % 180 - 90)
            values = (x0 + x1, y0 + y1, x0 + x2, y0 + y2, hypot(dx, dy), hypot(dx * sx, dy * sy),
                      axis, angle)
            out.update({f"{name}_{key}": value for key, value in zip(_MEASURES, values)})
            if name == "tight" and w1 > 0:
                out["tight_peak_ratio"] = w2 / w1
        records.append(out)
    return pd.DataFrame(records, columns=_ALT)
