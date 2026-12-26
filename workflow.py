"""Join spindle proposals to cell labels, retaining unmatched labels and QC data."""
from math import ceil, hypot

import numpy as np
from scipy import ndimage as ndi

from geometry import calculate
from wall import local_wall


def validate(rows):
    """Prevent silent double use of confirmed endpoints or dangling aliases."""
    by_id = {r["cell_id"]: r for r in rows}
    if len(by_id) != len(rows):
        raise ValueError("Duplicate cell_id")
    used = {}
    for r in rows:
        cid, target = r["cell_id"], r["duplicate_of"]
        if target and (target not in by_id or by_id[target]["duplicate_of"]
                       or by_id[target]["status"] == "excluded"):
            raise ValueError(f"{cid}: duplicate_of must reference a retained representative.")
        if r["status"] != "confirmed":
            continue
        for prefix in ("pole", "dna"):
            for i in (1, 2):
                point = tuple(r[f"{prefix}{i}_{k}"] for k in "xyz")
                if point[0] is None:
                    continue
                key = (prefix, point)
                if key in used:
                    raise ValueError(f"{cid} and {used[key]} share a confirmed {prefix} point {point}.")
                used[key] = cid
    return rows


def match(cells, spindles, vox, max_um=5., max_dz=3):
    """Match nearby locators once in increasing XY distance plus Z penalty."""
    _, sy, sx = vox
    candidates = []
    for i, cell in enumerate(cells):
        if cell["status"] == "excluded" or cell["duplicate_of"]:
            continue
        for j, s in enumerate(spindles):
            d = hypot((cell["x_px"] - s["x_px"]) * sx, (cell["y_px"] - s["y_px"]) * sy)
            dz = abs(cell["z_best"] - s["z"])
            if d < max_um and dz <= max_dz:
                candidates.append((d + .3 * dz, i, j))
    taken, assignment = set(), {}
    for cost, i, j in sorted(candidates):
        if i in assignment or j in taken:
            continue
        assignment[i] = j
        taken.add(j)
        spindles[j]["cell_id"] = cells[i]["cell_id"]
        spindles[j]["match_cost"] = cost
    return assignment


def _dna_centers(vol, s):
    """Two intensity centroids on opposite sides of the spindle midpoint.

    Only propose them when the DNA profile has a central valley. Keep each
    centroid's strongest slice, rather than assigning a projection a fake Z.
    """
    vox = np.asarray(vol["voxel"])
    a, b = (np.array([s[f"p{i}_z"]-1, s[f"p{i}_y"], s[f"p{i}_x"]]) for i in (1, 2))
    axis = (b-a) * vox
    length = np.linalg.norm(axis)
    mid = (a+b)/2
    half = np.ceil((length/2 + 3) / vox).astype(int)
    lo = np.maximum(0, mid.astype(int) - half)
    hi = np.minimum(vol["shape"], mid.astype(int) + half + 2)
    image = vol["DNA"][tuple(slice(l, h) for l, h in zip(lo, hi))]
    sm = ndi.gaussian_filter(image, (0, .35/vox[1], .35/vox[2]))
    pos = (np.indices(sm.shape).reshape(3, -1).T + lo - mid) * vox
    along = pos @ (axis / length)
    perp = np.linalg.norm(pos - np.outer(along, axis/length), axis=1)
    threshold = np.percentile(sm, 85)
    points = []
    for sign in (-1, 1):
        part = ((sign * along > .08 * length) & (sign * along < .6 * length)
                & (perp < 2.2)).reshape(sm.shape)
        weights = np.maximum(sm - threshold, 0) * part
        z = int(weights.sum(axis=(1, 2)).argmax())
        if np.count_nonzero(weights[z]) < 8:
            return {}
        y, x = ndi.center_of_mass(weights[z])
        points.append((x + lo[2], y + lo[1], z + lo[0] + 1))
    dx, dy = (points[1][i] - points[0][i] for i in (0, 1))
    if hypot(dx * vox[2], dy * vox[1]) < 1.5:
        return {}
    return {f"dna{i}_{k}": v for i, pt in enumerate(points, 1) for k, v in zip("xyz", pt)}


def _locator(row):
    # Import positions only. Previous stages, angles and notes may refer to
    # a different measurement and must not be interpreted as a new review.
    fields = "cell_id x_px y_px z_first z_best z_last duplicate_of".split()
    result = {k: row.get(k) for k in fields}
    result["status"] = "excluded" if str(row.get("status")).lower() == "excluded" else "review"
    return result


def propose(vol, wall, sp, locators, sample, center=None):
    vox, shape = vol["voxel"], vol["shape"]
    if center is None and wall is not None:
        center = (wall["center"][1]/vox[2], wall["center"][0]/vox[1])
    proposals = sp.to_dict("records")
    for s in proposals:
        s["cell_id"], s["match_cost"] = "", None
        z = ceil(s["z"])
        _, dist, normal = local_wall(wall, s["x_px"], s["y_px"], z, vox)
        s["dist_to_wall_um"], s["angle_3d_deg"] = dist, None
        if normal is not None:
            axis = np.array([s[f"p2_{c}"] - s[f"p1_{c}"] for c in "zyx"]) * vox
            cosine = abs(axis @ normal) / np.linalg.norm(axis)
            s["angle_3d_deg"] = float(np.degrees(np.arcsin(np.clip(cosine, 0, 1))))
    if locators is None:
        cells, assignment = [], {}
        for i, s in enumerate(proposals):
            cid = s["cell_id"] = f"{sample}-A{i+1:03d}"
            cells.append(dict(cell_id=cid, x_px=s["x_px"], y_px=s["y_px"],
                              z_first=min(s["p1_z"], s["p2_z"]), z_best=ceil(s["z"]),
                              z_last=max(s["p1_z"], s["p2_z"]), status="review"))
            assignment[i] = i
    else:
        cells = [_locator(calculate(_locator(r), vox, shape)) for r in locators]
        assignment = match(cells, proposals, vox)
    rows = []
    for i, cell in enumerate(cells):
        row = dict(cell, reader="automatic", mitotic_stage="uncertain")
        if center is not None:
            row.update(radial_center_x_px=center[0], radial_center_y_px=center[1])
        if cell["status"] == "excluded" or cell.get("duplicate_of"):
            rows.append(calculate(row, vox, shape))
            continue
        notes = []
        if i in assignment:
            s = proposals[assignment[i]]
            notes.append(f"pair {s['spindle']} / {s['stage_hint']}")
            if s["flags"]:
                notes.append(s["flags"])
            row.update(locator_x_px=cell["x_px"], locator_y_px=cell["y_px"],
                       locator_z_best=cell["z_best"], x_px=s["x_px"], y_px=s["y_px"],
                       z_first=min(cell["z_first"], s["p1_z"], s["p2_z"]),
                       z_last=max(cell["z_last"], s["p1_z"], s["p2_z"]), z_best=ceil(s["z"]))
            if "end_on" not in s["flags"]:
                row.update({f"pole{n}_{k}": s[f"p{n}_{k}"] for n in (1, 2) for k in "xyz"})
            if s["stage_hint"] == "two DNA masses?":
                centers = _dna_centers(vol, s)
                if centers:
                    row.update(centers, angle_source="DNA", radial_axis_source="DNA")
                    row["z_first"] = min(row["z_first"], centers["dna1_z"], centers["dna2_z"])
                    row["z_last"] = max(row["z_last"], centers["dna1_z"], centers["dna2_z"])
                else:
                    notes.append("check DNA centers")
        else:
            notes.append("unmatched locator")
        tangent, dist, _ = local_wall(wall, row["x_px"], row["y_px"], row["z_best"], vox)
        coords = [(tangent[f"tangent_x{j}"], tangent[f"tangent_y{j}"]) for j in (1, 2)] if tangent else []
        if tangent and abs(dist) <= 30 and all(0 <= x < shape[2] and 0 <= y < shape[1] for x, y in coords):
            row.update(tangent)
        else:
            notes.append("check local tangent")
        row["measure_note"] = " | ".join(notes)
        rows.append(calculate(row, vox, shape))
    for key in ("cell_id", "match_cost", "dist_to_wall_um", "angle_3d_deg"):
        sp[key] = [s[key] for s in proposals]
    return validate(rows)


def reviewed(vol, points, center=None):
    rows = []
    for point in points:
        row = dict(point)
        if center is not None:
            row.update(radial_center_x_px=center[0], radial_center_y_px=center[1])
        rows.append(calculate(row, vol["voxel"], vol["shape"]))
    return validate(rows)
