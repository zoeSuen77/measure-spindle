"""Recompute the measurement table from reviewed points in full-resolution pixels."""

from math import atan2, degrees, hypot, isfinite


COLUMNS = """
cell_id x_px y_px z_first z_best z_last status mitotic_stage
pole_distance_px pole_distance_um angle_deg angle_source chromatin_dist_um
confidence measure_note tpx2_angle_deg dna_angle_deg angle_radial_method_deg
radial_axis_source tpx2_axis_deg dna_axis_deg tangent_angle_deg radial_tangent_deg
radial_center_x_px radial_center_y_px
pole1_x pole1_y pole1_z pole2_x pole2_y pole2_z
tangent_x1 tangent_y1 tangent_x2 tangent_y2 tangent_z
dna1_x dna1_y dna1_z dna2_x dna2_y dna2_z
pole_confidence angle_confidence chromatin_confidence duplicate_of
locator_x_px locator_y_px locator_z_best cross_z_channels reader panel_file roi_file
""".split()

_PAIRS = {
    "TPX2": "pole1_x pole1_y pole1_z pole2_x pole2_y pole2_z".split(),
    "DNA": "dna1_x dna1_y dna1_z dna2_x dna2_y dna2_z".split(),
    "tangent": "tangent_x1 tangent_y1 tangent_x2 tangent_y2 tangent_z".split(),
}
_MISSING = "unmeasurable"


def _clean(value):
    return (value.strip() or None) if isinstance(value, str) else value


def _acute(axis, tangent):
    if axis is None or tangent is None:
        return None
    return abs((axis - tangent + 90) % 180 - 90)


def calculate(row, vox, shape):
    """Return a new 53-column row, with blanks as None.

    vox (µm per voxel) and shape are Z,Y,X. XY indices start at zero and
    slices start at one. Independent endpoint slices are retained for QC.
    All distances and angles are projected into the calibrated XY plane.
    """
    out = {key: _clean(row.get(key)) for key in COLUMNS}
    cid = out["cell_id"]
    if cid is None:
        raise ValueError("Missing cell_id")
    nz, ny, nx = shape
    _, sy, sx = map(float, vox)
    if not all(isfinite(v) and v > 0 for v in (sx, sy)):
        raise ValueError(f"{cid}: invalid XY calibration")

    def coord(key, axis, default=None):
        value = out[key] if out[key] is not None else default
        try:
            number = float(value)
        except (TypeError, ValueError):
            raise ValueError(f"{cid}: expected a number for {key}, got {value!r}") from None
        size = {"x": nx, "y": ny, "z": nz}[axis]
        if axis == "z":
            if not number.is_integer() or not 1 <= number <= size:
                raise ValueError(f"{cid}: {key} must be a slice from 1 to {size}")
        elif not 0 <= number < size:
            raise ValueError(f"{cid}: {key} must be in [0, {size})")
        out[key] = int(number) if number.is_integer() else number
        return out[key]

    def present(keys):
        count = sum(out[k] is not None for k in keys)
        if count and count != len(keys):
            missing = ", ".join(k for k in keys if out[k] is None)
            raise ValueError(f"{cid}: incomplete coordinates, missing {missing}")
        return bool(count)

    x, y, z = coord("x_px", "x"), coord("y_px", "y"), coord("z_best", "z")
    first, last = coord("z_first", "z", z), coord("z_last", "z", z)
    if not first <= z <= last:
        raise ValueError(f"{cid}: expected z_first <= z_best <= z_last")
    coord("locator_x_px", "x", x)
    coord("locator_y_px", "y", y)
    coord("locator_z_best", "z", z)
    out["status"] = str(out["status"] or "review").lower()
    out["mitotic_stage"] = out["mitotic_stage"] or "uncertain"
    if out["status"] not in {"confirmed", "review", "excluded"}:
        raise ValueError(f"{cid}: unknown status {out['status']!r}")
    if out["duplicate_of"] == cid:
        raise ValueError(f"{cid}: a cell cannot duplicate itself")
    skip = out["status"] == "excluded" or out["duplicate_of"] is not None
    if out["duplicate_of"] is not None and out["status"] == "confirmed":
        out["status"] = "review"

    def direction(dx, dy):
        # Fiji's positive Y points up, while image rows increase downwards.
        return degrees(atan2(-dy * sy, dx * sx))

    radial = None
    if present(("radial_center_x_px", "radial_center_y_px")):
        dx = x - coord("radial_center_x_px", "x")
        dy = y - coord("radial_center_y_px", "y")
        if dx or dy:
            radial = direction(dx, dy) % 180 - 90
    out["radial_tangent_deg"] = radial

    directions = {}
    cross = []
    out["pole_distance_px"] = out["pole_distance_um"] = out["chromatin_dist_um"] = None
    for name, keys in _PAIRS.items():
        directions[name] = None
        if skip:
            for key in keys:
                out[key] = None
            continue
        if not present(keys):
            continue
        if name == "tangent":
            x1, y1, x2, y2, _ = [coord(k, a) for k, a in zip(keys, "xyxyz")]
        else:
            x1, y1, z1, x2, y2, z2 = [coord(k, a) for k, a in zip(keys, "xyzxyz")]
            if z1 != z2:
                cross.append(name)
        dx, dy = x2 - x1, y2 - y1
        if not (dx or dy):
            raise ValueError(f"{cid}: {name} endpoints coincide in XY")
        directions[name] = direction(dx, dy)
        if name == "TPX2":
            out["pole_distance_px"] = hypot(dx, dy)
            out["pole_distance_um"] = hypot(dx * sx, dy * sy)
        elif name == "DNA":
            out["chromatin_dist_um"] = hypot(dx * sx, dy * sy)

    out["cross_z_channels"] = ", ".join(cross) or None
    tangent = out["tangent_angle_deg"] = directions["tangent"]
    for name in ("TPX2", "DNA"):
        out[name.lower() + "_axis_deg"] = directions[name]
        out[name.lower() + "_angle_deg"] = _acute(directions[name], tangent)

    stage = str(out["mitotic_stage"]).lower()
    separated = any(term in stage for term in ("anaphase", "telophase", "后期", "末期"))
    auto = "DNA" if separated and directions["DNA"] is not None else "TPX2"
    for key, target, reference in (
        ("angle_source", "angle_deg", tangent),
        ("radial_axis_source", "angle_radial_method_deg", radial),
    ):
        source = str(out[key] or "auto").upper()
        if source == "AUTO":
            source = auto
        if source not in ("TPX2", "DNA", _MISSING.upper()):
            raise ValueError(f"{cid}: unknown {key} {out[key]!r}")
        out[target] = _acute(directions.get(source), reference)
        out[key] = source if out[target] is not None else _MISSING

    measured = False
    for key, target in (
        ("pole_confidence", "pole_distance_um"),
        ("angle_confidence", "angle_deg"),
        ("chromatin_confidence", "chromatin_dist_um"),
        ("confidence", None),
    ):
        available = measured if target is None else out[target] is not None
        measured |= available
        rating = str(out[key] or "low").lower() if available else _MISSING
        if rating not in ("high", "medium", "low", _MISSING):
            raise ValueError(f"{cid}: unknown {key} {rating!r}")
        out[key] = rating
    return out
