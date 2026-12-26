"""Per-cell Z slices, XY projection and corresponding ImageJ ROI archives."""

import math
import re
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont
from roifile import ImagejRoi, ROI_TYPE, roiwrite


CHANNELS = {"TPX2": 0, "Actin": 1, "DNA": 3}
COLORS = {"TPX2": "#ffdc47", "Actin": "#68ff88", "DNA": "#47e6ff"}
TILE = 260
BODY = ImageFont.load_default(size=16)
TITLE = ImageFont.load_default(size=21)


def _segments(row):
    """Use exactly the endpoints in the table, including each endpoint's Z."""
    for channel, kind in (("TPX2", "pole"), ("DNA", "dna")):
        if row.get(f"{kind}1_x") is not None:
            yield channel, tuple(
                (float(row[f"{kind}{n}_x"]), float(row[f"{kind}{n}_y"]), int(row[f"{kind}{n}_z"]))
                for n in (1, 2)
            )
    if row.get("tangent_x1") is not None:
        yield "Actin", tuple(
            (float(row[f"tangent_x{n}"]), float(row[f"tangent_y{n}"]), int(row["tangent_z"]))
            for n in (1, 2)
        )


def _rois(row, segments, vol):
    _, height, width = vol["TPX2"].shape
    channels = vol.get("channels", CHANNELS)
    frame = int(vol.get("timepoint", 0)) + 1
    cx, cy, z = round(row["x_px"]), round(row["y_px"]), int(row["z_best"])
    label = re.sub(r"[^\w-]+", "_", str(row["cell_id"]))[:96]
    yield ImagejRoi(
        roitype=ROI_TYPE.RECT, name=f"{label}_locator_Z{z}",
        left=max(0, cx - 10), top=max(0, cy - 10),
        right=min(width, cx + 10), bottom=min(height, cy + 10),
        z_position=z, t_position=frame, stroke_color=b"\xff\xc0\xc0\xc0",
    )
    for channel, ((x1, y1, z1), (x2, y2, z2)) in segments:
        c = int(channels[channel]) + 1
        color = bytes.fromhex("ff" + COLORS[channel][1:])
        kind = "tangent" if channel == "Actin" else "axis"
        prefix = f"{label}_{channel}_{kind}"
        # A cross-Z line represents the XY projection. Separate Point ROIs
        # remember the real slices, including when neither is the review slice.
        draw_z = z1 if z1 == z2 else z
        suffix = "" if z1 == z2 else f"_fromZ{z1}_toZ{z2}"
        yield ImagejRoi(
            roitype=ROI_TYPE.LINE, name=f"{prefix}_Z{draw_z}{suffix}",
            left=math.floor(min(x1, x2)), top=math.floor(min(y1, y2)),
            right=math.floor(max(x1, x2)) + 1, bottom=math.floor(max(y1, y2)) + 1,
            x1=x1, y1=y1, x2=x2, y2=y2, stroke_color=color, stroke_width=1,
            c_position=c, z_position=draw_z, t_position=frame,
        )
        if z1 != z2:
            for i, (x, y, zz) in enumerate(((x1, y1, z1), (x2, y2, z2)), 1):
                pt = ImagejRoi.frompoints([[x, y]], name=f"{prefix}_P{i}_Z{zz}")
                pt.roitype = ROI_TYPE.POINT
                pt.c_position, pt.z_position, pt.t_position = c, zz, frame
                pt.stroke_color = color
                yield pt


def _normalize(arr):
    lo, hi = np.percentile(arr, [1, 99.8])
    if hi <= lo:
        hi = arr.max()
    scaled = arr.astype(np.float32)
    scaled -= lo
    scaled *= 255 / max(hi - lo, 1e-9)
    return np.clip(scaled, 0, 255, out=scaled).astype("uint8")


def _panel(row, index, segments, vol):
    nz, height, width = vol["TPX2"].shape
    _, sy, sx = vol["voxel"]
    cx, cy, z = round(row["x_px"]), round(row["y_px"]), int(row["z_best"])
    layers = set(range(max(1, z - 1), min(nz, z + 1) + 1))
    # Fit every endpoint and a physical margin. Black padding keeps the
    # locator centered, even at the first/last pixel of an image.
    radius = 12.0
    for _, ends in segments:
        for x, y, zz in ends:
            layers.add(zz)
            radius = max(radius, abs(x - cx) * sx + 1.5, abs(y - cy) * sy + 1.5)
    rx, ry = math.ceil(radius / sx), math.ceil(radius / sy)
    x0, y0 = max(cx - rx, 0), max(cy - ry, 0)
    x1, y1 = min(cx + rx + 1, width), min(cy + ry + 1, height)
    first, last = min(layers), max(layers)
    # A single display window per channel across Z. The MIP includes all
    # intervening planes even if only selected slices are shown individually.
    stacks = {
        key: _normalize(vol[key][first - 1:last, y0:y1, x0:x1])
        for key in CHANNELS
    }
    kx, ky = TILE / (2 * rx + 1), TILE / (2 * ry + 1)

    def xy(x, y):
        return (x - cx + rx + 0.5) * kx - 0.5, (y - cy + ry + 0.5) * ky - 0.5

    def tile(arr):
        # Map output to local coordinates. The fill outside the image is black.
        left, top = cx - rx - x0, cy - ry - y0
        return Image.fromarray(arr).transform(
            (TILE, TILE), Image.Transform.AFFINE, (1 / kx, 0, left, 0, 1 / ky, top),
            resample=Image.Resampling.BILINEAR,
        ).convert("RGB")

    gap, gutter, head = 5, 89, 104
    stride = TILE + gap
    panel = Image.new("RGB", (gutter + stride * 4, head + (len(layers) + 1) * stride + 45), "#111a26")
    d = ImageDraw.Draw(panel)
    caption = f"{index:03}   {row['cell_id']}     ({cx}, {cy})   Z{z}     {row['status']}"
    d.text((14, 9), caption, font=TITLE, fill="white")
    d.text((14, 41), "Single slices   |   Rings mark endpoints at their own Z. The last row shows XY projections.", font=BODY, fill="#bbccdd")
    cols = ["TPX2", "DNA", "Actin", "Merge"]
    sub = {"TPX2": "poles", "DNA": "centers", "Actin": "tangent", "Merge": "RGB = TPX2 / Actin / DNA"}
    for j, name in enumerate(cols):
        d.text((gutter + j * stride, 74), f"{name}   {sub[name]}", font=BODY, fill=COLORS.get(name, "white"))
    for i, layer in enumerate([*sorted(layers), None]):
        top = head + i * stride
        label = f"Z{layer}" if layer else f"MIP\nZ{first}-{last}"
        d.multiline_text((10, top + TILE // 2 - 10), label, font=BODY, fill="#ffdc47" if layer == z else "white")
        planes = {k: arr[layer - first] if layer else arr.max(0) for k, arr in stacks.items()}
        planes["Merge"] = np.stack([planes[k] for k in CHANNELS], axis=-1)
        for j, name in enumerate(cols):
            im = tile(planes[name])
            draw = ImageDraw.Draw(im)
            for channel, ends in segments:
                if name != "Merge" and (layer or name != channel):
                    continue
                pts = [xy(x, y) for x, y, zz in ends if layer is None or zz == layer]
                if len(pts) == 2:
                    draw.line(pts, fill=COLORS[channel], width=2)
                for x, y in pts:
                    draw.ellipse((x - 5, y - 5, x + 5, y + 5), outline=COLORS[channel], width=2)
            panel.paste(im, (gutter + j * stride, top))
    bottom = panel.height - 24
    d.line((gutter, bottom, gutter + 5 * kx / sx, bottom), fill="white", width=3)
    d.text((gutter + 5 * kx / sx + 9, bottom - 9), "5 um", font=BODY, fill="white")
    d.text((gutter + stride, bottom - 9), "Contrast fixed across Z within each channel and panel.", font=BODY, fill="#bbccdd")
    return panel


def _overview(rows, vol):
    """Whole-field MIP. Numeric labels refer to panel filenames, not cell IDs."""
    _, h, w = vol["TPX2"].shape
    rgb = np.empty((h, w, 3), dtype=np.uint8)
    for n, channel in enumerate(CHANNELS):
        projection = vol[channel][0].copy()
        for z in range(1, vol[channel].shape[0]):
            np.maximum(projection, vol[channel][z], out=projection)
        rgb[..., n] = _normalize(projection)
    # Reserve the label area separately from the image to preserve its coordinates.
    out = Image.new("RGB", (max(730, w + 96), h + 110), "#111a26")
    out.paste(Image.fromarray(rgb), (48, 70))
    d = ImageDraw.Draw(out)
    d.text((14, 8), "XY projection  /  panel numbers", font=TITLE, fill="white")
    d.text((14, 39), "RGB = TPX2 / Actin / DNA     |     Select a numbered PNG for the cell ID and Z slices.",
           font=BODY, fill="#bbccdd")
    centers = [(48 + round(r["x_px"]), 70 + round(r["y_px"])) for r in rows]
    occupied = np.zeros((out.height, out.width), dtype=bool)
    for x, y in centers:
        occupied[y - 6:y + 7, x - 6:x + 7] = True
    labels = []
    for x, y in centers:
        # Try nearby positions first and avoid covering locators or labels.
        choices = ((x + u * a, y + v * b) for a, b in ((27, 18), (46, 33), (69, 53), (93, 75))
                   for u, v in ((1, -1), (-1, -1), (1, 1), (-1, 1), (0, -1), (0, 1)))
        for tx, ty in choices:
            if not (20 < tx < out.width - 20 and 67 < ty < out.height - 11):
                continue
            if not occupied[ty - 10:ty + 11, tx - 19:tx + 20].any():
                break
        else:
            tx, ty = x + 27, y + 18
        occupied[ty - 10:ty + 11, tx - 19:tx + 20] = True
        labels.append((tx, ty))
        d.line((x, y, tx, ty), fill="#ffdc47")
    for index, (tx, ty) in enumerate(labels, 1):
        d.rounded_rectangle((tx - 18, ty - 9, tx + 18, ty + 9), radius=3, fill="#111a26")
        d.text((tx, ty), f"{index:03}", font=BODY, anchor="mm", fill="#ffdc47")
    for x, y in centers:
        d.ellipse((x - 5, y - 5, x + 5, y + 5), outline="#ffdc47", width=2)
    return out


def write_evidence(out, rows, vol):
    """Write evidence and put portable file references into the supplied rows."""
    out = Path(out)
    for name in ("panels", "rois"):
        (out / name).mkdir(parents=True, exist_ok=True)
    _overview(rows, vol).save(out / "overview.png")
    for index, row in enumerate(rows, 1):
        segments = list(_segments(row))
        row["panel_file"] = f"panels/{index:03}.png"
        row["roi_file"] = f"rois/{index:03}.zip"
        _panel(row, index, segments, vol).save(out / row["panel_file"])
        roiwrite(out / row["roi_file"], list(_rois(row, segments, vol)), mode="w")
