"""Run the IMS-to-Excel workflow for one full-resolution volume."""
import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys

import pandas as pd

from evidence import write_evidence
from ims import load_ims
from legacy import alternatives, candidates
from pairing import Params, detect
from review import write_review
from tables import export, read_points
from wall import trace_wall
from workflow import propose, reviewed


def parser():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("image", type=Path)
    ap.add_argument("--out", required=True, type=Path, help="A new or empty output folder")
    group = ap.add_mutually_exclusive_group()
    group.add_argument("--cells", type=Path, help="CSV/XLSX locators to match to automatic pairs")
    group.add_argument("--points", type=Path, help="Recalculate reviewed endpoints, skipping detection")
    ap.add_argument("--poles", type=Path, help="Optional picked TPX2 peaks CSV with x,y,z columns")
    ap.add_argument("--sample", help="Short ID prefix, defaults to the first word of the IMS stem")
    ap.add_argument("--tpx2", type=int, default=0)
    ap.add_argument("--actin", type=int, default=1)
    ap.add_argument("--dna", type=int, default=3)
    ap.add_argument("--timepoint", type=int, default=0)
    ap.add_argument("--z-step", type=float, help="Override Z spacing in µm")
    ap.add_argument("--center", nargs=2, type=float, metavar=("X", "Y"), help="Lumen center in pixels")
    ap.add_argument("--radii", nargs=2, type=float, default=(5., 30.), metavar=("MIN", "MAX"),
                    help="Actin search radii in µm")
    ap.add_argument("--c-min", type=float, default=Params.c_min, help="Lower connectivity threshold")
    ap.add_argument("--no-editor", action="store_true", help="Skip offline editor and frames")
    ap.add_argument("--no-legacy", action="store_true", help="Skip old pixel-window comparisons")
    return ap


def run(args):
    out = args.out
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        raise ValueError(f"Destination is not empty: {out}. Pick another --out folder.")
    if args.points and args.poles:
        raise ValueError("Use --poles to pair or --points to recalculate, not both.")
    sample = args.sample or args.image.stem.split()[0]
    channels = {"TPX2": args.tpx2, "Actin": args.actin, "DNA": args.dna}
    source = args.points or args.cells
    selections = read_points(source) if source else None
    if args.points and selections and not any(k in selections[0] for k in ("pole1_x", "dna1_x", "tangent_x1")):
        raise ValueError("Missing endpoint columns in --points. Use --cells for locators.")
    print("Reading", args.image.name, flush=True)
    v = load_ims(args.image, channels, args.timepoint, args.z_step)
    print("Valid ZYX:", v["shape"], "µm/voxel:", v["voxel"], flush=True)
    meta = dict(image=args.image.name, sample=sample, shape_zyx=v["shape"], voxel_zyx_um=v["voxel"],
                ims_unit=v["unit"], channels=channels, timepoint=args.timepoint,
                z_step_override=args.z_step, selection_file=source.name if source else None,
                mode="points" if args.points else "cells" if args.cells else "automatic",
                center_override_xy=args.center)
    draft = args.points is None
    if draft:
        params = Params(c_min=args.c_min)
        wall = trace_wall(v["Actin"], v["voxel"], args.center, args.radii)
        if wall is None:
            print("No supported Actin wall. Local angles will be blank.", file=sys.stderr)
        seeds = None
        if args.poles:
            seeds = pd.read_csv(args.poles)[["z", "y", "x"]].to_numpy(float)
            seeds[:, 0] -= 1
            meta["picked_poles"] = args.poles.name
        poles, pairs, spindles = detect(v["TPX2"], v["DNA"], v["voxel"], params,
                                       wall, v["saturation"], seeds)
        rows = propose(v, wall, spindles, selections, sample, args.center)
        meta.update(pairing=asdict(params), radii_um=args.radii, saturation=v["saturation"],
                    center_yx_um=list(wall["center"]) if wall else None,
                    n_peaks=len(poles), n_pairs=len(spindles),
                    n_assigned=int((spindles.cell_id != "").sum()))
        print(f"{len(poles)} peaks, {len(pairs)} links, {len(spindles)} selected, "
              f"{meta['n_assigned']} assigned", flush=True)
    else:
        rows = reviewed(v, selections, args.center)
    out.mkdir(exist_ok=True, parents=True)
    if draft:
        tables = {"poles": poles, "all_pairs": pairs, "spindles": spindles}
        if not args.no_legacy:
            tables.update(pass1_candidates=candidates(v), alternatives=alternatives(v, rows))
        for filename, table in tables.items():
            table.to_csv(out / (filename + ".csv"), index=False, encoding="utf-8-sig")
    print(f"Writing evidence for {len(rows)} records", flush=True)
    write_evidence(out, rows, v)
    export(out, rows, sample, draft)
    if not args.no_editor:
        write_review(out, rows, v)
    meta["n_records"] = len(rows)
    (out / "run.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False, allow_nan=False),
                                  encoding="utf-8")
    print("Saved", out / "measurements.xlsx")
    return rows


if __name__ == "__main__":
    cli = parser()
    try:
        run(cli.parse_args())
    except (ValueError, OSError, KeyError) as exc:
        cli.error(str(exc))
