"""Regression tests use synthetic images only. Run python -m unittest -v."""
from pathlib import Path
import tempfile
import unittest

import h5py
import numpy as np
import openpyxl
from roifile import roiread

from geometry import calculate
from ims import load_ims
from measure import parser, run
from pairing import connectivity, detect, Params
from tables import read_points, DETAIL
from workflow import match, validate


class MeasurementTests(unittest.TestCase):
    def setUp(self):
        self.vox = (2., .5, .25)
        self.shape = (3, 60, 80)
        self.row = dict(cell_id="C1", x_px=25, y_px=20, z_best=2, status="confirmed",
                        pole1_x=20, pole1_y=20, pole1_z=1, pole2_x=32, pole2_y=28, pole2_z=3,
                        tangent_x1=12, tangent_y1=40, tangent_x2=36, tangent_y2=40, tangent_z=2,
                        radial_center_x_px=25, radial_center_y_px=40, pole_confidence="high")

    def calc(self, **changes):
        return calculate({**self.row, **changes}, self.vox, self.shape)

    def test_calibration_and_projection(self):
        r = self.calc(pole_distance_um=999, angle_deg=999)
        self.assertEqual(r["pole_distance_um"], 5)
        self.assertAlmostEqual(r["tpx2_axis_deg"], -53.13010235)
        self.assertAlmostEqual(r["angle_deg"], 53.13010235)
        self.assertEqual(r["cross_z_channels"], "TPX2")
        self.assertEqual(r["angle_deg"], self.calc(tangent_x1=36, tangent_x2=12)["angle_deg"])

    def test_dna_and_missing_wall(self):
        r = self.calc(mitotic_stage="anaphase-like", dna1_x=3, dna1_y=4, dna1_z=1,
                      dna2_x=3, dna2_y=12, dna2_z=2)
        self.assertEqual((r["angle_source"], r["angle_deg"], r["chromatin_dist_um"]), ("DNA", 90, 4))
        r = self.calc(**{k: None for k in self.row if k.startswith("tangent")})
        self.assertIsNone(r["angle_deg"])
        self.assertIsNotNone(r["angle_radial_method_deg"])
        self.assertIsNone(self.calc(angle_source="unmeasurable")["angle_deg"])

    def test_review_validation(self):
        self.assertIsNone(self.calc(status="excluded")["pole_distance_um"])
        self.assertIsNone(self.calc(duplicate_of="C2")["pole_distance_um"])
        for change in ({"pole1_x": None}, {"z_best": 0}, {"pole1_z": 1.5}, {"pole1_x": 80}):
            with self.assertRaises(ValueError):
                self.calc(**change)
        with self.assertRaises(ValueError):
            validate([self.calc(), self.calc(cell_id="C2")])

    def test_no_double_claim(self):
        rows = [self.calc(), self.calc(cell_id="C2", x_px=26), self.calc(cell_id="C3", status="excluded")]
        proposals = [dict(x_px=25, y_px=20, z=2)]
        self.assertEqual(match(rows, proposals, self.vox), {0: 0})
        self.assertEqual(proposals[0]["cell_id"], "C1")

    def test_connectivity_and_selected_peaks(self):
        a = np.zeros(self.shape, np.float32)
        a[1, 20, 20:41] = 4
        a[1, 20, [20, 40]] = 10
        seeds = np.array([[1, 20, 20], [1, 20, 40]])
        self.assertAlmostEqual(connectivity(a, *seeds, self.vox, 0), .4, delta=.005)
        peaks, pairs, sp = detect(a, a, self.vox, Params(smooth_um=0), seeds=seeds)
        self.assertEqual((len(peaks), len(pairs), len(sp)), (2, 1, 1))
        self.assertEqual(sp.loc[0, "p1_z"], 2)
        a[1, 20, 30] = 0
        self.assertEqual(connectivity(a, *seeds, self.vox, 0), 0)
        with self.assertRaises(ValueError):
            detect(a, a, self.vox, Params(), seeds=seeds[[0, 0]])

    def test_padded_stack_and_exports(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            image = root / "demo.ims"
            with h5py.File(image, "w") as f:
                attrs = f.create_group("DataSetInfo/Image").attrs
                for i, k in enumerate("XYZ"):
                    n = self.shape[2-i]
                    attrs[k] = str(n).encode()
                    attrs[f"ExtMin{i}"] = 0.
                    attrs[f"ExtMax{i}"] = n * self.vox[2-i]
                attrs["Unit"] = np.array([b"u", b"m"])
                for c in (0, 1, 3):
                    a = np.zeros((4, 64, 96), np.uint16)
                    a[3] = 65535
                    f.create_dataset(f"DataSet/ResolutionLevel 0/TimePoint 0/Channel {c}/Data", data=a)
            vol = load_ims(image, {"TPX2": 0, "Actin": 1, "DNA": 3})
            self.assertEqual(vol["shape"], self.shape)
            self.assertEqual(vol["voxel"], self.vox)
            self.assertEqual(vol["DNA"].max(), 0)
            out = root / "auto"
            args = parser().parse_args([str(image), "--out", str(out)])
            self.assertEqual(run(args), [])
            self.assertEqual(read_points(out/"measurements.xlsx"), [])
            with self.assertRaises(ValueError):
                run(args)
            import csv
            points = root / "reviewed.csv"
            with points.open("w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=list(self.row))
                w.writeheader()
                w.writerow(self.row)
            out = root / "final"
            args = parser().parse_args([str(image), "--out", str(out), "--points", str(points)])
            result = run(args)
            rows = read_points(out/"measurements.xlsx")
            self.assertEqual(list(rows[0]), DETAIL)
            self.assertEqual(len(DETAIL), 53)
            self.assertEqual(rows[0]["pole_distance_um"], 5)
            self.assertEqual(len(roiread(out/result[0]["roi_file"])), 5)
            self.assertTrue((out/result[0]["panel_file"]).exists())
            book = openpyxl.load_workbook(out/"measurements.xlsx", data_only=True)
            self.assertEqual(book["目视复核"]["D10"].value, 1)
            book.close()


if __name__ == "__main__":
    unittest.main()
