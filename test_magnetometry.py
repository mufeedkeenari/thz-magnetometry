"""Check the signed geometry, magnetic history, calibration and numerical results."""

import hashlib
import json
import unittest

import numpy as np

from magnetometry import (DATA, Branch, analyze, angles, calibrate_loops, reduce_pulses,
                          split_sweep)
from prepare import verify, waveform_fields


class VectorTests(unittest.TestCase):
    def test_full_circle_and_wraparound(self):
        def unit(degrees):
            t = np.deg2rad(degrees)
            return np.column_stack((np.cos(t), np.sin(t)))
        actual = angles(unit([0, 90, 179, 0]), unit([180, 0, -179, 360]))
        np.testing.assert_allclose(actual, [180, 90, 2, 0], atol=1e-12)
        with self.assertRaises(ValueError):
            angles(unit([90]), np.zeros((1, 2)))

    def test_duplicate_fields_keep_their_magnetic_history(self):
        records = np.array([[2, 0], [1, 6], [1, 8], [-2, 0], [1, -4], [2, 0]])
        down, up = split_sweep(records)
        self.assertEqual(down.at(1)[0, 0], 7)
        self.assertEqual(up.at(1)[0, 0], -4)
        with self.assertRaises(ValueError):
            up.at([3])

    def test_linear_interpolation(self):
        b = Branch(np.array([1, 3]), np.array([[4, 2], [8, 4]]))
        np.testing.assert_allclose(b.at(2), [[6, 3]])

    def test_paired_optical_columns(self):
        labels = [f"E{axis} (a.u.): {i} kA/m" for i in range(12) for axis in "xy"]
        header = "Time delay (fs)\t" + "\t".join(labels)
        np.testing.assert_array_equal(waveform_fields(header), np.arange(12))
        with self.assertRaises(ValueError):
            waveform_fields(header.replace("Ey (a.u.): 0", "Ey (a.u.): 3"))

    def test_damaged_archive(self):
        meta = {"bytes": 3, "sha256": hashlib.sha256(b"abc").hexdigest()}
        with self.assertRaisesRegex(ValueError, "Zenodo"):
            verify(b"abd", meta)


class FieldTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.report, cls.sparse, cls.dense = analyze()

    def test_one_signed_sample_by_hand(self):
        with np.load(DATA, allow_pickle=False) as data:
            h = data["field_kAm"]
            self.assertEqual(h.max(), 17.75)
            self.assertEqual(h.min(), -17.90)
            self.assertFalse(set(self.sparse.field).intersection({h.min(), h.max()}))
        gain = (345.68 - (-356.36)) / 2
        np.testing.assert_allclose(self.sparse.estimates["signed_sample"][0],
                                   np.array([185.29, 271.98]) / gain)

    def test_one_test_pulse_cannot_change_the_others(self):
        with np.load(DATA, allow_pickle=False) as data:
            raw = data["electric_field"].copy()
            raw[:, 1] *= -3
            _, _, estimates = reduce_pulses(data["delay_fs"], data["field_kAm"], raw)
        for method, values in estimates.items():
            np.testing.assert_allclose(values[1:], self.sparse.estimates[method][1:])

    def test_interior_samples_do_not_calibrate_the_loops(self):
        with np.load(DATA, allow_pickle=False) as data:
            changed = {k: data[k].copy() for k in ("vsm", "optical_x", "optical_y")}
        reference = calibrate_loops(changed)
        for values in changed.values():
            values[abs(values[:, 0]) < 8, 1:] += 1000
        self.assertEqual(reference.calibration, calibrate_loops(changed).calibration)

    def test_angles_by_independent_dot_product(self):
        for case in [self.sparse, *self.dense]:
            a = case.reference
            for b in case.estimates.values():
                cosine = (a*b).sum(1) / (np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1))
                expected = np.rad2deg(np.arccos(np.clip(cosine, -1, 1)))
                np.testing.assert_allclose(angles(a, b), expected, atol=1e-8)

    def test_reversal_brackets_and_metrics(self):
        stats = self.report["waveforms"]["signed_sample"]
        self.assertEqual(stats["n"], 10)
        self.assertAlmostEqual(stats["mean_deg"], 4.06035309, places=6)
        for leg, maximum in zip(("descending", "ascending"), (61.94529, 30.79995)):
            entry = self.report["loops"][leg]
            self.assertEqual(entry["n"], 65)
            self.assertAlmostEqual(entry["max_deg"], maximum, places=4)
            a, b = entry["vsm_reversal_kAm"], entry["optical_reversal_kAm"]
            self.assertLess(max(a[0], b[0]), min(a[1], b[1]))
        self.assertGreater(self.report["opposite_branch_control"]["mean_deg"], 100)
        saved = json.loads((DATA.parents[1] / "results/summary.json").read_text(encoding="utf-8"))
        for method, metrics in self.report["waveforms"].items():
            for key, value in metrics.items():
                self.assertAlmostEqual(value, saved["waveforms"][method][key], places=8)


if __name__ == "__main__":
    unittest.main()
