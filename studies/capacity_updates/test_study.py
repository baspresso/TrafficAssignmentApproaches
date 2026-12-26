"""Offline regression checks for the saved study and a small native replay."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import pandas as pd

from plots import load_timings
from sample import DATA, generate, validate_plan


def ledger(path):
    return pd.read_csv(path, float_precision="round_trip")


class Study(unittest.TestCase):
    def test_reproduce_plans(self):
        metadata = json.loads((DATA / "provenance.json").read_text())
        for name, grid in metadata["datasets"].items():
            actual = generate(name, grid["per_pattern"], metadata["seed"])
            with np.load(DATA / f"{name}.npz") as expected:
                for key in expected:
                    np.testing.assert_array_equal(actual[key], expected[key])

    def test_reject_infeasible_or_mislabeled_draw(self):
        plan = generate("SiouxFalls", 1, seed=742)
        for key, value in [("target", -plan["target"]), ("regime", plan["regime"][::-1])]:
            with self.assertRaises(ValueError):
                validate_plan("SiouxFalls", {**plan, key: value})

    def test_saved_results(self):
        bases, targets = (ledger(DATA / name) for name in ("bases.csv", "timings.csv"))
        self.assertEqual((len(bases), len(targets)), (96, 576))
        summary = load_timings()
        keys = ["dataset", "case_index", "case", "regime", "draw"]
        self.assertEqual(len(summary.merge(bases, on=keys, validate="1:1")), 96)
        self.assertEqual((summary.speedup > 1).sum(), 94)
        self.assertEqual((summary.warm_sweeps == 0).sum(), 8)
        rows = pd.concat([bases, targets])
        self.assertTrue(rows.valid.all() and rows.status.eq("ok").all())
        self.assertTrue(rows[["gap", "independent_gap"]].abs().le(1e-12).all().all())
        self.assertTrue(rows[["od_error", "flow_error", "cost_error", "balance"]].abs().lt(1e-7).all().all())
        self.assertTrue(rows.min_flow.ge(-1e-8).all())
        for key in ("tstt", "objective"):
            np.testing.assert_allclose(rows[key], rows["independent_" + key], rtol=1e-12, atol=0)

    def test_native_replay(self):
        # Include an immediate warm exit, a normal warm solve and both mixed patterns.
        with tempfile.TemporaryDirectory() as folder:
            out = Path(folder) / "results"
            cmd = [sys.executable, "-B", str(DATA.parent / "run.py"), "--dataset", "SiouxFalls",
                   "--cases", "0", "3", "20", "40", "--repeats", "2", "--output", str(out)]
            subprocess.run(cmd, check=True, capture_output=True)
            self.assertEqual(len(load_timings(out / "timings.csv")), 4)
            for file in ("bases.csv", "timings.csv"):
                keys = ["dataset", "case", "repeat", "start"]
                actual, saved = (ledger(d / file).set_index(keys) for d in (out, DATA))
                expected = saved.loc[actual.index]
                for k in ("sweeps", "routes", "position"):
                    np.testing.assert_array_equal(actual[k], expected[k])
                for k in ("tstt", "objective"):
                    np.testing.assert_allclose(actual[k], expected[k], rtol=1e-12, atol=0)
                self.assertTrue(actual.valid.all())


if __name__ == "__main__":
    unittest.main()
