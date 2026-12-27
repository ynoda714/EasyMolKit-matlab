"""Unit test for the fixed scaffold split in rp02_sklearn_core.py (ADR-022).

Run: python_env\\python.exe -I repro/rp02_bbbp/test_rp02_fixed_split.py
The split follows DeepChem's ScaffoldSplitter: scaffold sets sorted by
(size, first index) descending, then filled into train / valid / test by
molecule-count cutoffs (0.8 / 0.9 of the total).
"""
import json
import os
import random
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
CORE = os.path.join(HERE, "rp02_sklearn_core.py")
ROOT = os.path.dirname(os.path.dirname(HERE))
BBBP = os.path.join(ROOT, "data", "benchmark", "bbbp.csv")


def _load_core():
    ns = {}
    with open(CORE, encoding="utf-8") as f:
        exec(compile(f.read(), CORE, "exec"), ns)
    return ns


class TestFixedScaffoldSplit(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.core = _load_core()
        cls.split = staticmethod(cls.core["deepchem_like_scaffold_split"])

    def test_small_example_matches_deepchem_order(self):
        # sizes a=5, b=3, c=2, d=1 (first index 10), e=1 (first index 11)
        keys = ["a"] * 5 + ["b"] * 3 + ["c"] * 2 + ["d", "e"]
        out = self.split(keys)
        self.assertEqual(sorted(out["train"]), [0, 1, 2, 3, 4, 5, 6, 7, 11])
        self.assertEqual(sorted(out["valid"]), [8, 9])
        self.assertEqual(sorted(out["test"]), [10])

    def test_splits_are_disjoint_and_cover_everything(self):
        rnd = random.Random(0)
        keys = [str(rnd.randint(0, 60)) for _ in range(500)]
        out = self.split(keys)
        allidx = out["train"] + out["valid"] + out["test"]
        self.assertEqual(sorted(allidx), list(range(500)))

    def test_no_scaffold_crosses_splits(self):
        rnd = random.Random(1)
        keys = [str(rnd.randint(0, 80)) for _ in range(600)]
        out = self.split(keys)
        sets = {name: {keys[i] for i in out[name]} for name in out}
        self.assertFalse(sets["train"] & sets["valid"])
        self.assertFalse(sets["train"] & sets["test"])
        self.assertFalse(sets["valid"] & sets["test"])

    def test_fractions_are_close_to_80_10_10(self):
        rnd = random.Random(2)
        keys = [str(rnd.randint(0, 300)) for _ in range(1000)]
        out = self.split(keys)
        self.assertGreaterEqual(len(out["train"]), 780)
        self.assertLessEqual(len(out["train"]), 810)
        self.assertGreater(len(out["valid"]), 60)
        self.assertGreater(len(out["test"]), 60)

    def test_deterministic(self):
        rnd = random.Random(3)
        keys = [str(rnd.randint(0, 50)) for _ in range(300)]
        self.assertEqual(self.split(keys), self.split(keys))

    @unittest.skipUnless(os.path.isfile(BBBP), "data/benchmark/bbbp.csv not cached")
    def test_end_to_end_on_bbbp(self):
        res = json.loads(self.core["run_rp02_fixed_scaffold_split"](BBBP))
        self.assertTrue(res["success"], res.get("traceback"))
        self.assertEqual(res["n_valid"], 2039)
        sizes = res["split_sizes"]
        self.assertEqual(sizes["train"] + sizes["valid"] + sizes["test"], 2039)
        for key in ("test_auc_train_only", "test_auc_refit_train_valid", "selected_C"):
            self.assertIn(key, res)
        self.assertTrue(0.5 < res["test_auc_train_only"] < 1.0)


if __name__ == "__main__":
    unittest.main()
