"""Lightweight arithmetic, model and output checks. No network or external data."""
import json
from math import ceil, floor
from pathlib import Path
import unittest

if __package__:
    from . import celulas as cel
    from .counts import RULES, count_one, cases
    from .quadratico import Quad as Q, unir
    from .summarize import TOP, predict, summarize
else:
    import celulas as cel
    from counts import RULES, count_one, cases
    from quadratico import Quad as Q, unir
    from summarize import TOP, predict, summarize


class ExactArithmetic(unittest.TestCase):
    def setUp(self):
        Q.corpo(2)

    def test_floor_ceil_and_sign(self):
        root = Q(0, 1)
        self.assertEqual((floor(root), ceil(root)), (1, 2))
        self.assertEqual((floor(-root), ceil(-root)), (-2, -1))
        self.assertEqual((floor(2-root), ceil(2-root)), (0, 1))
        self.assertEqual(root**2, 2)
        self.assertEqual((root-1)*(root+1), 1)
        self.assertEqual(1 / (root-1), root+1)
        self.assertEqual(Q(3, 6, -9), Q(-1, -2, 3))
        self.assertTrue(99 - 70*root > 0)
        self.assertTrue(239 - 169*root < 0)

    def test_merge_and_exclusion(self):
        root = Q(0, 1)
        self.assertEqual(unir([(root, Q(2)), (Q(), root), (Q(3), Q(4))]),
                         [(Q(), Q(2)), (Q(3), Q(4))])
        self.assertEqual(cel.recortar(Q(), Q(3), Q(1), root), (Q(), root))
        self.assertIsNone(cel.recortar(Q(), Q(3), Q(1), Q()))


class ModelChecks(unittest.TestCase):
    def test_rule_244_joint_maps(self):
        for m in (84, 85, 338, 339):
            maps = cel.padroes(m, 2, "244", (1, 3), False)
            adjacent = {(row[4], row[5]) for row in maps}
            self.assertEqual(adjacent, {(2, 4), (4, 2)} if m % 2 else {(2, 4)})

    def test_direct_enumeration_at_85(self):
        for rule in ("214", "244"):
            row = count_one((85, rule))
            self.assertEqual(row["count"], 6 if rule == "244" else 5)
            self.assertEqual(row["bands"][0][0], [1, 0, 64])
            self.assertEqual(row["bands"][1][1], [85, 0, 1392])
            self.assertEqual(row["bands"][2][1], [30258144, -115361, 8223240])

    def test_touching_fragments_at_338(self):
        m = 338
        Q.corpo(4*m*(m+2))
        lam = Q(2*m, 1, 2*m)
        tables = cel.padroes(m, 2, "244", (1, 3), False)
        stages = {28: []}
        for i, low, high, rows in cel.etapas(m, 2, tables, lam):
            if i > 28:
                break
            if i == 28:
                stages[i].append((low, high, rows))
        pieces = cel.get_stage_cells(stages, tables, 28, 28)
        pairs = [(a, b) for j, a, b, _ in pieces if j == 170]
        self.assertEqual(unir(pairs), [(Q(565752187225, 0, 116948), Q(4913000))])

    def test_case_sets_and_prediction(self):
        self.assertEqual(len(set(cases("window"))), 1270)
        self.assertEqual(len(set(cases("sample"))), 22)
        self.assertEqual(set(TOP), {(r*r + 8*r + 18) % 64 for r in range(32)})
        self.assertEqual([predict(337, r)[-1] for r in RULES], [6, 6, 6, 6, 7])
        self.assertEqual([predict(338, r)[-1] for r in RULES], [6]*5)
        self.assertEqual(predict(347, "244")[-1], 8)
        self.assertEqual(predict(363, "244")[-1], 5)

    def test_recorded_sample(self):
        path = Path(__file__).resolve().parents[1] / "results" / "counts_sample.json"
        data = json.loads(path.read_text(encoding="utf-8"))
        rows = summarize(data, "sample")
        self.assertTrue(all(row[-1] == 1 for row in rows))
        with self.assertRaises(ValueError):
            summarize(data, "window")
        data["cases"][0]["count"] += 1
        with self.assertRaises(ValueError):
            summarize(data, "sample")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run Python without -O.")
    unittest.main()
