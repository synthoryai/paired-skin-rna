import json
from pathlib import Path
import unittest

import numpy as np

import study


class PairedSkinTest(unittest.TestCase):
    def test_ambiguous_or_technical_names(self):
        for bad in ("1-Mar", "30-SEP", "__ambiguous", "N_unmapped", ""):
            self.assertFalse(study.keep(bad, 1))
        self.assertFalse(study.keep("NTRK2", 2))
        self.assertTrue(study.keep("NTRK2", 1))

    def test_ad_minus_psoriasis_and_family(self):
        a, b = np.array([1., 2., 3.]), np.array([-2., -1., 0.])
        primary = study.compare(a, b, True, True)
        self.assertEqual(primary["AD minus PSO"]["estimate"], 3.)
        self.assertEqual(primary["PSO change"]["negative"], 2)
        self.assertEqual(sum("CI99" in x for x in primary.values()), 3)
        secondary = study.compare(a, b, True, False)
        self.assertEqual(sum("CI99" in x for x in secondary.values()), 1)
        self.assertLess(primary["AD minus PSO"]["CI99"][0], primary["AD minus PSO"]["CI95"][0])

    def test_ntrk2_needs_three_components_and_batch_signs(self):
        frozen = json.loads(Path(__file__).with_name("expected.json").read_text())
        effects = frozen["genes"]["NTRK2"]["effects"]
        main, same = effects["primary"], effects["same-batch"]
        adjusted = effects["shared-batch adjusted"]["AD minus PSO"]

        def result():
            return study.decision("NTRK2", main, same, adjusted)["decision"]

        self.assertEqual(result(), "Inconclusive")
        main["AD change"]["CI99"] = [.001, .02]
        self.assertEqual(result(), "Supported")
        adjusted["estimate"] *= -1
        self.assertEqual(result(), "Inconclusive")
        main["AD change"]["CI99"] = [-.25, -.01]
        self.assertEqual(result(), "Weakened")

    def test_swapped_labels_fail(self):
        with self.assertRaises(ValueError):
            study.fingerprint([["B", 1], ["A", 2]], "5a640bc43e1bfc1f5e2c1248949d76fdae7e09e96019e87c80dbd6e82ffa478c")
