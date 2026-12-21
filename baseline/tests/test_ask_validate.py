"""공식 벤치마크 검증기(ask/validate.py) 변이 시험.

손으로 만든 두 net 인스턴스(µm, 간격 표는 공식 yaml 값)에 정상 해를 두고, 제약을 하나씩 깨서 해당 범주가 잡히는지 본다.
공식 데이터(../ASK_competition)가 있으면 기준해 9 개가 위반 0 이고 목적함수가 summary.json 과 같은지도 본다.
"""
import copy
import json
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from ask.load import instance_dirs, load_instance, load_solution, parse_yaml  # noqa: E402
from ask.validate import validate  # noqa: E402

DATA = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "ASK_competition")


def tiny():
    return {
        "name": "tiny", "dir": "", "W": 200, "H": 200, "L": 4, "delta": 4,
        "d": {"micro": 24, "C4": 40, "via": 8, "wire": 4},
        "pitch": {"micro": 48, "C4": 152},
        "sc_via": {"micro": 20, "C4": 28, "via": 12},
        "sc_wire": {"micro": 18, "C4": 26, "via": 10, "wire": 8},
        "eta": 25, "q": 3, "p": 6, "phi": 0.0,
        "rho": {1: 0.25}, "sigma": {}, "groups": {"G1": 2},
        "nets": [{"name": "G1_0001", "group": "G1", "micro": (96, 96)},
                 {"name": "G1_0002", "group": "G1", "micro": (96, 144)}],
        "dummies": [],
        "c4": [(0, 0), (152, 0), (0, 152), (152, 152)],
    }


def good():
    return {
        "G1_0001": [[(0, 0), (28, 0)], [(28, 0), (28, 40)], [(28, 40), (28, 48), (76, 96)], [(76, 96), (96, 96)]],
        "G1_0002": [[(0, 152), (28, 152)], [(28, 152), (28, 140)], [(28, 140), (76, 140)], [(76, 140), (80, 144), (96, 144)]],
    }


def cats(res):
    return {**res["placement"]["by_category"], **res["routing"]["by_category"]}


class TinyTest(unittest.TestCase):
    def check(self, routes, expect, inst=None):
        res = validate(inst or tiny(), routes)
        self.assertIn(expect, cats(res), cats(res))
        return res

    def test_good(self):
        res = validate(tiny(), good())
        self.assertTrue(res["feasible"], res["violations"])
        self.assertEqual(res["metrics"]["total_bends"], 2)

    def test_own_vias_too_close(self):
        r = good()
        r["G1_0002"][1] = [(28, 152), (28, 144)]
        r["G1_0002"][2] = [(28, 144), (76, 144)]
        r["G1_0002"][3] = [(76, 144), (96, 144)]
        self.check(r, "clear_via_via")

    def test_stacked_via_ok(self):
        r = good()
        r["G1_0001"] = [[(0, 0), (28, 0)], [(28, 0)], [(28, 0), (28, 48), (76, 96)], [(76, 96), (96, 96)]]
        self.assertTrue(validate(tiny(), r)["feasible"])

    def test_turn_90(self):
        r = good()
        r["G1_0001"][2] = [(28, 40), (28, 96), (76, 96)]
        self.check(r, "turn")

    def test_connectivity(self):
        r = good()
        r["G1_0001"][3] = [(76, 96), (92, 96)]
        self.check(r, "connectivity")

    def test_via_own_c4(self):
        r = good()
        r["G1_0001"][0] = [(0, 0), (20, 0)]
        r["G1_0001"][1] = [(20, 0), (20, 40), (28, 48)]
        r["G1_0001"][2] = [(28, 48), (76, 96)]
        self.check(r, "clear_via_c4")

    def test_via_own_micro(self):
        r = good()
        r["G1_0001"][2] = [(28, 40), (28, 44), (80, 96)]
        r["G1_0001"][3] = [(80, 96), (96, 96)]
        self.check(r, "clear_via_micro")

    def test_layer_ratio_total(self):
        inst = tiny()
        inst["rho"] = {1: 0.1}
        self.check(good(), "layer_ratio", inst)

    def test_group_skew(self):
        inst = tiny()
        inst["sigma"] = {"G1": 0.3}
        res = self.check(good(), "group_skew", inst)
        inst["sigma"] = {"G1": 0.6}
        self.assertTrue(validate(inst, good())["feasible"], res["group_skew"])

    def test_density(self):
        inst = tiny()
        inst["p"] = 1
        self.check(good(), "density", inst)

    def test_duplicate_and_wire_clearance(self):
        r = good()
        r["G1_0002"] = copy.deepcopy(r["G1_0001"])
        r["G1_0002"][3] = [(76, 96), (96, 120), (96, 144)]
        res = self.check(r, "c4_duplicate")
        self.assertIn("clear_wire_wire", cats(res))

    def test_off_grid(self):
        r = good()
        r["G1_0001"][1] = [(28, 0), (28, 22), (28, 40)]
        self.check(r, "grid")


class YamlTest(unittest.TestCase):
    def test_parse(self):
        y = parse_yaml("a: 1  # c\nb:\n  c: null\n  d: 0.25\nlst:\n  - \"x (y)\"\n  - z\n")
        self.assertEqual(y, {"a": 1, "b": {"c": None, "d": 0.25}, "lst": ["x (y)", "z"]})


@unittest.skipUnless(os.path.isdir(DATA), "공식 데이터(ASK_competition) 없음")
class ReferenceTest(unittest.TestCase):
    def test_reference_solutions_valid(self):
        for d in instance_dirs(DATA):
            inst = load_instance(d)
            res = validate(inst, load_solution(os.path.join(d, "solution", "routing_result.json"), inst["L"]))
            ref = json.load(open(os.path.join(d, "solution", "summary.json")))["metrics"]
            self.assertTrue(res["feasible"], (inst["name"], cats(res)))
            self.assertAlmostEqual(res["metrics"]["objective"], ref["objective"], places=2)
            self.assertEqual(res["metrics"]["total_bends"], ref["total_bends"])


if __name__ == "__main__":
    unittest.main()
