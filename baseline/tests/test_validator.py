"""검증기 변이 시험: 정상 해를 하나 만들고 위반을 하나씩 넣어 정확히 그 위반만 잡는지 본다.

실행: cd baseline && python3 -m unittest discover -s tests -v
"""
import copy
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from geom import seg_dist  # noqa: E402
from validator import validate  # noqa: E402

# 8×8, 2층. 배선-배선 최소 거리 0.9, 배선-bump 최소 거리 1.0
INST = {
    "name": "tiny", "W": 8, "H": 8, "L": 2,
    "bend_weight": 0.5, "wire_width": 0.4, "bump_diameter": 0.6, "min_space": 0.5,
    "density": {"q": 3, "p": 1},
    "group_dev_max": 1.0, "layer_ratio_max": 0.7,
    "nets": [{"id": 0, "micro": [3, 1], "group": 0}, {"id": 1, "micro": [3, 6], "group": 0}],
    "dummy_micro": [],
    "c4_candidates": [[1, 1], [6, 1], [1, 6]],  # 후보 1 (6,1) 은 선택 안 됨 → dummy
}
SOL = {
    "assign": {"0": 0, "1": 2},
    "routes": {
        "0": [[1, 1, 1], [2, 1, 1], [2, 1, 2], [3, 1, 2]],
        "1": [[1, 6, 1], [2, 6, 1], [2, 6, 2], [3, 6, 2]],
    },
}


def check(inst, sol):
    return validate(inst, sol)["violation_counts"]


class ValidatorTest(unittest.TestCase):
    def test_valid_solution(self):
        rep = validate(INST, SOL)
        self.assertTrue(rep["valid"], rep["violations"])
        self.assertAlmostEqual(rep["metrics"]["length"], 4.0)
        self.assertEqual(rep["metrics"]["bends"], 0)

    def test_90_degree_turn(self):
        sol = copy.deepcopy(SOL)
        sol["routes"]["0"] = [[1, 1, 1], [2, 1, 1], [2, 2, 1], [2, 2, 2], [3, 1, 2]]
        self.assertEqual(set(check(INST, sol)), {"turn"})

    def test_revisit_is_cycle(self):
        sol = copy.deepcopy(SOL)
        sol["routes"]["0"] = [[1, 1, 1], [2, 1, 1], [1, 1, 1], [2, 1, 1], [2, 1, 2], [3, 1, 2]]
        self.assertIn("cycle", check(INST, sol))

    def test_wrong_start_and_bad_step(self):
        sol = copy.deepcopy(SOL)
        sol["routes"]["0"] = [[1, 2, 1], [2, 1, 1], [2, 1, 2], [3, 1, 2]]
        self.assertEqual(set(check(INST, sol)), {"route"})
        sol["routes"]["0"] = [[1, 1, 1], [3, 1, 1], [3, 1, 2]]  # 두 칸 점프
        self.assertIn("step", check(INST, sol))

    def test_bump_clearance_equal_is_allowed(self):
        # (5,1) 은 dummy (6,1) 과 정확히 1.0 → 허용. 대각선 (5,1)→(6,2) 는 0.707 → 위반.
        sol = copy.deepcopy(SOL)
        sol["routes"]["0"] = [[1, 1, 1], [2, 1, 1], [3, 1, 1], [4, 1, 1], [5, 1, 1],
                              [5, 1, 2], [4, 1, 2], [3, 1, 2]]
        self.assertEqual(check(INST, sol), {})
        sol["routes"]["0"] = [[1, 1, 1], [2, 1, 1], [3, 1, 1], [4, 1, 1], [5, 1, 1], [6, 2, 1],
                              [6, 2, 2], [5, 1, 2], [4, 1, 2], [3, 1, 2]]
        self.assertEqual(set(check(INST, sol)), {"clear_bump"})

    def test_wire_clearance(self):
        # net 1 의 대각선 (2,2)→(3,1) 이 net 0 의 노드 (2,1) 을 0.707 거리로 지난다 (< 0.9).
        sol = copy.deepcopy(SOL)
        sol["routes"]["1"] = [[1, 6, 1], [1, 5, 1], [1, 4, 1], [1, 3, 1], [2, 2, 1], [3, 1, 1],
                              [4, 1, 1], [4, 1, 2], [4, 2, 2], [4, 3, 2], [4, 4, 2], [4, 5, 2],
                              [3, 6, 2]]
        self.assertEqual(set(check(INST, sol)), {"clear_wire"})

    def test_layer_ratio(self):
        sol = copy.deepcopy(SOL)
        sol["routes"]["0"] = [[1, 1, 1], [2, 1, 1], [3, 1, 1], [3, 1, 2]]  # 층 1 비율 1.0
        self.assertEqual(set(check(INST, sol)), {"layer_ratio"})

    def test_density(self):
        inst = copy.deepcopy(INST)
        inst["density"] = {"q": 8, "p": 1}
        self.assertEqual(set(check(inst, SOL)), {"density"})

    def test_duplicate_assignment(self):
        sol = copy.deepcopy(SOL)
        sol["assign"]["1"] = 0
        self.assertIn("assign", check(INST, sol))

    def test_group_length(self):
        inst = copy.deepcopy(INST)
        inst["group_dev_max"] = 0.2
        sol = copy.deepcopy(SOL)  # net 1 길이 2 → 2+2√2 ≈ 4.83
        sol["routes"]["1"] = [[1, 6, 1], [2, 5, 1], [3, 5, 1], [3, 5, 2], [2, 5, 2], [2, 6, 2], [3, 6, 2]]
        counts = check(inst, sol)
        self.assertIn("group_len", counts)


class GeometryTest(unittest.TestCase):
    def test_seg_dist(self):
        self.assertEqual(seg_dist(0, 0, 1, 1, 0, 1, 1, 0), 0.0)  # X 자 교차
        self.assertAlmostEqual(seg_dist(0, 0, 1, 1, 1, 0, 2, 1), 2 ** -0.5)  # 평행 대각선
        self.assertAlmostEqual(seg_dist(0, 0, 1, 0, 0, 1, 1, 1), 1.0)  # 평행 직선


class EndToEndTest(unittest.TestCase):
    def test_small_instance_is_solved_validly(self):
        from instance import generate
        from run import solve
        inst = generate("small", 2)
        sol, info = solve(inst, rounds=20, verbose=False, engine="py")
        rep = validate(inst, sol)
        self.assertTrue(rep["valid"], rep["violation_counts"])


class RustParityTest(unittest.TestCase):
    """Rust 워커가 Python 배선과 같은 해를 내는지 본다 (워커를 빌드했을 때만)."""

    def test_same_solution(self):
        from instance import generate
        from run import RUST_BIN, solve
        if not os.path.exists(RUST_BIN):
            self.skipTest("cd router_rs && cargo build --release 먼저")
        for size, seed in [("small", 1), ("small", 3), ("medium", 1)]:
            inst = generate(size, seed)
            py, _ = solve(inst, 20, False, "py")
            rs, _ = solve(inst, 20, False, "rust")
            self.assertEqual(py["routes"], rs["routes"], f"{size}_{seed}")


if __name__ == "__main__":
    unittest.main()
