"""베이스라인 실행: 배정 → 배선 → 검증 → 결과 저장 + 실행 기록.

사용법
  (cd router_rs && cargo build --release)          # 처음 한 번: 배선 Rust 워커 빌드
  python3 run.py instances/*.json                  # 기본 엔진 rust
  python3 run.py instances/small_1.json --rounds 30 --out results
  python3 run.py instances/small_*.json --engine py  # Python 기준 구현 (작은 인스턴스 대조용)

산출물
  results/<인스턴스>.sol.json   해
  results/runs.jsonl            실행마다 한 줄 (AI 활용보고서·실행 기록용)
"""
import argparse
import datetime
import json
import os
import subprocess
import sys
import time

from assign import assign_c4
from instance import load
from router import match_groups, route_all
from validator import validate

RUST_BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "router_rs", "target", "release", "router_rs")
SOLVER = "baseline-v0 (group-aware greedy-assign + direction-state A* + reorder + group-length reroute)"


def route_rust(inst, assign, rounds, verbose):
    """배선을 Rust 워커에 맡긴다. 알고리즘은 router.route_all + match_groups 와 같다."""
    if not os.path.exists(RUST_BIN):
        sys.exit("Rust 워커가 없습니다: (cd router_rs && cargo build --release) 로 빌드하거나 --engine py 로 실행하세요")
    req = json.dumps({"instance": inst, "assign": {str(k): v for k, v in assign.items()}, "max_rounds": rounds})
    out = subprocess.run([RUST_BIN], input=req, capture_output=True, text=True, check=True)
    if verbose:
        print(out.stderr, end="")
    res = json.loads(out.stdout)
    routes = {int(k): [tuple(p) for p in v] for k, v in res["routes"].items()}
    return routes, res["failed"], res["rounds"], res["matched"]


def solve(inst, rounds, verbose, engine="rust"):
    log = print if verbose else None
    assign = assign_c4(inst)
    if engine == "rust":
        routes, failed, rnd, matched = route_rust(inst, assign, rounds, verbose)
    else:
        routes, failed, rnd, occ = route_all(inst, assign, max_rounds=rounds, log=log)
        matched = match_groups(inst, occ, routes, assign, log=log) if not failed else 0
    sol = {
        "instance": inst["name"],
        "assign": {str(k): v for k, v in sorted(assign.items())},
        "routes": {str(k): [list(p) for p in v] for k, v in sorted(routes.items())},
    }
    return sol, {"failed": failed, "rounds": rnd, "matched": matched}


def main():
    ap = argparse.ArgumentParser(description="베이스라인 솔버 실행")
    ap.add_argument("instances", nargs="+")
    ap.add_argument("--rounds", type=int, default=20)
    ap.add_argument("--out", default="results")
    ap.add_argument("--engine", choices=["py", "rust"], default="rust", help="배선 엔진 (기본 rust, py 는 기준 구현)")
    ap.add_argument("-v", "--verbose", action="store_true")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    print(f"{'인스턴스':<10} {'유효':<4} {'배선':>7} {'길이':>9} {'bend':>5} {'목적함수':>9} {'시간(s)':>7}  위반")
    all_valid = True
    for path in a.instances:
        inst = load(path)
        t0 = time.time()
        sol, info = solve(inst, a.rounds, a.verbose, a.engine)
        sec = time.time() - t0
        rep = validate(inst, sol)
        m = rep["metrics"]
        all_valid &= rep["valid"]
        with open(os.path.join(a.out, inst["name"] + ".sol.json"), "w", encoding="utf-8") as f:
            json.dump(sol, f)
        record = {
            "ts": datetime.datetime.now().isoformat(timespec="seconds"),
            "solver": SOLVER,
            "engine": a.engine,
            "instance": inst["name"],
            "valid": rep["valid"],
            **m,
            "violations": rep["violation_counts"],
            "failed_nets": info["failed"],
            "rounds": info["rounds"],
            "matched_reroutes": info["matched"],
            "sec": round(sec, 2),
        }
        with open(os.path.join(a.out, "runs.jsonl"), "a", encoding="utf-8") as f:
            f.write(json.dumps(record, ensure_ascii=False) + "\n")
        print(
            f"{inst['name']:<10} {'O' if rep['valid'] else 'X':<4} "
            f"{m['routed']:>3}/{m['nets']:<3} {m['length']:>9.2f} {m['bends']:>5} "
            f"{m['objective']:>9.2f} {sec:>7.2f}  {rep['violation_counts'] or '-'}"
        )
    sys.exit(0 if all_valid else 1)


if __name__ == "__main__":
    main()
