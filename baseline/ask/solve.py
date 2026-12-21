"""공식 벤치마크 풀이: C4 배정 → 배선(Rust ask_router) → 검증 → 공식 형식으로 저장.

사용법 (baseline/ 에서)
  (cd router_rs && cargo build --release)
  python3 -m ask.solve ../ASK_competition/small/instance_small_1
  python3 -m ask.solve --all ../ASK_competition --out results_ask

산출물
  <out>/<인스턴스>/routing_result.json  공식 형식 해
  <out>/<인스턴스>/summary.json         검증 결과 (기준해 summary.json 과 같은 틀)
  <out>/runs.jsonl                      실행마다 한 줄 (AI 활용보고서·실행 기록용)
"""
import argparse
import collections
import datetime
import heapq
import json
import os
import subprocess
import sys
import time

from geom import octile
from ask.load import instance_dirs, load_instance, load_solution, save_solution
from ask.validate import validate

ASK_BIN = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                       "router_rs", "target", "release", "ask_router")
SOLVER = "ask-baseline-v0 (group-aware greedy-assign + direction-state A* w/ via clearance + reorder + group-length reroute)"
K_NEAREST = 80        # net 마다 볼 C4 후보 수
SHORT_PENALTY = 3.0   # σ 그룹에서 목표보다 짧은 거리 1 당 벌점
EPS_D = 1e-6
BAND_SLACK = 0.8      # 배정 띠는 σ 의 80% 로 잡는다 (실제 배선 길이는 직선거리보다 조금 길다)
M1_PENALTY = 0.5      # m1 걸음 1 당 추가 비용 (층 비율 m1 ≤ ρ 를 여유 있게)


# ---------------- C4 배정 ----------------

def _windows_of(inst):
    xs = sorted({x for x, _ in inst["c4"]})
    ys = sorted({y for _, y in inst["c4"]})
    xi = {x: i for i, x in enumerate(xs)}
    yi = {y: i for i, y in enumerate(ys)}
    q = inst["q"]

    def wins(c):
        i, j = xi[c[0]], yi[c[1]]
        for a in range(max(0, i - q + 1), min(i, len(xs) - q) + 1):
            for b in range(max(0, j - q + 1), min(j, len(ys) - q) + 1):
                yield a, b
    return wins


class _State:
    """배정 진행 상태: 고른 후보, 창별 선택 수. 이분 탐색에서 복사해 시험해 본다."""

    def __init__(self, inst):
        self.inst, self.wins = inst, _windows_of(inst)
        self.count, self.taken, self.assign = collections.Counter(), set(), {}

    def copy(self):
        o = _State.__new__(_State)
        o.inst, o.wins = self.inst, self.wins
        o.count, o.taken, o.assign = self.count.copy(), set(self.taken), dict(self.assign)
        return o

    def try_take(self, name, i):
        if name in self.assign or i in self.taken:
            return False
        ws = list(self.wins(self.inst["c4"][i]))
        if any(self.count[w] >= self.inst["p"] for w in ws):
            return False
        for w in ws:
            self.count[w] += 1
        self.assign[name] = i
        self.taken.add(i)
        return True


def _near(inst, n, k):
    """net 의 가까운 C4 후보 k 개 (거리, 번호) 오름차순."""
    c4 = inst["c4"]
    mx, my = n["micro"]
    return heapq.nsmallest(k, ((octile(c[0] - mx, c[1] - my), i) for i, c in enumerate(c4)))


def _greedy(st, nets, near, cost):
    """(비용, net, 후보) 오름차순 탐욕. 다 채우면 True."""
    pairs = sorted((cost(n, d), n["name"], i) for n in nets for d, i in near[n["name"]])
    for _, name, i in pairs:
        st.try_take(name, i)
    return all(n["name"] in st.assign for n in nets)


def greedy_assign(inst, cost=None, k=K_NEAREST, st=None, nets=None):
    """가까운 후보부터 탐욕 배정 (q×q 후보 창마다 선택 ≤ p).
    micro bump 가 몰려 있으면 밀도 제약 때문에 먼 후보까지 써야 한다: 못 채우면 k 를 두 배로 늘려 다시 한다."""
    cost = cost or (lambda n, d: d)
    st = st or _State(inst)
    nets = nets if nets is not None else inst["nets"]
    while True:
        trial = st.copy()
        near = {n["name"]: _near(inst, n, k) for n in nets}
        if _greedy(trial, nets, near, cost):
            return trial
        if k >= len(inst["c4"]):
            raise RuntimeError("밀도 제약 때문에 배정 못 한 net 이 있다")
        k *= 2


def _band_assign(st, inst, nets, sigma):
    """σ 그룹: 모든 net 을 거리 띠 [D/(1+σ'), D] 에 넣는 가장 작은 D 를 이분 탐색한다.
    띠 밖 후보는 아예 뺀다(벌점만 주면 띠 안 후보가 먼저 찼을 때 가까운 후보로 새어 나간다). σ' = BAND_SLACK·σ 로 배선 우회 여유를 남긴다."""
    k = min(len(inst["c4"]), max(4 * K_NEAREST, 8 * len(nets)))
    near_all = {n["name"]: _near(inst, n, k) for n in nets}
    sa = BAND_SLACK * sigma

    def attempt(D):
        lo = D / (1 + sa)
        near = {nm: [(d, i) for d, i in v if lo - EPS_D <= d <= D] for nm, v in near_all.items()}
        trial = st.copy()
        ok = _greedy(trial, nets, near, lambda n, d: d)
        return trial if ok else None

    # 띠를 아래에서부터 올려 가며 처음 성공하는 D 를 찾는다 (띠가 움직이므로 단조성이 없어 이분 탐색 대신 선형 탐색)
    d0 = max(v[0][0] for v in near_all.values())
    d1 = max(v[-1][0] for v in near_all.values())
    step = max(inst["pitch"]["C4"] / 8, (d1 - d0) / 200)
    D = d0
    while D <= d1 + EPS_D:
        t = attempt(D)
        if t is not None:
            return t
        D += step
    return None


def assign_c4(inst):
    """σ 그룹부터(σ 작은 순) 띠 배정으로 그룹 최대 거리를 줄이고, 나머지 net 은 남은 후보에서 최근접 탐욕.
    σ 그룹을 먼저 하는 이유: 제약 없는 net 이 가까운 후보를 먼저 차지하면 σ 그룹 net 이 멀리 밀려
    그룹 최대 길이가 커지고, 나머지 net 전부를 그만큼 우회시켜야 한다."""
    st = _State(inst)
    by_group = collections.defaultdict(list)
    for n in inst["nets"]:
        by_group[n["group"]].append(n)
    for g in sorted(inst["sigma"], key=lambda g: inst["sigma"][g]):
        if len(by_group.get(g, [])) < 2:
            continue
        t = _band_assign(st, inst, by_group[g], inst["sigma"][g])
        if t is not None:
            st = t
    rest = [n for n in inst["nets"] if n["name"] not in st.assign]
    return greedy_assign(inst, st=st, nets=rest).assign


# ---------------- 배선 요청 / 결과 변환 ----------------

def build_request(inst, assign, rounds):
    g = inst["delta"]
    idx = {n["name"]: i for i, n in enumerate(inst["nets"])}
    gid = {name: k for k, name in enumerate(sorted(inst["groups"]))}
    owner = {assign[n]: idx[n] for n in assign}
    members = collections.defaultdict(list)
    for i, n in enumerate(inst["nets"]):
        members[n["group"]].append(i)
    scw, scv = inst["sc_wire"], inst["sc_via"]
    return {
        "instance": {
            "w": inst["W"] // g + 1, "h": inst["H"] // g + 1, "l": inst["L"],
            "bend": inst["eta"] / g, "m1_pen": M1_PENALTY,
            "clear": {"ww": scw["wire"] / g, "wm": scw["micro"] / g, "wc": scw["C4"] / g, "wv": scw["via"] / g,
                      "vv": scv["via"] / g, "vm": scv["micro"] / g, "vc": scv["C4"] / g},
            "nets": [{"micro": [n["micro"][0] // g, n["micro"][1] // g],
                      "c4": [inst["c4"][assign[n["name"]]][0] // g, inst["c4"][assign[n["name"]]][1] // g],
                      "group": gid[n["group"]]} for n in inst["nets"]],
            "groups": [{"members": members[name], "sigma": inst["sigma"].get(name)} for name in sorted(inst["groups"])],
            "micro_all": [[n["micro"][0] // g, n["micro"][1] // g, idx[n["name"]]] for n in inst["nets"]]
                         + [[x // g, y // g, -1] for x, y in inst["dummies"]],
            "c4_all": [[x // g, y // g, owner.get(i, -1)] for i, (x, y) in enumerate(inst["c4"])],
        },
        "max_rounds": rounds,
    }


def to_polylines(path, L, g):
    """[(x, y, 층)] 격자 경로 → 층별 µm 폴리라인 (직선 구간의 중간점은 뺀다)."""
    layers = [[] for _ in range(L)]
    for x, y, l in path:
        layers[l - 1].append((x * g, y * g))
    out = []
    for pts in layers:
        comp = []
        for p in pts:
            if len(comp) >= 2:
                a, b = comp[-2], comp[-1]
                if (b[0] - a[0]) * (p[1] - b[1]) == (b[1] - a[1]) * (p[0] - b[0]):
                    comp[-1] = p
                    continue
            comp.append(p)
        out.append(comp)
    return out


def route_rust(inst, assign, rounds, verbose):
    if not os.path.exists(ASK_BIN):
        sys.exit("ask_router 가 없습니다: (cd router_rs && cargo build --release)")
    req = json.dumps(build_request(inst, assign, rounds))
    # -v 면 Rust 로그(회차별 실패 수·시간)를 그대로 흘려 보낸다
    out = subprocess.run([ASK_BIN], input=req, stdout=subprocess.PIPE,
                         stderr=None if verbose else subprocess.PIPE, text=True)
    if out.returncode:
        print(out.stderr or "", end="")
    out.check_returncode()
    res = json.loads(out.stdout)
    names = [n["name"] for n in inst["nets"]]
    routes = {names[int(k)]: to_polylines(v, inst["L"], inst["delta"]) for k, v in res["routes"].items()}
    return routes, [names[i] for i in res["failed"]], res["rounds"], res["matched"]


def solve(inst, rounds=20, verbose=False):
    t = time.time()
    assign = assign_c4(inst)
    ta = time.time() - t
    routes, failed, rnd, matched = route_rust(inst, assign, rounds, verbose)
    return routes, {"failed": failed, "rounds": rnd, "matched": matched, "assign_sec": round(ta, 2)}


def main():
    ap = argparse.ArgumentParser(description="공식 벤치마크 베이스라인 풀이")
    ap.add_argument("target", help="인스턴스 폴더, 또는 --all 이면 ASK_competition 폴더")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--rounds", type=int, default=20)
    ap.add_argument("--out", default="results_ask")
    ap.add_argument("-v", "--verbose", action="store_true")
    a = ap.parse_args()
    dirs = instance_dirs(a.target) if a.all else [a.target]
    os.makedirs(a.out, exist_ok=True)
    print(f"{'인스턴스':<10} {'유효':<3} {'배선':>9} {'목적함수':>12} {'기준해':>12} {'차이':>7} {'시간(s)':>7}  위반")
    for d in dirs:
        inst = load_instance(d)
        t = time.time()
        routes, info = solve(inst, a.rounds, a.verbose)
        sec = time.time() - t
        od = os.path.join(a.out, inst["name"])
        os.makedirs(od, exist_ok=True)
        path = os.path.join(od, "routing_result.json")
        save_solution(path, routes)
        res = validate(inst, load_solution(path, inst["L"]))
        summ = {k: v for k, v in res.items() if k not in ("per_net", "violations")}
        json.dump(summ, open(os.path.join(od, "summary.json"), "w"), ensure_ascii=False, indent=1)
        ref = json.load(open(os.path.join(d, "solution", "summary.json")))["metrics"]["objective"]
        m = res["metrics"]
        viol = {**res["placement"]["by_category"], **res["routing"]["by_category"]}
        gap = (m["objective"] - ref) / ref * 100
        print(f"{inst['name']:<10} {'O' if res['feasible'] else 'X':<3} {m['routed']:>4}/{m['nets']:<4} "
              f"{m['objective']:>12,.1f} {ref:>12,.1f} {gap:>+6.1f}% {sec:>7.1f}  {viol or '-'}", flush=True)
        with open(os.path.join(a.out, "runs.jsonl"), "a") as f:
            f.write(json.dumps({
                "ts": datetime.datetime.now().isoformat(timespec="seconds"), "solver": SOLVER,
                "instance": inst["name"], "metrics": m, "reference_objective": ref, "gap_pct": round(gap, 2),
                "violations": viol, "failed_nets": info["failed"], "rounds": info["rounds"],
                "matched_reroutes": info["matched"], "layer_ratio": res["layer_ratio"],
                "group_skew": res["group_skew"], "sec": round(sec, 2),
            }, ensure_ascii=False) + "\n")


if __name__ == "__main__":
    main()
