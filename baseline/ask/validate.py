"""공식 벤치마크 해 검증기 (routing_result.json 형식, 단위 µm).

출제 측 검증 코드는 공개되지 않는다. 문제 설명서 제약 (A) 1~8 과 yaml 의 간격 표를 그대로 구현했다.
기준해 9 개가 모두 위반 0 이고, 목적함수가 summary.json 과 일치하는 것으로 해석을 확인했다.

간격 규칙 (중심점·중심선 기준, 최소 간격과 같은 거리는 허용)
  배선 ↔ 배선(다른 net, 같은 층)            sc_wire.wire
  배선 ↔ micro/dummy bump (최상층)           sc_wire.micro
  배선 ↔ C4 후보 전부 (최하층, 안 고른 후보도 dummy) sc_wire.C4
  배선 ↔ via (그 via 가 닿는 층, 다른 net)    sc_wire.via
  via ↔ via (닿는 층이 겹치고 위치가 다르면 같은 net 도) sc_via.via
  via ↔ micro/dummy bump (최상층에 닿는 via)  sc_via.micro
  via ↔ C4 후보 전부 (최하층에 닿는 via)      sc_via.C4
층 길이 비율은 전체 net 합으로 잰다: Σ 층 l 길이 / Σ 전체 길이 ≤ ρ_l.
배선은 자기 net 의 단자·via 와의 간격을 보지 않는다(단자에서 출발·도착하므로).
via 는 자기 단자와도 간격을 지켜야 한다(엄격 해석. 기준해 9 개 모두 이를 만족: via-own-* 최소값 참고).

사용법
  python3 -m ask.validate <인스턴스 폴더> [해.json]      # 해 생략 시 기준해
  python3 -m ask.validate --all ../ASK_competition         # 9 개 기준해 일괄
"""
import argparse
import collections
import csv
import json
import math
import os
import sys

from geom import pt_seg_dist, seg_dist
from ask.load import instance_dirs, load_instance, load_solution

EPS = 1e-6
CELL = 64  # 공간 해시 칸 크기 (µm). 간격 최대값(28)보다 크면 된다.


class Hash:
    """칸 단위 공간 해시. 항목은 bbox 가 걸치는 모든 칸에 넣는다."""

    def __init__(self):
        self.cells = collections.defaultdict(list)

    def _range(self, x0, y0, x1, y1, pad):
        for cx in range(int((x0 - pad) // CELL), int((x1 + pad) // CELL) + 1):
            for cy in range(int((y0 - pad) // CELL), int((y1 + pad) // CELL) + 1):
                yield cx, cy

    def add(self, item, x0, y0, x1, y1):
        for c in self._range(min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1), 0):
            self.cells[c].append(item)

    def query(self, x0, y0, x1, y1, pad):
        seen = set()
        for c in self._range(min(x0, x1), min(y0, y1), max(x0, x1), max(y0, y1), pad):
            for it in self.cells.get(c, ()):
                if id(it) not in seen:
                    seen.add(id(it))
                    yield it


def _dir(a, b):
    dx, dy = b[0] - a[0], b[1] - a[1]
    if dx == 0 and dy == 0:
        return None
    if dx != 0 and dy != 0 and abs(dx) != abs(dy):
        return "bad"
    return math.atan2(dy, dx)


def _turn_deg(a, b):
    t = abs(math.degrees(a - b)) % 360
    return round(min(t, 360 - t))


def validate(inst, routes, density_mode="index"):
    L, W, H, delta = inst["L"], inst["W"], inst["H"], inst["delta"]
    scw, scv = inst["sc_wire"], inst["sc_via"]
    nets = {n["name"]: n for n in inst["nets"]}
    c4set = {p: i for i, p in enumerate(inst["c4"])}
    viol = collections.defaultdict(list)
    mind = {}  # 범주별 관측 최소 거리 (여유 확인용)

    def note(cat, d):
        if d < mind.get(cat, (math.inf,))[0]:
            mind[cat] = (d,)

    def bad(cat, msg):
        viol[cat].append(msg)

    # ---------- 1. 배정 + 연결성 + 기하 ----------
    per_net = {}
    chosen = {}  # net → C4 좌표
    for name in nets:
        if name not in routes:
            bad("missing_net", name)
    for name in routes:
        if name not in nets:
            bad("unknown_net", name)
    for name, layers in routes.items():
        if name not in nets:
            continue
        if len(layers) != L or any(len(pl) < 1 for pl in layers):
            bad("connectivity", f"{name}: 층 {L} 개 모두 필요")
            continue
        s = layers[0][0]
        if s not in c4set:
            bad("c4_assign", f"{name}: 시작점 {s} 가 C4 후보가 아님")
        else:
            chosen[name] = s
        if layers[-1][-1] != nets[name]["micro"]:
            bad("connectivity", f"{name}: 끝점 {layers[-1][-1]} ≠ micro bump {nets[name]['micro']}")
        for l in range(L - 1):
            if layers[l][-1] != layers[l + 1][0]:
                bad("connectivity", f"{name}: m{l+1} 끝 {layers[l][-1]} ≠ m{l+2} 시작 {layers[l+1][0]}")
        lens, bends = [], 0
        for l, pl in enumerate(layers):
            ln, prev, pts = 0.0, None, set()
            for a, b in zip(pl, pl[1:]):
                for (x, y) in (a, b):
                    if not (0 <= x <= W and 0 <= y <= H):
                        bad("bounds", f"{name} m{l+1}: {(x, y)}")
                    if x % delta or y % delta:
                        bad("grid", f"{name} m{l+1}: {(x, y)} 가 Δ 격자 밖")
                d = _dir(a, b)
                if d is None:
                    continue
                if d == "bad":
                    bad("direction", f"{name} m{l+1}: {a}→{b} 가 8 방향이 아님")
                    continue
                ln += math.dist(a, b)
                # 층 안 순환: Δ 단위로 펼친 격자점이 겹치면 안 된다
                n = max(abs(b[0] - a[0]), abs(b[1] - a[1])) // delta
                sx, sy = (b[0] - a[0]) // n, (b[1] - a[1]) // n
                for k in range(0 if not pts else 1, n + 1):
                    q = (a[0] + k * sx, a[1] + k * sy)
                    if q in pts:
                        bad("cycle", f"{name} m{l+1}: {q} 재방문")
                    pts.add(q)
                if prev is not None:
                    t = _turn_deg(prev, d)
                    if t == 45:
                        bends += 1
                    elif t != 0:
                        bad("turn", f"{name} m{l+1}: {a} 에서 {t}° 꺾기")
                prev = d
            lens.append(ln)
        tot = sum(lens)
        per_net[name] = {"length": tot, "bends": bends, "layers": lens}

    # 같은 C4 중복
    used = collections.defaultdict(list)
    for n, p in chosen.items():
        used[p].append(n)
    for p, ns in used.items():
        if len(ns) > 1:
            bad("c4_duplicate", f"{p}: {ns}")

    # 층 길이 비율: 전체 net 합 기준 (기준해의 LAYER_M1 행과 같은 정의. net 별로 보면 기준해도 어긴다)
    tl_all = sum(v["length"] for v in per_net.values())
    layer_ratio = {}
    for l, r in inst["rho"].items():
        ll = sum(v["layers"][l - 1] for v in per_net.values())
        layer_ratio[f"m{l}"] = round(ll / tl_all, 4) if tl_all else 0.0
        if tl_all > 0 and ll / tl_all > r + EPS:
            bad("layer_ratio", f"m{l}: {ll:.1f}/{tl_all:.1f} = {ll/tl_all:.4f} > {r}")

    # ---------- 2. 밀도: q×q 창 안 선택 C4 ≤ p ----------
    pc, q, pmax = inst["pitch"]["C4"], inst["q"], inst["p"]
    xs = sorted({x for x, _ in inst["c4"]})
    ys = sorted({y for _, y in inst["c4"]})
    xi = {x: i for i, x in enumerate(xs)}
    yi = {y: i for i, y in enumerate(ys)}
    cnt = collections.Counter((xi[x], yi[y]) for x, y in used)
    worst = 0
    for i in range(max(1, len(xs) - q + 1)):
        for j in range(max(1, len(ys) - q + 1)):
            c = sum(cnt.get((i + a, j + b), 0) for a in range(q) for b in range(q))
            worst = max(worst, c)
            if c > pmax:
                bad("density", f"창 ({xs[i]},{ys[j]}) 에 {c} > {pmax}")
    if any(xs[k + 1] - xs[k] != pc for k in range(len(xs) - 1)) or any(ys[k + 1] - ys[k] != pc for k in range(len(ys) - 1)):
        bad("density", "C4 후보가 균일 격자가 아님: 창 정의 재확인 필요")

    # ---------- 3. 그룹 길이 편차 (max-min)/min ≤ σ ----------
    grp = collections.defaultdict(list)
    for name, v in per_net.items():
        grp[nets[name]["group"]].append(v["length"])
    skew = {}
    for g, ls in grp.items():
        if min(ls) > 0:
            skew[g] = (max(ls) - min(ls)) / min(ls)
        if g in inst["sigma"] and skew.get(g, math.inf) > inst["sigma"][g] + EPS:
            bad("group_skew", f"{g}: {skew.get(g, math.inf):.4f} > {inst['sigma'][g]}")

    # ---------- 4. 간격 ----------
    segs = [Hash() for _ in range(L)]
    vias_h = Hash()
    vias = []  # (net, k, p): 층 k(0-기준) 와 k+1 을 잇는 via
    for name, layers in routes.items():
        if name not in nets or len(layers) != L:
            continue
        for l, pl in enumerate(layers):
            for a, b in zip(pl, pl[1:]):
                if a != b:
                    it = (name, a, b)
                    segs[l].add(it, a[0], a[1], b[0], b[1])
        for k in range(L - 1):
            v = (name, k, layers[k][-1])
            vias.append(v)
            vias_h.add(v, *v[2], *v[2])

    bumps_top = Hash()
    for n in inst["nets"]:
        bumps_top.add(("micro", n["name"], n["micro"]), *n["micro"], *n["micro"])
    for p in inst["dummies"]:
        bumps_top.add(("dummy", None, p), *p, *p)
    # 고르지 않은 C4 후보도 dummy C4 로 남는다(문제 설명서). 기준해도 이 간격을 지킨다.
    c4_h = Hash()
    owner = {p: n for n, p in chosen.items()}
    for p in inst["c4"]:
        c4_h.add((owner.get(p), p), *p, *p)

    ww, wm, wc, wv = scw["wire"], scw["micro"], scw["C4"], scw["via"]
    vv, vm, vc = scv["via"], scv["micro"], scv["C4"]
    pad = max(ww, wm, wc, wv, vv, vm, vc)

    for l in range(L):
        done = set()
        allsegs = {id(it): it for cell in segs[l].cells.values() for it in cell}
        for it in allsegs.values():
            name, a, b = it
            # 배선 ↔ 배선
            for jt in segs[l].query(a[0], a[1], b[0], b[1], ww):
                if jt[0] == name or (id(jt), id(it)) in done:
                    continue
                done.add((id(it), id(jt)))
                d = seg_dist(*a, *b, *jt[1], *jt[2])
                note("wire-wire", d)
                if d < ww - EPS:
                    bad("clear_wire_wire", f"m{l+1} {name}↔{jt[0]} {d:.2f} < {ww}")
            # 배선 ↔ micro/dummy (최상층)
            if l == L - 1:
                for kind, nm, p in bumps_top.query(a[0], a[1], b[0], b[1], wm):
                    if nm == name:
                        continue
                    d = pt_seg_dist(*p, *a, *b)
                    note(f"wire-{kind}", d)
                    if d < wm - EPS:
                        bad("clear_wire_micro", f"{name} ↔ {kind} {nm or p} {d:.2f} < {wm}")
            # 배선 ↔ C4 (최하층)
            if l == 0:
                for nm, p in c4_h.query(a[0], a[1], b[0], b[1], wc):
                    if nm == name:
                        continue
                    d = pt_seg_dist(*p, *a, *b)
                    note("wire-C4" if nm else "wire-C4dummy", d)
                    if d < wc - EPS:
                        bad("clear_wire_c4", f"{name} ↔ C4 {nm or p} {d:.2f} < {wc}")
            # 배선 ↔ via (via 가 닿는 층 = k, k+1)
            for nm, k, p in vias_h.query(a[0], a[1], b[0], b[1], wv):
                if nm == name or l not in (k, k + 1):
                    continue
                d = pt_seg_dist(*p, *a, *b)
                note("wire-via", d)
                if d < wv - EPS:
                    bad("clear_wire_via", f"m{l+1} {name} ↔ via {nm}@m{k+1}-{k+2} {d:.2f} < {wv}")

    for v in vias:
        name, k, p = v
        for w in vias_h.query(*p, *p, vv):
            if w is v or id(w) < id(v):
                continue
            if w[2] == p and w[0] == name:
                continue  # 같은 net 의 적층 via
            if abs(w[1] - k) > 1:
                continue  # 닿는 층이 겹치지 않는 via (예: m1-2 와 m3-4). 기준해도 같은 XY 에 둔다
            d = math.dist(p, w[2])
            note("via-via", d)
            if d < vv - EPS:
                bad("clear_via_via", f"{name}@m{k+1}-{k+2} ↔ {w[0]}@m{w[1]+1}-{w[1]+2} {d:.2f} < {vv}")
        if k + 1 == L - 1:  # 최상층에 닿는 via
            for kind, nm, bp in bumps_top.query(*p, *p, vm):
                d = math.dist(p, bp)
                note("via-own-micro" if nm == name else f"via-{kind}", d)
                if d < vm - EPS:
                    bad("clear_via_micro", f"{name} via ↔ {kind} {nm or bp} {d:.2f} < {vm}")
        if k == 0:  # 최하층에 닿는 via
            for nm, bp in c4_h.query(*p, *p, vc):
                d = math.dist(p, bp)
                note("via-own-C4" if nm == name else ("via-C4" if nm else "via-C4dummy"), d)
                if d < vc - EPS:
                    bad("clear_via_c4", f"{name} via ↔ C4 {nm or bp} {d:.2f} < {vc}")

    # ---------- 결과 ----------
    tl = sum(v["length"] for v in per_net.values())
    tb = sum(v["bends"] for v in per_net.values())
    placement_cats = {"c4_assign", "c4_duplicate", "density"}
    by = {k: len(v) for k, v in viol.items()}
    total = sum(by.values())
    return {
        "instance": inst["name"],
        "feasible": total == 0,
        "total_violations": total,
        "metrics": {"total_routing_length": round(tl, 4), "total_bends": tb,
                    "objective": round(tl + inst["eta"] * tb, 4), "eta": inst["eta"],
                    "routed": len(per_net), "nets": len(nets)},
        "placement": {"by_category": {k: v for k, v in by.items() if k in placement_cats}},
        "routing": {"by_category": {k: v for k, v in by.items() if k not in placement_cats}},
        "density_max": worst,
        "layer_ratio": layer_ratio,
        "group_skew": {g: round(s, 4) for g, s in sorted(skew.items())},
        "min_distance": {k: round(v[0], 3) for k, v in sorted(mind.items())},
        "violations": {k: v[:20] for k, v in viol.items()},
        "per_net": per_net,
    }


def inst_names(inst):
    return {n["name"] for n in inst["nets"]}


def compare_reference(inst, res):
    """기준해 routing_metrics.csv / summary.json 과 net 별 길이·bend 를 대조한다."""
    sol = os.path.join(inst["dir"], "solution")
    diff = 0
    for r in csv.DictReader(open(os.path.join(sol, "routing_metrics.csv"))):
        if r["netname"] not in inst_names(inst):
            continue  # TOTAL, GROUP_*, LAYER_* 요약 행
        v = res["per_net"].get(r["netname"])
        if v is None or abs(v["length"] - float(r["routing_length"])) > 1e-3 or v["bends"] != int(r["bend_count"]):
            diff += 1
    ref = json.load(open(os.path.join(sol, "summary.json")))["metrics"]
    return diff, ref


def main():
    ap = argparse.ArgumentParser(description="공식 벤치마크 해 검증기")
    ap.add_argument("target", help="인스턴스 폴더, 또는 --all 이면 ASK_competition 폴더")
    ap.add_argument("solution", nargs="?", help="routing_result.json (생략 시 기준해)")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--json", action="store_true", help="결과 JSON 출력 (per_net 제외)")
    a = ap.parse_args()
    dirs = instance_dirs(a.target) if a.all else [a.target]
    ok = True
    for d in dirs:
        inst = load_instance(d)
        path = a.solution or os.path.join(d, "solution", "routing_result.json")
        res = validate(inst, load_solution(path, inst["L"]))
        ok &= res["feasible"]
        if a.json:
            print(json.dumps({k: v for k, v in res.items() if k != "per_net"}, ensure_ascii=False, indent=1))
            continue
        m = res["metrics"]
        line = f"{inst['name']:<10} {'O' if res['feasible'] else 'X'}  obj {m['objective']:>12,.2f}  len {m['total_routing_length']:>12,.2f}  bends {m['total_bends']:>5}"
        if not a.solution:
            diff, ref = compare_reference(inst, res)
            line += f"  | 기준 obj {ref['objective']:>12,.2f}  net 불일치 {diff}"
        print(line)
        if not res["feasible"]:
            print("   위반:", {**res["placement"]["by_category"], **res["routing"]["by_category"]})
            for k, v in res["violations"].items():
                print(f"   {k}: {v[:3]}")
        print("   최소거리:", res["min_distance"])
        print("   밀도최대", res["density_max"], "/", inst["p"], " 층비율", res["layer_ratio"], "/", inst["rho"],
              " skew", {g: s for g, s in res["group_skew"].items() if g in inst["sigma"]}, "/", inst["sigma"])
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
