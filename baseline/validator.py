"""제약 검증기 (아이디어 1의 최소판).

솔버 코드(router.py)와 공유하는 것은 geom.py 의 기하 함수뿐이다.
간격 검사는 격자 버킷 대신 x 정렬 스윕으로 따로 구현해 솔버의 점유 판정과 독립시킨다.

해 JSON
  {"instance": 이름, "assign": {net_id: 후보 번호}, "routes": {net_id: [[x, y, 층], ...]}}
  경로는 배정된 C4 (x, y, 1) 에서 시작해 micro bump (x, y, L) 에서 끝난다.
  한 걸음은 같은 층 8 방향 이웃 이동이거나 같은 (x, y) 에서 한 층 위로의 via 다.

사용법
  python3 validator.py 인스턴스.json 해.json
"""
import json
import sys
from collections import defaultdict

from geom import DIR_INDEX, EPS, clearances, pt_seg_dist, seg_dist, step_len, turn_ok


def validate(inst, sol, max_per_type=20):
    viol, counts = [], defaultdict(int)

    def bad(kind, net, msg):
        counts[kind] += 1
        if counts[kind] <= max_per_type:
            viol.append({"type": kind, "net": net, "detail": msg})

    W, H, L = inst["W"], inst["H"], inst["L"]
    nets = inst["nets"]
    cands = [tuple(c) for c in inst["c4_candidates"]]
    assign = {int(k): v for k, v in sol.get("assign", {}).items()}
    routes = {int(k): v for k, v in sol.get("routes", {}).items()}
    rho, delta, w = inst["layer_ratio_max"], inst["group_dev_max"], inst["bend_weight"]

    # (1) 배정: net 마다 후보 하나, 후보 중복 금지
    used = {}
    for n in nets:
        nid, c = n["id"], assign.get(n["id"])
        if not isinstance(c, int) or not 0 <= c < len(cands):
            bad("assign", nid, "후보 미배정 또는 범위 밖")
            continue
        if c in used:
            bad("assign", nid, f"후보 {c} 를 net {used[c]} 와 중복 사용")
        used[c] = nid

    # (2) 밀도: 모든 q×q 창에서 선택 C4 ≤ p
    q, p = inst["density"]["q"], inst["density"]["p"]
    sel = [cands[c] for c in used]
    for wx in range(0, W - q + 1):
        for wy in range(0, H - q + 1):
            k = sum(1 for x, y in sel if wx <= x < wx + q and wy <= y < wy + q)
            if k > p:
                bad("density", None, f"창 ({wx},{wy}) 에 {k} 개 > {p}")

    # (3)~(5) 경로 형식, 순환, 꺾기 / bend·길이 집계
    per_net = {}
    items = defaultdict(list)  # 층 -> [(net, ax, ay, bx, by)]  점은 a == b
    micro_of = {n["id"]: tuple(n["micro"]) for n in nets}
    for n in nets:
        nid = n["id"]
        path = routes.get(nid)
        if not path:
            bad("route", nid, "경로 없음")
            continue
        path = [tuple(v) for v in path]
        if any(not (0 <= x < W and 0 <= y < H and 1 <= l <= L) for x, y, l in path):
            bad("route", nid, "격자 밖 노드")
            continue
        c = assign.get(nid)
        if isinstance(c, int) and 0 <= c < len(cands) and path[0] != (*cands[c], 1):
            bad("route", nid, f"시작점 {path[0]} ≠ 배정 C4 {(*cands[c], 1)}")
        if path[-1] != (*micro_of[nid], L):
            bad("route", nid, f"끝점 {path[-1]} ≠ micro bump {(*micro_of[nid], L)}")
        if len(set(path)) != len(path):
            bad("cycle", nid, "같은 층 같은 위치 재방문")

        length, bends, prev = 0.0, 0, None
        layer_len = [0.0] * (L + 1)
        seg_layers = set()
        broken = False
        for a, b in zip(path, path[1:]):
            dx, dy, dl = b[0] - a[0], b[1] - a[1], b[2] - a[2]
            if dl == 1 and dx == 0 and dy == 0:  # via: 방향 초기화
                prev = None
                continue
            if dl != 0 or (dx, dy) not in DIR_INDEX:
                bad("step", nid, f"허용되지 않는 이동 {a} → {b}")
                broken = True
                break
            d = DIR_INDEX[(dx, dy)]
            if prev is not None:
                if not turn_ok(prev, d):
                    bad("turn", nid, f"{a} 에서 {45 * min((d - prev) % 8, (prev - d) % 8)}° 꺾기")
                if d != prev:
                    bends += 1
            prev = d
            s = step_len(d)
            length += s
            layer_len[a[2]] += s
            seg_layers.add(a[2])
            items[a[2]].append((nid, a[0], a[1], b[0], b[1]))
        if broken:
            continue
        for x, y, l in path:  # 층 안 이동이 없는 층의 via 위치는 점으로 등록
            if l not in seg_layers:
                items[l].append((nid, x, y, x, y))
        if length > EPS:
            for l in range(1, L + 1):
                if layer_len[l] > rho * length + EPS:
                    bad("layer_ratio", nid, f"층 {l} 비율 {layer_len[l] / length:.3f} > {rho}")
        per_net[nid] = {"length": length, "bends": bends, "layer_len": layer_len[1:]}

    # (6) 간격: 서로 다른 net 의 배선끼리, 배선과 남의 bump
    d_ww, d_wb = clearances(inst)
    bumps = defaultdict(list)
    for n in nets:
        bumps[L].append((n["id"], *n["micro"]))
    for x, y in inst["dummy_micro"]:
        bumps[L].append((-1, x, y))
    for i, (x, y) in enumerate(cands):
        bumps[1].append((used.get(i, -1), x, y))

    for l, segs in items.items():
        segs.sort(key=lambda t: min(t[1], t[3]))
        for i, (ni, ax, ay, bx, by) in enumerate(segs):
            maxx, miny, maxy = max(ax, bx), min(ay, by), max(ay, by)
            for nj, cx, cy, ex, ey in segs[i + 1:]:
                if min(cx, ex) > maxx + d_ww:
                    break
                if ni == nj or min(cy, ey) > maxy + d_ww or max(cy, ey) < miny - d_ww:
                    continue
                dist = seg_dist(ax, ay, bx, by, cx, cy, ex, ey)
                if dist < d_ww - EPS:
                    bad("clear_wire", ni, f"층 {l} net {nj} 와 거리 {dist:.3f} < {d_ww}")
            for owner, px, py in bumps.get(l, ()):
                if owner == ni or abs(px - ax) > d_wb + 2 or abs(py - ay) > d_wb + 2:
                    continue
                dist = pt_seg_dist(px, py, ax, ay, bx, by)
                if dist < d_wb - EPS:
                    bad("clear_bump", ni, f"층 {l} bump ({px},{py}) 소유 {owner} 와 거리 {dist:.3f} < {d_wb}")

    # (7) 그룹 길이 편차: 최대 길이 기준과 평균 기준을 모두 만족해야 한다 (해석 쟁점 5)
    groups = defaultdict(list)
    for n in nets:
        groups[n["group"]].append(per_net.get(n["id"]))
    for g, lens in groups.items():
        if len(lens) < 2 or None in lens:
            continue
        ls = [v["length"] for v in lens]
        mx, mn, mean = max(ls), min(ls), sum(ls) / len(ls)
        if mx <= EPS:
            continue
        dev_max = (mx - mn) / mx
        dev_mean = max(abs(v - mean) for v in ls) / mean
        if max(dev_max, dev_mean) > delta + EPS:
            bad("group_len", None, f"그룹 {g} 편차 (최대 기준 {dev_max:.3f}, 평균 기준 {dev_mean:.3f}) > {delta}")

    total_len = sum(v["length"] for v in per_net.values())
    total_bend = sum(v["bends"] for v in per_net.values())
    return {
        "valid": not counts,
        "violation_counts": dict(counts),
        "violations": viol,
        "metrics": {
            "routed": len(per_net),
            "nets": len(nets),
            "length": round(total_len, 6),
            "bends": total_bend,
            "objective": round(total_len + w * total_bend, 6),
        },
        "per_net": per_net,
    }


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    with open(sys.argv[1], encoding="utf-8") as f:
        inst = json.load(f)
    with open(sys.argv[2], encoding="utf-8") as f:
        sol = json.load(f)
    rep = validate(inst, sol)
    rep.pop("per_net")
    print(json.dumps(rep, ensure_ascii=False, indent=2))
    sys.exit(0 if rep["valid"] else 1)


if __name__ == "__main__":
    main()
