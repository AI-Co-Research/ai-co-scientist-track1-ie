"""배선: 방향 상태 A* + 순차 배선 + 실패 net 앞당겨 재시도 (아이디어 2의 1단계).

탐색 상태는 (x, y, 층, 진입 방향). 진입 방향 -1 은 "이 층에 방금 들어옴"이다.
- 같은 층 이동은 직전 방향과 0° 또는 ±45° 차이만 허용하고, 방향이 바뀌면 bend 가중치를 더한다.
- via 는 같은 (x, y) 에서 한 층 위로만 가며 비용 0 (수직 길이 제외).
- 층별 길이 비율은 목표 총 길이 T* 로 강제한다: 층 길이 ≤ ρ·T*, 총 길이 ≥ T*.
  T* 는 max(팔각 거리, 1/ρ) 에서 시작해 실패하면 늘린다.

혼잡 협상(PathFinder)은 다음 단계에서 이 파일에 더한다.
"""
import heapq
import math
from collections import defaultdict

from assign import group_dprime
from geom import DIRS, EPS, clearances, octile, pt_seg_dist, seg_dist, step_len, turn_ok


class Occupancy:
    """층별 격자 버킷에 배선 선분과 bump 를 넣어 두고 간격 위반을 판정한다."""

    def __init__(self, inst, assign):
        self.L = inst["L"]
        self.d_ww, self.d_wb = clearances(inst)
        self.rw, self.rb = math.ceil(self.d_ww), math.ceil(self.d_wb)
        self.segs = [defaultdict(list) for _ in range(self.L + 1)]
        self.owned = defaultdict(list)  # net -> [(층, 칸, 항목)]  제거용
        self.bumps = [defaultdict(list) for _ in range(self.L + 1)]
        for n in inst["nets"]:
            self._bump(self.L, n["id"], *n["micro"])
        for x, y in inst["dummy_micro"]:
            self._bump(self.L, -1, x, y)
        owner = {c: n for n, c in assign.items()}
        for i, (x, y) in enumerate(inst["c4_candidates"]):
            self._bump(1, owner.get(i, -1), x, y)

    def _bump(self, l, owner, x, y):
        self.bumps[l][(x, y)].append((owner, x, y))

    def seg_ok(self, net, l, ax, ay, bx, by):
        minx, maxx = min(ax, bx), max(ax, bx)
        miny, maxy = min(ay, by), max(ay, by)
        cells, d = self.segs[l], self.d_ww - EPS
        for cx in range(minx - self.rw, maxx + self.rw + 1):
            for cy in range(miny - self.rw, maxy + self.rw + 1):
                for o, px, py, qx, qy in cells.get((cx, cy), ()):
                    if o != net and seg_dist(ax, ay, bx, by, px, py, qx, qy) < d:
                        return False
        cells, d = self.bumps[l], self.d_wb - EPS
        for cx in range(minx - self.rb, maxx + self.rb + 1):
            for cy in range(miny - self.rb, maxy + self.rb + 1):
                for o, px, py in cells.get((cx, cy), ()):
                    if o != net and pt_seg_dist(px, py, ax, ay, bx, by) < d:
                        return False
        return True

    def point_ok(self, net, l, x, y):
        return self.seg_ok(net, l, x, y, x, y)

    def add_path(self, net, path):
        seg_layers = set()
        for a, b in zip(path, path[1:]):
            if a[2] == b[2]:
                self._seg(a[2], net, a[0], a[1], b[0], b[1])
                seg_layers.add(a[2])
        for x, y, l in path:
            if l not in seg_layers:
                self._seg(l, net, x, y, x, y)

    def _seg(self, l, net, ax, ay, bx, by):
        item = (net, ax, ay, bx, by)
        for cx in range(min(ax, bx), max(ax, bx) + 1):
            for cy in range(min(ay, by), max(ay, by) + 1):
                self.segs[l][(cx, cy)].append(item)
                self.owned[net].append((l, (cx, cy), item))

    def remove_path(self, net):
        for l, cell, item in self.owned.pop(net, ()):
            self.segs[l][cell].remove(item)


def astar(inst, occ, net, src, dst, target_len, max_pops=400_000):
    """층 길이 ≤ ρ·target_len 이고 총 길이 ≥ target_len 인 경로 중 비용 최소를 찾는다.
    두 조건이 함께 성립하면 층 길이 ≤ ρ·총 길이가 보장된다.
    상태 = (x, y, 층, 진입 방향, 총 길이 도달 여부)."""
    W, H, L, w = inst["W"], inst["H"], inst["L"], inst["bend_weight"]
    (sx, sy), (tx, ty) = src, dst
    if not occ.point_ok(net, 1, sx, sy):
        return None
    budget = inst["layer_ratio_max"] * target_len + EPS
    need = target_len - EPS

    def h(x, y, tot):
        return max(octile(tx - x, ty - y), target_len - tot)

    # 레이블은 한 번 만들면 바꾸지 않는다: (상태, 부모 레이블, g, 층 길이, 총 길이).
    # 상태의 부모를 덮어쓰면 이미 뻗어 나간 후손의 길이 정보와 경로가 어긋난다.
    start = (sx, sy, 1, -1, need <= 0)
    labels = [(start, -1, 0.0, 0.0, 0.0)]
    best = {start: 0}  # 상태 -> 가장 싼 레이블 번호
    heap = [(h(sx, sy, 0.0), 0.0, 0)]
    pops = 0
    while heap:
        _, _, li = heapq.heappop(heap)
        s, _, g, ll, tot = labels[li]
        if best[s] != li:  # 더 싼 레이블이 나중에 들어왔다
            continue
        pops += 1
        if pops > max_pops:
            return None
        x, y, l, d, done = s
        if done and l == L and x == tx and y == ty:
            path = []
            while li >= 0:
                path.append(labels[li][0][:3])
                li = labels[li][1]
            path.reverse()
            # 방향을 바꾸려고 같은 위치를 다시 지나는 고리는 순환 금지 위반이다.
            return path if len(set(path)) == len(path) else None

        succ = []
        if l < L and occ.point_ok(net, l + 1, x, y):
            succ.append(((x, y, l + 1, -1, done), g, 0.0, tot))
        for nd, (dx, dy) in enumerate(DIRS):
            if d != -1 and not turn_ok(d, nd):
                continue
            nx, ny = x + dx, y + dy
            if not (0 <= nx < W and 0 <= ny < H):
                continue
            st = step_len(nd)
            if ll + st > budget or not occ.seg_ok(net, l, x, y, nx, ny):
                continue
            nt = tot + st
            ng = g + st + (w if d != -1 and nd != d else 0.0)
            succ.append(((nx, ny, l, nd, done or nt >= need), ng, ll + st, nt))
        for ns, ng, nll, nt in succ:
            old = best.get(ns)
            if old is None or ng < labels[old][2] - EPS:
                best[ns] = len(labels)
                labels.append((ns, li, ng, nll, nt))
                heapq.heappush(heap, (ng + h(ns[0], ns[1], nt), -ng, best[ns]))
    return None


def route_net(inst, occ, net, src, dst, min_len=0.0):
    rho = inst["layer_ratio_max"]
    base = octile(dst[0] - src[0], dst[1] - src[1])
    if base == 0 and min_len == 0:  # C4 바로 위가 micro bump: via 만 쌓는다
        return astar(inst, occ, net, src, dst, 0.0)
    # 1/ρ: 한 걸음(≥1)도 한 층에 다 넣을 수 없게 하는 최소 총 길이. min_len: 그룹 길이 목표.
    t0 = max(base, 1.0 / rho, min_len)
    for factor in (1.0, 1.25, 1.6, 2.2):
        path = astar(inst, occ, net, src, dst, t0 * factor)
        if path:
            return path
    return None


def path_len(path):
    return sum(math.hypot(b[0] - a[0], b[1] - a[1]) for a, b in zip(path, path[1:]) if a[2] == b[2])


def group_targets(inst, src, dst):
    """그룹 안 가장 먼 net 의 팔각 거리로 그룹 목표 길이를 추정해, 짧은 net 이
    처음부터 우회하도록 하한을 준다 (공간이 비어 있을 때 우회해야 자리가 있다)."""
    oct_ = {n: octile(dst[n][0] - src[n][0], dst[n][1] - src[n][1]) for n in src}
    gmax = defaultdict(float)
    for n in inst["nets"]:
        gmax[n["group"]] = max(gmax[n["group"]], oct_[n["id"]])
    sizes = defaultdict(int)
    for n in inst["nets"]:
        sizes[n["group"]] += 1
    return {n["id"]: (1 - group_dprime(inst)) * gmax[n["group"]] if sizes[n["group"]] > 1 else 0.0
            for n in inst["nets"]}


def route_all(inst, assign, max_rounds=20, log=None, use_targets=True):
    """모든 net 을 순서대로 배선한다. 실패한 net 은 다음 회차에서 맨 앞으로 옮긴다."""
    cands = inst["c4_candidates"]
    src = {n["id"]: tuple(cands[assign[n["id"]]]) for n in inst["nets"]}
    dst = {n["id"]: tuple(n["micro"]) for n in inst["nets"]}
    order = sorted(src, key=lambda n: octile(dst[n][0] - src[n][0], dst[n][1] - src[n][1]))
    min_len = group_targets(inst, src, dst)
    best = None
    for rnd in range(1, max_rounds + 1):
        occ = Occupancy(inst, assign)
        routes, failed = {}, []
        for n in order:
            path = route_net(inst, occ, n, src[n], dst[n], min_len[n] if use_targets else 0.0)
            if path:
                occ.add_path(n, path)
                routes[n] = path
            else:
                failed.append(n)
        if log:
            log(f"  회차 {rnd}: 실패 {len(failed)} 개 {failed[:10]}")
        if best is None or len(failed) < len(best[1]):
            best = (routes, failed, rnd, occ)
        if not failed:
            break
        order = failed + [n for n in order if n not in failed]
    return best


def match_groups(inst, occ, routes, assign, passes=4, log=None):
    """그룹 길이 매칭 (아이디어 7의 최소판): 짧은 net 을 목표 길이 이상으로 다시 배선한다.

    모든 길이가 [(1-δ')·M, M] 에 있으면 최대 기준 편차 ≤ δ', 평균 기준 편차 ≤ δ'/(1-δ').
    δ' 는 assign.group_dprime 참고."""
    rho = inst["layer_ratio_max"]
    dp = group_dprime(inst)
    cands = inst["c4_candidates"]
    groups = defaultdict(list)
    for n in inst["nets"]:
        groups[n["group"]].append(n)
    changed_total = 0
    for p in range(1, passes + 1):
        changed = 0
        for members in groups.values():
            if len(members) < 2 or any(n["id"] not in routes for n in members):
                continue
            M = max(path_len(routes[n["id"]]) for n in members)
            req = (1 - dp) * M
            for n in members:
                nid = n["id"]
                if path_len(routes[nid]) >= req - EPS:
                    continue
                src, dst = tuple(cands[assign[nid]]), tuple(n["micro"])
                old = routes[nid]
                occ.remove_path(nid)
                new = None
                for factor in (1.0, 1.05, 1.15):
                    new = astar(inst, occ, nid, src, dst, max(req * factor, 1.0 / rho))
                    if new:
                        break
                routes[nid] = new or old
                occ.add_path(nid, routes[nid])
                changed += bool(new)
        changed_total += changed
        if log:
            log(f"  길이 매칭 {p}회차: 재배선 {changed} 개")
        if not changed:
            break
    return changed_total
