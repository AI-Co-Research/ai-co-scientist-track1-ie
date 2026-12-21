"""C4 배정: 비용 오름차순 탐욕 배정 + 밀도 창 검사.

1차: 거리만으로 배정해 그룹별 최대 거리 D 를 구한다.
2차: 거리가 (1-δ')·D 보다 짧은 배정에 벌점을 주어 다시 배정한다.
     그룹 안 거리가 비슷해져 배선 단계의 우회(길이 매칭) 부담이 줄어든다.
아이디어 3(혼잡 보정 배정)과 6(정수계획)이 이 함수를 대체한다.
"""
from collections import defaultdict

from geom import octile

SHORT_PENALTY = 3.0  # 목표보다 짧은 거리 1 당 벌점


def group_dprime(inst):
    """모든 길이가 [(1-δ')·M, M] 이면 최대 기준 편차 ≤ δ', 평균 기준 편차 ≤ δ'/(1-δ').
    δ' = 0.95·δ/(1+δ) 이면 두 기준 모두 δ 이하가 된다."""
    d = inst["group_dev_max"]
    return 0.95 * d / (1 + d)


def assign_c4(inst):
    first = greedy_assign(inst)
    cands = inst["c4_candidates"]
    dist = {n["id"]: octile(n["micro"][0] - cands[first[n["id"]]][0],
                            n["micro"][1] - cands[first[n["id"]]][1]) for n in inst["nets"]}
    gmax, size = defaultdict(float), defaultdict(int)
    for n in inst["nets"]:
        gmax[n["group"]] = max(gmax[n["group"]], dist[n["id"]])
        size[n["group"]] += 1
    req = {n["id"]: (1 - group_dprime(inst)) * gmax[n["group"]] if size[n["group"]] > 1 else 0.0
           for n in inst["nets"]}
    return greedy_assign(inst, lambda nid, d: d + SHORT_PENALTY * max(0.0, req[nid] - d))


def greedy_assign(inst, cost=None):
    W, H = inst["W"], inst["H"]
    q, p = inst["density"]["q"], inst["density"]["p"]
    cands = [tuple(c) for c in inst["c4_candidates"]]
    count = {}  # 창 왼쪽 아래 (wx, wy) -> 선택 수

    def windows(x, y):
        for wx in range(max(0, x - q + 1), min(x, W - q) + 1):
            for wy in range(max(0, y - q + 1), min(y, H - q) + 1):
                yield wx, wy

    cost = cost or (lambda nid, d: d)
    pairs = sorted(
        (cost(n["id"], octile(n["micro"][0] - cx, n["micro"][1] - cy)), n["id"], ci)
        for n in inst["nets"]
        for ci, (cx, cy) in enumerate(cands)
    )
    assign, taken = {}, set()
    for _, nid, ci in pairs:
        if nid in assign or ci in taken:
            continue
        ws = list(windows(*cands[ci]))
        if any(count.get(win, 0) >= p for win in ws):
            continue
        for win in ws:
            count[win] = count.get(win, 0) + 1
        assign[nid] = ci
        taken.add(ci)
    missing = [n["id"] for n in inst["nets"] if n["id"] not in assign]
    if missing:
        raise RuntimeError(f"밀도 제약 때문에 배정하지 못한 net: {missing}")
    return assign
