"""공통 기하 함수: 팔각 격자 방향, 45° 꺾기 판정, 선분 간 거리.

좌표는 모두 정수 격자점이고 Δ = 1 로 둔다.
"""
import math

SQRT2 = math.sqrt(2.0)
EPS = 1e-9

# 0..7 은 45° 간격의 진행 방향 (반시계). 홀수 번호가 대각선이다.
DIRS = [(1, 0), (1, 1), (0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1)]
DIR_INDEX = {d: i for i, d in enumerate(DIRS)}


def step_len(d):
    return SQRT2 if d & 1 else 1.0


def turn_ok(a, b):
    """같은 층에서 방향 a → b 전환이 직진 또는 ±45° 이면 True."""
    return (a - b) % 8 in (0, 1, 7)


def octile(dx, dy):
    """장애물을 무시한 팔각 격자 최단거리 (A* 휴리스틱, 하한 계산용)."""
    dx, dy = abs(dx), abs(dy)
    return max(dx, dy) + (SQRT2 - 1.0) * min(dx, dy)


def pt_seg_dist(px, py, ax, ay, bx, by):
    vx, vy = bx - ax, by - ay
    l2 = vx * vx + vy * vy
    if l2 == 0:
        return math.hypot(px - ax, py - ay)
    t = ((px - ax) * vx + (py - ay) * vy) / l2
    t = 0.0 if t < 0 else (1.0 if t > 1 else t)
    return math.hypot(px - ax - t * vx, py - ay - t * vy)


def _orient(ax, ay, bx, by, cx, cy):
    return (bx - ax) * (cy - ay) - (by - ay) * (cx - ax)


def seg_dist(ax, ay, bx, by, cx, cy, dx, dy):
    """선분 AB 와 CD 사이 최소 거리. 정수 좌표라 교차 판정은 정확하다."""
    o1 = _orient(ax, ay, bx, by, cx, cy)
    o2 = _orient(ax, ay, bx, by, dx, dy)
    o3 = _orient(cx, cy, dx, dy, ax, ay)
    o4 = _orient(cx, cy, dx, dy, bx, by)
    if o1 * o2 < 0 and o3 * o4 < 0:  # X 자 교차
        return 0.0
    # 접촉·공선 겹침은 아래 점-선분 거리가 0 으로 잡는다.
    return min(
        pt_seg_dist(ax, ay, cx, cy, dx, dy),
        pt_seg_dist(bx, by, cx, cy, dx, dy),
        pt_seg_dist(cx, cy, ax, ay, bx, by),
        pt_seg_dist(dx, dy, ax, ay, bx, by),
    )


def clearances(inst):
    """(배선-배선, 배선-범프) 최소 중심 거리. 해석 쟁점 1 의 (나) 엄격 해석:
    중심 거리 ≥ 반지름 합 + 최소 간격."""
    ww = inst["wire_width"]
    return (
        ww + inst["min_space"],
        ww / 2 + inst["bump_diameter"] / 2 + inst["min_space"],
    )
