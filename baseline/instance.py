"""임시 인스턴스 형식과 합성 인스턴스 생성기.

공식 입출력 형식이 공개되면 load() 만 바꾼다.

인스턴스 JSON
  W, H, L               격자 가로·세로·층 수. 층 1 = 최하층(C4), 층 L = 최상층(micro bump)
  bend_weight           목적함수 bend 가중치 w
  wire_width, bump_diameter, min_space   간격 계산용 (geom.clearances)
  density {q, p}        q×q 격자점 창 안의 선택 C4 ≤ p
  group_dev_max         그룹 길이 상대 편차 상한 δ
  layer_ratio_max       net 별 층 길이 / 총 길이 상한 ρ
  nets [{id, micro:[x,y], group}]
  dummy_micro [[x,y]]   최상층 dummy bump
  c4_candidates [[x,y]] 최하층 C4 후보 (선택 안 된 후보는 dummy bump)

사용법
  python3 instance.py --all --out instances      # 규모별 3개씩 9개
  python3 instance.py --size small --seed 1 --out instances
"""
import argparse
import json
import math
import os
import random

SIZES = {
    "small": dict(W=24, H=24, L=3, N=12, rho=0.6),
    "medium": dict(W=40, H=40, L=3, N=36, rho=0.6),
    "large": dict(W=64, H=64, L=4, N=80, rho=0.5),
}


def load(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def generate(size, seed):
    cfg = SIZES[size]
    rng = random.Random(f"{size}-{seed}")
    W, H, L, N = cfg["W"], cfg["H"], cfg["L"], cfg["N"]
    cx, cy = W // 2, H // 2

    # micro bump: 중앙에 피치 2 정사각 배열, 남는 자리는 dummy bump
    k = math.ceil(math.sqrt(N / 0.8))
    x0, y0 = cx - (k - 1), cy - (k - 1)
    micro = [(x0 + 2 * i, y0 + 2 * j) for i in range(k) for j in range(k)]
    rng.shuffle(micro)
    net_pos, dummy = micro[:N], micro[N:]

    # C4 후보: 더 넓은 영역에 피치 3 배열, 그중 1.6N 개를 무작위 선택 (fan-out 유도)
    m = math.ceil(math.sqrt(2.2 * N))
    gx0, gy0 = cx - 3 * (m - 1) // 2, cy - 3 * (m - 1) // 2
    grid = [(gx0 + 3 * i, gy0 + 3 * j) for i in range(m) for j in range(m)]
    grid = [(x, y) for x, y in grid if 0 <= x < W and 0 <= y < H]
    cands = sorted(rng.sample(grid, min(len(grid), math.ceil(1.6 * N))))

    # 그룹: 위치가 가까운 net 4 개씩
    order = sorted(range(N), key=lambda i: (net_pos[i][1], net_pos[i][0]))
    group = {n: idx // 4 for idx, n in enumerate(order)}

    return {
        "name": f"{size}_{seed}",
        "W": W, "H": H, "L": L,
        "bend_weight": 0.5,
        "wire_width": 0.4, "bump_diameter": 0.6, "min_space": 0.5,
        "density": {"q": 7, "p": 5},
        "group_dev_max": 0.35,
        "layer_ratio_max": cfg["rho"],
        "nets": [{"id": i, "micro": list(net_pos[i]), "group": group[i]} for i in range(N)],
        "dummy_micro": [list(p) for p in sorted(dummy)],
        "c4_candidates": [list(p) for p in cands],
    }


def save(inst, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, inst["name"] + ".json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(inst, f, ensure_ascii=False)
    return path


def main():
    ap = argparse.ArgumentParser(description="합성 인스턴스 생성")
    ap.add_argument("--size", choices=SIZES)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--all", action="store_true", help="small/medium/large × seed 1~3")
    ap.add_argument("--out", default="instances")
    a = ap.parse_args()
    jobs = [(s, k) for s in SIZES for k in (1, 2, 3)] if a.all else [(a.size or "small", a.seed)]
    for s, k in jobs:
        print(save(generate(s, k), a.out))


if __name__ == "__main__":
    main()
