"""공식 벤치마크(ASK_competition) 인스턴스와 해 파일 읽기.

인스턴스 폴더 구조
  <dir>/problem/input_<tier>_<k>.yaml, micro_bump.csv, C4_candidate.csv
  <dir>/solution/routing_result.json (기준해)

층 번호: m1 = C4 쪽(최하층), mL = micro bump 쪽(최상층).
README.txt 에는 반대로 적혀 있지만 기준해 9 개 모두 m1 이 C4 에서 시작하고 m4 가 micro bump 에서 끝난다.
"""
import csv
import glob
import json
import os


def _scalar(s):
    s = s.strip()
    if s in ("null", "~", ""):
        return None
    if len(s) >= 2 and s[0] == s[-1] and s[0] in "\"'":
        return s[1:-1]
    for cast in (int, float):
        try:
            return cast(s)
        except ValueError:
            pass
    return s


def parse_yaml(text):
    """공식 yaml 에 쓰인 부분집합만 읽는다: 들여쓰기 맵, '- ' 리스트, 스칼라, # 주석."""
    lines = []
    for raw in text.splitlines():
        if raw.lstrip().startswith("#") or not raw.strip():
            continue
        # 따옴표 밖의 주석 제거
        out, q = [], None
        for ch in raw:
            if q:
                q = None if ch == q else q
            elif ch in "\"'":
                q = ch
            elif ch == "#":
                break
            out.append(ch)
        line = "".join(out).rstrip()
        if line.strip():
            lines.append((len(line) - len(line.lstrip()), line.strip()))

    def block(i, indent):
        if lines[i][1].startswith("- "):
            items = []
            while i < len(lines) and lines[i][0] == indent and lines[i][1].startswith("- "):
                items.append(_scalar(lines[i][1][2:]))
                i += 1
            return items, i
        d = {}
        while i < len(lines) and lines[i][0] == indent:
            key, _, val = lines[i][1].partition(":")
            i += 1
            if val.strip():
                d[key.strip()] = _scalar(val)
            elif i < len(lines) and lines[i][0] > indent:
                d[key.strip()], i = block(i, lines[i][0])
            else:
                d[key.strip()] = None
        return d, i

    return block(0, lines[0][0])[0]


def load_instance(d):
    """인스턴스 폴더 → 내부 표현(dict). 좌표는 µm 정수."""
    d = d.rstrip("/")
    prob = os.path.join(d, "problem")
    cfg = parse_yaml(open(glob.glob(os.path.join(prob, "*.yaml"))[0]).read())
    lay, spec, sig, rt = cfg["layout"], cfg["spec"], cfg["signal"], cfg["routing"]
    L = lay["L"]

    nets, dummies = [], []
    for r in csv.DictReader(open(os.path.join(prob, "micro_bump.csv"))):
        p = (int(r["micro_x"]), int(r["micro_y"]))
        if r["group"] == "dummy":
            dummies.append(p)
        else:
            nets.append({"name": f"{r['group']}_{r['micro_id']}", "group": r["group"], "micro": p})
    c4 = [(int(r["C4_x"]), int(r["C4_y"])) for r in csv.DictReader(open(os.path.join(prob, "C4_candidate.csv")))]

    rho = {int(k[1:]): v for k, v in (rt.get("rho") or {}).items() if v is not None}
    sigma = {k: v for k, v in (rt.get("sigma") or {}).items() if v is not None}
    return {
        "name": os.path.basename(d).replace("instance_", ""),
        "dir": d,
        "W": lay["W"], "H": lay["H"], "L": L,
        "delta": spec["delta"],
        "d": {"micro": spec["d_micro"], "C4": spec["d_C4"], "via": spec["d_via"], "wire": spec["delta"]},
        "pitch": {"micro": spec["sc"]["micro"], "C4": spec["sc"]["C4"]},
        "sc_via": dict(spec["sc_via"]),     # via ↔ micro / C4 / via  (중심 간 최소 거리)
        "sc_wire": dict(spec["sc_wire"]),   # 배선 중심선 ↔ micro / C4 / via / wire
        "eta": cfg["eta"],
        "q": cfg["placement"]["q"], "p": cfg["placement"]["p"], "phi": cfg["placement"].get("phi"),
        "rho": rho,          # {층 번호: 상한}, 없는 층은 제약 없음
        "sigma": sigma,      # {그룹: 상한}, (max-min)/min
        "groups": {k: v for k, v in sig.items() if k.startswith("G") and k[1:].isdigit()},
        "nets": nets,
        "dummies": dummies,
        "c4": c4,
    }


def load_solution(path, L):
    """routing_result.json → {net 이름: [층1 폴리라인, ..., 층L 폴리라인]} (좌표는 정수 튜플)."""
    out = {}
    for e in json.load(open(path)):
        layers = []
        for l in range(1, L + 1):
            pts = e.get(f"m{l}") or []
            layers.append([(int(round(x)), int(round(y))) for x, y in pts])
        out[e["netname"]] = layers
    return out


def save_solution(path, routes):
    """{net: [층1 폴리라인, ...]} → 공식 routing_result.json 형식."""
    rows = []
    for name in sorted(routes):
        e = {"netname": name}
        for l in range(len(routes[name]), 0, -1):
            e[f"m{l}"] = [[float(x), float(y)] for x, y in routes[name][l - 1]]
        rows.append(e)
    with open(path, "w") as f:
        json.dump(rows, f)


def instance_dirs(root):
    return sorted(glob.glob(os.path.join(root, "*", "instance_*")))
