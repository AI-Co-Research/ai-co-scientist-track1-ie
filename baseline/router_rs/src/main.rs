//! 배선 워커: router.py 의 route_all + match_groups 를 Rust 로 옮긴 것.
//!
//! 입력 (stdin JSON):  {"instance": {...}, "assign": {"net_id": 후보 번호}, "max_rounds": 20}
//! 출력 (stdout JSON): {"routes": {"net_id": [[x, y, 층], ...]}, "failed": [...], "rounds": n, "matched": k}
//!
//! 알고리즘과 탐색 순서는 router.py 와 같다. 배정과 검증은 Python 쪽에 남긴다.

use serde::Deserialize;
use serde_json::json;
use std::cmp::Ordering;
use std::collections::{BinaryHeap, HashMap, HashSet};
use std::io::Read;

const EPS: f64 = 1e-9;
const SQRT2: f64 = std::f64::consts::SQRT_2;
const DIRS: [(i32, i32); 8] = [(1, 0), (1, 1), (0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1)];
const MAX_POPS: usize = 400_000;

#[derive(Deserialize)]
struct Net {
    id: i64,
    micro: [i32; 2],
    group: i64,
}

#[derive(Deserialize)]
struct Inst {
    #[serde(rename = "W")]
    w: i32,
    #[serde(rename = "H")]
    h: i32,
    #[serde(rename = "L")]
    l: usize,
    bend_weight: f64,
    wire_width: f64,
    bump_diameter: f64,
    min_space: f64,
    group_dev_max: f64,
    layer_ratio_max: f64,
    nets: Vec<Net>,
    dummy_micro: Vec<[i32; 2]>,
    c4_candidates: Vec<[i32; 2]>,
}

#[derive(Deserialize)]
struct Request {
    instance: Inst,
    assign: HashMap<String, usize>,
    #[serde(default = "default_rounds")]
    max_rounds: usize,
}

fn default_rounds() -> usize {
    20
}

type Node = (i32, i32, usize);

// ---------- 기하 (geom.py 와 같은 공식) ----------

fn step_len(d: usize) -> f64 {
    if d & 1 == 1 { SQRT2 } else { 1.0 }
}

fn turn_ok(a: usize, b: usize) -> bool {
    matches!((a + 8 - b) % 8, 0 | 1 | 7)
}

fn octile(dx: i32, dy: i32) -> f64 {
    let (dx, dy) = (dx.abs() as f64, dy.abs() as f64);
    dx.max(dy) + (SQRT2 - 1.0) * dx.min(dy)
}

fn pt_seg(px: f64, py: f64, ax: f64, ay: f64, bx: f64, by: f64) -> f64 {
    let (vx, vy) = (bx - ax, by - ay);
    let l2 = vx * vx + vy * vy;
    if l2 == 0.0 {
        return (px - ax).hypot(py - ay);
    }
    let t = (((px - ax) * vx + (py - ay) * vy) / l2).clamp(0.0, 1.0);
    (px - ax - t * vx).hypot(py - ay - t * vy)
}

fn orient(a: (i64, i64), b: (i64, i64), c: (i64, i64)) -> i64 {
    (b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0)
}

fn seg_dist(s: [i32; 4], t: [i32; 4]) -> f64 {
    let p = |x: i32, y: i32| (x as i64, y as i64);
    let (a, b, c, d) = (p(s[0], s[1]), p(s[2], s[3]), p(t[0], t[1]), p(t[2], t[3]));
    if orient(a, b, c) * orient(a, b, d) < 0 && orient(c, d, a) * orient(c, d, b) < 0 {
        return 0.0;
    }
    let f = |v: i32| v as f64;
    pt_seg(f(s[0]), f(s[1]), f(t[0]), f(t[1]), f(t[2]), f(t[3]))
        .min(pt_seg(f(s[2]), f(s[3]), f(t[0]), f(t[1]), f(t[2]), f(t[3])))
        .min(pt_seg(f(t[0]), f(t[1]), f(s[0]), f(s[1]), f(s[2]), f(s[3])))
        .min(pt_seg(f(t[2]), f(t[3]), f(s[0]), f(s[1]), f(s[2]), f(s[3])))
}

// ---------- 점유 상태 ----------

#[derive(Clone, Copy, PartialEq)]
struct Seg {
    net: i64,
    s: [i32; 4],
}

struct Occ {
    w: i32,
    h: i32,
    d_ww: f64,
    d_wb: f64,
    rw: i32,
    rb: i32,
    segs: Vec<Vec<Vec<Seg>>>,            // [층][칸]
    bumps: Vec<Vec<Vec<(i64, i32, i32)>>>, // [층][칸] (소유 net, x, y)
    owned: HashMap<i64, Vec<(usize, usize, Seg)>>,
}

impl Occ {
    fn new(inst: &Inst, assign: &HashMap<i64, usize>) -> Self {
        let d_ww = inst.wire_width + inst.min_space;
        let d_wb = inst.wire_width / 2.0 + inst.bump_diameter / 2.0 + inst.min_space;
        let cells = (inst.w * inst.h) as usize;
        let mut o = Occ {
            w: inst.w,
            h: inst.h,
            d_ww,
            d_wb,
            rw: d_ww.ceil() as i32,
            rb: d_wb.ceil() as i32,
            segs: vec![vec![Vec::new(); cells]; inst.l + 1],
            bumps: vec![vec![Vec::new(); cells]; inst.l + 1],
            owned: HashMap::new(),
        };
        for n in &inst.nets {
            o.add_bump(inst.l, n.id, n.micro);
        }
        for d in &inst.dummy_micro {
            o.add_bump(inst.l, -1, *d);
        }
        let owner: HashMap<usize, i64> = assign.iter().map(|(n, c)| (*c, *n)).collect();
        for (i, c) in inst.c4_candidates.iter().enumerate() {
            o.add_bump(1, *owner.get(&i).unwrap_or(&-1), *c);
        }
        o
    }

    fn cell(&self, x: i32, y: i32) -> Option<usize> {
        (x >= 0 && y >= 0 && x < self.w && y < self.h).then(|| (y * self.w + x) as usize)
    }

    fn add_bump(&mut self, l: usize, owner: i64, p: [i32; 2]) {
        let c = self.cell(p[0], p[1]).expect("bump 가 격자 밖");
        self.bumps[l][c].push((owner, p[0], p[1]));
    }

    fn seg_ok(&self, net: i64, l: usize, s: [i32; 4]) -> bool {
        let (minx, maxx) = (s[0].min(s[2]), s[0].max(s[2]));
        let (miny, maxy) = (s[1].min(s[3]), s[1].max(s[3]));
        let d = self.d_ww - EPS;
        for cx in minx - self.rw..=maxx + self.rw {
            for cy in miny - self.rw..=maxy + self.rw {
                if let Some(c) = self.cell(cx, cy) {
                    for t in &self.segs[l][c] {
                        if t.net != net && seg_dist(s, t.s) < d {
                            return false;
                        }
                    }
                }
            }
        }
        let d = self.d_wb - EPS;
        let f = |v: i32| v as f64;
        for cx in minx - self.rb..=maxx + self.rb {
            for cy in miny - self.rb..=maxy + self.rb {
                if let Some(c) = self.cell(cx, cy) {
                    for &(o, px, py) in &self.bumps[l][c] {
                        if o != net && pt_seg(f(px), f(py), f(s[0]), f(s[1]), f(s[2]), f(s[3])) < d {
                            return false;
                        }
                    }
                }
            }
        }
        true
    }

    fn point_ok(&self, net: i64, l: usize, x: i32, y: i32) -> bool {
        self.seg_ok(net, l, [x, y, x, y])
    }

    fn add_path(&mut self, net: i64, path: &[Node]) {
        let mut seg_layers = HashSet::new();
        for p in path.windows(2) {
            let (a, b) = (p[0], p[1]);
            if a.2 == b.2 {
                self.add_seg(a.2, net, [a.0, a.1, b.0, b.1]);
                seg_layers.insert(a.2);
            }
        }
        for &(x, y, l) in path {
            if !seg_layers.contains(&l) {
                self.add_seg(l, net, [x, y, x, y]);
            }
        }
    }

    fn add_seg(&mut self, l: usize, net: i64, s: [i32; 4]) {
        let item = Seg { net, s };
        for cx in s[0].min(s[2])..=s[0].max(s[2]) {
            for cy in s[1].min(s[3])..=s[1].max(s[3]) {
                let c = self.cell(cx, cy).expect("선분이 격자 밖");
                self.segs[l][c].push(item);
                self.owned.entry(net).or_default().push((l, c, item));
            }
        }
    }

    fn remove_path(&mut self, net: i64) {
        for (l, c, item) in self.owned.remove(&net).unwrap_or_default() {
            let v = &mut self.segs[l][c];
            if let Some(i) = v.iter().position(|t| *t == item) {
                v.remove(i);
            }
        }
    }
}

// ---------- A* ----------

struct Label {
    x: i32,
    y: i32,
    l: usize,
    d: i8, // -1 = 이 층에 방금 들어옴
    done: bool,
    parent: i32,
    g: f64,
    ll: f64,
    tot: f64,
}

struct HeapItem {
    f: f64,
    g: f64,
    idx: u32,
}

impl PartialEq for HeapItem {
    fn eq(&self, o: &Self) -> bool {
        self.cmp(o) == Ordering::Equal
    }
}
impl Eq for HeapItem {}
impl PartialOrd for HeapItem {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
impl Ord for HeapItem {
    // BinaryHeap 은 최대 힙: f 작은 것, g 큰 것, 먼저 만든 것이 "크다" (router.py 의 (f, -g, tick) 순서)
    fn cmp(&self, o: &Self) -> Ordering {
        o.f.total_cmp(&self.f)
            .then(self.g.total_cmp(&o.g))
            .then(o.idx.cmp(&self.idx))
    }
}

fn astar(inst: &Inst, occ: &Occ, net: i64, src: (i32, i32), dst: (i32, i32), target: f64) -> Option<Vec<Node>> {
    let (w, h, big_l, bw) = (inst.w, inst.h, inst.l, inst.bend_weight);
    let ((sx, sy), (tx, ty)) = (src, dst);
    if !occ.point_ok(net, 1, sx, sy) {
        return None;
    }
    let budget = inst.layer_ratio_max * target + EPS;
    let need = target - EPS;
    let hfun = |x: i32, y: i32, tot: f64| octile(tx - x, ty - y).max(target - tot);
    let key = |x: i32, y: i32, l: usize, d: i8, done: bool| -> usize {
        ((((l * h as usize + y as usize) * w as usize + x as usize) * 9 + (d + 1) as usize) * 2) + done as usize
    };
    let mut best = vec![u32::MAX; (big_l + 1) * (w * h) as usize * 18];
    let mut labels = vec![Label { x: sx, y: sy, l: 1, d: -1, done: need <= 0.0, parent: -1, g: 0.0, ll: 0.0, tot: 0.0 }];
    best[key(sx, sy, 1, -1, need <= 0.0)] = 0;
    let mut heap = BinaryHeap::new();
    heap.push(HeapItem { f: hfun(sx, sy, 0.0), g: 0.0, idx: 0 });
    let mut pops = 0usize;
    let mut succ: Vec<(i32, i32, usize, i8, bool, f64, f64, f64)> = Vec::with_capacity(9);

    while let Some(HeapItem { idx, .. }) = heap.pop() {
        let li = idx as usize;
        let (x, y, l, d, done, g, ll, tot) = {
            let s = &labels[li];
            (s.x, s.y, s.l, s.d, s.done, s.g, s.ll, s.tot)
        };
        if best[key(x, y, l, d, done)] != idx {
            continue; // 더 싼 레이블이 나중에 들어왔다
        }
        pops += 1;
        if pops > MAX_POPS {
            return None;
        }
        if done && l == big_l && x == tx && y == ty {
            let mut path = Vec::new();
            let mut i = li as i32;
            while i >= 0 {
                let s = &labels[i as usize];
                path.push((s.x, s.y, s.l));
                i = s.parent;
            }
            path.reverse();
            let uniq: HashSet<&Node> = path.iter().collect();
            return (uniq.len() == path.len()).then_some(path);
        }

        succ.clear();
        if l < big_l && occ.point_ok(net, l + 1, x, y) {
            succ.push((x, y, l + 1, -1, done, g, 0.0, tot));
        }
        for (nd, &(dx, dy)) in DIRS.iter().enumerate() {
            if d != -1 && !turn_ok(d as usize, nd) {
                continue;
            }
            let (nx, ny) = (x + dx, y + dy);
            if nx < 0 || ny < 0 || nx >= w || ny >= h {
                continue;
            }
            let st = step_len(nd);
            if ll + st > budget || !occ.seg_ok(net, l, [x, y, nx, ny]) {
                continue;
            }
            let nt = tot + st;
            let ng = g + st + if d != -1 && nd as i8 != d { bw } else { 0.0 };
            succ.push((nx, ny, l, nd as i8, done || nt >= need, ng, ll + st, nt));
        }
        for &(nx, ny, nl, ndir, ndone, ng, nll, nt) in &succ {
            let k = key(nx, ny, nl, ndir, ndone);
            let old = best[k];
            if old == u32::MAX || ng < labels[old as usize].g - EPS {
                let ni = labels.len() as u32;
                best[k] = ni;
                labels.push(Label { x: nx, y: ny, l: nl, d: ndir, done: ndone, parent: li as i32, g: ng, ll: nll, tot: nt });
                heap.push(HeapItem { f: ng + hfun(nx, ny, nt), g: ng, idx: ni });
            }
        }
    }
    None
}

// ---------- 배선 전체 ----------

fn route_net(inst: &Inst, occ: &Occ, net: i64, src: (i32, i32), dst: (i32, i32), min_len: f64) -> Option<Vec<Node>> {
    let rho = inst.layer_ratio_max;
    let base = octile(dst.0 - src.0, dst.1 - src.1);
    if base == 0.0 && min_len == 0.0 {
        return astar(inst, occ, net, src, dst, 0.0);
    }
    let t0 = base.max(1.0 / rho).max(min_len);
    for factor in [1.0, 1.25, 1.6, 2.2] {
        if let Some(p) = astar(inst, occ, net, src, dst, t0 * factor) {
            return Some(p);
        }
    }
    None
}

fn path_len(p: &[Node]) -> f64 {
    p.windows(2)
        .filter(|v| v[0].2 == v[1].2)
        .map(|v| ((v[1].0 - v[0].0) as f64).hypot((v[1].1 - v[0].1) as f64))
        .sum()
}

fn dprime(inst: &Inst) -> f64 {
    0.95 * inst.group_dev_max / (1.0 + inst.group_dev_max)
}

/// 그룹 id 를 처음 나온 순서대로 (router.py 의 defaultdict 순서와 같게)
fn groups(inst: &Inst) -> Vec<(i64, Vec<usize>)> {
    let mut out: Vec<(i64, Vec<usize>)> = Vec::new();
    for (i, n) in inst.nets.iter().enumerate() {
        match out.iter_mut().find(|(g, _)| *g == n.group) {
            Some((_, v)) => v.push(i),
            None => out.push((n.group, vec![i])),
        }
    }
    out
}

struct Solved {
    routes: HashMap<i64, Vec<Node>>,
    failed: Vec<i64>,
    rounds: usize,
    occ: Occ,
}

fn route_all(inst: &Inst, assign: &HashMap<i64, usize>, max_rounds: usize) -> Solved {
    let c = &inst.c4_candidates;
    let src: HashMap<i64, (i32, i32)> = inst.nets.iter().map(|n| { let p = c[assign[&n.id]]; (n.id, (p[0], p[1])) }).collect();
    let dst: HashMap<i64, (i32, i32)> = inst.nets.iter().map(|n| (n.id, (n.micro[0], n.micro[1]))).collect();
    let oct = |n: i64| octile(dst[&n].0 - src[&n].0, dst[&n].1 - src[&n].1);
    let mut order: Vec<i64> = inst.nets.iter().map(|n| n.id).collect();
    order.sort_by(|a, b| oct(*a).total_cmp(&oct(*b)));

    let mut min_len: HashMap<i64, f64> = HashMap::new();
    for (_, members) in groups(inst) {
        let gmax = members.iter().map(|&i| oct(inst.nets[i].id)).fold(0.0, f64::max);
        for &i in &members {
            let v = if members.len() > 1 { (1.0 - dprime(inst)) * gmax } else { 0.0 };
            min_len.insert(inst.nets[i].id, v);
        }
    }

    let mut best: Option<Solved> = None;
    for rnd in 1..=max_rounds {
        let mut occ = Occ::new(inst, assign);
        let mut routes = HashMap::new();
        let mut failed = Vec::new();
        for &n in &order {
            match route_net(inst, &occ, n, src[&n], dst[&n], min_len[&n]) {
                Some(p) => {
                    occ.add_path(n, &p);
                    routes.insert(n, p);
                }
                None => failed.push(n),
            }
        }
        eprintln!("  회차 {rnd}: 실패 {} 개", failed.len());
        let done = failed.is_empty();
        // 실패한 net 을 다음 회차 맨 앞으로
        order = failed.iter().copied().chain(order.iter().copied().filter(|n| !failed.contains(n))).collect();
        if best.as_ref().map_or(true, |b| failed.len() < b.failed.len()) {
            best = Some(Solved { routes, failed, rounds: rnd, occ });
        }
        if done {
            break;
        }
    }
    best.expect("max_rounds ≥ 1")
}

fn match_groups(inst: &Inst, s: &mut Solved, assign: &HashMap<i64, usize>, passes: usize) -> usize {
    let dp = dprime(inst);
    let rho = inst.layer_ratio_max;
    let gs = groups(inst);
    let mut total = 0;
    for p in 1..=passes {
        let mut changed = 0;
        for (_, members) in &gs {
            let ids: Vec<i64> = members.iter().map(|&i| inst.nets[i].id).collect();
            if ids.len() < 2 || ids.iter().any(|n| !s.routes.contains_key(n)) {
                continue;
            }
            let m = ids.iter().map(|n| path_len(&s.routes[n])).fold(0.0, f64::max);
            let req = (1.0 - dp) * m;
            for (&nid, &i) in ids.iter().zip(members) {
                if path_len(&s.routes[&nid]) >= req - EPS {
                    continue;
                }
                let c = inst.c4_candidates[assign[&nid]];
                let (src, dst) = ((c[0], c[1]), (inst.nets[i].micro[0], inst.nets[i].micro[1]));
                s.occ.remove_path(nid);
                let mut new = None;
                for factor in [1.0, 1.05, 1.15] {
                    new = astar(inst, &s.occ, nid, src, dst, (req * factor).max(1.0 / rho));
                    if new.is_some() {
                        break;
                    }
                }
                if let Some(p) = &new {
                    s.routes.insert(nid, p.clone());
                    changed += 1;
                }
                let path = s.routes[&nid].clone();
                s.occ.add_path(nid, &path);
            }
        }
        total += changed;
        eprintln!("  길이 매칭 {p}회차: 재배선 {changed} 개");
        if changed == 0 {
            break;
        }
    }
    total
}

fn main() {
    let mut buf = String::new();
    std::io::stdin().read_to_string(&mut buf).expect("stdin 읽기 실패");
    let req: Request = serde_json::from_str(&buf).expect("입력 JSON 형식 오류");
    let inst = &req.instance;
    let assign: HashMap<i64, usize> = req.assign.iter().map(|(k, v)| (k.parse().expect("net id"), *v)).collect();

    let mut s = route_all(inst, &assign, req.max_rounds);
    let matched = if s.failed.is_empty() { match_groups(inst, &mut s, &assign, 4) } else { 0 };

    let mut ids: Vec<&i64> = s.routes.keys().collect();
    ids.sort();
    let routes: serde_json::Map<String, serde_json::Value> = ids
        .into_iter()
        .map(|n| (n.to_string(), json!(s.routes[n].iter().map(|&(x, y, l)| [x, y, l as i32]).collect::<Vec<_>>())))
        .collect();
    println!("{}", json!({"routes": routes, "failed": s.failed, "rounds": s.rounds, "matched": matched}));
}
