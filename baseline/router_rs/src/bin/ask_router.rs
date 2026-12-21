//! 공식 벤치마크(ASK_competition)용 배선 워커.
//!
//! 입력 (stdin JSON, 좌표는 Δ 격자 단위): ask/solve.py 의 build_request() 참고
//! 출력 (stdout JSON): {"routes": {"net 번호": [[x, y, 층], ...]}, "failed": [...], "rounds": n, "matched": k}
//!
//! 합성 인스턴스용 워커(main.rs)와 같은 틀이다: 방향 상태 A* + 실패 net 앞세운 재정렬 + 그룹 길이 재배선.
//! 공식 문제에 맞춰 바꾼 점
//!   - via 가 간격 대상이다: via↔via(닿는 층이 겹칠 때), via↔배선, via↔bump
//!   - 정적 장애물(최상층 micro/dummy, 최하층 C4 후보 전부)은 칸·방향별 비트맵으로 미리 계산한다
//!   - 격자가 커서(최대 2500×2500×4) A* 방문 기록은 해시맵, 탐색은 두 단자 bbox + 여유 안으로 제한
//!   - 층 길이 비율은 전체 합 기준(m1 ≤ ρ)이라 net 별 예산 대신 m1 걸음에 작은 벌점만 준다

use serde::Deserialize;
use serde_json::json;
use std::cmp::Ordering;
use std::collections::{BinaryHeap, HashMap, HashSet};
use std::hash::{BuildHasherDefault, Hasher};
use std::io::Read;
use std::time::Instant;

const EPS: f64 = 1e-9;
const SQRT2: f64 = std::f64::consts::SQRT_2;
const DIRS: [(i32, i32); 8] = [(1, 0), (1, 1), (0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1)];
const MAX_POPS: usize = 3_000_000;
const MARGINS: [i32; 3] = [24, 64, 160];
const B: i32 = 4; // 동적 버킷 한 변 (격자 칸)

#[derive(Default)]
struct Fx(u64);
impl Hasher for Fx {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.write_u64(b as u64);
        }
    }
    fn write_u64(&mut self, v: u64) {
        self.0 = (self.0.rotate_left(5) ^ v).wrapping_mul(0x517c_c1b7_2722_0a95);
    }
}
type FxMap<K, V> = HashMap<K, V, BuildHasherDefault<Fx>>;

#[derive(Deserialize)]
struct Net {
    micro: [i32; 2],
    c4: [i32; 2],
    group: usize,
}

#[derive(Deserialize)]
struct Group {
    members: Vec<usize>,
    sigma: Option<f64>,
}

#[derive(Deserialize)]
struct Clear {
    ww: f64,
    wm: f64,
    wc: f64,
    wv: f64,
    vv: f64,
    vm: f64,
    vc: f64,
}

#[derive(Deserialize)]
struct Inst {
    w: i32, // 격자점 수 (0..w-1)
    h: i32,
    l: usize,
    bend: f64,
    m1_pen: f64,
    clear: Clear,
    nets: Vec<Net>,
    groups: Vec<Group>,
    micro_all: Vec<[i32; 3]>, // x, y, 소유 net (-1 = dummy)
    c4_all: Vec<[i32; 3]>,    // x, y, 소유 net (-1 = 안 고른 후보)
}

#[derive(Deserialize)]
struct Request {
    instance: Inst,
    #[serde(default = "default_rounds")]
    max_rounds: usize,
}

fn default_rounds() -> usize {
    20
}

type Node = (i32, i32, usize);

// ---------- 기하 ----------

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

fn pt_seg(px: f64, py: f64, s: [i32; 4]) -> f64 {
    let (ax, ay, bx, by) = (s[0] as f64, s[1] as f64, s[2] as f64, s[3] as f64);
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
    pt_seg(f(s[0]), f(s[1]), t)
        .min(pt_seg(f(s[2]), f(s[3]), t))
        .min(pt_seg(f(t[0]), f(t[1]), s))
        .min(pt_seg(f(t[2]), f(t[3]), s))
}

// ---------- 정적 장애물 ----------

/// 한 층의 bump 집합. step 비트맵: 칸에서 방향 d 로 한 걸음 가면 어떤 bump 와 간격 thr 미만이 되는가.
struct Bumps {
    w: i32,
    h: i32,
    thr_wire: f64,
    step: Vec<u8>,
    via: Vec<bool>, // 이 층에 닿는 via 를 그 칸에 둘 수 없음 (자기 단자 포함, 엄격)
    bucket: FxMap<(i32, i32), Vec<(i32, i32, i32)>>,
}

impl Bumps {
    fn new(w: i32, h: i32, pts: &[[i32; 3]], thr_wire: f64, thr_via: f64) -> Self {
        let n = (w * h) as usize;
        let mut b = Bumps { w, h, thr_wire, step: vec![0; n], via: vec![false; n], bucket: FxMap::default() };
        let r = thr_wire.max(thr_via).ceil() as i32 + 1;
        for &[px, py, o] in pts {
            b.bucket.entry((px.div_euclid(B), py.div_euclid(B))).or_default().push((px, py, o));
            for y in (py - r).max(0)..=(py + r).min(h - 1) {
                for x in (px - r).max(0)..=(px + r).min(w - 1) {
                    let i = (y * w + x) as usize;
                    if ((x - px) as f64).hypot((y - py) as f64) < thr_via - EPS {
                        b.via[i] = true;
                    }
                    for (d, &(dx, dy)) in DIRS.iter().enumerate() {
                        if pt_seg(px as f64, py as f64, [x, y, x + dx, y + dy]) < thr_wire - EPS {
                            b.step[i] |= 1 << d;
                        }
                    }
                }
            }
        }
        b
    }

    /// 비트맵이 막았을 때만 부른다: 자기 net 의 bump 를 빼고 다시 정확히 잰다.
    fn step_ok_excluding(&self, net: i32, s: [i32; 4]) -> bool {
        let r = self.thr_wire.ceil() as i32 + 1;
        let (x0, x1) = ((s[0].min(s[2]) - r).div_euclid(B), (s[0].max(s[2]) + r).div_euclid(B));
        let (y0, y1) = ((s[1].min(s[3]) - r).div_euclid(B), (s[1].max(s[3]) + r).div_euclid(B));
        for cx in x0..=x1 {
            for cy in y0..=y1 {
                if let Some(v) = self.bucket.get(&(cx, cy)) {
                    for &(px, py, o) in v {
                        if o != net && pt_seg(px as f64, py as f64, s) < self.thr_wire - EPS {
                            return false;
                        }
                    }
                }
            }
        }
        true
    }

    fn step_ok(&self, net: i32, x: i32, y: i32, d: usize) -> bool {
        let i = (y * self.w + x) as usize;
        if self.step[i] & (1 << d) == 0 {
            return true;
        }
        let (dx, dy) = DIRS[d];
        self.step_ok_excluding(net, [x, y, x + dx, y + dy])
    }

    fn via_ok(&self, x: i32, y: i32) -> bool {
        let _ = self.h;
        !self.via[(y * self.w + x) as usize]
    }
}

// ---------- 동적 점유 (다른 net 의 배선·via) ----------

#[derive(Clone, Copy, PartialEq)]
struct Seg {
    net: i32,
    l: u8,
    s: [i32; 4],
}

#[derive(Clone, Copy, PartialEq)]
struct Via {
    net: i32,
    k: u8, // 층 k 와 k+1 을 잇는다 (1-기준)
    x: i32,
    y: i32,
}

struct Dyn {
    bw: i32,
    bh: i32,
    segs: Vec<Vec<Seg>>, // [층 * 버킷수 + 버킷]
    vias: Vec<Vec<Via>>, // [버킷]
    owned_segs: FxMap<i32, Vec<(usize, Seg)>>,
    owned_vias: FxMap<i32, Vec<(usize, Via)>>,
    c: (f64, f64, f64), // ww, wv, vv
}

impl Dyn {
    fn new(inst: &Inst) -> Self {
        let bw = inst.w / B + 2;
        let bh = inst.h / B + 2;
        let n = (bw * bh) as usize;
        Dyn {
            bw,
            bh,
            segs: vec![Vec::new(); n * (inst.l + 1)],
            vias: vec![Vec::new(); n],
            owned_segs: FxMap::default(),
            owned_vias: FxMap::default(),
            c: (inst.clear.ww, inst.clear.wv, inst.clear.vv),
        }
    }

    fn buckets(&self, x0: i32, y0: i32, x1: i32, y1: i32, pad: f64) -> impl Iterator<Item = usize> + '_ {
        let p = pad.ceil() as i32;
        let (bx0, bx1) = ((x0 - p).div_euclid(B).max(0), (x1 + p).div_euclid(B).min(self.bw - 1));
        let (by0, by1) = ((y0 - p).div_euclid(B).max(0), (y1 + p).div_euclid(B).min(self.bh - 1));
        (by0..=by1).flat_map(move |by| (bx0..=bx1).map(move |bx| (by * self.bw + bx) as usize))
    }

    fn nb(&self) -> usize {
        (self.bw * self.bh) as usize
    }

    fn seg_ok(&self, net: i32, l: usize, s: [i32; 4]) -> bool {
        let (ww, wv, _) = self.c;
        let (x0, x1, y0, y1) = (s[0].min(s[2]), s[0].max(s[2]), s[1].min(s[3]), s[1].max(s[3]));
        let nb = self.nb();
        for b in self.buckets(x0, y0, x1, y1, ww) {
            for t in &self.segs[l * nb + b] {
                if t.net != net && seg_dist(s, t.s) < ww - EPS {
                    return false;
                }
            }
        }
        for b in self.buckets(x0, y0, x1, y1, wv) {
            for v in &self.vias[b] {
                let touches = v.k as usize == l || v.k as usize + 1 == l;
                if v.net != net && touches && pt_seg(v.x as f64, v.y as f64, s) < wv - EPS {
                    return false;
                }
            }
        }
        true
    }

    /// 층 k → k+1 via 를 (x, y) 에 둘 수 있나. 자기 net 의 via 는 아직 여기 없다(A* 가 따로 잰다).
    fn via_ok(&self, net: i32, k: usize, x: i32, y: i32) -> bool {
        let (_, wv, vv) = self.c;
        for b in self.buckets(x, y, x, y, vv) {
            for v in &self.vias[b] {
                if v.net != net && (v.k as i32 - k as i32).abs() <= 1 && ((v.x - x) as f64).hypot((v.y - y) as f64) < vv - EPS {
                    return false;
                }
            }
        }
        let nb = self.nb();
        for l in [k, k + 1] {
            for b in self.buckets(x, y, x, y, wv) {
                for t in &self.segs[l * nb + b] {
                    if t.net != net && pt_seg(x as f64, y as f64, t.s) < wv - EPS {
                        return false;
                    }
                }
            }
        }
        true
    }

    fn add_path(&mut self, net: i32, path: &[Node]) {
        let nb = self.nb();
        for p in path.windows(2) {
            let (a, b) = (p[0], p[1]);
            if a.2 == b.2 {
                let s = Seg { net, l: a.2 as u8, s: [a.0, a.1, b.0, b.1] };
                let idx: Vec<usize> = self.buckets(a.0.min(b.0), a.1.min(b.1), a.0.max(b.0), a.1.max(b.1), 0.0).collect();
                for bk in idx {
                    self.segs[a.2 * nb + bk].push(s);
                    self.owned_segs.entry(net).or_default().push((a.2 * nb + bk, s));
                }
            } else {
                let v = Via { net, k: a.2 as u8, x: a.0, y: a.1 };
                let bk = self.buckets(a.0, a.1, a.0, a.1, 0.0).next().unwrap();
                self.vias[bk].push(v);
                self.owned_vias.entry(net).or_default().push((bk, v));
            }
        }
    }

    fn remove_path(&mut self, net: i32) {
        for (i, s) in self.owned_segs.remove(&net).unwrap_or_default() {
            let v = &mut self.segs[i];
            if let Some(j) = v.iter().position(|t| *t == s) {
                v.swap_remove(j);
            }
        }
        for (i, s) in self.owned_vias.remove(&net).unwrap_or_default() {
            let v = &mut self.vias[i];
            if let Some(j) = v.iter().position(|t| *t == s) {
                v.swap_remove(j);
            }
        }
    }
}

// ---------- A* ----------

struct Label {
    x: i32,
    y: i32,
    l: u8,
    d: i8, // -1 = 이 층에 방금 들어옴
    done: bool,
    parent: i32,
    g: f64,
    tot: f64,
    ex: i32, // 이 층에 들어온 via 위치 (자기 via 간격 확인용)
    ey: i32,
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
    fn cmp(&self, o: &Self) -> Ordering {
        o.f.total_cmp(&self.f).then(self.g.total_cmp(&o.g)).then(o.idx.cmp(&self.idx))
    }
}

struct Ctx<'a> {
    inst: &'a Inst,
    top: Bumps,
    bot: Bumps,
}

fn astar(cx: &Ctx, dy: &Dyn, net: i32, target: f64, margin: i32, pops_out: &mut usize) -> Option<Vec<Node>> {
    let inst = cx.inst;
    let n = &inst.nets[net as usize];
    let (big_l, bw) = (inst.l, inst.bend);
    let ((sx, sy), (tx, ty)) = ((n.c4[0], n.c4[1]), (n.micro[0], n.micro[1]));
    let (bx0, bx1) = ((sx.min(tx) - margin).max(0), (sx.max(tx) + margin).min(inst.w - 1));
    let (by0, by1) = ((sy.min(ty) - margin).max(0), (sy.max(ty) + margin).min(inst.h - 1));
    let need = target - EPS;
    let vv = inst.clear.vv;
    // 목표 길이가 있으면 비용이 같은 우회 경로가 많아 탐색이 넓게 퍼진다: 휴리스틱을 1.3 배로 부풀려(가중 A*)
    // 깊은 쪽을 먼저 본다. 목표가 없는 첫 배선은 그대로 최적 A*.
    let hw = if target > 0.0 { 1.3 } else { 1.0 };
    let hfun = |x: i32, y: i32, tot: f64| hw * octile(tx - x, ty - y).max(target - tot);
    let (w, h) = (inst.w as u64, inst.h as u64);
    let key = |x: i32, y: i32, l: u8, d: i8, done: bool| -> u64 {
        ((((l as u64 * h + y as u64) * w + x as u64) * 9 + (d + 1) as u64) << 1) | done as u64
    };
    let mut best: FxMap<u64, u32> = FxMap::default();
    let d0 = need <= 0.0;
    let mut labels = vec![Label { x: sx, y: sy, l: 1, d: -1, done: d0, parent: -1, g: 0.0, tot: 0.0, ex: sx, ey: sy }];
    best.insert(key(sx, sy, 1, -1, d0), 0);
    let mut heap = BinaryHeap::new();
    heap.push(HeapItem { f: hfun(sx, sy, 0.0), g: 0.0, idx: 0 });
    let mut pops = 0usize;
    let mut succ: Vec<(i32, i32, u8, i8, bool, f64, f64, i32, i32)> = Vec::with_capacity(9);

    while let Some(HeapItem { idx, .. }) = heap.pop() {
        let li = idx as usize;
        let (x, y, l, d, done, g, tot, ex, ey) = {
            let s = &labels[li];
            (s.x, s.y, s.l, s.d, s.done, s.g, s.tot, s.ex, s.ey)
        };
        if best.get(&key(x, y, l, d, done)) != Some(&idx) {
            continue;
        }
        pops += 1;
        if pops > MAX_POPS {
            *pops_out += pops;
            return None;
        }
        if done && l as usize == big_l && x == tx && y == ty {
            *pops_out += pops;
            let mut path = Vec::new();
            let mut i = li as i32;
            while i >= 0 {
                let s = &labels[i as usize];
                path.push((s.x, s.y, s.l as usize));
                i = s.parent;
            }
            path.reverse();
            // 같은 층 안 재방문(순환) 금지
            let uniq: HashSet<&Node> = path.iter().collect();
            return (uniq.len() == path.len()).then_some(path);
        }

        succ.clear();
        let lu = l as usize;
        // via: 층 l → l+1
        if lu < big_l {
            let own_ok = lu == 1 || (x == ex && y == ey) || ((x - ex) as f64).hypot((y - ey) as f64) >= vv - EPS;
            let st_ok = (lu != 1 || cx.bot.via_ok(x, y)) && (lu + 1 != big_l || cx.top.via_ok(x, y));
            if own_ok && st_ok && dy.via_ok(net, lu, x, y) {
                succ.push((x, y, l + 1, -1, done, g, tot, x, y));
            }
        }
        for (nd, &(ddx, ddy)) in DIRS.iter().enumerate() {
            if d != -1 && !turn_ok(d as usize, nd) {
                continue;
            }
            let (nx, ny) = (x + ddx, y + ddy);
            if nx < bx0 || ny < by0 || nx > bx1 || ny > by1 {
                continue;
            }
            if lu == 1 && !cx.bot.step_ok(net, x, y, nd) {
                continue;
            }
            if lu == big_l && !cx.top.step_ok(net, x, y, nd) {
                continue;
            }
            if !dy.seg_ok(net, lu, [x, y, nx, ny]) {
                continue;
            }
            let st = step_len(nd);
            let nt = tot + st;
            let pen = if lu == 1 { inst.m1_pen * st } else { 0.0 };
            let ng = g + st + pen + if d != -1 && nd as i8 != d { bw } else { 0.0 };
            succ.push((nx, ny, l, nd as i8, done || nt >= need, ng, nt, ex, ey));
        }
        for &(nx, ny, nl, ndir, ndone, ng, nt, nex, ney) in &succ {
            let k = key(nx, ny, nl, ndir, ndone);
            let better = match best.get(&k) {
                None => true,
                Some(&old) => ng < labels[old as usize].g - EPS,
            };
            if better {
                let ni = labels.len() as u32;
                best.insert(k, ni);
                labels.push(Label { x: nx, y: ny, l: nl, d: ndir, done: ndone, parent: li as i32, g: ng, tot: nt, ex: nex, ey: ney });
                heap.push(HeapItem { f: ng + hfun(nx, ny, nt), g: ng, idx: ni });
            }
        }
    }
    *pops_out += pops;
    None
}

fn route_net(cx: &Ctx, dy: &Dyn, net: i32, min_len: f64, pops: &mut usize) -> Option<Vec<Node>> {
    let (t, p0) = (Instant::now(), *pops);
    let mut res = None;
    for &m in &MARGINS {
        let m = m.max((min_len / 3.0) as i32);
        if let Some(p) = astar(cx, dy, net, min_len, m, pops) {
            res = Some(p);
            break;
        }
    }
    let used = *pops - p0;
    if used > 1_000_000 {
        let n = &cx.inst.nets[net as usize];
        eprintln!(
            "    느린 net {net}: {} pops {:.2}s 목표 {:.0} 직선 {:.0} {}",
            used,
            t.elapsed().as_secs_f64(),
            min_len,
            octile_net(n),
            if res.is_some() { "성공" } else { "실패" }
        );
    }
    res
}

fn path_len(p: &[Node]) -> f64 {
    p.windows(2)
        .filter(|v| v[0].2 == v[1].2)
        .map(|v| ((v[1].0 - v[0].0) as f64).hypot((v[1].1 - v[0].1) as f64))
        .sum()
}

/// 모든 길이가 [M/(1+σ'), M] 이면 (max-min)/min ≤ σ'. 여유를 두고 σ' = 0.95σ.
fn lower_bound(m: f64, sigma: f64) -> f64 {
    m / (1.0 + 0.95 * sigma)
}

struct Solved {
    routes: FxMap<i32, Vec<Node>>,
    failed: Vec<i32>,
    rounds: usize,
    dy: Dyn,
}

fn octile_net(n: &Net) -> f64 {
    octile(n.micro[0] - n.c4[0], n.micro[1] - n.c4[1])
}

fn route_all(cx: &Ctx, max_rounds: usize) -> Solved {
    let inst = cx.inst;
    let mut order: Vec<i32> = (0..inst.nets.len() as i32).collect();
    order.sort_by(|&a, &b| octile_net(&inst.nets[a as usize]).total_cmp(&octile_net(&inst.nets[b as usize])));

    // σ 가 있는 그룹은 처음부터 그룹 최대 직선거리의 하한을 목표 길이로 준다
    let mut min_len = vec![0.0; inst.nets.len()];
    for g in &inst.groups {
        if let (Some(s), true) = (g.sigma, g.members.len() > 1) {
            let m = g.members.iter().map(|&i| octile_net(&inst.nets[i])).fold(0.0, f64::max);
            for &i in &g.members {
                min_len[i] = lower_bound(m, s);
            }
        }
    }

    let mut best: Option<Solved> = None;
    for rnd in 1..=max_rounds {
        let t = Instant::now();
        let mut dy = Dyn::new(inst);
        let mut routes = FxMap::default();
        let mut failed = Vec::new();
        let mut pops = 0usize;
        for &n in &order {
            match route_net(cx, &dy, n, min_len[n as usize], &mut pops) {
                Some(p) => {
                    dy.add_path(n, &p);
                    routes.insert(n, p);
                }
                None => failed.push(n),
            }
        }
        eprintln!("  회차 {rnd}: 실패 {} 개 ({:.1}s, pops {})", failed.len(), t.elapsed().as_secs_f64(), pops);
        let done = failed.is_empty();
        let fs: HashSet<i32> = failed.iter().copied().collect();
        order = failed.iter().copied().chain(order.iter().copied().filter(|n| !fs.contains(n))).collect();
        if best.as_ref().map_or(true, |b| failed.len() < b.failed.len()) {
            best = Some(Solved { routes, failed, rounds: rnd, dy });
        }
        if done {
            break;
        }
    }
    best.expect("max_rounds ≥ 1")
}

fn match_groups(cx: &Ctx, s: &mut Solved, passes: usize) -> usize {
    let inst = cx.inst;
    let mut total = 0;
    // 목표 하한은 처음 배선 결과의 그룹 최대 길이로 고정한다. 회차마다 다시 재면, 늘린 net 이 최대를 넘을 때
    // 목표가 올라가 그룹 전체를 또 늘리는 추격이 생긴다 (medium_2 에서 회차마다 190 개 재배선).
    let mut fixed: HashMap<usize, f64> = HashMap::new();
    for (gi, g) in inst.groups.iter().enumerate() {
        if g.sigma.is_some() && g.members.iter().all(|&i| s.routes.contains_key(&(i as i32))) {
            fixed.insert(gi, g.members.iter().map(|&i| path_len(&s.routes[&(i as i32)])).fold(0.0, f64::max));
        }
    }
    for p in 1..=passes {
        let mut changed = 0;
        let mut pops = 0usize;
        for (gi, g) in inst.groups.iter().enumerate() {
            let Some(sigma) = g.sigma else { continue };
            let ids: Vec<i32> = g.members.iter().map(|&i| i as i32).collect();
            if ids.len() < 2 || !fixed.contains_key(&gi) {
                continue;
            }
            let m = fixed[&gi];
            let req = lower_bound(m, sigma);
            for &nid in &ids {
                if path_len(&s.routes[&nid]) >= req - EPS {
                    continue;
                }
                s.dy.remove_path(nid);
                let new = route_net(cx, &s.dy, nid, req, &mut pops);
                if let Some(pth) = new {
                    s.routes.insert(nid, pth);
                    changed += 1;
                }
                let path = s.routes[&nid].clone();
                s.dy.add_path(nid, &path);
            }
        }
        total += changed;
        eprintln!("  길이 매칭 {p}회차: 재배선 {changed} 개 (pops {pops})");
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
    let t = Instant::now();
    let c = &inst.clear;
    let cx = Ctx {
        inst,
        top: Bumps::new(inst.w, inst.h, &inst.micro_all, c.wm, c.vm),
        bot: Bumps::new(inst.w, inst.h, &inst.c4_all, c.wc, c.vc),
    };
    eprintln!("  정적 장애물 비트맵 {:.2}s", t.elapsed().as_secs_f64());

    let mut s = route_all(&cx, req.max_rounds);
    let matched = if s.failed.is_empty() { match_groups(&cx, &mut s, 4) } else { 0 };

    let mut ids: Vec<&i32> = s.routes.keys().collect();
    ids.sort();
    let routes: serde_json::Map<String, serde_json::Value> = ids
        .into_iter()
        .map(|n| (n.to_string(), json!(s.routes[n].iter().map(|&(x, y, l)| [x, y, l as i32]).collect::<Vec<_>>())))
        .collect();
    println!("{}", json!({"routes": routes, "failed": s.failed, "rounds": s.rounds, "matched": matched}));
}
