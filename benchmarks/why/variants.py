# usage: variants.py PROJECT NEW_FOLDER   a scratch copy of the project in which one idea at a time can be switched off when it is compiled:
#   OFF_SKIP   no star is passed over at once: each one goes to the search for a cone point, as if a label were next to it
#   OFF_CONE   no search for a cone point: every star that is not passed over goes to the spanning tree
#   OFF_TREE   no spanning tree: a star without a cone point is listed, triangle by triangle and tetrahedron by tetrahedron
#   OFF_SHARE  every labelled edge and triangle has a record of its own, also where the labels are equal
#   OFF_WIDE   words of 64 bits instead of AVX2 registers
#   OFF_FETCH  no rows fetched ahead
#   OFF_CLOCK  nothing off, but counts and cycles for each kind of edge, printed with ASAPH_STATS=1
# e.g.  OFF_CONE=1 cargo build --release --target-dir t/cone
# With none of them set the copy is the engine as it is. Results stay the same in all of them.
import sys, os, shutil
src, new = sys.argv[1:3]
shutil.copytree(src, new, ignore=shutil.ignore_patterns('target', '.git', '__pycache__', 'venv', '*.so'))
def edit(path, pairs):
    p = os.path.join(new, path); s = open(p, encoding='utf8').read()
    for a, b in pairs:
        assert s.count(a) == 1, (path, s.count(a), a)
        s = s.replace(a, b)
    open(p, 'w', encoding='utf8').write(s)
open(os.path.join(new, 'src/off.rs'), 'w').write('''//! Scratch: ideas switched off when the crate is compiled, and a clock.
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
pub const SKIP: bool = option_env!("OFF_SKIP").is_some();
pub const CONE: bool = option_env!("OFF_CONE").is_some();
pub const TREE: bool = option_env!("OFF_TREE").is_some();
pub const SHARE: bool = option_env!("OFF_SHARE").is_some();
pub const WIDE: bool = option_env!("OFF_WIDE").is_some();
pub const FETCH: bool = option_env!("OFF_FETCH").is_some();
pub const CLOCK: bool = option_env!("OFF_CLOCK").is_some();
pub const BINS: usize = 50;
pub const KINDS: [&str; 11] = [
    "quiet", "tree", "open1", "label1", "cone_free", "cone_carried", "whole", "death2", "death1", "birth2", "equal",
];
static N: [[AtomicU64; 11]; BINS] = [const { [const { AtomicU64::new(0) }; 11] }; BINS];
static T: [AtomicU64; 11] = [const { AtomicU64::new(0) }; 11];
static RUNS: AtomicU64 = AtomicU64::new(0);
static OPEN_SUM: AtomicU64 = AtomicU64::new(0);
static OPEN_MOST: AtomicU64 = AtomicU64::new(0);
pub static DIED: AtomicU64 = AtomicU64::new(0);
static PUTS: AtomicU64 = AtomicU64::new(0);
static TERMS: AtomicU64 = AtomicU64::new(0);
#[inline(always)]
pub fn add(a: &AtomicU64, k: u64) {
    a.store(a.load(Relaxed) + k, Relaxed);
}
#[inline(always)]
pub fn tsc() -> u64 {
    if CLOCK {
        unsafe { core::arch::x86_64::_rdtsc() }
    } else {
        0
    }
}
/// `quiet` edges from `i` on were passed over in `cycles`.
pub fn run(i: usize, quiet: usize, all: usize, cycles: u64, born: usize) {
    add(&T[0], cycles);
    add(&RUNS, 1);
    let open = born as u64 - DIED.load(Relaxed);
    add(&OPEN_SUM, open * quiet as u64);
    OPEN_MOST.store(OPEN_MOST.load(Relaxed).max(open), Relaxed);
    let mut k = i;
    while k < i + quiet {
        let b = k * BINS / all;
        let end = ((b + 1) * all).div_ceil(BINS).min(i + quiet);
        add(&N[b][0], (end - k) as u64);
        k = end;
    }
}
pub fn one(i: usize, all: usize, kind: usize, edges: usize, cycles: u64) {
    add(&N[i * BINS / all][kind], edges as u64);
    add(&T[kind], cycles);
}
pub fn put(terms: usize) {
    add(&PUTS, 1);
    add(&TERMS, terms as u64);
}
pub fn json(edges: usize, seconds: f64) -> String {
    let all = |k: usize| (0..BINS).map(|b| N[b][k].load(Relaxed)).sum::<u64>();
    let cycles: u64 = T.iter().map(|t| t.load(Relaxed)).sum();
    let mut s = format!(
        "{{\\"edges\\":{edges},\\"seconds\\":{seconds:.6},\\"cycles\\":{cycles},\\"runs\\":{},\\"open_sum\\":{},\\"open_most\\":{},\\"puts\\":{},\\"terms\\":{}",
        RUNS.load(Relaxed), OPEN_SUM.load(Relaxed), OPEN_MOST.load(Relaxed), PUTS.load(Relaxed), TERMS.load(Relaxed)
    );
    for (k, name) in KINDS.iter().enumerate() {
        let bins: Vec<String> = (0..BINS).map(|b| N[b][k].load(Relaxed).to_string()).collect();
        s += &format!(",\\"{name}\\":{{\\"n\\":{},\\"cycles\\":{},\\"bins\\":[{}]}}", all(k), T[k].load(Relaxed), bins.join(","));
    }
    s + "}"
}
''')
lib = open(os.path.join(new, 'src/lib.rs'), encoding='utf8').read()
at = lib.index('\nmod '); open(os.path.join(new, 'src/lib.rs'), 'w', encoding='utf8').write(lib[:at] + '\npub mod off;' + lib[at:])
edit('src/engine/stars.rs', [
    ('use crate::matrix::DistanceMatrix;\nuse crate::switches;', 'use crate::matrix::DistanceMatrix;\nuse crate::off;\nuse crate::switches;'),
    # no star passed over at once
    ('        if out.is_zero() {\n            return Link::Quiet;\n        }', '        if out.is_zero() {\n            return if off::SKIP { Link::Marked } else { Link::Quiet };\n        }'),
    # no fetching
    ('        if let Some(e) = edges.get(i + 12) {', '        if let Some(e) = edges.get(i + 12).filter(|_| !off::FETCH) {'),
    # no wide registers
    ('        if is_x86_feature_detected!("avx2")\n', '        if !off::WIDE\n            && is_x86_feature_detected!("avx2")\n'),
    # no cone point
    ('    fn apex(&mut self, near: &[u64], u: usize, v: usize) -> Option<usize> {\n', '    fn apex(&mut self, near: &[u64], u: usize, v: usize) -> Option<usize> {\n        if off::CONE {\n            return None;\n        }\n'),
    # no spanning tree
    ('        if stars.slow {\n            self.killers = Some(killers);', '        let listed = stars.slow\n            || off::TREE\n                && !(kind == Link::Marked && stars.apex(&self.rows.near, e.u, e.v).is_some());\n        if listed {\n            self.killers = Some(killers);'),
    # a record for every triangle
    ('    fn put(&mut self, u: usize, v: usize, x: usize, c: Code) {\n', '    fn put(&mut self, u: usize, v: usize, x: usize, c: Code) {\n        let c = if off::SHARE { self.labels.own(c).unwrap() } else { c };\n        if off::CLOCK {\n            off::put(self.labels.terms[(c >> 7) as usize].len());\n        }\n'),
    ('            match self.values.iter_mut().find(|t| t.0 == c) {\n                Some(t) => t.1 += 1,\n                None => self.values.push((c, 1)),\n            }\n        }\n        let most', '            let sheet = &self.sheet;\n            match self.values.iter_mut().find(|t| sheet.same(t.0, c)) {\n                Some(t) => t.1 += 1,\n                None => self.values.push((c, 1)),\n            }\n        }\n        let most'),
    ('            let c = self.f[x];\n            match self.values.iter_mut().find(|t| t.0 == c) {', '            let c = self.f[x];\n            let sheet = &self.sheet;\n            match self.values.iter_mut().find(|t| sheet.same(t.0, c)) {'),
    ('    /// a + b for codes as `find` returns them.\n    #[inline(always)]\n    fn plus(', '    /// Do two codes say the same? With shared records that is seen at once.\n    #[inline(always)]\n    fn same(&self, a: Code, b: Code) -> bool {\n        if !off::SHARE || a == b || a == 0 || b == 0 {\n            return a == b;\n        }\n        let (s, t) = (&self.labels.terms[(a >> 7) as usize], &self.labels.terms[(b >> 7) as usize]);\n        let p = self.labels.p;\n        s.len() == t.len()\n            && s.iter().zip(t.iter()).all(|(x, y)| {\n                x.0 == y.0 && x.1 as u32 * (a & 127) % p == y.1 as u32 * (b & 127) % p\n            })\n    }\n\n    /// a + b for codes as `find` returns them.\n    #[inline(always)]\n    fn plus('),
    # the clock
    ('        self.sheet.labels.close(&gone);\n        self.sheet.sweep();', '        self.sheet.labels.close(&gone);\n        if off::CLOCK {\n            off::add(&off::DIED, 1);\n        }\n        self.sheet.sweep();'),
    ('            let (quiet, mut link) = stars.skip(&edges[i..], &mut self.rows);\n', '            let clock = off::tsc();\n            let (quiet, mut link) = stars.skip(&edges[i..], &mut self.rows);\n            if off::CLOCK {\n                off::run(i, quiet, edges.len(), off::tsc() - clock, stars.born.len());\n            }\n            let clock = off::tsc();\n'),
    ('                self.single(e, *kind, length, stars)?;\n                self.rows.join(e.u, e.v);\n', '                let at = |s: &Stars| (s.counts.carried, s.counts.searched, s.counts.failed, s.born.len());\n                let (old, closed) = (at(stars), self.out.counts.closed);\n                self.single(e, *kind, length, stars)?;\n                self.rows.join(e.u, e.v);\n                if off::CLOCK {\n                    let now = at(stars);\n                    let k = match kind {\n                        Link::Empty if e.tree => 1,\n                        Link::Empty => 2,\n                        Link::Quiet => 3,\n                        _ if now.3 > old.3 => 9,\n                        _ if self.out.counts.closed > closed => 8,\n                        _ if now.2 > old.2 => 7,\n                        _ if now.1 > old.1 => 6,\n                        _ if now.0 > old.0 => 5,\n                        _ => 4,\n                    };\n                    off::one(i - 1, edges.len(), k, 1, off::tsc() - clock);\n                }\n'),
    ('            self.several(&class, &kinds, length, stars, &mut events)?;\n            self.own_rows(&class, true);\n', '            self.several(&class, &kinds, length, stars, &mut events)?;\n            self.own_rows(&class, true);\n            if off::CLOCK {\n                off::one(i - 1, edges.len(), 10, class.len(), off::tsc() - clock);\n            }\n'),
    ('            if first_only {\n                eprintln!("PASSSTATS dim=1 {line}");', '            if off::CLOCK {\n                eprintln!("CLOCK {}", off::json(total, walked));\n            }\n            if first_only {\n                eprintln!("PASSSTATS dim=1 {line}");'),
])
edit('src/engine/one_pass.rs', [
    ('use crate::matrix::DistanceMatrix;\n', 'use crate::matrix::DistanceMatrix;\nuse crate::off;\n'),
    ('        if let Some(&id) = self.by_terms.get(&key) {', '        if let Some(&id) = self.by_terms.get(&key).filter(|_| !off::SHARE) {'),
    ('            if let Some(&other) = self.by_terms.get(&key) {', '            if let Some(&other) = self.by_terms.get(&key).filter(|_| !off::SHARE) {'),
    ('    /// b - a for codes as `find` returns them.', '    /// A record of its own with the terms of `c`.\n    pub(super) fn own(&mut self, c: Code) -> Option<Code> {\n        if c == 0 {\n            return Some(0);\n        }\n        let id = self.now.len();\n        if id >= MAX_IDS {\n            return None;\n        }\n        let terms = self.terms[(c >> 7) as usize].clone();\n        for &(k, _) in terms.iter() {\n            self.holders[k as usize].push(id as u32);\n        }\n        self.now.push(code(id as u32, 1));\n        self.terms.push(terms);\n        if self.keep_edges {\n            self.edges.push(Vec::new());\n        }\n        Some(code(id as u32, c & 127))\n    }\n\n    /// b - a for codes as `find` returns them.'),
    ('        self.out.counts.labelled += 1;\n        let minus = self.labels.neg(c);', '        self.out.counts.labelled += 1;\n        let c = if off::SHARE { self.labels.own(c).unwrap() } else { c };\n        let minus = self.labels.neg(c);'),
])
print('patched', new)
