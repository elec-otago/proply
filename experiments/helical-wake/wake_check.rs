// Analyse the UIUC DA4002/DA4022 propellers (SDA1075 section, measured twist)
// with the lifting-line model, and export the polars it used.
// usage: wake_check <dir with sda.txt and uiuc/> <polar cache> <polar csv> <cases.csv>
// Fails when the mean power error, at rest or in forward flight, is over LIMIT.
use proply_rs::{cache::PolarStore, foil::{FoilLike, NU_AIR}, lift_line::*, pchip::Pchip, simulator::*};
use std::{cell::RefCell, rc::Rc, sync::{Arc, Mutex}};
#[derive(Clone)]
struct Sda { c: f64, up: Rc<Pchip>, lo: Rc<Pchip> }
impl Sda { fn load(p: &str) -> Self {
    let (mut u, mut l) = (vec![(0.0, 0.0)], vec![(0.0, 0.0)]);
    for line in std::fs::read_to_string(p).unwrap().lines() {
        let v: Vec<f64> = line.split_whitespace().map(|x| x.parse().unwrap()).collect();
        let th = |x: f64| (1.0 - 2.0 * x.clamp(0.0, 1.0)).acos();
        u.push((th(v[0]), v[1])); if v.len() > 2 { l.push((th(v[2]), v[3])); }
    }
    let f = |mut v: Vec<(f64, f64)>| { v.sort_by(|a, b| a.0.total_cmp(&b.0)); v.dedup_by(|a, b| a.0 - b.0 < 1e-9);
        Rc::new(Pchip::new(&v.iter().map(|p| p.0).collect::<Vec<_>>(), &v.iter().map(|p| p.1).collect::<Vec<_>>())) };
    Sda { c: 1.0, up: f(u), lo: f(l) } } }
impl FoilLike for Sda {
    fn chord(&self) -> f64 { self.c }
    fn thickness(&self) -> f64 { 0.12 }
    // The published section's edge is 1.1% of chord thick.
    fn trailing_edge(&self) -> f64 { 0.0111 }
    fn modify_chord(&mut self, c: f64) { self.c = c; }
    fn set_trailing_edge(&mut self, _: f64) {}
    fn hash(&self) -> String { "SDA1075".into() }
    fn polar_section(&self) -> Self { let mut f = self.clone(); f.c = 1.0; f }
    fn get_shape_points(&self, n: usize) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
        let th: Vec<f64> = (0..n).map(|i| std::f64::consts::PI * i as f64 / (n - 1) as f64).collect();
        let x: Vec<f64> = th.iter().map(|t| 0.5 * (1.0 - t.cos()) * self.c).collect();
        let y = |p: &Pchip| th.iter().map(|t| p.eval(*t) * self.c).collect::<Vec<f64>>();
        (x.clone(), y(&self.lo), x, y(&self.up)) }
    fn get_points(&self, _: usize, _: f64) -> (Vec<[f64; 2]>, Vec<[f64; 2]>) { unimplemented!() }
    fn get_bounding_box(&self, _: f64) -> (f64, f64, f64, f64) { unimplemented!() }
    fn get_max_chord(&self, _: f64, _: f64, _: f64) -> f64 { unimplemented!() }
    fn reynolds(&self, v: f64) -> f64 { v * self.c / NU_AIR }
    fn mach(&self, v: f64) -> f64 { v / 343.0 }
}
/// Largest mean absolute power error at the measured thrust (%).
const LIMIT: f64 = 5.0;
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let (d, sda) = (&a[1], Sda::load(&format!("{}/sda.txt", a[1])));
    let store = Arc::new(Mutex::new(PolarStore::load(&a[2])));
    let probe = FoilSimulator::new(Rc::new(RefCell::new(sda.clone())), store.clone());
    let mut csv = String::from("re,alpha,cl,cd\n");
    for k in 0..9 { let re = 3.0e4 * (2.0e6f64 / 3.0e4).powf(k as f64 / 19.0);
        println!("Re {re:.0}: simulated {:.0}%", 100.0 * probe.simulated_share(re * NU_AIR * (1.0 + 1e-9)));
        for i in -40..=100 { let al = (i as f64 * 0.25).to_radians(); let (cl, cd) = probe.get_cl_cd(re * NU_AIR, al); csv += &format!("{re},{al},{cl},{cd}\n"); } }
    std::fs::write(&a[3], csv).unwrap(); store.lock().unwrap().save();
    let rows = |f: &str| -> Vec<Vec<f64>> { std::fs::read_to_string(format!("{d}/uiuc/{f}.txt")).unwrap().lines().skip(1).map(|l| l.split_whitespace().map(|x| x.parse().unwrap()).collect()).collect() };
    let rad = 0.1143;
    let mut errors = [vec![], vec![]]; // at rest, in forward flight
    // Cases written by cruise.py: geometry, blades, rpm, J, CT, CP.
    for line in std::fs::read_to_string(&a[4]).unwrap().lines() {
        let p: Vec<&str> = line.split(',').collect();
        let (geom, nb) = (p[0], p[1].parse::<usize>().unwrap());
        let v: Vec<f64> = p[2..].iter().map(|x| x.parse().unwrap()).collect();
        let (rpm, j, ct, cp) = (v[0], v[1], v[2], v[3]);
        let g = rows(&format!("{geom}_geom"));
        let pt = |r: f64, j: usize| -> f64 { let r = r.clamp(g[0][0], g[g.len() - 1][0]); let i = g.iter().position(|p| p[0] >= r - 1e-9).unwrap().max(1); let w = (r - g[i - 1][0]) / (g[i][0] - g[i - 1][0]); let v = |p: &Vec<f64>| if j == 2 { p[0] * p[2].to_radians().tan() } else { p[1] }; v(&g[i - 1]) * (1.0 - w) + v(&g[i]) * w };
        let m = 24;
        let x: Vec<f64> = (0..m).map(|i| 0.2 + 0.8 * i as f64 / (m - 1) as f64).collect();
        let fs: Vec<FoilSimulator<Sda>> = x.iter().map(|&x| { let mut f = sda.clone(); f.c = pt(x, 1) * rad; FoilSimulator::new(Rc::new(RefCell::new(f)), store.clone()) }).collect();
        let refs: Vec<&FoilSimulator<Sda>> = fs.iter().collect();
        let rings = annuli(&x.iter().map(|x| x * rad).collect::<Vec<_>>(), nb);
        let n = rpm / 60.0; let om = n * 2.0 * std::f64::consts::PI;
        let run = |trim: f64| { let st: Vec<Station> = x.iter().map(|&x| Station { r: x * rad, c: pt(x, 1) * rad, alpha: (pt(x, 2) / x).atan() + trim.to_radians() }).collect();
            let r = analyse_annuli(&st, om, j * n * 2.0 * rad, &refs, &rings);
            (r.thrust / (1.225 * n * n * (2.0 * rad).powi(4)), r.torque * om / (1.225 * n.powi(3) * (2.0 * rad).powi(5)), r.converged) };
        // The lowest pitch that gives the measured thrust.
        let (mut lo, mut hi) = (-5.0, -5.0);
        while hi < 6.0 && run(hi).0 < ct { lo = hi; hi += 1.0; }
        for _ in 0..10 { let m = 0.5 * (lo + hi); if run(m).0 < ct { lo = m } else { hi = m } }
        let r = run(hi);
        let (error, solved) = (100.0 * (r.1 / cp - 1.0), r.2 && (r.0 / ct - 1.0).abs() < 0.01);
        println!("{geom} B{nb} J={j:.2}: power {error:+.1}% trim {hi:+.1} {}", if solved { "" } else { "no solution" });
        if solved { errors[usize::from(j > 0.0)].push(error.abs()); }
    }
    let mean = |e: &[f64]| e.iter().sum::<f64>() / e.len() as f64;
    let [rest, flight] = [mean(&errors[0]), mean(&errors[1])];
    println!("mean power error: {rest:.1}% at rest ({} cases), {flight:.1}% in forward flight ({})", errors[0].len(), errors[1].len());
    // (Also fails when there are no cases, and the mean is not a number.)
    if !(rest <= LIMIT && flight <= LIMIT) { eprintln!("over {LIMIT}%"); std::process::exit(1); }
}
