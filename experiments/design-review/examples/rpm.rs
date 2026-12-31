use proply_rs::{lift_line::*, foil::{Naca4, FoilLike}, simulator::FoilSimulator, cache::PolarStore, prop::trim_pitch, design_parameters::DesignParameters};
use std::{rc::Rc, cell::RefCell, sync::{Arc, Mutex}};
// reeval <yaml> <json>: analyse an exported blade at its fixed twist, trimmed to its design torque.
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let y: serde_yaml::Value = serde_yaml::from_str(&std::fs::read_to_string(&a[1]).unwrap()).unwrap();
    let p = DesignParameters::from_file(&a[2]).unwrap();
    let f = |v: &serde_yaml::Value, k: &str| v[k].as_f64().unwrap();
    let (rpm, q0, t0) = (f(&y["performance"], "rpm"), f(&y["performance"], "torque_nm"), f(&y["performance"], "thrust_n"));
    let omega = rpm * std::f64::consts::PI / 30.0;
    let store = Arc::new(Mutex::new(PolarStore::load("foil_cache.json")));
    let sec = y["sections"].as_sequence().unwrap();
    let r: Vec<f64> = sec.iter().map(|s| f(s, "r_m")).collect();
    let sims: Vec<_> = sec.iter().map(|s| { let c = f(s, "chord_m"); let mut n = Naca4::new(c, f(s, "thickness_fraction"), f(s, "camber"), 0.4); n.set_trailing_edge(p.trailing_edge / 1000.0); FoilSimulator::new(Rc::new(RefCell::new(n)), store.clone()) }).collect();
    let fs: Vec<&FoilSimulator<Naca4>> = sims.iter().collect();
    let name = std::path::Path::new(&a[1]).file_stem().unwrap().to_string_lossy().into_owned();
    let _ = t0; let ex = 2.0 * std::f64::consts::PI / AXIAL_K;
    let mut infl = influence(&r, p.blades); infl.stack_scale = ex; infl.full_area = true; infl.tip_loss = true;
    let kq = 30.0 / (std::f64::consts::PI * p.motor_Kv);
    let mut seed: Vec<f64> = vec![]; let mut tstar = 0.0;
    for k in [1.0, 0.95, 0.9, 0.85, 0.8, 0.75, 0.7] {
        let om = omega * k;
        let mut run = |q: f64, seed: &[f64]| { let mut an = |pitch: f64, sd: &[f64]| { let s: Vec<Station> = (0..r.len()).map(|i| Station { r: r[i], c: f(&sec[i], "chord_m"), alpha: f(&sec[i], "twist_deg").to_radians() + pitch }).collect();
            let q = analyse_with_influence(&s, p.blades, om, p.forward_airspeed, &fs, sd, &infl); (q.converged && q.torque > 0.0).then_some(q) };
            trim_pitch(q, seed, &mut an).filter(|(_, x)| (x.torque / q - 1.0).abs() < 0.01) };
        if k == 1.0 { if let Some((_, x)) = run(q0, &[]) { tstar = x.thrust; seed = x.gamma.clone(); } else { println!("base none"); return; } }
        let mut prev: Option<(f64, f64)> = None; let mut hit = None; let mut sd = seed.clone();
        for j in 0..30 { let q = q0 * (0.9 + 0.03 * j as f64); if let Some((pi, x)) = run(q, &sd) { sd = x.gamma.clone(); if x.thrust >= tstar { let qq = match prev { Some((pq, pt)) => pq + (x.torque - pq) * (tstar - pt) / (x.thrust - pt), None => x.torque }; hit = Some((qq, pi, x)); break; } prev = Some((x.torque, x.thrust)); } }
        match hit { Some((q, pi, _)) => { let i = q / kq + p.motor_no_load_current; let n = rpm * k; let v = n / p.motor_Kv + i * p.motor_winding_resistance; println!("{name} k={k:.2} T={tstar:.3} Q={q:.4} pitch={:+.1} Pshaft={:.2} V={v:.2} I={i:.2} Pelec={:.2} g/W={:.2}", pi.to_degrees(), q * om, v * i, tstar / 9.81 * 1000.0 / (v * i)); }, None => println!("{name} k={k:.2} thrust not reached") }
    }
}
