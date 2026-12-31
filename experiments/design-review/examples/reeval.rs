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
    let sims: Vec<_> = sec.iter().map(|s| { let c = f(s, "chord_m"); let mut n = Naca4::new(c, envf("T", 0.0).max(f(s, "thickness_fraction")), if envf("M", -1.0) >= 0.0 { envf("M", 0.0) } else { f(s, "camber") }, 0.4); n.set_trailing_edge(p.trailing_edge / 1000.0); FoilSimulator::new(Rc::new(RefCell::new(n)), store.clone()) }).collect();
    let fs: Vec<&FoilSimulator<Naca4>> = sims.iter().collect();
    let name = std::path::Path::new(&a[1]).file_stem().unwrap().to_string_lossy().into_owned();
    print!("RE {name:28} yml T={t0:.3} Q={q0:.4}");
    let ex = 2.0 * std::f64::consts::PI / AXIAL_K;
    for (n, st, ar, tl) in [("current", 4.3, false, false), ("exact", ex, true, false), ("exact+tip", ex, true, true)] {
        let mut infl = influence(&r, p.blades); infl.stack_scale = st; infl.full_area = ar; infl.tip_loss = tl;
        let mut an = |pitch: f64, seed: &[f64]| { let s: Vec<Station> = (0..r.len()).map(|i| Station { r: r[i], c: f(&sec[i], "chord_m"), alpha: f(&sec[i], "twist_deg").to_radians() + pitch + envf("OFF", 0.0).to_radians() }).collect();
            let q = analyse_with_influence(&s, p.blades, omega, p.forward_airspeed, &fs, seed, &infl); (q.converged && q.torque > 0.0).then_some(q) };
        match trim_pitch(q0, &[], &mut an) { Some((pi, q)) => print!(" | {n} T={:.3} Q={:.4} {:+.1}deg a75={:.1}", q.thrust, q.torque, pi.to_degrees() + envf("OFF", 0.0), q.alpha[(q.alpha.len() * 7) / 10].to_degrees()), None => print!(" | {n} none") }
    }
    println!();
}
