use proply_rs::{lift_line::*, foil::Naca4, simulator::FoilSimulator, cache::PolarStore};
use std::{rc::Rc, cell::RefCell, sync::{Arc, Mutex}};
fn main() {
    let omega = 6000.0 * std::f64::consts::PI / 30.0;
    for m in [6usize, 12, 24, 40] {
        let r: Vec<f64> = (0..m).map(|i| 0.02 + 0.05 * i as f64 / (m - 1) as f64).collect();
        let sims: Vec<_> = r.iter().map(|_| { let mut f = FoilSimulator::new(Rc::new(RefCell::new(Naca4::new(0.006, 0.10, 0.0, 0.4))), Arc::new(Mutex::new(PolarStore::load("/nonexistent/c.json")))); f.set_plate_mode(true); f }).collect();
        let fs: Vec<&FoilSimulator<Naca4>> = sims.iter().collect();
        let st: Vec<Station> = r.iter().map(|&r| Station { r, c: 0.006, alpha: 0.06 }).collect();
        for s in [4.3, 2.0 * std::f64::consts::PI / AXIAL_K] {
            let mut infl = influence(&r, 2); infl.stack_scale = s; infl.full_area = std::env::args().len() > 1;
            let q = solve_with_influence(&st, 2, omega, 0.0, &fs, &[], &infl);
            let dr = r[1] - r[0];
            let i0 = r.iter().position(|&x| x >= 0.02 + 0.3 * 0.05 - 1e-12).unwrap();
            let a_full = std::f64::consts::PI * ((0.07 + dr / 2.0_f64).powi(2) - (0.02 - dr / 2.0_f64).powi(2));
            let a_code = std::f64::consts::PI * (0.07_f64.powi(2) - r[i0].powi(2));
            let uw = (0..m).map(|i| q.u_i[i] * q.d_thrust[i]).sum::<f64>() / q.thrust;
            let ui0: Vec<usize> = (0..m).filter(|&i| i >= i0).collect(); let tl: f64 = ui0.iter().map(|&i| q.d_thrust[i]).sum(); let a_l = std::f64::consts::PI * ((0.07 + dr / 2.0_f64).powi(2) - (r[i0] - dr / 2.0_f64).powi(2)); let uwl = ui0.iter().map(|&i| q.u_i[i] * q.d_thrust[i]).sum::<f64>() / tl; print!("loaded-edge ratio={:.2} ", uwl / (tl / (2.0 * RHO * a_l)).sqrt()); let v = |a: f64| (q.thrust / (2.0 * RHO * a)).sqrt();
            println!("m={m:2} scale={s:.2} T={:.4} conv={} A_code/A_edges={:.2}  ui/vi(A_code)={:.2}  ui/vi(A_edges)={:.2}", q.thrust, q.converged, a_code / a_full, uw / v(a_code), uw / v(a_full));
        }
    }
}
