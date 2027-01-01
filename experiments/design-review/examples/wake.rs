use proply_rs::lift_line::*;
fn main() {
    // A uniform-pitch wake: row response to (a) uniform circulation and (b) the exact B/(2p) law.
    for (rh, rt, m, b) in [(0.007, 0.114, 32usize, 2usize), (0.02, 0.07, 6, 2), (0.1, 0.6, 36, 3)] {
        let r: Vec<f64> = (0..m).map(|i| rh + (rt - rh) * i as f64 / (m - 1) as f64).collect();
        let infl = influence(&r, b);
        let dr = r[1] - r[0];
        let e: Vec<f64> = (0..=m).map(|j| r[0] + (j as f64 - 0.5) * dr).collect();
        for x in [0.3, 0.45, 0.6, 0.8, 0.9, 1.0, 1.2, 1.4, 1.6, 2.0] {
            let p = x * rt; let h = p / (2.0 * std::f64::consts::PI);
            let tanp: Vec<f64> = e.iter().map(|a| h / a).collect();
            let u = infl.axial_matrix(&tanp);
            let exact = b as f64 / (2.0 * p);
            let row = |i: usize, g: &dyn Fn(f64) -> f64| (0..m).map(|j| u[i * m + j] * g(r[j])).sum::<f64>() / (exact * g(r[i]));
            let k = |f: f64| ((m - 1) as f64 * f) as usize;
            let el = |q: f64| { let t = (q - rh) / (rt - rh) ; (t * (1.02 - t)).max(1e-6).sqrt() };
            println!("m={m:2} x={x:.2}  uniform G: r40%={:.2} r70%={:.2} | elliptic G: 40%={:.2} 60%={:.2} 80%={:.2} 95%={:.2}", row(k(0.4), &|_| 1.0), row(k(0.7), &|_| 1.0), row(k(0.4), &el), row(k(0.6), &el), row(k(0.8), &el), row(k(0.95), &el));
        }
    }
}
