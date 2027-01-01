// Polars of outlines on disk, swept the way `simulate_section` does it.
// usage: section_polar <n_crit> <out.csv> <re,re,...> <outline.dat>...
// Copy to proply-rs/examples to build.
use std::sync::{atomic::{AtomicUsize, Ordering}, Mutex};
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let nc: f64 = a[1].parse().unwrap();
    let res: Vec<f64> = a[3].split(',').map(|x| x.parse().unwrap()).collect();
    let jobs: Vec<(&String, f64)> = a[4..].iter().flat_map(|f| res.iter().map(move |&r| (f, r))).collect();
    let (next, out) = (AtomicUsize::new(0), Mutex::new(String::from("section,re,alpha,cl,cd\n")));
    std::thread::scope(|s| for _ in 0..6 { s.spawn(|| loop {
        let Some(&(f, re)) = jobs.get(next.fetch_add(1, Ordering::Relaxed)) else { break };
        let p: Vec<(f64, f64)> = std::fs::read_to_string(f).unwrap().lines().skip(1)
            .map(|l| { let mut v = l.split_whitespace().map(|x| x.parse().unwrap()); (v.next().unwrap(), v.next().unwrap()) }).collect();
        // rust-foil takes the outline from the trailing edge along the lower side.
        let (x, y): (Vec<f64>, Vec<f64>) = p.into_iter().rev().unzip();
        let name = std::path::Path::new(f).file_stem().unwrap().to_str().unwrap();
        for (start, step, n) in [(0.0, -0.5, 13), (0.5, 0.5, 24)] {
            let mut xf = rust_foil::XFoil::new();
            xf.set_show_output(false); xf.set_airfoil(&x, &y); xf.set_reynolds(re); xf.set_max_iter(80); xf.set_n_crit(nc);
            let mut failures = 0;
            for i in 0..n {
                let al = start + step * i as f64;
                let (_, cl, cd, _, _, ok) = xf.aseq(al, al + step, 1)[0];
                if ok && cl.is_finite() && cd > 0.002 { failures = 0; *out.lock().unwrap() += &format!("{name},{re},{al},{cl},{cd}\n"); continue; }
                failures += 1; if failures >= 6 { break; }
                xf.reset_bls();
            }
        }
    }); });
    std::fs::write(&a[2], out.into_inner().unwrap()).unwrap();
}
