// Needs sweep_section to take N_crit from the environment: a local edit, not committed.
// Polars of the sections the optimizer picked, with proply's own retries.
// Copy to proply-rs/examples to build.  usage: N_CRIT=<n> opt_sections <keys.csv: m,p,t,re> <out.csv>
use proply_rs::{cache::PolarStore, foil::Naca4, simulator::*};
use std::{cell::RefCell, rc::Rc, sync::{atomic::{AtomicUsize, Ordering}, Arc, Mutex}};
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let jobs: Vec<Vec<f64>> = std::fs::read_to_string(&a[1]).unwrap().lines().map(|l| l.split(',').map(|x| x.parse().unwrap()).collect()).collect();
    let (next, out) = (AtomicUsize::new(0), Mutex::new(String::from("m,p,t,re,alpha,cl,cd\n")));
    std::thread::scope(|s| for _ in 0..3 { s.spawn(|| loop {
        let Some(j) = jobs.get(next.fetch_add(1, Ordering::Relaxed)) else { break };
        let store = Arc::new(Mutex::new(PolarStore::in_memory()));
        FoilSimulator::new(Rc::new(RefCell::new(Naca4::new(1.0, j[2], j[0], j[1]))), store.clone()).warm_bucket(j[3]);
        let st = store.lock().unwrap();
        { let key = format!("{}|v3", proply_rs::cache::cache_key(&Naca4::new(1.0, j[2], j[0], j[1]).hash(), j[3])); let Some(p) = st.get(&key) else { panic!("no polar for {key}") };
            for i in 0..p.alpha.len() {
            *out.lock().unwrap() += &format!("{},{},{},{},{},{},{}\n", j[0], j[1], j[2], j[3], p.alpha[i].to_degrees(), p.cl[i], p.cd[i]);
        } }
    }); });
    std::fs::write(&a[2], out.into_inner().unwrap()).unwrap();
}
