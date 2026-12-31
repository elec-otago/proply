// Copyright (c) Tim Molteno tim@elec.ac.nz 2026
//! Airfoil polars via rust-foil, with the flat-plate fallback — a port of
//! `proply/foil_simulator.py` (the `XfoilSimulatedFoil` class).
//!
//! A polar is an 80-step alpha sweep from -20° to 20° at a Reynolds number
//! on a log-spaced grid; the converged (cl, cd) points are interpolated in
//! alpha (radians) with a shape-preserving cubic (PCHIP), which never leaves
//! the range of the data.  (The Python fitted a degree-9 polynomial, which
//! undercuts the drag bucket and swings to negative drag wherever a sweep
//! has a hole.)  Results are cached per foil per Reynolds number, both in
//! memory and on disk.
//!
//! Polars are *simulated* at the grid points only, but *evaluated* by
//! log-Re interpolation between the two bracketing buckets' polars.  Below the grid floor the same blend runs from the
//! first bucket down to the analytic flat-plate model, so cl/cd — and
//! everything derived from them (best-L/D angles, circulation) — are
//! continuous in Reynolds number instead of stepping at every bucket
//! boundary.
//!
//! Sections are simulated as incompressible, so a polar is fixed by the foil
//! and the Reynolds number alone and is cached under those two.  (The Python
//! also put the Mach number in the key without giving it to XFOIL, which
//! repeated the same sweep for every Mach step.)

use std::cell::RefCell;
use std::collections::HashMap;
use std::rc::Rc;
use std::sync::{Arc, Mutex, OnceLock};

use crate::cache::{PolarStore, StoredPolar};
use crate::foil::{polar_grid_thickness, FoilLike};
use crate::pchip::Pchip;

const DEG2RAD: f64 = std::f64::consts::PI / 180.0;

/// Reynolds grid the polars are simulated at: np.geomspace(30000, 2e6, 20).
const RE_MIN: f64 = 30000.0;
const RE_MAX: f64 = 2.0e6;
const N_RE: usize = 20;
/// Below the grid floor the polars blend from the first bucket down to the
/// analytic flat-plate model, reaching it at this Reynolds number (XFOIL is
/// not trustworthy there, but a continuous blend beats a hard switch —
/// low-Re hub stations would otherwise jump between two very different
/// cl/cd models across one radius).
const RE_FLAT_PLATE: f64 = 10000.0;
/// Physical floor on the profile drag: at these Reynolds numbers a smooth
/// airfoil's cd never drops below ~0.008 over the working alpha range, but
/// rust-foil occasionally "converges" with cd ~ 0 (a failed viscous solve
/// flagged as converged).  Such a sweep produces spurious cl/cd
/// peaks of 200+ that `best_alpha` happily chases, so those buckets
/// are treated as degenerate (flat-plate fallback), exactly like sweeps
/// with too few converged points.
const CD_FLOOR: f64 = 0.004;

/// Transition-turbulence level for the e^n model.  Above [`N_CRIT_HI_RE`]
/// the standard XFOIL free-flight value (Ncrit 9) is used; at and below it
/// the environment is noisier (low-Re propellers/rotors run in their own
/// turbulent wake), and Ncrit 9 makes the boundary-layer solve fail
/// wholesale — measured on thin cambered sections (NACA 2406-class):
/// 0 of 81 sweep points converge at Re 15k/30k with Ncrit 9, while
/// Ncrit 5 converges 76-80 of 81 at Re 10k-30k with physical drag.
const N_CRIT_HI_RE: f64 = 100_000.0;
const N_CRIT_LOW_RE: f64 = 5.0;
const N_CRIT_HIGH_RE: f64 = 9.0;

/// Version of the way polars are simulated, part of every cache key.
/// Increase it whenever a change makes cached polars (or cached failure
/// markers) wrong, so the old entries are never found again.
///
/// 2: sections are simulated on the 0.01 shape grid their key names, and
/// incomplete sweeps are re-run outwards from zero lift.
const POLAR_VERSION: u32 = 2;

/// The cache key of one simulated polar bucket (see [`POLAR_VERSION`]).
fn bucket_cache_key(hash: &str, reynolds: f64) -> String {
    let k = crate::cache::cache_key(hash, reynolds);
    format!("{k}|v{POLAR_VERSION}")
}

/// Flat-plate fallback blend window for high attack angles (radians).
///
/// The simulated polars cover the ±20° alpha sweep and XFOIL's viscous
/// solution is unreliable post-stall, so the legacy code switched to the
/// analytic flat-plate model at |alpha| > 30°.  That hard switch made cl/cd
/// discontinuous, and the design optimizers exploited the cliff as a free
/// lift source.  Instead, blend smoothly from the polar to the flat-plate
/// model (cubic smoothstep: C1-continuous at both ends) over
/// [`ALPHA_BLEND_WIDTH`], starting at [`ALPHA_BLEND_LO`] — or at the last
/// converged point, when the sweep ends earlier.
const ALPHA_BLEND_LO: f64 = 18.0_f64.to_radians();
const ALPHA_BLEND_WIDTH: f64 = 15.0_f64.to_radians();

/// Smoothstep (Hermite) weight from the polar to the flat-plate model at
/// `excess` radians past the start of the blend window: 0 at or before it,
/// 1 from [`ALPHA_BLEND_WIDTH`] on.
fn stall_blend(excess: f64) -> f64 {
    let t = (excess / ALPHA_BLEND_WIDTH).clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

/// The analytic flat plate: cl = 2 pi alpha, cd = 1.28 |sin alpha|.
fn flat_plate(alpha: f64) -> (f64, f64) {
    (
        2.0 * std::f64::consts::PI * alpha,
        1.28 * alpha.sin().abs(),
    )
}

/// Zero-lift drag of a section of thickness `t` (fraction of chord) that has
/// no usable polar: Hoerner's estimate for elliptical sections with laminar
/// separation, `2 cf (1 + t) + 1.1 t^2` per unit chord with `cf` the laminar
/// friction coefficient `1.328 / sqrt(Re)`.  The second term is the pressure
/// drag of the separated flow behind the section; it takes a round section
/// to cd ~ 1.1.  Close to the simulated polars where those exist (6% at Re
/// 110k: 0.012 against 0.013-0.014).
fn section_drag(t: f64, reynolds: f64) -> f64 {
    let cf = 1.328 / reynolds.max(RE_FRICTION_MIN).sqrt();
    2.0 * cf * (1.0 + t) + 1.1 * t * t
}

/// Below this Reynolds number the friction in [`section_drag`] is held.
const RE_FRICTION_MIN: f64 = 1000.0;

/// The model of a section without a usable polar: the flat plate plus the
/// drag of its thickness ([`section_drag`]).  The bare plate has no drag at
/// zero incidence however thick the section is, which made 50%-thick
/// sections that cannot be simulated look better than thin ones that can.
fn unsimulated_section(alpha: f64, t: f64, reynolds: f64) -> (f64, f64) {
    let (cl, cd) = flat_plate(alpha);
    (cl, cd + section_drag(t, reynolds))
}

/// The working alpha range a sweep has to cover, and the widest hole
/// between converged points (or at the ends) allowed inside it (radians).
/// Interpolating across anything wider invents the part of the polar the
/// design actually uses.
const COVER_LO: f64 = -4.0_f64.to_radians();
const COVER_HI: f64 = 10.0_f64.to_radians();
const COVER_MAX_GAP: f64 = 3.0_f64.to_radians();

/// Whether the converged points (ascending in alpha) cover the working
/// range (see [`COVER_MAX_GAP`]).
fn polar_covers_working_range(p: &StoredPolar) -> bool {
    let mut last = COVER_LO;
    for &a in p.alpha.iter().filter(|a| (COVER_LO..=COVER_HI).contains(*a)) {
        if a - last > COVER_MAX_GAP {
            return false;
        }
        last = a;
    }
    COVER_HI - last <= COVER_MAX_GAP
}

/// Whether a sweep can be used as a polar; anything else is degenerate and
/// is replaced by [`unsimulated_section`].
fn polar_is_usable(p: &StoredPolar) -> bool {
    p.alpha.len() > 20 && polar_is_physical(p) && polar_covers_working_range(p)
}

/// Reject sweeps whose drag is unphysical (see [`CD_FLOOR`]): the minimum
/// cd over the |alpha| <= 15 deg working window must clear the floor.
fn polar_is_physical(p: &StoredPolar) -> bool {
    let win = 15.0 * DEG2RAD;
    let mut min_cd = f64::INFINITY;
    let mut n_win = 0;
    for (&a, &cd) in p.alpha.iter().zip(p.cd.iter()) {
        if a.abs() <= win {
            if cd.is_nan() {
                return false;
            }
            min_cd = min_cd.min(cd);
            n_win += 1;
        }
    }
    n_win > 0 && min_cd > CD_FLOOR
}

/// Per-key in-flight simulations (process-wide).  A worker pool and the
/// parallel design passes can miss the same cache key concurrently; the
/// gate makes the expensive sweep run once per key, with waiters blocking
/// on the condvar instead of duplicating it.  Lives outside the polar
/// store so a waiter never blocks while holding the store's data lock.
fn sim_keys() -> &'static std::sync::Mutex<std::collections::HashSet<String>> {
    static KEYS: std::sync::OnceLock<std::sync::Mutex<std::collections::HashSet<String>>> =
        std::sync::OnceLock::new();
    KEYS.get_or_init(|| std::sync::Mutex::new(std::collections::HashSet::new()))
}

fn sim_cv() -> &'static std::sync::Condvar {
    static CV: std::sync::OnceLock<std::sync::Condvar> = std::sync::OnceLock::new();
    CV.get_or_init(std::sync::Condvar::new)
}

/// Cache keys whose sweep came back degenerate this session: too few
/// converged points, or an unphysical near-zero-drag polar (see
/// [`polar_is_physical`] and [`CD_FLOOR`]).  rust-foil's viscous solve
/// fails *deterministically* on those (foil, Reynolds) targets, so
/// re-running the sweep reproduces the same garbage — yet every fresh
/// design pass (new simulators, empty fit caches) used to re-run it, once
/// per pass, for each stubborn bucket.  A key lands here the first time a
/// sweep proves it degenerate, and [`FoilSimulator::bucket_polar`] then falls straight
/// back to the flat-plate model — numerically identical to what the
/// repeated sweeps returned, without the sweeps.
fn bad_keys() -> &'static std::sync::Mutex<std::collections::HashSet<String>> {
    static BAD: std::sync::OnceLock<std::sync::Mutex<std::collections::HashSet<String>>> =
        std::sync::OnceLock::new();
    BAD.get_or_init(|| std::sync::Mutex::new(std::collections::HashSet::new()))
}

/// The sidecar file that carries the degenerate-key markers across runs:
/// the polar-cache path with `.bad.json` appended (`foil_cache.bad.json`
/// beside `foil_cache.json`).  The CLI loads it at startup and saves it at
/// exit, so keys proven degenerate in one run (or one prop of a `make`
/// sweep) are not swept again by the next.
pub fn bad_keys_sidecar(cache_path: &str) -> String {
    format!("{cache_path}.bad.json")
}

/// Load the persisted degenerate-key markers into the session set (the
/// native CLI calls this at startup, next to loading the polar cache).
/// Missing or unreadable files are fine — the markers only suppress
/// re-sweeping keys already proven degenerate.  Deleting the sidecar
/// clears them (e.g. after a code update that might simulate them).
pub fn load_persisted_bad_keys(cache_path: &str) {
    let Ok(text) = std::fs::read_to_string(bad_keys_sidecar(cache_path)) else {
        return;
    };
    if let Ok(keys) = serde_json::from_str::<Vec<String>>(&text) {
        let mut set = bad_keys().lock().unwrap();
        for key in keys {
            set.insert(key);
        }
    }
}

/// Persist the session's degenerate-key markers (the native CLI calls this
/// at exit, next to saving the polar cache).  An empty set removes any
/// stale sidecar.  Only meaningful on hosts with a filesystem — the
/// WebAssembly build never calls it.
pub fn save_persisted_bad_keys(cache_path: &str) {
    let mut keys: Vec<String> = bad_keys().lock().unwrap().iter().cloned().collect();
    keys.sort();
    let path = bad_keys_sidecar(cache_path);
    if keys.is_empty() {
        let _ = std::fs::remove_file(&path);
        return;
    }
    if let Ok(json) = serde_json::to_string(&keys) {
        let _ = std::fs::write(&path, json);
    }
}

/// The Reynolds grid the polars are simulated at, computed once
/// (`np.geomspace(30000, 2e6, 20)`); [`re_grid`] indexes it.
fn re_grid_values() -> &'static [f64; N_RE] {
    static GRID: OnceLock<[f64; N_RE]> = OnceLock::new();
    GRID.get_or_init(|| {
        std::array::from_fn(|i| RE_MIN * (RE_MAX / RE_MIN).powf(i as f64 / (N_RE - 1) as f64))
    })
}

/// Grid point `i` of the Reynolds grid (log-spaced, `RE_MIN..=RE_MAX`).
fn re_grid(i: usize) -> f64 {
    re_grid_values()[i]
}

/// Bracket `re >= RE_MIN` on the Reynolds grid: `(lo, hi, w)` with `lo`/`hi`
/// adjacent grid indices and `w` the log-Re blend weight toward `hi`
/// (0 at `re_grid(lo)`, 1 at `re_grid(hi)`).  Clamped at the top of the
/// grid — no extrapolation past `RE_MAX`.
///
/// The grid is geometric (`re_grid(i) = RE_MIN * q^i`), so the bracket
/// index is a single logarithm; the correction loops only absorb
/// floating-point rounding at exact grid points.  (The old linear scan
/// recomputed grid points with `powf` on every step — up to a microsecond
/// of the hot lookup path at high Reynolds numbers.)
fn re_bracket(re: f64) -> (usize, usize, f64) {
    let grid = re_grid_values();
    let spread = (RE_MAX / RE_MIN).ln();
    let mut lo = (((re / RE_MIN).ln() / spread) * (N_RE - 1) as f64) as usize;
    lo = lo.min(N_RE - 2);
    while lo < N_RE - 2 && grid[lo + 1] <= re {
        lo += 1;
    }
    while lo > 0 && grid[lo] > re {
        lo -= 1;
    }
    let (g_lo, g_hi) = (grid[lo], grid[lo + 1]);
    let w = ((re / g_lo).ln() / (g_hi / g_lo).ln()).clamp(0.0, 1.0);
    (lo, lo + 1, w)
}

/// The section model of one Reynolds bucket.
enum BucketPolar {
    /// Interpolated sweep data: valid on `lo..=hi`, blended into the flat
    /// plate outside (see [`ALPHA_BLEND_LO`]).
    Sweep {
        cl: Pchip,
        cd: Pchip,
        lo: f64,
        hi: f64,
    },
    /// The fallback for buckets whose sweep is degenerate: the flat plate
    /// plus the section's own drag `cd0` (see [`unsimulated_section`]).
    FlatPlate { cd0: f64 },
}

impl BucketPolar {
    /// Interpolate a usable sweep (see [`polar_is_usable`]).
    fn from_sweep(p: &StoredPolar) -> Self {
        // [`polar_is_physical`] only vets the working window; drop
        // unphysical points outside it here.
        let keep: Vec<usize> = (0..p.alpha.len())
            .filter(|&i| p.cl[i].is_finite() && p.cd[i] > CD_FLOOR)
            .collect();
        let pick = |v: &[f64]| -> Vec<f64> { keep.iter().map(|&i| v[i]).collect() };
        let alpha = pick(&p.alpha);
        BucketPolar::Sweep {
            lo: alpha[0].max(-ALPHA_BLEND_LO),
            hi: alpha[alpha.len() - 1].min(ALPHA_BLEND_LO),
            cl: Pchip::new(&alpha, &pick(&p.cl)),
            cd: Pchip::new(&alpha, &pick(&p.cd)),
        }
    }

    /// The angle of maximum lift of the simulated sweep, `None` without one.
    fn max_lift_alpha(&self) -> Option<f64> {
        const SAMPLES: usize = 120;
        let BucketPolar::Sweep { cl, lo, hi, .. } = self else {
            return None;
        };
        (0..=SAMPLES)
            .map(|k| lo + (hi - lo) * k as f64 / SAMPLES as f64)
            .max_by(|a, b| cl.eval(*a).total_cmp(&cl.eval(*b)))
    }

    /// (cl, cd) at `alpha` (radians).
    fn eval(&self, alpha: f64) -> (f64, f64) {
        let plate = flat_plate(alpha);
        match self {
            BucketPolar::FlatPlate { cd0 } => (plate.0, plate.1 + cd0),
            BucketPolar::Sweep { cl, cd, lo, hi } => {
                let w = stall_blend((alpha - hi).max(lo - alpha));
                if w >= 1.0 {
                    return plate;
                }
                lerp((cl.eval(alpha), cd.eval(alpha)), plate, w)
            }
        }
    }
}

/// `(1 - w) a + w b` for a (cl, cd) pair.
fn lerp(a: (f64, f64), b: (f64, f64), w: f64) -> (f64, f64) {
    ((1.0 - w) * a.0 + w * b.0, (1.0 - w) * a.1 + w * b.1)
}

/// A simulated foil: returns CL and CD for a velocity and angle of attack,
/// simulating polars with rust-foil on demand.
///
/// The foil is shared with the owning blade element (`Rc<RefCell>`), exactly
/// like the Python `self.fs = FoilSimulator(self.foil)` — so chord changes
/// made through `set_chord` are seen by the simulator (they feed the
/// Reynolds number).
pub struct FoilSimulator<F: FoilLike> {
    foil: Rc<RefCell<F>>,
    store: Arc<Mutex<PolarStore>>,
    polars: BucketCache,
    /// When set, CL/CD come from the analytic flat-plate model (2 pi alpha,
    /// 1.28 |sin alpha|) instead of simulated polars — used for testing the
    /// design chain against the Python `PlateSimulatedFoil`.
    plate_mode: bool,
}

/// Sections this thick (fraction of chord) are not simulated: none of the 387
/// sweeps the gallery ran at or above it converged to a usable polar.
const UNSIMULATED_THICKNESS: f64 = 0.70 - 1.0e-9;

/// Keyed cache of interpolated polars.  The cache belongs to one [`FoilSimulator`],
/// whose foil shape changes in thickness only (with its chord: to hold the
/// trailing edge, or its stiffness), so (Reynolds bucket, thickness on the
/// polar grid) identifies the polar without hashing the foil on every lookup.
type BucketCache = RefCell<HashMap<(u64, u64), Rc<BucketPolar>>>;

impl<F: FoilLike> FoilSimulator<F> {
    pub fn new(foil: Rc<RefCell<F>>, store: Arc<Mutex<PolarStore>>) -> Self {
        Self {
            foil,
            store,
            polars: RefCell::new(HashMap::new()),
            plate_mode: false,
        }
    }

    /// The shared foil's current chord (used by the optimizer as the
    /// initial chord guess, mirroring `foil_simulator.foil.chord`).
    pub fn chord(&self) -> f64 {
        self.foil.borrow().chord()
    }

    /// Switch to the analytic flat-plate polar model.
    pub fn set_plate_mode(&mut self, on: bool) {
        self.plate_mode = on;
    }

    pub fn get_cl(&self, v: f64, alpha: f64) -> f64 {
        self.get_cl_cd(v, alpha).0
    }

    pub fn get_cd(&self, v: f64, alpha: f64) -> f64 {
        self.get_cl_cd(v, alpha).1
    }

    /// (cl, cd) at speed `v` and attack angle `alpha` (radians),
    /// interpolated across Reynolds buckets (see the module docs): the
    /// bracketing grid buckets' values are blended in log-Re, and below the
    /// grid floor the blend runs from the first bucket down to the
    /// flat-plate model.
    pub fn get_cl_cd(&self, v: f64, alpha: f64) -> (f64, f64) {
        if self.plate_mode {
            return flat_plate(alpha);
        }
        let (ma, re, t) = {
            let f = self.foil.borrow();
            (f.mach(v), f.reynolds(v), f.thickness())
        };
        if ma > 0.97 || re < RE_FLAT_PLATE {
            return unsimulated_section(alpha, t, re);
        }
        if re < RE_MIN {
            let w = (re / RE_FLAT_PLATE).ln() / (RE_MIN / RE_FLAT_PLATE).ln();
            let first = self.bucket_polar(RE_MIN).eval(alpha);
            return lerp(unsimulated_section(alpha, t, re), first, w);
        }
        let (lo, hi, w) = re_bracket(re);
        let at_lo = self.bucket_polar(re_grid(lo)).eval(alpha);
        let at_hi = self.bucket_polar(re_grid(hi)).eval(alpha);
        lerp(at_lo, at_hi, w)
    }

    /// The attack angle (rad) of maximum lift at speed `v`, blended between
    /// the bracketing Reynolds buckets like the polars themselves.  `None`
    /// when a bucket has no simulated polar: the flat plate never stalls.
    pub fn max_lift_alpha(&self, v: f64) -> Option<f64> {
        if self.plate_mode {
            return None;
        }
        let (ma, re) = {
            let f = self.foil.borrow();
            (f.mach(v), f.reynolds(v))
        };
        if ma > 0.97 || re < RE_FLAT_PLATE {
            return None;
        }
        let (lo, hi, w) = re_bracket(re.max(RE_MIN));
        let at_lo = self.bucket_polar(re_grid(lo)).max_lift_alpha()?;
        if w <= 0.0 {
            return Some(at_lo);
        }
        let at_hi = self.bucket_polar(re_grid(hi)).max_lift_alpha()?;
        Some((1.0 - w) * at_lo + w * at_hi)
    }

    /// The section model of the single grid bucket at `reynolds` (a
    /// [`re_grid`] point): the memoized interpolant of the cached polar,
    /// simulated with rust-foil on first use.  This is the bucket-level
    /// fetch the interpolation blends.
    fn bucket_polar(&self, reynolds: f64) -> Rc<BucketPolar> {
        let thickness = polar_grid_thickness(self.foil.borrow().thickness());
        let key = (reynolds.to_bits(), thickness.to_bits());
        let fallback = || BucketPolar::FlatPlate {
            cd0: section_drag(thickness, reynolds),
        };
        if let Some(polar) = self.polars.borrow().get(&key) {
            return polar.clone();
        }

        let hash = self.foil.borrow().hash();
        let ck = bucket_cache_key(&hash, reynolds);
        // A key this session (or a previous run — see
        // load_persisted_bad_keys) already proved degenerate: skip the
        // store and the sweep entirely — the flat-plate fallback is what
        // the sweep would have returned anyway.
        if bad_keys().lock().unwrap().contains(&ck) {
            let plate = Rc::new(fallback());
            self.polars.borrow_mut().insert(key, plate.clone());
            return plate;
        }
        let cached = {
            let store = self.store.lock().unwrap();
            store.get(&ck).cloned()
        };
        let polar = match &cached {
            None if thickness >= UNSIMULATED_THICKNESS => fallback(),
            Some(p) if polar_is_usable(p) => BucketPolar::from_sweep(p),
            _ => {
                // Claim the key (blocking while another thread simulates
                // it), then inspect the store once the claim is ours — the
                // previous holder may have stored a good polar in the
                // meantime.
                {
                    let mut keys = sim_keys().lock().unwrap();
                    while keys.contains(&ck) {
                        keys = sim_cv().wait(keys).unwrap();
                    }
                    keys.insert(ck.clone());
                }
                let polar = {
                    let store = self.store.lock().unwrap();
                    let entry = store.get(&ck).cloned();
                    match entry {
                        // A good cached polar: use it.
                        Some(p) if polar_is_usable(&p) => BucketPolar::from_sweep(&p),
                        // A *stored but degenerate* sweep.  rust-foil fails
                        // deterministically on these targets, so the entry
                        // itself is the proof: re-sweeping reproduces the
                        // same garbage.  Blacklist the key for the session
                        // and take the flat-plate fallback immediately —
                        // the value the doomed sweep would have produced.
                        Some(_) => {
                            drop(store);
                            bad_keys().lock().unwrap().insert(ck.clone());
                            fallback()
                        }
                        // Nothing stored: this is the cold first touch (or
                        // the previous holder's sweep stored nothing, which
                        // the blacklist check below catches).
                        None => {
                            drop(store);
                            if bad_keys().lock().unwrap().contains(&ck) {
                                fallback()
                            } else {
                                self.xfoil_simulate_polars(reynolds);
                                let store = self.store.lock().unwrap();
                                match store.get(&ck) {
                                    Some(p) if polar_is_usable(p) => {
                                        BucketPolar::from_sweep(p)
                                    }
                                    // Degenerate case: too few converged
                                    // points, or an unphysical (near-zero
                                    // drag) sweep.  The Python code recurses
                                    // forever here (its fallback never writes
                                    // to the DB); we return the flat-plate
                                    // model instead — and remember the key so
                                    // the design never pays for this doomed
                                    // sweep again.
                                    _ => {
                                        drop(store);
                                        bad_keys().lock().unwrap().insert(ck.clone());
                                        fallback()
                                    }
                                }
                            }
                        }
                    }
                };
                let mut keys = sim_keys().lock().unwrap();
                keys.remove(&ck);
                sim_cv().notify_all();
                polar
            }
        };

        let polar = Rc::new(polar);
        self.polars.borrow_mut().insert(key, polar.clone());
        polar
    }

    /// The Reynolds-grid buckets (warm targets) an evaluation at
    /// speed `v` will consult: the two grid buckets bracketing the foil's
    /// raw Reynolds number there (the low-Re blend zone needs only the
    /// first bucket; below the blend floor nothing is simulated).
    /// Split out so a worker pool can deduplicate its queue on these —
    /// adjacent stations share bracketing buckets, and per-station tasks
    /// would otherwise pile every worker onto the same first bucket.
    pub fn warm_plan(&self, v: f64) -> Vec<f64> {
        if self.plate_mode {
            return Vec::new();
        }
        let re = self.foil.borrow().reynolds(v);
        if re < RE_FLAT_PLATE {
            return Vec::new(); // analytic branch: nothing is simulated
        }
        if re < RE_MIN {
            return vec![RE_MIN];
        }
        let (lo, hi, _) = re_bracket(re);
        vec![re_grid(lo), re_grid(hi)]
    }

    /// Simulate and cache one [`warm_plan`] target (a Reynolds-grid
    /// bucket).  Cheap when the bucket is already cached; this
    /// is the expensive first-touch path of [`FoilSimulator::get_cl_cd`], split out so a
    /// worker pool can populate the shared store one distinct bucket per
    /// task.  No-op in plate mode (no polars are consulted).
    pub fn warm_bucket(&self, reynolds: f64) {
        if self.plate_mode {
            return;
        }
        self.bucket_polar(reynolds);
    }

    /// Simulate and cache the polar buckets an evaluation at speed `v`
    /// would need ([`warm_plan`] + [`warm_bucket`]).
    pub fn warm_polars(&self, v: f64) {
        for re in self.warm_plan(v) {
            self.warm_bucket(re);
        }
    }

    /// Simulate the polar with rust-foil and store it in the shared cache:
    /// the polar itself when the sweep converged, a degenerate marker when
    /// it failed (so the failure is cached too and never re-attempted).
    fn xfoil_simulate_polars(&self, reynolds: f64) {
        // The section the cache key names, not this station's exact shape
        // (see [`FoilLike::polar_section`]).
        let (x, y) = prepare_airfoil_coords(&self.foil.borrow().polar_section(), 42);

        // XFOIL marches the sweep, each point starting from the previous
        // solution, so a sweep that starts deep in negative stall can fail
        // wholesale or lose a wide stretch of angles.  When it does, sweep
        // again outwards from zero, where the boundary layer is easiest to
        // start, and as a last resort combine the two.
        let mut polar = sweep_section(&x, &y, reynolds, &[(-20.0, 20.0, 80)]);
        if !polar_is_usable(&polar) {
            let outward = sweep_section(&x, &y, reynolds, &[(0.0, -20.5, 41), (0.0, 20.0, 40)]);
            polar = if polar_is_usable(&outward) {
                outward
            } else {
                merge_sweeps(outward, &polar)
            };
        }

        let key = bucket_cache_key(&self.foil.borrow().hash(), reynolds);
        let mut store = self.store.lock().unwrap();
        if polar.alpha.len() < 5 {
            // The sweep failed — nothing usable to fit (see bucket_polar).
            // Cache the *failure* as a marker polar: a marker never passes
            // the polar checks, so any later fetch — this run or a future
            // one, since markers persist like any other polar — treats the
            // key as degenerate and never runs the doomed sweep again.
            // Without this, every fresh run re-attempted each failing
            // bucket once (the seeding warm-up on thick mechanical-law
            // root sections failed ~half its sweeps).
            crate::dprintln!(
                "polar sweep FAILED ({} pts): {} -> cached as degenerate marker",
                polar.alpha.len(),
                key
            );
            store.insert(
                key,
                StoredPolar {
                    alpha: Vec::new(),
                    cl: Vec::new(),
                    cd: Vec::new(),
                },
            );
            return;
        }

        crate::dprintln!("polar sweep: {} ({} pts)", key, polar.alpha.len());
        store.insert(key, polar);
    }
}

/// Run the alpha sweeps `(start, end, steps)` (degrees), each on a fresh
/// solver, and return the converged points in ascending alpha.
fn sweep_section(x: &[f64], y: &[f64], reynolds: f64, sweeps: &[(f64, f64, usize)]) -> StoredPolar {
    let mut points: Vec<(f64, f64, f64)> = Vec::new();
    for &(start, end, steps) in sweeps {
        let mut xf = rust_foil::XFoil::new();
        xf.set_show_output(false);
        xf.set_airfoil(x, y);
        xf.set_reynolds(reynolds);
        xf.set_max_iter(80);
        // Low-Re buckets trip transition early (see [`N_CRIT_HI_RE`]): the
        // e^n critical amplification is lowered there so the viscous solve
        // converges at all.
        xf.set_n_crit(if reynolds <= N_CRIT_HI_RE {
            N_CRIT_LOW_RE
        } else {
            N_CRIT_HIGH_RE
        });
        for (alpha_deg, cl, cd, _cm, _cp, converged) in xf.aseq(start, end, steps) {
            if converged {
                points.push((alpha_deg * DEG2RAD, cl, cd));
            }
        }
    }
    ascending(points)
}

/// Two sweeps' points together; `first` wins where both have an angle.
fn merge_sweeps(first: StoredPolar, second: &StoredPolar) -> StoredPolar {
    let points = |p: &StoredPolar| -> Vec<(f64, f64, f64)> {
        (0..p.alpha.len())
            .map(|i| (p.alpha[i], p.cl[i], p.cd[i]))
            .collect()
    };
    let mut all = points(&first);
    all.extend(points(second));
    ascending(all)
}

/// Sort points by alpha (stable), keeping the first of any repeated angle:
/// the interpolation needs strictly increasing alpha.
fn ascending(mut points: Vec<(f64, f64, f64)>) -> StoredPolar {
    points.sort_by(|a, b| a.0.total_cmp(&b.0));
    // Sweep steps are 0.5 deg, so closer angles are the same one up to
    // rounding.
    points.dedup_by(|later, kept| later.0 - kept.0 < 0.1 * DEG2RAD);
    StoredPolar {
        alpha: points.iter().map(|p| p.0).collect(),
        cl: points.iter().map(|p| p.1).collect(),
        cd: points.iter().map(|p| p.2).collect(),
    }
}

/// Build the airfoil coordinate pair fed to rust-foil for a polar sweep,
/// exactly as the Python's `xfoil_simulate_polars` does — except that the
/// trailing edge is closed.
///
/// rust-foil normalizes the input to unit chord itself (its `set_airfoil`
/// default, matching canonical XFOIL), so the chord-scaled coordinates can
/// be passed through as-is.  The TE close is a deliberate deviation: the
/// proply TE gap (~0.25 mm) has negligible aerodynamic effect but
/// destabilizes the low-Reynolds boundary-layer solve (rust-foil, like the
/// XFOIL family, struggles to converge an open-TE boundary layer below
/// Re ~ 2e5; the converged values there are non-physical).  The design
/// geometry keeps the gap.
fn prepare_airfoil_coords(foil: &impl FoilLike, n_points: usize) -> (Vec<f64>, Vec<f64>) {
    let (xl, yl, xu, yu) = foil.get_shape_points(n_points);

    // xcoords = concat(xl[::-1], xu), ycoords likewise: from the TE,
    // around the LE, back to the TE.
    let mut xc: Vec<f64> = xl.iter().rev().copied().collect();
    let mut yc: Vec<f64> = yl.iter().rev().copied().collect();
    for i in 0..n_points {
        xc.push(xu[i]);
        yc.push(yu[i]);
    }

    // Chop off overhang: keep points with x <= xcoords[0].
    let x0 = xc[0];
    let mut kept_x = Vec::new();
    let mut kept_y = Vec::new();
    for (x, y) in xc.iter().zip(yc.iter()) {
        if *x <= x0 {
            kept_x.push(*x);
            kept_y.push(*y);
        }
    }

    // Close the trailing edge by replacing the two TE endpoints with their
    // mean (see the function docs above).
    let n = kept_x.len();
    let mean_x = 0.5 * (kept_x[0] + kept_x[n - 1]);
    let mean_y = 0.5 * (kept_y[0] + kept_y[n - 1]);
    kept_x[0] = mean_x;
    kept_y[0] = mean_y;
    kept_x[n - 1] = mean_x;
    kept_y[n - 1] = mean_y;

    (kept_x, kept_y)
}

/// Convenience: build a shared polar store, loaded from `path`.
pub fn shared_store(path: &str) -> Arc<Mutex<PolarStore>> {
    Arc::new(Mutex::new(PolarStore::load(path)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::foil::{Naca4, NU_AIR};

    fn test_store() -> Arc<Mutex<PolarStore>> {
        let dir = std::env::temp_dir().join("proply_rs_sim_test");
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("cache.json");
        let _ = std::fs::remove_file(&path);
        Arc::new(Mutex::new(PolarStore::load(path.to_str().unwrap())))
    }

    #[test]
    fn reynolds_bracket_on_log_grid() {
        // v = 12 m/s, chord 0.05: Re = 12*0.05/15.11e-6 = 39709,
        // which lies between grid points 1 and 2.
        let f = Naca4::new(0.05, 0.12, 0.0, 0.4);
        let _fs = FoilSimulator::new(Rc::new(RefCell::new(f)), test_store());
        let re = 12.0 * 0.05 / NU_AIR;
        let (lo, hi, w) = re_bracket(re);
        assert_eq!((lo, hi), (1, 2), "re = {}", re);
        assert!(
            w > 0.0 && w < 1.0,
            "w = {} for re = {} between {} and {}",
            w,
            re,
            re_grid(lo),
            re_grid(hi)
        );
        // Exactly on a grid point: weight zero, bracket starts there.
        let (lo, _hi, w) = re_bracket(re_grid(5));
        assert_eq!(lo, 5);
        assert!(w.abs() < 1.0e-12);
        // Above the grid: clamped to the top pair, no extrapolation.
        let (lo, hi, w) = re_bracket(RE_MAX * 10.0);
        assert_eq!((lo, hi), (N_RE - 2, N_RE - 1));
        assert!((w - 1.0).abs() < 1.0e-12);
    }

    #[test]
    fn warm_plan_lists_distinct_bucket_targets() {
        // The warm targets are the bracketing Reynolds-grid buckets
        // — what a worker pool deduplicates its queue on.
        let chord = 0.05;
        let v = 22.0; // Re ~ 72800, between two grid points
        let f = Naca4::new(chord, 0.12, 0.0, 0.4);
        let store = test_store();
        let fs = FoilSimulator::new(Rc::new(RefCell::new(f.clone())), store.clone());
        let (lo, hi, _) = re_bracket(f.reynolds(v));
        let plan = fs.warm_plan(v);
        assert_eq!(plan, vec![re_grid(lo), re_grid(hi)]);

        // The low-Re blend zone needs only the first bucket; below the
        // blend floor nothing is simulated at all.
        let v_for = |re: f64| re * NU_AIR / chord;
        assert_eq!(
            fs.warm_plan(v_for(RE_MIN * 0.9)),
            vec![RE_MIN]
        );
        assert!(fs.warm_plan(v_for(RE_FLAT_PLATE * 0.9)).is_empty());
    }

    #[test]
    fn unsimulated_sections_pay_for_their_thickness() {
        // Regression: sections whose sweeps all fail had no drag at zero
        // incidence, and a design covered most of its blade with 50%-thick
        // ones.
        for re in [2.0e3, 3.0e4, 1.1e5, 1.0e6] {
            let cd = |t: f64| unsimulated_section(0.0, t, re).1;
            assert!(cd(0.06) > CD_FLOOR / 2.0);
            assert!(cd(0.5) > 0.25 && cd(0.5) > 3.0 * cd(0.2));
            assert!((1.1..1.4).contains(&cd(1.0)), "round section: {}", cd(1.0));
        }
        // Agrees with the simulated drag where both exist.
        let thin = section_drag(0.06, 1.1e5);
        assert!((0.010..0.016).contains(&thin), "{thin}");
        // Continuous where the simulated range ends.
        let f = Naca4::new(0.05, 0.3, 0.0, 0.4);
        let store = test_store();
        seed_bucket(&f, &store, RE_MIN, 1.0);
        let fs = FoilSimulator::new(Rc::new(RefCell::new(f)), store);
        let cd = |re: f64| fs.get_cd(re * NU_AIR / 0.05, 0.05);
        let (a, b) = (cd(RE_FLAT_PLATE * 0.999999), cd(RE_FLAT_PLATE * 1.000001));
        assert!((a - b).abs() < 1.0e-5, "{a} vs {b}");
    }

    #[test]
    fn one_polar_serves_every_speed_at_a_reynolds_number() {
        // Regression: the Mach number was part of the cache key although the
        // simulation never used it, so one bucket was swept once per Mach
        // step.  A small fast section and a large slow one share the polar.
        let store = test_store();
        let small = Naca4::new(0.01, 0.13, 0.02, 0.4);
        let large = Naca4::new(0.1, 0.13, 0.02, 0.4);
        let v = 100.0;
        let (lo, hi, _) = re_bracket(small.reynolds(v));
        seed_bucket(&small, &store, re_grid(lo), 0.5);
        seed_bucket(&small, &store, re_grid(hi), 0.5);
        let a = 5.0 * DEG2RAD;
        let want = 0.5 * 2.0 * std::f64::consts::PI * a;
        for (f, v) in [(small, v), (large, v / 10.0)] {
            let fs = FoilSimulator::new(Rc::new(RefCell::new(f)), store.clone());
            assert!((fs.get_cl(v, a) - want).abs() < 1.0e-9);
        }
    }

    #[test]
    fn flat_plate_fallback_outside_envelope() {
        let f = Naca4::new(0.05, 0.12, 0.0, 0.4);
        let fs = FoilSimulator::new(Rc::new(RefCell::new(f)), test_store());
        // |alpha| beyond the stall-blend window (>= 33 deg) is pure flat plate.
        let alpha = 35.0 * DEG2RAD;
        let cl = fs.get_cl(10.0, alpha);
        let cd = fs.get_cd(10.0, alpha);
        assert!((cl - 2.0 * std::f64::consts::PI * alpha).abs() < 1e-12);
        assert!((cd - 1.28 * alpha.sin()).abs() < 1e-12);
    }

    #[test]
    fn stall_blend_is_continuous_across_thirty_degrees() {
        // Regression (browser_demo plate-vs-full-polar discrepancy): the
        // legacy hard switch at |alpha| > 30° made cl/cd jump (a fitted cl of
        // ~1 just below 30° vs 2 pi alpha ~ 3.3 just above), and the design
        // optimizers exploited the cliff as a free lift source.  The blend
        // must be continuous — and smooth — across the old switch point, so
        // an optimizer cannot gain a free force jump by crossing it.
        let chord = 0.1;
        let v = 11.0; // Re ~ 72800, between two grid points
        let f = Naca4::new(chord, 0.12, 0.0, 0.4);
        let store = test_store();
        let fs = FoilSimulator::new(Rc::new(RefCell::new(f.clone())), store.clone());

        // Distinctive seeded polars (cl = 0.5 * 2 pi alpha, cd quadratic) on
        // the bracketing buckets: the blend mixes the polar with the
        // flat-plate model, so the result must move continuously through the
        // 30° boundary with no step between the two models.
        let re_raw = f.reynolds(v);
        let (lo, hi, _) = re_bracket(re_raw);
        seed_bucket(&f, &store, re_grid(lo), 0.5);
        seed_bucket(&f, &store, re_grid(hi), 0.5);

        let eps = 1.0e-9;
        let a30 = 30.0 * DEG2RAD;
        let cl_lo = fs.get_cl(v, a30 - eps);
        let cl_hi = fs.get_cl(v, a30 + eps);
        let cd_lo = fs.get_cd(v, a30 - eps);
        let cd_hi = fs.get_cd(v, a30 + eps);
        // No jump: the 30°-crossing step must be gone entirely (the old code
        // stepped by most of the difference between the polar and the plate).
        let scale = (2.0 * std::f64::consts::PI * a30).abs().max(1.0);
        assert!(
            (cl_lo - cl_hi).abs() < 1.0e-6 * scale,
            "cl jump at 30°: {} vs {}",
            cl_lo,
            cl_hi
        );
        assert!(
            (cd_lo - cd_hi).abs() < 1.0e-6,
            "cd jump at 30°: {} vs {}",
            cd_lo,
            cd_hi
        );
        // The blend lies between the weak polar and the flat plate inside the
        // window, and the flat plate alone governs beyond it.
        let a40 = 40.0 * DEG2RAD;
        assert!(
            (fs.get_cl(v, a40) - 2.0 * std::f64::consts::PI * a40).abs() < 1e-12,
            "pure flat plate above the window"
        );
        let a10 = 10.0 * DEG2RAD;
        assert!(
            (fs.get_cl(v, a10) - 0.5 * 2.0 * std::f64::consts::PI * a10).abs() < 1e-6,
            "pure polar below the window"
        );
    }

    /// Seed `k`-scaled synthetic polar data (cl = k * 2 pi alpha, cd quadratic) under the store key of the grid Reynolds
    /// number `g`.
    fn seed_bucket(
        f: &Naca4,
        store: &Arc<Mutex<PolarStore>>,
        g: f64,
        k: f64,
    ) {
        let mut alpha = Vec::new();
        let mut cl = Vec::new();
        let mut cd = Vec::new();
        for i in 0..81 {
            let a = (-20.0 + 0.5 * i as f64) * DEG2RAD;
            alpha.push(a);
            cl.push(k * 2.0 * std::f64::consts::PI * a);
            cd.push(0.005 + 0.3 * a * a);
        }
        let key = bucket_cache_key(&f.hash(), g);
        store
            .lock()
            .unwrap()
            .insert(key, StoredPolar { alpha, cl, cd });
    }


    #[test]
    fn polar_matches_stored_data() {
        // The lookup must find the stored bucket data and reproduce it.  The interpolation fetches both bracketing
        // buckets, so seed them with the same polar.
        let chord = 0.1;
        let v = 11.0; // Re ~ 72800
        let f = Naca4::new(chord, 0.12, 0.0, 0.4);
        let store = test_store();
        let fs = FoilSimulator::new(Rc::new(RefCell::new(f.clone())), store.clone());

        let re_raw = f.reynolds(v);
        let (lo, hi, _w) = re_bracket(re_raw);
        seed_bucket(&f, &store, re_grid(lo), 1.0);
        seed_bucket(&f, &store, re_grid(hi), 1.0);

        let a = 5.0 * DEG2RAD;
        let cl_ref = 2.0 * std::f64::consts::PI * a;
        let cl_est = fs.get_cl(v, a);
        assert!(
            (cl_est - cl_ref).abs() < 1e-6,
            "cl_est {} cl_ref {}",
            cl_est,
            cl_ref
        );
        let cd_ref = 0.005 + 0.3 * a * a;
        let cd_est = fs.get_cd(v, a);
        assert!(
            (cd_est - cd_ref).abs() < 1e-6,
            "cd_est {} cd_ref {}",
            cd_est,
            cd_ref
        );
    }

    #[test]
    fn polars_interpolate_across_reynolds() {
        // Adjacent buckets carry different polars; cl must move continuously
        // from one to the other in log-Re, with no step at the bucket
        // boundary (the snapped behaviour jumped by the full
        // bucket-to-bucket difference).
        let chord = 0.05;
        let v_for = |re: f64| re * NU_AIR / chord;
        let f = Naca4::new(chord, 0.12, 0.0, 0.4);
        let store = test_store();
        let fs = FoilSimulator::new(Rc::new(RefCell::new(f.clone())), store.clone());

        // cl_k(alpha) = k * 2 pi alpha; buckets 1..3 get k = 1, 3, 5.
        seed_bucket(&f, &store, re_grid(1), 1.0);
        seed_bucket(&f, &store, re_grid(2), 3.0);
        seed_bucket(&f, &store, re_grid(3), 5.0);

        let a = 5.0 * DEG2RAD;
        let tau = 2.0 * std::f64::consts::PI;
        let cl_at = |re: f64| fs.get_cl(v_for(re), a);

        // On grid points the bucket's own polar is returned.
        assert!((cl_at(re_grid(1)) - tau * a).abs() < 1e-9);
        assert!((cl_at(re_grid(2)) - 3.0 * tau * a).abs() < 1e-9);
        // Log-midpoint: exactly the mean of the bracketing polars.
        let re_mid = (re_grid(1) * re_grid(2)).sqrt();
        assert!((cl_at(re_mid) - 2.0 * tau * a).abs() < 1e-9);
        // Continuity across a bucket boundary (this is the regression: the
        // snapped code stepped by the full (3-1) * tau * a here).
        let eps = 1.0e-6;
        let below = cl_at(re_grid(2) * (1.0 - eps));
        let above = cl_at(re_grid(2) * (1.0 + eps));
        assert!(
            (below - above).abs() < 1.0e-4 * tau * a,
            "bucket-boundary step: {} vs {}",
            below,
            above
        );
    }

    #[test]
    fn polar_physicality_guard() {
        // rust-foil sometimes "converges" with cd ~ 0 (a failed viscous
        // solve); such a sweep gives spurious cl/cd
        // peaks of 200+ that best_alpha chases.  The guard must reject those
        // sweeps (and NaNs) while accepting healthy drag levels.  (A
        // rejected cached sweep is re-simulated; the flat-plate fallback only
        // applies when that fails too, which cannot be forced here.)
        let mk = |cd_val: f64| {
            let mut alpha = Vec::new();
            let mut cl = Vec::new();
            let mut cd = Vec::new();
            for i in 0..41 {
                let a = (-20.0 + i as f64) * DEG2RAD;
                alpha.push(a);
                cl.push(2.0 * std::f64::consts::PI * a);
                cd.push(cd_val.max(0.01 + 0.3 * a.abs()));
            }
            StoredPolar { alpha, cl, cd }
        };
        // Healthy drag passes.
        assert!(polar_is_physical(&mk(0.02)));
        // Near-zero drag inside the working window is rejected...
        let mut garbage = mk(0.02);
        for (i, cdv) in garbage.cd.iter_mut().enumerate() {
            if garbage.alpha[i].abs() <= 10.0 * DEG2RAD {
                *cdv = 1.0e-9;
            }
        }
        assert!(!polar_is_physical(&garbage), "zero-drag sweep accepted");
        // ...as is NaN drag.
        let mut nan_p = mk(0.02);
        nan_p.cd[20] = f64::NAN;
        assert!(!polar_is_physical(&nan_p), "NaN-drag sweep accepted");
    }

    /// A smooth synthetic sweep with the angles in `hole` (degrees) missing.
    fn sweep_with_hole(hole: std::ops::Range<f64>) -> StoredPolar {
        ascending(
            (0..81)
                .map(|i| -20.0 + 0.5 * i as f64)
                .filter(|d| !hole.contains(d))
                .map(|d| {
                    let a = d * DEG2RAD;
                    (a, 5.0 * a, 0.012 + 0.6 * a * a)
                })
                .collect(),
        )
    }

    #[test]
    fn sweeps_with_a_hole_in_the_working_range_are_rejected() {
        // Regression: a sweep that lost -13..7.5 deg kept 38 points and was
        // accepted; its polynomial fit reached cd = -0.51.
        assert!(!polar_is_usable(&sweep_with_hole(-13.0..7.5)));
        assert!(!polar_is_usable(&sweep_with_hole(5.0..20.5)), "ends too early");
        assert!(!polar_is_usable(&sweep_with_hole(-20.5..0.0)), "starts too late");
        // Small holes, and losses outside the working range, are fine.
        assert!(polar_is_usable(&sweep_with_hole(2.0..4.0)));
        assert!(polar_is_usable(&sweep_with_hole(12.0..20.5)));
        assert!(polar_is_usable(&sweep_with_hole(-20.5..-6.0)));
    }

    #[test]
    fn maximum_lift_is_that_of_the_simulated_sweep() {
        let mut sweep = sweep_with_hole(99.0..99.0);
        for (a, cl) in sweep.alpha.iter().zip(sweep.cl.iter_mut()) {
            // Lift peaks at 10 degrees; the flat plate beyond keeps rising.
            *cl = 1.2 - 40.0 * (a - 10.0 * DEG2RAD).powi(2);
        }
        let stall = BucketPolar::from_sweep(&sweep).max_lift_alpha().unwrap();
        assert!((stall / DEG2RAD - 10.0).abs() < 0.5, "{}", stall / DEG2RAD);
        assert!(BucketPolar::FlatPlate { cd0: 0.02 }.max_lift_alpha().is_none());
    }

    #[test]
    fn drag_stays_positive_and_polars_continuous_at_every_angle() {
        for hole in [99.0..99.0, 12.0..20.5, -20.5..-6.0, 2.0..4.0] {
            let sweep = sweep_with_hole(hole.clone());
            assert!(polar_is_usable(&sweep));
            let polar = BucketPolar::from_sweep(&sweep);
            let mut last = polar.eval(-45.0 * DEG2RAD);
            for i in -4500..=4500 {
                let (cl, cd) = polar.eval(i as f64 * 0.01 * DEG2RAD);
                assert!(cd >= 0.012 - 1.0e-9, "cd {cd} at {i} ({hole:?})");
                assert!((cl - last.0).abs() < 0.01, "cl step at {i} ({hole:?})");
                assert!((cd - last.1).abs() < 0.01, "cd step at {i} ({hole:?})");
                last = (cl, cd);
            }
        }
        // The flat plate drags at negative angles too.
        assert!(flat_plate(-0.1).1 > 0.0);
    }

    #[test]
    fn incomplete_sweep_is_recovered() {
        // The real case behind the hole test: NACA 4-series, 4% camber, 10%
        // thick at the grid bucket near Re 113k, including the off-grid
        // 9.51% section whose own sweep lost -13..7.5 deg.
        let chord = 0.05;
        let sim = |t: f64| {
            let f = Naca4::new(chord, t, 0.04, 0.4);
            let fs = FoilSimulator::new(
                Rc::new(RefCell::new(f)),
                Arc::new(Mutex::new(PolarStore::in_memory())),
            );
            fs.get_cl_cd(re_grid(6) * NU_AIR / chord, 4.0 * DEG2RAD)
        };
        let (cl, cd) = sim(0.0951);
        assert!((0.7..1.1).contains(&cl), "cl {cl}");
        assert!((0.01..0.04).contains(&cd), "cd {cd}");
        assert_eq!((cl, cd), sim(0.1049), "same key, same polar");
    }

    #[test]
    fn low_re_blends_flat_plate_with_first_bucket() {
        // Below the grid floor the polar blends from the first bucket down
        // to the flat-plate model over [RE_FLAT_PLATE, RE_MIN); below
        // RE_FLAT_PLATE the analytic branch is exact.
        let chord = 0.05;
        let v_for = |re: f64| re * NU_AIR / chord;
        let f = Naca4::new(chord, 0.12, 0.0, 0.4);
        let store = test_store();
        let fs = FoilSimulator::new(Rc::new(RefCell::new(f.clone())), store.clone());

        // A distinctive first bucket: cl = 0.5 * 2 pi alpha.
        seed_bucket(&f, &store, RE_MIN, 0.5);

        let a = 5.0 * DEG2RAD;
        let tau = 2.0 * std::f64::consts::PI;
        // Just below the grid floor: nearly the first bucket's polar.
        let cl = fs.get_cl(v_for(RE_MIN * (1.0 - 1.0e-9)), a);
        assert!((cl - 0.5 * tau * a).abs() < 1e-6, "cl {}", cl);
        // Near the bottom of the blend: nearly the flat plate.
        let cl = fs.get_cl(v_for(RE_FLAT_PLATE * (1.0 + 1.0e-9)), a);
        assert!((cl - tau * a).abs() < 1e-6, "cl {}", cl);
        // Below the blend floor the analytic flat plate is exact.
        let cl = fs.get_cl(v_for(RE_FLAT_PLATE * 0.999), a);
        assert!((cl - tau * a).abs() < 1e-12, "cl {}", cl);
    }

    #[test]
    fn stored_degenerate_polar_is_not_resimulated() {
        // A stored sweep with unphysical (near-zero) drag must fall back to
        // the flat-plate model WITHOUT re-running the sweep: rust-foil
        // fails deterministically on those targets, and re-sweeping them on
        // every design pass used to dominate warm runs (the honda cache
        // held 29 such polars of 348; a re-run spent ~90% of its time
        // re-simulating them).  If the code regressed and re-swept, the
        // *real* polar (cd ~ 0.008 at 5°) would come back instead of the
        // flat-plate fallback, and this assertion fails.
        let chord = 0.06;
        let v = 22.0; // Re ~ 87k, between two buckets
        // A foil configuration no other test uses, so the session-wide
        // degenerate-key blacklist below cannot leak into their keys.
        let f = Naca4::new(chord, 0.14, 0.01, 0.35);
        let store = test_store();
        let fs = FoilSimulator::new(Rc::new(RefCell::new(f.clone())), store.clone());
        let re_raw = f.reynolds(v);
        let (lo, hi, _) = re_bracket(re_raw);
        let tau = 2.0 * std::f64::consts::PI;
        for g in [re_grid(lo), re_grid(hi)] {
            let mut alpha = Vec::new();
            let mut cl = Vec::new();
            let mut cd = Vec::new();
            for i in 0..41 {
                let a = (-20.0 + i as f64) * DEG2RAD;
                alpha.push(a);
                cl.push(tau * a);
                cd.push(1.0e-9); // the degenerate signature: ~zero drag
            }
            let key = bucket_cache_key(&f.hash(), g);
            store
                .lock()
                .unwrap()
                .insert(key, StoredPolar { alpha, cl, cd });
        }
        let a = 5.0 * DEG2RAD;
        let cd = fs.get_cd(v, a);
        let cd_expected = {
            // Blended between the two buckets, each with its own friction.
            let (lo, hi, w) = re_bracket(re_raw);
            let at = |i| unsimulated_section(a, 0.14, re_grid(i)).1;
            (1.0 - w) * at(lo) + w * at(hi)
        };
        assert!(
            (cd - cd_expected).abs() < 1.0e-12,
            "cd {} should be the flat-plate fallback {} (a stored degenerate polar must not be re-simulated)",
            cd,
            cd_expected
        );
    }

    #[test]
    fn bad_key_sidecar_round_trips() {
        // The CLI persists the session's degenerate-key markers so future
        // runs skip the doomed sweeps.  The probe key is unique to this
        // test, so the shared session set is only ever *extended* by it
        // (never cleared) and no other test can collide with it.
        let dir = std::env::temp_dir().join(format!("proply-bad-keys-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let cache = dir.join("cache.json");
        let cs = cache.to_str().unwrap().to_string();
        let side = bad_keys_sidecar(&cs);
        let probe = "proply-probe-bad-key|12345.6|0.05";

        // A hand-written sidecar loads into the session set...
        std::fs::write(&side, format!(r#"["{probe}"]"#)).unwrap();
        load_persisted_bad_keys(&cs);
        assert!(bad_keys().lock().unwrap().contains(probe));
        // ...and saving persists it (with whatever else the session holds).
        save_persisted_bad_keys(&cs);
        let text = std::fs::read_to_string(&side).expect("sidecar written");
        let parsed: Vec<String> = serde_json::from_str(&text).expect("sidecar parses");
        assert!(parsed.contains(&probe.to_string()), "probe key persisted");

        bad_keys().lock().unwrap().remove(probe);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn airfoil_coords_close_the_trailing_edge() {
        // Regression test for the polar-preparation fix: rust-foil needs a
        // closed-TE airfoil or the low-Reynolds viscous solution breaks.
        // (Normalization is rust-foil's own default now; the coordinates
        // stay chord-scaled here.)
        let mut f = Naca4::new(0.02, 0.10, 0.0, 0.4);
        f.base.set_trailing_edge(0.25 / 1000.0);
        let (x, y) = prepare_airfoil_coords(&f, 42);
        let n = x.len();
        assert_eq!(n, y.len());
        // Closed TE: the first and last points coincide.
        assert!((x[0] - x[n - 1]).abs() < 1e-12, "TE not closed");
        assert!((y[0] - y[n - 1]).abs() < 1e-12, "TE not closed");
        // Coordinates are still chord-scaled (max x ~ chord, not 1).
        let mut mx = f64::NEG_INFINITY;
        for v in &x {
            mx = mx.max(*v);
        }
        assert!((mx - 0.02).abs() < 1e-3, "max x {} (chord-scaled)", mx);
        // 84 points (42 per side), and the LE is a single point.
        assert_eq!(n, 84);
    }
}