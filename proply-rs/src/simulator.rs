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

use crate::air::Air;
use crate::cache::{PolarStore, StoredPolar};
use crate::foil::{polar_grid_gap, polar_grid_thickness, FoilLike};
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
/// Least profile drag a simulated point may have, as a share of the laminar
/// friction on both sides of a flat plate (Blasius).  No section gets below
/// that friction, but rust-foil occasionally "converges" to less, down to
/// cd ~ 0, which makes cl/cd peaks of 200+ that `best_alpha` happily chases.
/// A fixed floor of 0.004 was wrong both ways: thin sections really reach it
/// above Re ~ 1e6, and at Re 1e5 it let false solutions through.
const FRICTION_SHARE_MIN: f64 = 0.9;

/// The least credible cd at a Reynolds number (see [`FRICTION_SHARE_MIN`]).
fn cd_floor(reynolds: f64) -> f64 {
    FRICTION_SHARE_MIN * 2.0 * 1.328 / reynolds.sqrt()
}

/// Floor for polars whose Reynolds number is not at hand: [`cd_floor`] at the
/// top of the grid.  Sweeps are cleaned point by point when they are run, so
/// this only catches bad stored data.
const CD_FLOOR: f64 = 0.0016;

/// Critical amplification of the e^n transition model at every Reynolds
/// number: XFOIL's standard value, for an average wind tunnel.  It was 5 up to
/// Re 100k, because 9 did not converge there; it does now, and 5 gives 22% too
/// little drag at Re 60k-100k on sections measured in a wind tunnel, where 9
/// is within 8% (RESEARCH.md, experiment 1).
const N_CRIT: f64 = 9.0;

/// Version of the way polars are simulated, part of every cache key.
/// Increase it whenever a change makes cached polars (or cached failure
/// markers) wrong, so the old entries are never found again.
///
/// 2: sections are simulated on the 0.01 shape grid their key names, and
/// incomplete sweeps are re-run outwards from zero lift.
/// 3: thick cambered sections no longer fail in rust-foil, the trailing edge
/// closes without a kink, sweeps run outwards from zero on the outlines of
/// [`POLAR_POINTS`], and points are dropped by [`cd_floor`].
/// 4: [`N_CRIT`] is 9 below Re 100k too.
/// 5: sections are simulated with their trailing-edge gap.
const POLAR_VERSION: u32 = 5;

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
    /// Filled in from the same section at the nearest Reynolds numbers that
    /// could be simulated: `(below, friction ratio)` and `(above, ...)`,
    /// with the weight of the second (see [`FoilSimulator::fill_bucket`]).
    Filled {
        below: (Rc<BucketPolar>, f64),
        above: (Rc<BucketPolar>, f64),
        w: f64,
    },
}

/// Thickest section (fraction of chord) whose missing polars are filled in
/// from other Reynolds numbers.  Thicker ones sit at the root, carry little
/// thrust, and often fail over the whole range, each try costing a sweep.
const FILL_THICKNESS: f64 = 0.16 + 1.0e-9;

/// How many grid buckets away to look for a polar to fill a gap from (three
/// are a factor of two in Reynolds number).
const FILL_REACH: usize = 3;

/// Profile drag falls about as Re^-0.2 between grid buckets where the
/// boundary layer is turbulent over much of the section.
const FILL_CD_EXPONENT: f64 = -0.2;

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

    /// The angles of zero and of maximum lift of the simulated sweep, `None`
    /// without one.
    fn lift_range(&self) -> Option<(f64, f64)> {
        const SAMPLES: usize = 120;
        if let BucketPolar::Filled { below, above, w } = self {
            return Some(lerp(below.0.lift_range()?, above.0.lift_range()?, *w));
        }
        let BucketPolar::Sweep { cl, lo, hi, .. } = self else {
            return None;
        };
        let at = |k: usize| lo + (hi - lo) * k as f64 / SAMPLES as f64;
        let lift: Vec<f64> = (0..=SAMPLES).map(|k| cl.eval(at(k))).collect();
        let top = (0..=SAMPLES).max_by(|a, b| lift[*a].total_cmp(&lift[*b]))?;
        // Zero lift is the first crossing on the way down from the maximum.
        let zero = match (0..top).rev().find(|&k| lift[k] <= 0.0) {
            Some(k) => at(k) + (at(k + 1) - at(k)) * lift[k] / (lift[k] - lift[k + 1]),
            None => *lo,
        };
        Some((zero, at(top)))
    }

    /// (cl, cd) at `alpha` (radians).
    fn eval(&self, alpha: f64) -> (f64, f64) {
        let plate = flat_plate(alpha);
        match self {
            BucketPolar::FlatPlate { cd0 } => (plate.0, plate.1 + cd0),
            BucketPolar::Filled { below, above, w } => {
                let of = |(polar, drag): &(Rc<BucketPolar>, f64)| {
                    let (cl, cd) = polar.eval(alpha);
                    (cl, cd * drag)
                };
                lerp(of(below), of(above), *w)
            }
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
    /// What [`FoilSimulator::bucket_polar`] uses where the sweep failed.
    filled: BucketCache,
    /// When set, CL/CD come from the analytic flat-plate model (2 pi alpha,
    /// 1.28 |sin alpha|) instead of simulated polars — used for testing the
    /// design chain against the Python `PlateSimulatedFoil`.
    plate_mode: bool,
    /// The air the section moves through.
    air: Air,
}

/// Mach number above which the polars are not used, only the analytic model of
/// an unsimulated section.
const MACH_MAX: f64 = 0.97;

/// Sections this thick (fraction of chord) are not simulated: none of the
/// 1140 polars the gallery asked for at or above it was usable, against 99%
/// of those below 40%.
const UNSIMULATED_THICKNESS: f64 = 0.45 - 1.0e-9;

/// Keyed cache of interpolated polars.  The cache belongs to one [`FoilSimulator`],
/// whose foil changes shape only with its chord: in thickness (to hold the
/// trailing edge, or its stiffness) and in the trailing-edge gap's share.  So
/// (Reynolds bucket, thickness, gap), the last two on their polar grids,
/// identifies the polar without hashing the foil on every lookup.
type BucketCache = RefCell<HashMap<(u64, u64, u64), Rc<BucketPolar>>>;

impl<F: FoilLike> FoilSimulator<F> {
    pub fn new(foil: Rc<RefCell<F>>, store: Arc<Mutex<PolarStore>>) -> Self {
        Self {
            foil,
            store,
            polars: RefCell::new(HashMap::new()),
            filled: RefCell::new(HashMap::new()),
            plate_mode: false,
            air: Air::SEA_LEVEL,
        }
    }

    /// The shared foil's current chord (used by the optimizer as the
    /// initial chord guess, mirroring `foil_simulator.foil.chord`).
    pub fn chord(&self) -> f64 {
        self.foil.borrow().chord()
    }

    /// Use the air of another altitude (sea level by default).
    pub fn set_air(&mut self, air: Air) {
        self.air = air;
    }

    pub fn air(&self) -> Air {
        self.air
    }

    /// Reynolds number at speed `v` in this simulator's air.
    fn reynolds(&self, v: f64) -> f64 {
        self.foil.borrow().reynolds(v) * (crate::air::NU_0 / self.air.nu)
    }

    /// Mach number at speed `v` in this simulator's air.
    fn mach(&self, v: f64) -> f64 {
        self.foil.borrow().mach(v) * (crate::air::SOUND_0 / self.air.sound)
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
        let (ma, re) = (self.mach(v), self.reynolds(v));
        let t = self.foil.borrow().thickness();
        if ma > MACH_MAX || re < RE_FLAT_PLATE {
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

    /// The attack angles (rad) of zero and of maximum lift at speed `v`,
    /// blended between the bracketing Reynolds buckets like the polars themselves.  `None`
    /// when a bucket has no simulated polar: the flat plate never stalls.
    pub fn lift_range(&self, v: f64) -> Option<(f64, f64)> {
        if self.plate_mode {
            return None;
        }
        let (ma, re) = (self.mach(v), self.reynolds(v));
        if ma > MACH_MAX || re < RE_FLAT_PLATE {
            return None;
        }
        let (lo, hi, w) = re_bracket(re.max(RE_MIN));
        let at_lo = self.bucket_polar(re_grid(lo)).lift_range()?;
        if w <= 0.0 {
            return Some(at_lo);
        }
        let at_hi = self.bucket_polar(re_grid(hi)).lift_range()?;
        Some(lerp(at_lo, at_hi, w))
    }

    /// The share (0..1) of the section model at speed `v` that comes from the
    /// section's own polars, not from a fill or the flat plate.
    pub fn simulated_share(&self, v: f64) -> f64 {
        if self.plate_mode {
            return 0.0;
        }
        let (ma, re) = (self.mach(v), self.reynolds(v));
        if ma > MACH_MAX || re < RE_FLAT_PLATE {
            return 0.0;
        }
        let own = |k: usize| match *self.simulated_polar(re_grid(k)) {
            BucketPolar::Sweep { .. } => 1.0,
            _ => 0.0,
        };
        if re < RE_MIN {
            return own(0) * (re / RE_FLAT_PLATE).ln() / (RE_MIN / RE_FLAT_PLATE).ln();
        }
        let (lo, hi, w) = re_bracket(re);
        (1.0 - w) * own(lo) + w * own(hi)
    }

    /// The section model of the single grid bucket at `reynolds` (a
    /// [`re_grid`] point), the fetch the interpolation blends: its simulated
    /// polar, or one filled in where the sweep failed.
    fn bucket_polar(&self, reynolds: f64) -> Rc<BucketPolar> {
        let polar = self.simulated_polar(reynolds);
        let (thickness, gap) = self.polar_shape();
        if !matches!(*polar, BucketPolar::FlatPlate { .. }) || thickness > FILL_THICKNESS {
            return polar;
        }
        let key = (reynolds.to_bits(), thickness.to_bits(), gap.to_bits());
        if let Some(filled) = self.filled.borrow().get(&key) {
            return filled.clone();
        }
        let filled = self.fill_bucket(reynolds).map_or(polar, Rc::new);
        self.filled.borrow_mut().insert(key, filled.clone());
        filled
    }

    /// A stand-in for a bucket whose sweep failed: the section's nearest
    /// simulated polars below and above in Reynolds number, blended in
    /// log-Re, with the drag scaled by friction.  `None` when there are none
    /// within [`FILL_REACH`].
    fn fill_bucket(&self, reynolds: f64) -> Option<BucketPolar> {
        let k = (0..N_RE).find(|&k| re_grid(k) >= reynolds * (1.0 - 1.0e-9))?;
        let usable = |j: usize| {
            let polar = self.simulated_polar(re_grid(j));
            matches!(*polar, BucketPolar::Sweep { .. }).then(|| {
                let drag = (re_grid(k) / re_grid(j)).powf(FILL_CD_EXPONENT);
                (j, (polar, drag))
            })
        };
        let below = (1..=FILL_REACH.min(k)).find_map(|d| usable(k - d));
        let above = (1..=FILL_REACH.min(N_RE - 1 - k)).find_map(|d| usable(k + d));
        Some(match (below, above) {
            (Some((i, below)), Some((j, above))) => BucketPolar::Filled {
                below,
                above,
                w: (k - i) as f64 / (j - i) as f64,
            },
            (Some((_, one)), None) | (None, Some((_, one))) => BucketPolar::Filled {
                below: one.clone(),
                above: one,
                w: 0.0,
            },
            (None, None) => return None,
        })
    }

    /// The thickness and trailing-edge gap of the section's polars: what
    /// changes of the shape while a design runs.
    fn polar_shape(&self) -> (f64, f64) {
        let foil = self.foil.borrow();
        let t = polar_grid_thickness(foil.thickness());
        (t, polar_grid_gap(foil.trailing_edge(), t))
    }

    /// The memoized interpolant of a grid bucket's cached polar, simulated
    /// with rust-foil on first use; the flat plate where that fails.
    fn simulated_polar(&self, reynolds: f64) -> Rc<BucketPolar> {
        let (thickness, gap) = self.polar_shape();
        let key = (reynolds.to_bits(), thickness.to_bits(), gap.to_bits());
        let fallback = || BucketPolar::FlatPlate {
            cd0: section_drag(thickness, reynolds),
        };
        if let Some(polar) = self.polars.borrow().get(&key) {
            return polar.clone();
        }

        let hash = self.foil.borrow().hash();
        let ck = bucket_cache_key(&hash, reynolds);
        let cached = {
            let store = self.store.lock().unwrap();
            store.get(&ck).cloned()
        };
        let polar = match &cached {
            // A good stored polar counts, even where an earlier run's sweep
            // failed: the store may have been improved or shared since.
            Some(p) if polar_is_usable(p) => BucketPolar::from_sweep(p),
            None if thickness >= UNSIMULATED_THICKNESS => fallback(),
            // This session (or a previous run — see
            // load_persisted_bad_keys) already proved the key degenerate:
            // skip the sweep, which would end in this fallback too.
            _ if bad_keys().lock().unwrap().contains(&ck) => fallback(),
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
    /// first bucket; below the blend floor, and above the Mach number the
    /// polars are used up to, nothing is simulated).
    /// Split out so a worker pool can deduplicate its queue on these —
    /// adjacent stations share bracketing buckets, and per-station tasks
    /// would otherwise pile every worker onto the same first bucket.
    pub fn warm_plan(&self, v: f64) -> Vec<f64> {
        if self.plate_mode {
            return Vec::new();
        }
        let re = self.reynolds(v);
        if self.mach(v) > MACH_MAX || re < RE_FLAT_PLATE {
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
        let polar = simulate_section(&self.foil.borrow().polar_section(), reynolds);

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

/// Simulate a section's polar.  Whether the viscous solve converges is partly
/// luck, so a section whose sweep comes back incomplete is tried again on the
/// other outlines of [`POLAR_POINTS`], and as a last resort all that converged
/// is put together.  What comes back may still be incomplete.
fn simulate_section(foil: &impl FoilLike, reynolds: f64) -> StoredPolar {
    let mut all: Option<StoredPolar> = None;
    for n_points in POLAR_POINTS {
        let (x, y) = prepare_airfoil_coords(foil, n_points);
        // Each point starts from the previous solution, so sweep outwards
        // from zero, where the boundary layer is easiest to start.  Starting
        // in deep negative stall lost a third of the sections.
        let polar = sweep_section(&x, &y, reynolds, &[(0.0, -0.5, 41), (0.5, 0.5, 39)]);
        if polar_is_usable(&polar) {
            return polar;
        }
        let both = match all {
            Some(earlier) => merge_sweeps(earlier, &polar),
            None => polar,
        };
        if polar_is_usable(&both) {
            return both;
        }
        all = Some(both);
    }
    all.expect("POLAR_POINTS is not empty")
}

/// Give a sweep up after this many angles in a row without a solution: it is
/// then past the stall, where each failure costs more than ten good points.
const MAX_FAILURES: usize = 6;

/// Run the alpha sweeps `(start, step, points)` (degrees), each on a fresh
/// solver, and return the converged points in ascending alpha, without those
/// of impossibly low drag ([`cd_floor`]).
fn sweep_section(x: &[f64], y: &[f64], reynolds: f64, sweeps: &[(f64, f64, usize)]) -> StoredPolar {
    let mut points: Vec<(f64, f64, f64)> = Vec::new();
    for &(start, step, n) in sweeps {
        let mut xf = rust_foil::XFoil::new();
        xf.set_show_output(false);
        xf.set_airfoil(x, y);
        xf.set_reynolds(reynolds);
        xf.set_max_iter(80);
        xf.set_n_crit(N_CRIT);
        let mut failures = 0;
        for i in 0..n {
            let alpha_deg = start + step * i as f64;
            // A sweep of one point, continuing from the solver's last state.
            let (_, cl, cd, _, _, converged) = xf.aseq(alpha_deg, alpha_deg + step, 1)[0];
            if converged && cl.is_finite() && cd > cd_floor(reynolds) {
                points.push((alpha_deg * DEG2RAD, cl, cd));
                failures = 0;
                continue;
            }
            failures += 1;
            if failures >= MAX_FAILURES {
                break;
            }
            // A failed solution is a bad start for the next point.
            xf.reset_bls();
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

/// Points per side of the outlines the polars are simulated on, in the order
/// they are tried.  The outline points become the panel nodes, so this sets
/// the resolution and the cost: 42 is within 3% of the best L/D at 100 and
/// takes a third of the time of 70.  The finer ones converge for most of the
/// thin sections above Re ~ 5e5 that fail on it.
const POLAR_POINTS: [usize; 3] = [42, 70, 55];

/// Build the airfoil coordinate pair fed to rust-foil for a polar sweep: from
/// the trailing edge along the lower surface, around the leading edge (a
/// single point) and back.
///
/// rust-foil normalizes the input to unit chord itself (its `set_airfoil`
/// default, matching canonical XFOIL), so the chord-scaled coordinates can
/// be passed through as-is.  The two surfaces end at different x on a
/// cambered section, and short of the trailing edge, so their ends are moved
/// above one another, as far apart as the section's trailing-edge gap (the
/// same point without one).  The shift grows linearly along the chord: moving
/// the end points alone left a kink there, which spoils the Kutta condition.
fn prepare_airfoil_coords(foil: &impl FoilLike, n_points: usize) -> (Vec<f64>, Vec<f64>) {
    let (xl, yl, xu, yu) = foil.get_shape_points(n_points);
    let last = n_points - 1;
    let end = (0.5 * (xl[last] + xu[last]), 0.5 * (yl[last] + yu[last]));
    let half_gap = 0.5 * foil.trailing_edge() * foil.chord();
    let to_end = |x: &[f64], y: &[f64], end: (f64, f64)| -> Vec<(f64, f64)> {
        let (dx, dy) = (end.0 - x[last], end.1 - y[last]);
        let mut side: Vec<(f64, f64)> = x
            .iter()
            .zip(y)
            .map(|(&xi, &yi)| {
                let w = (xi / x[last]).clamp(0.0, 1.0);
                (xi + w * dx, yi + w * dy)
            })
            .collect();
        side[last] = end; // exactly, not to rounding
        side
    };
    let mut points = to_end(&xl, &yl, (end.0, end.1 - half_gap));
    points.reverse();
    points.extend(to_end(&xu, &yu, (end.0, end.1 + half_gap)));
    points.dedup(); // both surfaces start at the leading edge
    points.into_iter().unzip()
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
        // Above the Mach limit the evaluation uses no polar either.
        let sound = crate::air::SOUND_0;
        assert!(!fs.warm_plan(0.9 * sound).is_empty());
        assert!(fs.warm_plan(sound).is_empty());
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
    fn zero_and_maximum_lift_are_those_of_the_simulated_sweep() {
        let mut sweep = sweep_with_hole(99.0..99.0);
        for (a, cl) in sweep.alpha.iter().zip(sweep.cl.iter_mut()) {
            // Lift peaks at 10 degrees; the flat plate beyond keeps rising.
            *cl = 1.2 - 40.0 * (a - 10.0 * DEG2RAD).powi(2);
        }
        let (zero, stall) = BucketPolar::from_sweep(&sweep).lift_range().unwrap();
        // 1.2 = 40 (a - 10 deg)^2 at 9.92 deg below the peak.
        assert!((zero / DEG2RAD - 0.08).abs() < 0.2, "{}", zero / DEG2RAD);
        assert!((stall / DEG2RAD - 10.0).abs() < 0.5, "{}", stall / DEG2RAD);
        assert!(BucketPolar::FlatPlate { cd0: 0.02 }.lift_range().is_none());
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
        // *real* polar would come back instead of the flat-plate fallback.
        // (What an evaluation then uses may be filled in from other Reynolds
        // numbers: see `failed_sweeps_use_the_fill_and_say_so`.)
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
        for g in [re_grid(lo), re_grid(hi)] {
            assert!(
                matches!(*fs.simulated_polar(g), BucketPolar::FlatPlate { cd0 }
                    if cd0 == section_drag(0.14, g)),
                "a stored degenerate polar must not be re-simulated"
            );
            let store = store.lock().unwrap();
            let kept = store.get(&bucket_cache_key(&f.hash(), g)).unwrap();
            assert!(kept.cd.iter().all(|&cd| cd == 1.0e-9), "stored sweep replaced");
        }
    }

    #[test]
    fn a_good_stored_polar_beats_a_stale_bad_key() {
        // Regression: a key in the sidecar hid the store's polar for good,
        // even after the store was regenerated.  (A section no other test
        // uses: the bad keys are shared by the whole process.)
        let f = Naca4::new(0.05, 0.13, 0.03, 0.3);
        let store = test_store();
        seed_bucket(&f, &store, re_grid(8), 0.8);
        let bad = |k: usize| bucket_cache_key(&f.hash(), re_grid(k));
        bad_keys().lock().unwrap().extend([bad(8), bad(9)]);
        let fs = FoilSimulator::new(Rc::new(RefCell::new(f.clone())), store.clone());
        assert!(matches!(*fs.simulated_polar(re_grid(8)), BucketPolar::Sweep { .. }));
        // Without a stored polar the key still saves the sweep.
        assert!(matches!(*fs.simulated_polar(re_grid(9)), BucketPolar::FlatPlate { .. }));
        assert!(store.lock().unwrap().get(&bad(9)).is_none());
        bad_keys().lock().unwrap().retain(|k| *k != bad(8) && *k != bad(9));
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
    fn airfoil_coords_keep_the_trailing_edge_gap() {
        // (Normalization is rust-foil's own default; the coordinates stay
        // chord-scaled here.)
        for (camber, gap) in [(0.0, 0.0), (0.04, 0.0), (0.0, 0.25e-3), (0.04, 0.25e-3)] {
            let mut f = Naca4::new(0.02, 0.14, camber, 0.4);
            f.base.set_trailing_edge(gap);
            let (x, y) = prepare_airfoil_coords(&f, 42);
            let n = x.len();
            // 42 points per side sharing one leading-edge point.
            assert_eq!((n, y.len()), (83, 83));
            // The outline runs from the lower to the upper end of the gap,
            // and from and to the same point without one.
            assert_eq!(x[0], x[n - 1]);
            assert!((y[n - 1] - y[0] - gap).abs() < 1.0e-12);
            assert!(gap > 0.0 || y[0] == y[n - 1]);
            // Coordinates are still chord-scaled (max x ~ chord, not 1).
            let mx = x.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            assert!((mx - 0.02).abs() < 1e-3, "max x {} (chord-scaled)", mx);
            // Regression: moving only the end points kinked the outline by
            // 20 degrees and more.  Both surfaces reach the edge smoothly.
            let heading = |i: usize| (y[i + 1] - y[i]).atan2((x[i + 1] - x[i]).abs());
            for (i, j) in [(0, 1), (n - 2, n - 3)] {
                let turn = (heading(i) - heading(j)).abs();
                assert!(turn < 3.0 * DEG2RAD, "camber {camber}: kink {}", turn / DEG2RAD);
            }
        }
    }

    /// Share of the sections up to 16% thick that get a usable polar between
    /// Re 50k and 2 million.  Takes about six minutes in release
    /// mode on 8 cores:
    /// `cargo test --release -p proply-rs --lib -- --ignored --nocapture polar_coverage`
    #[test]
    #[ignore = "slow survey"]
    fn polar_coverage() {
        let mut tasks = Vec::new();
        for camber in [0.0, 0.02, 0.04, 0.06] {
            for t in [0.06, 0.08, 0.10, 0.12, 0.14, 0.16] {
                for k in (0..N_RE).filter(|&k| re_grid(k) >= 5.0e4) {
                    tasks.push((camber, t, k));
                }
            }
        }
        // `POLAR_COVERAGE_ONLY=file` checks just the "camber thickness Re"
        // lines of that file.
        if let Ok(path) = std::env::var("POLAR_COVERAGE_ONLY") {
            let text = std::fs::read_to_string(path).unwrap();
            let wanted: Vec<&str> = text.lines().collect();
            tasks.retain(|&(m, t, k)| {
                wanted.contains(&format!("{m} {t} {:.0}", re_grid(k)).as_str())
            });
        }
        let next = std::sync::atomic::AtomicUsize::new(0);
        let failed = Mutex::new(Vec::new());
        std::thread::scope(|scope| {
            for _ in 0..std::thread::available_parallelism().map_or(1, |n| n.get()) {
                scope.spawn(|| loop {
                    let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    let Some(&(camber, t, k)) = tasks.get(i) else { break };
                    let foil = Rc::new(RefCell::new(Naca4::new(1.0, t, camber, 0.4)));
                    let store = Arc::new(Mutex::new(PolarStore::load("/nonexistent/cache.json")));
                    let polar = FoilSimulator::new(foil, store).simulated_polar(re_grid(k));
                    if matches!(*polar, BucketPolar::FlatPlate { .. }) {
                        let mut failed = failed.lock().unwrap();
                        println!("unusable: camber {camber} thickness {t} Re {:.0}", re_grid(k));
                        failed.push((camber, t, k));
                    }
                });
            }
        });
        let share = 1.0 - failed.lock().unwrap().len() as f64 / tasks.len() as f64;
        println!("usable: {:.1}% of {}", 100.0 * share, tasks.len());
        assert!(share > 0.95, "{:.1}%", 100.0 * share);
    }

    #[test]
    fn hidden_polars_are_filled_in() {
        // Hide a good polar and fill it from its neighbours: the best L/D and
        // the lift must come back within 10%.
        let peak = |p: &BucketPolar| {
            (0..=60)
                .map(|i| p.eval(i as f64 * 0.2 * DEG2RAD))
                .map(|(cl, cd)| cl / cd)
                .fold(0.0, f64::max)
        };
        for (camber, t, k) in [(0.02, 0.12, 9), (0.04, 0.10, 12), (0.02, 0.08, 7)] {
            let foil = Rc::new(RefCell::new(Naca4::new(1.0, t, camber, 0.4)));
            let store = Arc::new(Mutex::new(PolarStore::in_memory()));
            let fs = FoilSimulator::new(foil, store);
            let own = fs.simulated_polar(re_grid(k));
            assert!(matches!(*own, BucketPolar::Sweep { .. }));
            let filled = fs.fill_bucket(re_grid(k)).unwrap();
            let (want, got) = (peak(&own), peak(&filled));
            assert!((got / want - 1.0).abs() < 0.1, "m={camber} t={t} k={k}: L/D {got} vs {want}");
            let (want, got) = (own.eval(4.0 * DEG2RAD).0, filled.eval(4.0 * DEG2RAD).0);
            assert!((got / want - 1.0).abs() < 0.1, "m={camber} t={t} k={k}: cl {got} vs {want}");
        }
    }

    #[test]
    fn failed_sweeps_use_the_fill_and_say_so() {
        let chord = 1.0;
        let f = Naca4::new(chord, 0.10, 0.02, 0.4);
        let store = Arc::new(Mutex::new(PolarStore::in_memory()));
        seed_bucket(&f, &store, re_grid(9), 0.8);
        seed_bucket(&f, &store, re_grid(11), 1.0);
        let failed = StoredPolar { alpha: vec![], cl: vec![], cd: vec![] };
        let key = bucket_cache_key(&f.hash(), re_grid(10));
        store.lock().unwrap().insert(key, failed);
        let fs = FoilSimulator::new(Rc::new(RefCell::new(f)), store);
        let v = re_grid(10) * NU_AIR / chord;
        let a = 5.0 * DEG2RAD;
        let cl = fs.get_cl(v, a) / (2.0 * std::f64::consts::PI * a);
        assert!((cl - 0.9).abs() < 1e-6, "halfway between the neighbours: {cl}");
        assert!(fs.simulated_share(v) < 1e-6);
        assert!(fs.simulated_share(re_grid(9) * NU_AIR / chord) > 1.0 - 1e-6);
    }

    #[test]
    fn thick_cambered_sections_can_be_simulated() {
        // Regression: no section with 4% camber and 13% thickness or more had
        // a polar, so the design saw them as flat plates.
        for (camber, t) in [(0.04, 0.14), (0.04, 0.20), (0.06, 0.16)] {
            let f = Naca4::new(1.0, t, camber, 0.4);
            let (x, y) = prepare_airfoil_coords(&f, POLAR_POINTS[0]);
            let p = sweep_section(&x, &y, 2.0e5, &[(0.0, 1.0, 5)]);
            assert!(p.alpha.len() >= 4, "m={camber} t={t}: {} points", p.alpha.len());
            assert!(p.cl.iter().all(|cl| (0.2..1.4).contains(cl)), "m={camber} t={t}: {:?}", p.cl);
            assert!(p.cd.iter().all(|cd| (0.008..0.04).contains(cd)), "m={camber} t={t}: {:?}", p.cd);
        }
    }
}
