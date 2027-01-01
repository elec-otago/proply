// Copyright (c) Tim Molteno tim@elec.ac.nz 2026
//! The propeller design loop, ported from `proply/prop.py`.
//!
//! `full_optimize` sweeps radial stations from tip to hub, sizing each
//! blade element with `optimize_all`, then smooths the twist and chord
//! distributions and re-evaluates the forces with `get_forces`.

use std::cell::RefCell;
use std::collections::HashSet;
use std::rc::Rc;
use std::sync::{Arc, Mutex};
use std::thread;

use crate::blade_element::BladeElement;
use crate::cache::PolarStore;
use crate::design_parameters::DesignParameters;
use crate::foil::{Arad, Cst, FoilFamily, FoilLike, Naca4};
use crate::lift_line::{self, Station};
use crate::optimize;
use crate::pchip::Pchip;
use crate::polyfit::{polyfit, polyval};
use crate::simulator::FoilSimulator;
use crate::smooth::smooth;
use crate::thickness::StiffnessLaw;
use indicatif::{ProgressBar, ProgressStyle};

/// Camber values scanned by the lifting-line design when no explicit camber
/// is given (the JSON `camber` key / `--camber`): each candidate gets a full
/// design pass, plus one composed per-station distribution (the best of
/// these candidates at each radius, smoothed — see [`compose_camber`]);
/// the best torque at matched thrust wins.  A small fixed set, not a
/// continuous variable — the polar cache hashes camber at 0.01 granularity,
/// so a continuous camber would turn the objective into a staircase of
/// discrete polar families.
pub const CAMBER_CANDIDATES: [f64; 3] = [0.0, 0.02, 0.04];

/// The steps in minimum thickness/chord and in camber of the section search in
/// [`Prop::lift_line_design`].  For the two cruise props it was made for, 1%
/// steps, and a separate thickness at the tip, each gained less than 0.1%
/// thrust: not worth the polars.
const SECTION_STEP: (f64, f64) = (0.03, 0.02);
/// The thickest minimum thickness/chord and the largest camber it tries.
const SECTION_THICKEST: f64 = 0.18;
const SECTION_CAMBER_MAX: f64 = 0.06;
/// The smallest gain in [`design_score`] it moves for.
const SECTION_MIN_GAIN: f64 = 1.0e-3;
/// Most moves it makes.
const SECTION_MOVES: usize = 8;

/// The stall count starts at this share of the tip radius: inboard the
/// sections are thick, slow and carry little.
const STALL_FROM: f64 = 0.3;
/// A station counts as stalled from this angle (rad) past maximum lift, which
/// is itself located to half a sample, about 0.15 degrees
/// ([`FoilSimulator::lift_range`]).
const STALL_MARGIN: f64 = 0.0026;

/// Minimum chord (m) anywhere on the blade.
const CH_FLOOR: f64 = 0.002;
/// Lower bound on the common attack-angle offset `da` over the best-L/D
/// angles (rad), low enough to bring every station to zero lift: torque is
/// monotone in `da`, so the torque match can meet a low target at any chord.
/// Each station stops at its section's own zero and maximum lift (see [`attack_range`]).
const DA_MIN: f64 = -0.45;
/// How far above its best-L/D angle (rad) a section without a simulated
/// polar may be loaded: the flat plate has no maximum lift to stop at.
const DA_MAX_UNSIMULATED: f64 = 0.12;

/// Relative torque error at which a design evaluation counts as meeting its
/// target.
const TORQUE_TOL: f64 = 2.0e-3;
/// The same for the design a pass reports.
const TORQUE_TOL_FINAL: f64 = 2.0e-4;
/// Weight of the relative torque error in [`design_score`].  Ideal thrust
/// rises no faster than in proportion to the torque, so any weight above 1
/// makes missing the target unprofitable.  A much larger one would rank
/// blades by torque alone, whatever their thrust.
const TORQUE_WEIGHT: f64 = 1.5;
/// The mid-range start of the chord search, on its `[0, 1]` scale.
const MID_START: f64 = 0.7;
/// Scores from here up belong to blades without a usable state.
const SCORE_UNUSABLE: f64 = 1.0e3;

/// The actuator disk of the blade at the design's shaft power: the scale the
/// design score measures thrust on.
#[derive(Clone, Copy, Debug)]
struct IdealDisk {
    /// Thrust (N) that takes the whole shaft power without losses.
    thrust: f64,
    /// d ln(thrust) / d ln(power): 2/3 in hover, towards 1 at high airspeed.
    exponent: f64,
}

impl IdealDisk {
    /// Solve `T (u_0 + v_i) = P` with `v_i = -u_0/2 + sqrt(u_0^2/4 + T/(2 rho A))`.
    fn new(power: f64, u_0: f64, radius: f64, rho: f64) -> Self {
        let two_rho_a = 2.0 * rho * std::f64::consts::PI * radius * radius;
        // In terms of v_i the power is 2 rho A v_i (u_0 + v_i)^2, which rises
        // monotonically: bisect from the hover value, an upper bound.
        let (mut lo, mut hi) = (0.0, (power.max(1.0e-12) / two_rho_a).cbrt());
        for _ in 0..60 {
            let v = 0.5 * (lo + hi);
            if two_rho_a * v * (u_0 + v) * (u_0 + v) < power {
                lo = v;
            } else {
                hi = v;
            }
        }
        let v = 0.5 * (lo + hi);
        Self {
            thrust: two_rho_a * v * (u_0 + v),
            exponent: (u_0 + 2.0 * v) / (u_0 + 3.0 * v),
        }
    }
}

/// The value a design is judged on (lower is better): its thrust as a share
/// of the ideal disk's, less a penalty for missing the torque target.  An
/// error within [`TORQUE_TOL`] is not penalised; the thrust is scaled to the
/// target torque instead, so that the leftover error is not noise.
fn design_score(thrust: f64, torque: f64, q_target: f64, ideal: &IdealDisk) -> f64 {
    let ratio = torque / q_target.max(1.0e-9);
    let err = (ratio - 1.0).abs();
    let at_target = ratio.clamp(1.0 - TORQUE_TOL, 1.0 + TORQUE_TOL).powf(-ideal.exponent);
    let score = TORQUE_WEIGHT * (err - TORQUE_TOL).max(0.0)
        - at_target * thrust / ideal.thrust.max(1.0e-12);
    score.min(SCORE_UNUSABLE - 1.0)
}

/// Whether a blade keeps to the torque: it meets the target or falls short.
/// Too much torque would overload the motor.
fn keeps_to_torque(met: bool, torque: f64, q_target: f64) -> bool {
    met || torque < q_target
}

/// Whether design `a` ranks before `b`, each given as ([`keeps_to_torque`],
/// score): any design within the torque beats any that overloads the motor.
/// One that falls short pays for it in its score only, so a blade that
/// reaches the torque by stalling does not beat one with more thrust from
/// less torque.
fn ranks_before(a: (bool, f64), b: (bool, f64)) -> bool {
    if a.0 != b.0 {
        a.0
    } else {
        a.1 < b.1
    }
}

/// The attack angles (rad) at offset `da` over the best-L/D angles `base`,
/// each held within its section's `range`, faded out at the root by `unload`.
fn attack_angles(base: &[f64], range: &[(f64, f64)], da: f64, unload: &[f64]) -> Vec<f64> {
    (0..base.len())
        .map(|i| (base[i] + da).clamp(range[i].0, range[i].1) * unload[i])
        .collect()
}

/// The attack angles (rad) each station may be set to: from its section's zero
/// lift to its maximum lift, both smoothed like the best-L/D angles.  Without
/// the lower end, shedding load pushes the stations of the smallest angles past
/// zero lift: they brake, and the blade is rejected before it meets a low
/// torque.  A section without a simulated polar gets the flat plate's zero lift
/// and a fixed margin over the best-L/D angle.  The best-L/D angle itself is
/// always inside.
fn attack_range(rr: &[f64], base: &[f64], lift: &[Option<(f64, f64)>]) -> Vec<(f64, f64)> {
    let raw: Vec<(f64, f64)> = base
        .iter()
        .zip(lift)
        .map(|(b, range)| range.unwrap_or((0.0, b + DA_MAX_UNSIMULATED)))
        .collect();
    let smooth = |end: fn(&(f64, f64)) -> f64| {
        smooth_alpha_curve(rr, &raw.iter().map(end).collect::<Vec<_>>())
    };
    smooth(|r| r.0)
        .iter()
        .zip(smooth(|r| r.1))
        .zip(base)
        .map(|((lo, hi), b)| {
            (lo.min(*b).max(-lift_line::ALPHA_MAX), hi.max(*b).min(lift_line::ALPHA_MAX))
        })
        .collect()
}

/// The offset from which every station sits at its largest angle.
fn largest_offset(base: &[f64], range: &[(f64, f64)]) -> f64 {
    base.iter().zip(range).map(|(b, r)| r.1 - b).fold(0.0, f64::max)
}

/// Inboard fraction of the blade span (hub → tip) over which the
/// prescribed attack angle ramps down to zero at the hub.  The circulation
/// vanishes at the hub anyway ([`lift_line::HUB_RAMP_FRAC`]), so an attack
/// angle there gives no lift, only drag; ramping it down lets the root's
/// twist follow the inflow.
const ROOT_UNLOAD_FRAC: f64 = 0.22;

/// Smoothstep (C1) root-unload weight per station: 0 at the hub, 1 past
/// [`ROOT_UNLOAD_FRAC`] of the span.
fn root_unload_ramp(rr: &[f64], r_hub: f64) -> Vec<f64> {
    let span = rr[rr.len() - 1] - rr[0];
    let width = (ROOT_UNLOAD_FRAC * span).max(1.0e-9);
    rr.iter()
        .map(|&ri| {
            let t = ((ri - r_hub) / width).clamp(0.0, 1.0);
            t * t * (3.0 - 2.0 * t)
        })
        .collect()
}

/// Relative torque tolerance of the direct lifting-line operating-point
/// match ([`Prop::lift_line_design`]): above this the geometry could not
/// absorb the demanded torque and the result carries a warning.
const TOL_LIFT_LINE: f64 = 1.0e-2;

/// Worker threads available to the design's scoped-thread pools.
/// WebAssembly has no threads (`thread::scope`'s spawn panics there), and a
/// single-core host gains nothing from spawning: both fall back to running
/// the work lists inline.
fn worker_count() -> usize {
    if cfg!(target_arch = "wasm32") {
        1
    } else {
        thread::available_parallelism()
            .map(|n| n.get())
            .unwrap_or(1)
    }
}

/// Allowed chord as a function of radius (m): `tip_chord*R^2/r^2`, capped by
/// the blade-count spacing (and the local twist).  The parameter form shared
/// by the design passes (worker threads cannot borrow `Prop`).
fn max_chord(param: &DesignParameters, n_blades: usize, r: f64, twist: f64) -> f64 {
    let k = param.tip_chord * param.radius.powi(2);
    let c = k / r.powi(2);
    let upper_limit = (2.0 * std::f64::consts::PI * r / (n_blades as f64 + 2.0)) / twist.cos();
    c.min(upper_limit)
}

/// Free-chord law `tip_chord*R^2/r^2`, capped by the geometric limits
/// ([`max_chord`]).  `scale < 1` thins the blade for a higher aspect ratio.
/// The operation order matches the original method exactly — the optimizer
/// trajectories are sensitive to last-ulp changes.
fn chord_law(param: &DesignParameters, n_blades: usize, r: f64, twist: f64, scale: f64) -> f64 {
    let k = param.tip_chord * param.radius.powi(2);
    let cap = max_chord(param, n_blades, r, twist);
    (scale * k / r.powi(2)).min(cap).max(1.0e-6)
}

/// Allowed foil thickness (m) as a function of radius: a p = 0.3 power law
/// between the hub depth and a tenth of it at the tip.
fn foil_thickness(param: &DesignParameters, r: f64) -> f64 {
    let thickness_root = param.hub_depth * 1.0;
    let thickness_end = param.hub_depth * 0.1;
    let p = 0.3;
    let k = (thickness_root - thickness_end) / (param.hub_radius.powf(p) - param.radius.powf(p));
    let s = thickness_end - k * param.radius.powf(p);
    s + k * r.powf(p)
}

/// The foil of one station: the thickness law at radius `r` (the geometric
/// power law by default, or what the mechanical [`crate::thickness`] law
/// needs at this chord when `law` is given, see [`fit_station`]), chord `c`, camber fraction
/// `camber` and the parameter trailing edge.  The family is
/// [`DesignParameters::arad`] / [`DesignParameters::cst`]: the default NACA
/// 4-series, a CST (Kulfan) section — the default 18-parameter shape
/// re-thicknessed and cambered to the same laws — or the table-driven
/// ARA-D family, which carries its own camber (the `camber` argument does
/// not apply, as in the Python `ARADProp`).  Plain data (clonable,
/// sendable) so worker threads can build their own.
fn station_foil(param: &DesignParameters, law: Option<&StiffnessLaw>, r: f64, c: f64, camber: f64) -> FoilFamily {
    let t_frac = foil_thickness(param, r) / c;
    let mut foil = if param.arad {
        let mut f = Arad::new(c, t_frac);
        f.set_trailing_edge(param.trailing_edge / 1000.0);
        FoilFamily::Arad(f)
    } else if param.cst {
        let mut f = Cst::default(c);
        f.set_thickness(t_frac);
        f.set_camber(camber);
        f.set_trailing_edge(param.trailing_edge / 1000.0);
        FoilFamily::Cst(f)
    } else {
        let mut f = Naca4::new(c, t_frac, camber, 0.4);
        f.base.set_trailing_edge(param.trailing_edge / 1000.0);
        FoilFamily::Naca4(f)
    };
    if law.is_some() {
        fit_station(&mut foil, param, law, r, c);
    }
    foil
}

/// Give the section at radius `r` the chord `c`.  Under the mechanical law its
/// thickness follows, so that it keeps the bending inertia the load needs; a
/// chord too narrow for that even as a round section is widened (as far as
/// the blade spacing allows).  Without the law thickness/chord is kept.
fn fit_station(foil: &mut FoilFamily, param: &DesignParameters, law: Option<&StiffnessLaw>, r: f64, c: f64) {
    let Some(law) = law else {
        foil.modify_chord(c);
        return;
    };
    const POINTS: usize = 60;
    foil.modify_chord(c);
    // Camber adds to the inertia, the less so the thicker the section, so
    // the shape factors depend on the answer; the iteration contracts.
    for _ in 0..30 {
        let need = law.t_over_c(r, c, &foil.section_shape_factors(POINTS));
        let old = foil.thickness();
        foil.set_thickness(need.min(1.0));
        if need > 1.0 && old >= 1.0 - 1.0e-9 {
            let widest = max_chord(param, param.blades, r, 0.0).max(c);
            foil.modify_chord(law.min_chord(r, &foil.section_shape_factors(POINTS)).clamp(c, widest));
            return;
        }
        if (foil.thickness() - old).abs() < 1.0e-6 {
            return;
        }
    }
}

/// The outcome of a force evaluation over the blade: the totals summed over
/// the stations whose BEM solve converged, plus the station convergence
/// coverage — the design loop and the output summary report how much of the
/// blade actually reached a momentum equilibrium rather than silently
/// treating failed stations as zeros.
#[derive(Debug, Clone, Copy, Default)]
pub struct Forces {
    pub torque: f64,
    pub thrust: f64,
    pub converged: usize,
    pub total: usize,
}

/// The converged design: the absorbed torque and produced thrust at the
/// design RPM, the station convergence coverage, and — when the geometry
/// cannot absorb the design torque — an explicit warning describing the
/// closest design that was reached.
#[derive(Debug, Clone)]
pub struct DesignResult {
    pub torque: f64,
    pub thrust: f64,
    /// Set when the operating point could not be matched: explains the gap
    /// and the closest design returned.
    pub warning: Option<String>,
    pub converged_stations: usize,
    pub total_stations: usize,
}

/// A propeller: a collection of blade elements plus the design parameters.
pub struct Prop {
    pub param: DesignParameters,
    pub radial_resolution: f64,
    pub radial_steps: usize,
    pub n_blades: usize,
    pub blade_elements: Vec<BladeElement<FoilFamily>>,
    store: Arc<Mutex<PolarStore>>,
    scimitar_interpolator: Option<Pchip>,
    max_depth_interpolator: Option<(Vec<f64>, Vec<f64>)>,
    plate_mode: bool,
    /// The mechanical thickness law (the inertia each radius needs) installed by
    /// [`Prop::size_mechanical_thickness`]; `None` keeps the geometric
    /// power law ([`foil_thickness`]).
    pub mech_thickness_law: Option<StiffnessLaw>,
    /// Tip deflection of the mechanically sized blade (m),
    /// reported in the design summary.
    pub mech_tip_deflection: Option<f64>,
    /// The winning design of the most recent lifting-line pass: the next
    /// torque-match iteration seeds its incumbent candidate from this, so
    /// consecutive matches stay on the same geometry branch (fewer, less
    /// oscillatory torque-match iterations).
    prev_win: Option<PassOutcome>,
    /// Set when the most recent lifting-line design's exported blade has no
    /// usable flow solution of its own (see [`UNVERIFIED_NOTE`]).
    unverified: bool,
    /// Share of the exported blade's thrust computed from sections' own
    /// simulated polars, not from fills or the flat plate.  Lifting-line
    /// designs only.
    pub simulated_thrust_share: Option<f64>,
    /// Stations of the exported blade from [`STALL_FROM`] of the radius outward
    /// that run past maximum lift on their own polar.  Lifting-line designs
    /// only.
    pub stalled_stations: Option<usize>,
}

/// How many times the mechanical law is sized (and the blade designed again).
const MECH_ROUNDS: usize = 5;

/// The law is sized to this fraction of the allowed deflection: the design it
/// leads to carries a slightly different load.
const SIZING_MARGIN: f64 = 0.95;

/// The blade as the beam model sees it, one entry per station (hub → tip).
#[derive(Default)]
struct BeamRows {
    rr: Vec<f64>,
    chords: Vec<f64>,
    twist: Vec<f64>,
    shape: Vec<crate::foil::SectionShape>,
    /// Section thickness (m).
    thickness: Vec<f64>,
    /// Annular thrust (N, all blades).
    thrust: Vec<f64>,
}

/// Append `note` to an optional earlier one.
pub(crate) fn join_notes(first: Option<String>, note: &str) -> String {
    match first {
        Some(f) => format!("{f}; {note}"),
        None => note.to_string(),
    }
}

impl Prop {
    pub fn new(param: DesignParameters, element_width: f64, store: Arc<Mutex<PolarStore>>) -> Self {
        let radial_steps = (param.radius / element_width) as usize;
        Self {
            param,
            radial_resolution: element_width,
            radial_steps,
            n_blades: 2,
            blade_elements: Vec::new(),
            store,
            scimitar_interpolator: None,
            max_depth_interpolator: None,
            plate_mode: false,
            mech_thickness_law: None,
            mech_tip_deflection: None,
            prev_win: None,
            unverified: false,
            simulated_thrust_share: None,
            stalled_stations: None,
        }
    }

    /// Use the analytic flat-plate polar model for every blade element
    /// (testing only — mirrors the Python `PlateSimulatedFoil`).
    pub fn set_plate_mode(&mut self, on: bool) {
        self.plate_mode = on;
    }

    /// Create a blade element with a foil sized for the station (the
    /// configured family, default NACA4).
    fn new_blade_element(&mut self, r: f64, rpm: f64, twist: f64) -> BladeElement<FoilFamily> {
        let y_limit = self.get_max_depth(r);
        let x_limit = self.get_max_chord(r, twist);

        let foil = Rc::new(RefCell::new(station_foil(
            &self.param,
            self.mech_thickness_law.as_ref(),
            r,
            x_limit,
            self.param.camber.unwrap_or(0.0),
        )));

        let c_max = {
            let f = foil.borrow();
            f.get_max_chord(x_limit, y_limit, twist)
        };
        crate::dprintln!("Max Chord {}", c_max);
        fit_station(&mut foil.borrow_mut(), &self.param, self.mech_thickness_law.as_ref(), r, c_max);

        let mut be = BladeElement::new(
            r,
            self.radial_resolution,
            foil,
            twist,
            rpm,
            self.param.forward_airspeed,
            self.store.clone(),
        );
        be.fs.set_air(self.param.air());
        if self.plate_mode {
            be.set_plate_mode(true);
        }
        be
    }

    /// Create a blade element with an explicit chord `c` (the lifting-line
    /// design sizes the chord directly instead of the geometric fit) and
    /// camber fraction `camber` (NACA 4-series `m`).
    #[cfg(test)]
    fn new_blade_element_with_chord(
        &mut self,
        r: f64,
        rpm: f64,
        twist: f64,
        c: f64,
        camber: f64,
    ) -> BladeElement<FoilFamily> {
        let foil = Rc::new(RefCell::new(station_foil(
            &self.param,
            self.mech_thickness_law.as_ref(),
            r,
            c,
            camber,
        )));

        let mut be = BladeElement::new(
            r,
            self.radial_resolution,
            foil,
            twist,
            rpm,
            self.param.forward_airspeed,
            self.store.clone(),
        );
        be.fs.set_air(self.param.air());
        if self.plate_mode {
            be.set_plate_mode(true);
        }
        be
    }

    /// Allowed chord as a function of radius (m): k / r^2, capped by the
    /// blade-count spacing.  See [`max_chord`] (the parameter form the
    /// design passes use).
    pub fn get_max_chord(&self, r: f64, twist: f64) -> f64 {
        max_chord(&self.param, self.n_blades, r, twist)
    }

    /// Scimitar offset (m) as a function of radius.
    pub fn get_scimitar_offset(&mut self, r: f64) -> f64 {
        if self.scimitar_interpolator.is_none() {
            let hub_r = self.param.hub_radius;
            let max_r = self.param.radius * 0.8;
            let max_c = self.param.radius * (self.param.scimitar_percent / 100.0);
            let x = vec![0.0, hub_r, max_r, self.param.radius];
            let y = vec![0.0, 1.1 * 0.0, max_c, 0.0];
            self.scimitar_interpolator = Some(Pchip::new(&x, &y));
        }
        self.scimitar_interpolator.as_ref().unwrap().eval(r)
    }

    /// The *geometric* thickness law's foil thickness (m) as a function of
    /// radius: a p = 0.3 power law between the hub depth and a tenth of it
    /// at the tip.  See [`foil_thickness`] (the parameter form the design
    /// passes use).  This is the fallback law; when the mechanical law is
    /// active the design loop instead evaluates
    /// [`Prop::mech_thickness_law`] (the bending inertia each radius needs).
    pub fn get_foil_thickness(&self, r: f64) -> f64 {
        foil_thickness(&self.param, r)
    }

    /// Size the blade thickness from the converged design's station loads
    /// ([`crate::thickness::size_mechanical_thickness`]) and install the
    /// resulting radius → thickness/chord curve as the design's thickness
    /// law.  The sizing uses each station's twist (the section's z-bending
    /// inertia mixes the z-projections of the thickness and of the chord,
    /// so a twisted section is stiffer against the thrust).  The hub
    /// thickness is deliberately not involved — the airfoil thickness
    /// follows the beam-deflection sizing, not the hub geometry.
    /// Returns `false` (and leaves the geometric law active) when the
    /// design has nothing to size: no stations, or no load on the blade.
    pub fn size_mechanical_thickness(&mut self) -> bool {
        if self.blade_elements.len() < 2 {
            return false;
        }
        let BeamRows { rr, chords, twist, shape, thrust, .. } = self.beam_rows();
        let Some(law) = crate::thickness::size_mechanical_thickness(
            &rr,
            &chords,
            &twist,
            &shape,
            &thrust,
            self.n_blades,
            self.param.modulus,
            SIZING_MARGIN * self.param.deflection_fraction,
            self.param.thickness_floor,
        ) else {
            crate::deprintln!(
                "proply: mechanical thickness could not be sized (no station loads) — keeping the geometric law"
            );
            return false;
        };
        crate::dprintln!(
            "Mechanical thickness: sized from the station loads — predicted tip deflection {:.3} mm (allowed {:.3} mm, E = {} Pa)",
            law.tip_deflection * 1000.0,
            law.deflection_limit * 1000.0,
            self.param.modulus
        );
        self.mech_thickness_law =
            Some(StiffnessLaw::new(&rr, &law.inertia, &twist, self.param.thickness_floor));
        self.mech_tip_deflection = Some(law.tip_deflection);
        true
    }

    /// The current blade as the beam model sees it, hub → tip.
    fn beam_rows(&self) -> BeamRows {
        let mut stations: Vec<&BladeElement<FoilFamily>> = self.blade_elements.iter().collect();
        stations.sort_by(|a, b| a.r.partial_cmp(&b.r).unwrap());
        let mut rows = BeamRows::default();
        for be in stations {
            let f = be.foil.borrow();
            rows.rr.push(be.r);
            rows.chords.push(f.chord());
            rows.twist.push(be.get_twist());
            // The real section's bending inertia relative to its enclosing
            // rectangle (camber raises the flatwise factor — a curved
            // section is stiffer than a flat one).
            rows.shape.push(f.section_shape_factors(100));
            rows.thickness.push(f.chord() * f.thickness());
            rows.thrust.push(be.thrust_n.unwrap_or_else(|| be.d_t()));
        }
        rows
    }

    /// Tip deflection (m) of the current blade under its own thrust, or
    /// `None` when it carries none.
    pub fn tip_deflection(&self) -> Option<f64> {
        let b = self.beam_rows();
        crate::thickness::tip_deflection(
            &b.rr, &b.chords, &b.twist, &b.shape, &b.thickness, &b.thrust, self.n_blades, self.param.modulus,
        )
    }

    /// Allowed depth of the prop as a function of radius (m), from the
    /// fixed environment points in the Python (linear interpolation).
    pub fn get_max_depth(&mut self, r: f64) -> f64 {
        if self.max_depth_interpolator.is_none() {
            let hub_r = self.param.hub_radius;
            let hub_depth = self.param.hub_depth;
            let max_depth = self.param.hub_depth * 3.0;
            let max_r = self.param.radius / 3.0;
            let end_depth = self.param.hub_depth * 2.0;
            let x = vec![
                0.0,
                hub_r / 2.0,
                hub_r,
                1.1 * hub_r,
                1.5 * hub_r,
                max_r,
                0.9 * self.param.radius,
                self.param.radius,
            ];
            let y = vec![
                hub_depth,
                hub_depth,
                hub_depth,
                hub_depth,
                1.1 * hub_depth,
                max_depth,
                1.2 * end_depth,
                end_depth,
            ];
            self.max_depth_interpolator = Some((x, y));
        }
        let (x, y) = self.max_depth_interpolator.as_ref().unwrap();
        lin_interp(x, y, r)
    }

    /// Prandtl-style tip and hub loss factor.
    pub fn tip_loss(&self, r: f64, phi: f64) -> f64 {
        let f = (self.n_blades as f64 * (self.param.radius - r * 0.96)) / (2.0 * r * phi.sin());
        let tip_loss = 2.0 * (-f).exp().acos() / std::f64::consts::PI;
        let f = (self.n_blades as f64 * (r - self.param.hub_radius * 0.95)) / (2.0 * r * phi.sin());
        let hub_loss = 2.0 * (-f).exp().acos() / std::f64::consts::PI;
        tip_loss * hub_loss
    }

    /// Total torque and thrust at a given RPM, re-running the BEM on each
    /// element (mirrors `get_forces`).  Stations whose fixed-point solve
    /// fails are flagged (`BladeElement::converged` = false) and excluded
    /// from the totals, but keep their last induction state — previously
    /// they were silently reset to (dv=1, a_prime=0), which turned a
    /// struggling design into a zero-torque one without any explanation.
    pub fn get_forces(&mut self, rpm: f64) -> Forces {
        let mut torque = 0.0;
        let mut thrust = 0.0;
        let mut converged = 0usize;
        for be in self.blade_elements.iter_mut() {
            be.rpm = rpm;
            be.omega = optimize::rpm2omega(rpm);
            let dv_goal = be.dv;
            let (dv, a_prime, err) = be.bem(self.n_blades);
            be.converged = err < 0.01;

            if be.converged {
                converged += 1;
                let dt = be.d_t();
                let dm = be.d_m();
                thrust += dt;
                torque += dm;
                crate::dprintln!(
                    "r={}, theta={}, dv={}, a_prime={}, thrust={}, torque={}, eff={}, bem_err={}",
                    be.r,
                    be.get_twist().to_degrees(),
                    dv,
                    a_prime,
                    dt,
                    dm,
                    dt / dm,
                    err
                );
            } else {
                crate::deprintln!(
                    "r={}: BEM did not converge (bem_err {:.6}, dv_goal {}) dv={} a_prime={}",
                    be.r, err, dv_goal, dv, a_prime
                );
            }
        }
        Forces {
            torque,
            thrust,
            converged,
            total: self.blade_elements.len(),
        }
    }

    /// Design every blade element for the target thrust at the optimum RPM,
    /// smooth the twist/chord distributions, and return (torque, thrust).
    pub fn full_optimize(&mut self, optimum_rpm: f64, thrust: f64) -> (f64, f64) {
        self.blade_elements.clear();
        let u_0 = self.param.forward_airspeed;

        let dv_goal = optimize::dv_from_thrust(thrust, self.param.radius, u_0, self.param.air().rho);
        let radial_points: Vec<f64> = (0..self.radial_steps)
            .map(|i| {
                self.param.radius
                    - (self.param.radius - self.param.hub_radius) * i as f64
                        / (self.radial_steps - 1) as f64
            })
            .collect();
        // radial_points runs tip -> hub, as in the Python.

        let mut total_thrust = 0.0;
        let mut total_torque = 0.0;
        let omega = optimize::rpm2omega(optimum_rpm);
        let dr = (radial_points[0] - radial_points[1]).abs();

        let mut twist_angles: Vec<f64> = Vec::new();
        let mut chords: Vec<f64> = Vec::new();
        let mut prev_twist = 0.0;

        // Station bar: each iteration sizes one blade element, triggering the
        // lazy first-touch polar sweeps on a cold cache.
        let pb = ProgressBar::new(radial_points.len() as u64);
        pb.set_style(
            ProgressStyle::with_template(
                "{spinner:.green} [{elapsed_precise}] {pos}/{len} BEM stations (eta {eta})",
            )
            .unwrap(),
        );

        for r in &radial_points {
            let u = u_0 + dv_goal;
            let v = omega * r;
            let phi = (u / v).atan();

            let dv_modified = dv_goal * self.tip_loss(*r, phi);
            let mut be = self.new_blade_element(*r, optimum_rpm, prev_twist);

            let y_limit = self.get_max_depth(*r);
            let x_limit = self.get_max_chord(*r, prev_twist);
            let maxchord = be.foil.borrow().get_max_chord(x_limit, y_limit, prev_twist);
            // A degenerate station (zero chord extent makes both bounding-box
            // scales infinite/undefined) must bound the chord to zero, not
            // NaN: a NaN bound panics the optimizer's clamp.  This happens
            // with a zero hub_depth (zero-thickness blade law).
            let maxchord = if maxchord.is_finite() { maxchord } else { 0.0 };

            let x = optimize::optimize_all(
                &be.fs,
                dv_modified,
                optimum_rpm,
                *r,
                dr,
                u_0,
                self.n_blades as f64,
                maxchord,
            )
            .0;
            let (theta, dv, a_prime, chord) = (x[0], x[1], x[2], x[3]);
            fit_station(&mut be.foil.borrow_mut(), &self.param, self.mech_thickness_law.as_ref(), *r, chord);
            be.set_twist(theta);
            be.set_bem(dv, a_prime);
            twist_angles.push(theta);
            chords.push(be.foil.borrow().chord());

            let d_t = be.d_t();
            let d_m = be.d_m();
            total_thrust += d_t;
            total_torque += d_m;

            pb.println(format!(
                "r={} theta={}, dv={}, a_prime={}, thrust={}, torque={}, eff={} ",
                r,
                theta.to_degrees(),
                dv,
                a_prime,
                d_t,
                d_m,
                d_t / d_m
            ));
            pb.println(be.to_string());

            self.blade_elements.push(be);
            prev_twist = theta;
            pb.inc(1);
        }
        pb.finish();

        self.blade_elements.reverse();
        twist_angles.reverse();
        chords.reverse();

        // Smooth the twist (degree-4 polyfit) and the chords (PCHIP over the
        // smoothed distribution), as in `full_optimize`.
        let radial_hub_to_tip: Vec<f64> = radial_points.iter().rev().copied().collect();
        let twist_poly = polyfit(&radial_hub_to_tip, &twist_angles, 4);

        let mut c_points: Vec<f64> = vec![
            0.0,
            self.param.hub_radius / 2.0,
            0.9 * self.param.hub_radius,
        ];
        c_points.extend(radial_hub_to_tip.iter());
        let mut extra_chords: Vec<f64> = vec![
            0.9 * self.param.hub_depth,
            0.9 * self.param.hub_depth,
            0.9 * self.param.hub_depth,
        ];
        extra_chords.extend(chords.iter());
        let smoothed = smooth(&extra_chords, 11, "hanning");
        let chord_poly = Pchip::new(&c_points, &smoothed);

        crate::dprintln!("Smoothed Blade Form");
        for be in self.blade_elements.iter_mut() {
            let c = chord_poly.eval(be.r);
            let t = polyval(&twist_poly, be.r);
            fit_station(&mut be.foil.borrow_mut(), &self.param, self.mech_thickness_law.as_ref(), be.r, c);
            be.set_twist(t);
            crate::dprintln!("{}", be);
        }

        let f = self.get_forces(optimum_rpm);
        crate::dprintln!(
            "Total Thrust: {:5.2}, Torque: {:5.3} ({} of {} stations converged)",
            f.thrust, f.torque, f.converged, f.total
        );
        let _ = (total_thrust, total_torque);
        (f.torque, f.thrust)
    }

    /// Converge the design onto the operating point: at `rpm` the blade
    /// absorbs exactly `q_target` of torque (the motor's torque there), and
    /// the geometry maximises efficiency — equivalently thrust, since the
    /// shaft power Q·ω is fixed once (torque, RPM) is.
    ///
    /// The lifting-line path reaches the operating point *directly*: every
    /// design evaluation matches a common attack offset `da` so the
    /// absorbed torque equals `q_target` (torque is monotone in `da` over
    /// the attached range) and the chord/camber search then maximises the
    /// resulting thrust in a single pass.  No thrust target is iterated —
    /// the achieved thrust is an output, not a constraint.
    ///
    /// The BEM path sizes each station from momentum theory for a target
    /// induced velocity and has no equivalent single global offset, so it
    /// keeps the damped multiplicative iteration over the thrust target
    /// (torque rises monotonically with it); the iteration starts from a
    /// momentum-theory estimate of the thrust the demanded torque can
    /// produce (see [`Prop::bem_thrust_seed`]).
    ///
    /// If no geometry can absorb the demanded torque (chord/depth caps
    /// limit the loading), the closest design is returned with a warning.
    pub fn design_for_torque(&mut self, rpm: f64, q_target: f64, ar: Option<f64>) -> DesignResult {
        if self.param.lifting_line {
            let (q, t, err) = self.lift_line_design(rpm, q_target, ar);
            let (converged, total) = self.station_coverage();
            let mut warning = (err > TOL_LIFT_LINE).then(|| {
                // No station count: lifting-line elements carry no per-station
                // convergence state (see [`Prop::station_coverage`]).
                let msg = unmatched_warning(rpm, q_target, q, t);
                crate::dprintln!("proply: WARNING {}", msg);
                msg
            });
            if self.unverified {
                crate::dprintln!("proply: WARNING {}", UNVERIFIED_NOTE);
                warning = Some(join_notes(warning, UNVERIFIED_NOTE));
            }
            return DesignResult {
                torque: q,
                thrust: t,
                warning,
                converged_stations: converged,
                total_stations: total,
            };
        }
        let seed = self.bem_thrust_seed(rpm, q_target);
        self.bem_design_for_torque(rpm, q_target, seed)
    }

    /// Size the mechanical thickness law on the current design (`first`) and
    /// design again with it.  The new design has its own loads and twist, so
    /// its deflection is computed from the finished blade and the law is
    /// sized again on it if that is over the limit ([`MECH_ROUNDS`] times;
    /// then the design carries a warning).
    ///
    /// When a sized blade has no usable state at this operating point (only
    /// unattached/diverged flow states), the design it was sized on is put
    /// back — its blade, its law *and* what is reported about it — with a note
    /// saying so.
    pub fn redesign_mechanical(
        &mut self,
        first: DesignResult,
        mut redesign: impl FnMut(&mut Self) -> DesignResult,
    ) -> DesignResult {
        let limit = self.param.deflection_fraction * self.param.radius;
        let mut current = first;
        for round in 0..MECH_ROUNDS {
            let previous = (self.mech_thickness_law.clone(), self.mech_tip_deflection);
            if !self.size_mechanical_thickness() {
                break;
            }
            // The re-design starts from the incumbent, so that stays in place.
            let incumbent = self.prev_win.clone();
            let report = (self.unverified, self.simulated_thrust_share, self.stalled_stations);
            let blade = std::mem::take(&mut self.blade_elements);
            let sized = redesign(self);
            if !(sized.torque > 0.0 || sized.warning.is_none()) {
                self.blade_elements = blade;
                self.prev_win = incumbent;
                (self.unverified, self.simulated_thrust_share, self.stalled_stations) = report;
                (self.mech_thickness_law, self.mech_tip_deflection) = previous;
                if round == 0 {
                    current.warning = Some(join_notes(
                        current.warning,
                        "the mechanical-thickness re-design at this operating point was not achievable; this design uses the geometric thickness law",
                    ));
                    return current;
                }
                break;
            }
            current = sized;
            self.mech_tip_deflection = self.tip_deflection();
            let Some(w) = self.mech_tip_deflection else { break };
            crate::dprintln!(
                "Mechanical thickness: the finished blade deflects {:.3} mm at the tip (allowed {:.3} mm)",
                1000.0 * w,
                1000.0 * limit
            );
            if w <= limit {
                return current;
            }
        }
        if let Some(w) = self.mech_tip_deflection.filter(|w| *w > limit) {
            let note = format!(
                "the blade is too flexible: its tip deflects {:.2} mm under the design thrust (allowed {:.2} mm)",
                1000.0 * w,
                1000.0 * limit
            );
            crate::dprintln!("proply: WARNING {}", note);
            current.warning = Some(join_notes(current.warning, &note));
        }
        current
    }

    /// A starting thrust target for the BEM fixed-point iteration,
    /// estimated from the demanded torque by momentum theory: the
    /// iteration's absorbed torque is monotone in the target, so it
    /// converges from either side and the seed only needs the right
    /// magnitude.  In forward flight the thrust is bounded by P/u_0
    /// (with the ideal Froude efficiency at the disk ~P/(u_0+dv/2));
    /// hovering, the ideal disk gives T = (2 ρ A P²)^{1/3} and a real
    /// rotor achieves roughly half of that (figure of merit ~0.3-0.5), so
    /// the estimates sit within a factor ~2-3 of any sane answer.
    fn bem_thrust_seed(&self, rpm: f64, q_target: f64) -> f64 {
        let p = (q_target * optimize::rpm2omega(rpm)).abs();
        let u = self.param.forward_airspeed;
        let area = std::f64::consts::PI
            * (self.param.radius.powi(2) - self.param.hub_radius.powi(2)).max(1.0e-6);
        // Ideal-disk thrust for the shaft power P: T = (2 ρ A P²)^{1/3}.
        let hover = (2.0 * self.param.air().rho * area * p * p).cbrt();
        let seed = if u > 0.5 {
            // Forward flight: T ≤ P/u_0 (with η ≤ 1); blend the cruise
            // bound with the hover estimate so slow flight stays sane.
            let cruise = p / u;
            0.5 * (cruise * cruise * hover).cbrt()
        } else {
            0.5 * hover
        };
        seed.max(1.0e-3)
    }

    /// The BEM path of [`design_for_torque`]: iterate the thrust target
    /// until a full BEM design absorbs `q_target` at `rpm` (each iteration
    /// re-optimises every station for the induced velocity of that target).
    fn bem_design_for_torque(
        &mut self,
        rpm: f64,
        q_target: f64,
        thrust_seed: f64,
    ) -> DesignResult {
        const MAX_ITERS: usize = 30;
        /// Relative torque tolerance for a converged match.
        const TOL: f64 = 1.0e-2;
        /// Baseline damping exponent for the target update: ideally
        /// T ∝ Q^(2/3) in hover (T ∝ P^(2/3)) and ~Q^1 in cruise, so 0.8 is
        /// a sound starting point.  The exponent is then adapted to the
        /// locally measured response slope (see below).
        const DAMPING: f64 = 0.8;
        /// The measured thrust → torque response is steep with the
        /// mechanical thickness law (elasticity up to ~5, from the design
        /// logs) and slightly noisy, so an unbounded update overshoots and
        /// oscillates; cap every step at ±25% of the current target.
        const STEP_CAP: f64 = 0.25;

        let mut thrust = thrust_seed.max(1.0e-3);
        // (relative error, thrust target) of the closest design so far —
        // the fallback if the iteration cannot close on the target.
        let mut best: Option<(f64, f64)> = None;
        // (thrust, torque) of the previous sample: the local slope adapts
        // the damping exponent to the measured elasticity.  A fixed 0.8
        // exponent under-damped the mechanical-law phase (the log shows a
        // response elasticity of 2-5 and an 11-match oscillation; damping
        // above 1/elasticity is linearly unstable there).
        let mut prev: Option<(f64, f64)> = None;
        for iter in 0..MAX_ITERS {
            let (q, t) = self.full_optimize(rpm, thrust);
            let err = (q - q_target).abs() / q_target;
            crate::dprintln!(
                "Operating point match {:2}: thrust target {:6.3} N -> T={:6.3} N, Q={:6.4} Nm (design Q={:6.4}, err {:4.2}%)",
                iter + 1,
                thrust,
                t,
                q,
                q_target,
                100.0 * err
            );
            if err < TOL {
                let (converged, total) = self.station_coverage();
                return DesignResult {
                    torque: q,
                    thrust: t,
                    warning: None,
                    converged_stations: converged,
                    total_stations: total,
                };
            }
            if best.is_none_or(|(e, _)| err < e) {
                best = Some((err, thrust));
            }
            if !q.is_finite() || q <= 1.0e-9 {
                crate::deprintln!(
                    "proply: torque match stalled (absorbed Q={:.4}, design Q={:.4})",
                    q, q_target
                );
                break;
            }
            // Next target: the damped power law, with the exponent reduced
            // towards 1 / (measured elasticity) so the update stays inside
            // the linearly-stable range (elasticity from the last two
            // samples, when they are usable).
            let mut damp = DAMPING;
            if let Some((t0, q0)) = prev {
                let rel_dt = (thrust - t0) / t0;
                let rel_dq = (q - q0) / q0;
                if rel_dt.abs() > 1.0e-3 && rel_dq.abs() > 5.0e-3 {
                    let elasticity = rel_dq / rel_dt;
                    if (0.2..=6.0).contains(&elasticity) && elasticity.is_finite() {
                        damp = (0.9 / elasticity).clamp(0.25, DAMPING);
                    }
                }
            }
            let mut next = thrust * (q_target / q).powf(damp);
            let rel = (next - thrust) / thrust;
            if rel.abs() > STEP_CAP {
                next = thrust * (1.0 + STEP_CAP * rel.signum());
            }
            if (next - thrust).abs() / thrust < 1.0e-3 {
                crate::deprintln!(
                    "proply: torque match stalled at Q={:.4} Nm (design Q={:.4})",
                    q, q_target
                );
                break;
            }
            prev = Some((thrust, q));
            thrust = next;
        }
        // Not converged: re-run the closest design so the blade in place is
        // the one being reported, and hand back an explicit warning (a
        // silently "successful" but unmatched design is how the browser_demo
        // discrepancy surfaced: the tool reported a broken 10%-thrust design
        // as if nothing was wrong).
        if let Some((_, t_best)) = best {
            if (t_best - thrust).abs() > 1.0e-9 {
                crate::deprintln!(
                    "proply: falling back to the closest design (thrust target {:.3} N)",
                    t_best
                );
                return self.finish_unconverged(rpm, t_best, q_target);
            }
        }
        self.finish_unconverged(rpm, thrust, q_target)
    }

    /// Re-run the BEM design at `thrust` (the best match found by
    /// [`bem_design_for_torque`]) and report it with a warning describing
    /// the gap to the demanded operating point.
    fn finish_unconverged(&mut self, rpm: f64, thrust: f64, q_target: f64) -> DesignResult {
        let (q, t) = self.full_optimize(rpm, thrust);
        let (converged, total) = self.station_coverage();
        let warning = Some(format!(
            "{}; {}/{} BEM stations converged",
            unmatched_warning(rpm, q_target, q, t),
            converged,
            total
        ));
        crate::dprintln!("proply: WARNING {}", warning.as_ref().unwrap());
        DesignResult {
            torque: q,
            thrust: t,
            warning,
            converged_stations: converged,
            total_stations: total,
        }
    }

    /// How many of the current blade elements reached a converged BEM state:
    /// the YAML summary and the warning report the coverage.  Lifting-line
    /// elements never run `get_forces`, so their flag stays at the default
    /// (converged) — the count only carries meaning for the BEM loop.
    fn station_coverage(&self) -> (usize, usize) {
        let total = self.blade_elements.len();
        let converged = self.blade_elements.iter().filter(|be| be.converged).count();
        (converged, total)
    }

    /// Helical tip Mach number at `rpm`.
    pub fn tip_mach(&self, rpm: f64) -> f64 {
        let tip = optimize::rpm2omega(rpm) * self.param.radius;
        tip.hypot(self.param.forward_airspeed) / self.param.air().sound
    }

    /// The RPM at which the finished lifting-line blade and the motor, at full
    /// voltage `volts`, deliver the same torque: where it really settles when
    /// the blade misses its design torque.  Lifting-line designs only.  `None`
    /// when there is no blade, or it has no usable state there.
    pub fn settling_rpm(&self, motor: &crate::motor::Motor, volts: f64) -> Option<f64> {
        let elements = &self.blade_elements;
        if elements.len() < 2 {
            return None;
        }
        let rr: Vec<f64> = elements.iter().map(|be| be.r).collect();
        let stations: Vec<Station> = elements
            .iter()
            .map(|be| Station {
                r: be.r,
                c: be.foil.borrow().chord(),
                alpha: be.get_twist(),
            })
            .collect();
        let fs: Vec<&FoilSimulator<FoilFamily>> = elements.iter().map(|be| &be.fs).collect();
        let annuli = lift_line::annuli(&rr, self.n_blades);
        let u_0 = self.param.forward_airspeed;
        let analyse = |rpm: f64| {
            lift_line::analyse_annuli(&stations, optimize::rpm2omega(rpm), u_0, &fs, &annuli)
        };
        // The motor's spare torque falls steadily with RPM, to below zero at
        // the no-load speed.  Far below the settling speed the blade may brake
        // harder than momentum theory covers; that still says which way to go.
        let spare = |rpm: f64| -> Option<f64> {
            let blade = analyse(rpm);
            blade.closed.then(|| motor.torque_at(rpm, volts) - blade.torque)
        };
        let (mut lo, mut hi) = (0.3 * motor.get_rpm(0.0, volts), motor.get_rpm(0.0, volts));
        if spare(lo)? < 0.0 {
            return None;
        }
        while hi - lo > 1.0e-4 * hi {
            let mid = 0.5 * (lo + hi);
            if spare(mid)? > 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let rpm = 0.5 * (lo + hi);
        (state_defect(&analyse(rpm), &rr, u_0, optimize::rpm2omega(rpm)) == 0.0).then_some(rpm)
    }

    /// Forget the last lifting-line design: its blade and all that is reported
    /// about it.
    fn clear_lift_line_design(&mut self) {
        self.blade_elements.clear();
        self.prev_win = None;
        self.unverified = false;
        self.simulated_thrust_share = None;
        self.stalled_stations = None;
    }

    /// The maximum CL/CD at speed `v` and the angle of attack (rad) that
    /// gives it, found by scanning the polar and refining around the winner.
    /// Uses the cached polar, so repeated calls are cheap after the first.
    fn best_ld<F: FoilLike>(fs: &FoilSimulator<F>, v: f64) -> (f64, f64) {
        let ld = |alpha: f64| -> f64 {
            let cl = fs.get_cl(v, alpha);
            let cd = fs.get_cd(v, alpha).max(1.0e-6);
            cl / cd
        };
        let mut best = 0.0;
        let mut best_ld = f64::NEG_INFINITY;
        for a in -8..=16 {
            let alpha = (a as f64).to_radians();
            let l = ld(alpha);
            if l > best_ld {
                best_ld = l;
                best = alpha;
            }
        }
        // Degenerate/analytic models (flat-plate: cl/cd constant) tie at every
        // alpha; fall back to a working moderate attack angle instead of the
        // argmax tie (which would pick the scan start).
        if best_ld.is_finite() && best_ld <= 4.9 + 1.0e-6 {
            return (0.10, best_ld);
        }
        // A nearly flat L/D *tail* is the same non-optimum in disguise: the
        // flat-plate fallback's L/D creeps up ~1% across the whole scan (the
        // analytic cd rises slightly slower than linear), so its argmax parks
        // at the scan's +16 deg end even though every angle is equivalent —
        // and the design would prescribe the clamped maximum attack angle
        // (flywoo's tip sections rode this to alpha_base 20 deg).  When the
        // winner sits at the scan end and barely beats the moderate working
        // angle, treat the curve as flat: return the working angle.
        if best >= 15.0_f64.to_radians() {
            let moderate = ld(0.10);
            if moderate > 0.0 && best_ld <= 1.04 * moderate {
                return (0.10, best_ld);
            }
        }
        // The scan quantises the angle to whole degrees; refine to a
        // continuous maximum with a golden-section search in the +/- 1 deg
        // neighbourhood of the winner (cl/cd is a smooth polynomial ratio of
        // alpha there).
        const INV_PHI: f64 = 0.618_033_988_749_895;
        let step = 1.0_f64.to_radians();
        let (mut lo, mut hi) = (best - step, best + step);
        let (mut c, mut d) = (hi - INV_PHI * (hi - lo), lo + INV_PHI * (hi - lo));
        let (mut fc, mut fd) = (ld(c), ld(d));
        for _ in 0..40 {
            if fc > fd {
                hi = d;
                d = c;
                fd = fc;
                c = hi - INV_PHI * (hi - lo);
                fc = ld(c);
            } else {
                lo = c;
                c = d;
                fc = fd;
                d = lo + INV_PHI * (hi - lo);
                fd = ld(d);
            }
        }
        (0.5 * (lo + hi), fc.max(fd))
    }

    /// Populate the polar cache for `(foil, v)` work items on all available
    /// cores: the first-touch rust-foil sweeps dominate a cold design run,
    /// and the pool overlaps them.  The work list is flattened to one task
    /// per *distinct* `(foil, Reynolds bucket)` warm target —
    /// adjacent stations share bracketing buckets, so per-station tasks
    /// would pile every worker onto the same first bucket and serialize
    /// behind the per-key claim gate; distinct tasks keep every worker on a
    /// distinct simulation.  No-op in plate mode.  Progress is reported on
    /// a bar labelled `what` (hidden when stderr is not a TTY).
    fn warm_polar_pool(&self, work: &[(FoilFamily, f64)], what: &str) {
        if work.is_empty() || self.plate_mode {
            return;
        }
        let mut seen = HashSet::new();
        let mut tasks: Vec<(FoilFamily, f64)> = Vec::new();
        for (foil, v) in work {
            let mut fs = FoilSimulator::new(Rc::new(RefCell::new(foil.clone())), self.store.clone());
            fs.set_air(self.param.air());
            for re in fs.warm_plan(*v) {
                if seen.insert((foil.hash(), re.to_bits())) {
                    tasks.push((foil.clone(), re));
                }
            }
        }
        crate::dprintln!("warm-up {}: {} polar tasks", what, tasks.len());
        let pb = ProgressBar::new(tasks.len() as u64);
        pb.set_style(
            ProgressStyle::with_template(
                "[{elapsed_precise}] {bar:40.cyan/blue} {pos}/{len} foil polars ({msg}, eta {eta})",
            )
            .unwrap()
            .progress_chars("=>-"),
        );
        pb.set_message(what.to_string());
        let n_tasks = tasks.len();
        let queue = Mutex::new(tasks);
        let n_workers = worker_count().min(n_tasks);
        let store = self.store.clone();

        // One worker's share of the queue.  Pop through a `match` (not
        // `while let`): the guard of `while let ... = queue.lock().unwrap().pop()`
        // lives to the end of the loop body, so the first worker would hold
        // the queue lock for its whole simulation and serialize the entire
        // pool.
        fn worker(
            queue: &Mutex<Vec<(FoilFamily, f64)>>,
            store: &Arc<Mutex<PolarStore>>,
            pb: &ProgressBar,
        ) {
            loop {
                let (foil, re) = match queue.lock().unwrap().pop() {
                    Some(task) => task,
                    None => break,
                };
                let fs = FoilSimulator::new(Rc::new(RefCell::new(foil)), store.clone());
                fs.warm_bucket(re);
                pb.inc(1);
            }
        }

        if n_workers > 1 {
            thread::scope(|s| {
                for _ in 0..n_workers {
                    let (queue, store, pb) = (&queue, store.clone(), pb.clone());
                    s.spawn(move || worker(queue, &store, &pb));
                }
            });
        } else {
            // No thread support (wasm) or a single core: drain inline.
            worker(&queue, &store, &pb);
        }
        pb.finish();
        crate::dprintln!("warm-up {}: done", what);
    }

    /// Measure the sections of several candidates, each a camber per station
    /// and a minimum thickness (see [`PassSeed::floor`]), at the stations'
    /// full chords and speeds.  One worker pool warms all their polars first:
    /// the rust-foil sweeps dominate a cold run.
    fn measure_sections(
        &self,
        rr: &[f64],
        chords: &[f64],
        speeds: &[f64],
        sections: &[(Vec<f64>, f64)],
        what: &str,
    ) -> Vec<SectionRow> {
        let rows: Vec<Vec<FoilFamily>> = sections
            .iter()
            .map(|(camber, floor)| {
                let law = self.mech_thickness_law.as_ref().map(|l| l.with_floor(*floor));
                (0..rr.len())
                    .map(|i| station_foil(&self.param, law.as_ref(), rr[i], chords[i], camber[i]))
                    .collect()
            })
            .collect();
        let work: Vec<(FoilFamily, f64)> =
            rows.iter().flat_map(|row| row.iter().cloned().zip(speeds.iter().copied())).collect();
        self.warm_polar_pool(&work, what);
        rows.iter()
            .map(|row| {
                let mut out = SectionRow { alpha: Vec::new(), ld: Vec::new(), lift: Vec::new() };
                for (f, &v) in row.iter().zip(speeds) {
                    let mut fs = FoilSimulator::new(Rc::new(RefCell::new(f.clone())), self.store.clone());
                    fs.set_air(self.param.air());
                    fs.set_plate_mode(self.plate_mode);
                    let (alpha, ld) = Self::best_ld::<FoilFamily>(&fs, v);
                    out.alpha.push(alpha);
                    out.ld.push(ld);
                    out.lift.push(fs.lift_range(v));
                }
                out
            })
            .collect()
    }

    /// One section candidate's design pass: build the station elements from
    /// `camber_dist`, prescribe the attack angles `alpha_base` (plus a common
    /// offset `da` matched so the blade absorbs exactly `q_target` of torque,
    /// by an inner monotone bisection) and optimise the chord-spline controls
    /// with warm-chained Nelder-Mead starts on the resulting thrust.  At a
    /// fixed (torque, RPM) operating point the shaft power Q·ω is fixed, so
    /// maximum thrust *is* maximum efficiency.  Self-contained (own elements
    /// and torque-match hint, parameter-only geometry laws) so the camber candidates
    /// can run in parallel on scoped threads; returns the measured geometry,
    /// or `None` when no usable design was found.  `law` is the active
    /// thickness
    /// law (the mechanical radius → t/c curve, or `None` for the geometric
    /// power law); it is shared read-only, so the passes stay independent.
    #[allow(clippy::too_many_arguments)]
    fn run_design_pass(
        param: &DesignParameters,
        law: Option<&StiffnessLaw>,
        n_blades: usize,
        plate_mode: bool,
        store: &Arc<Mutex<PolarStore>>,
        radial_res: f64,
        rr: &[f64],
        ref_r: &[f64],
        cap_ctl: &[f64],
        annuli: &lift_line::Annuli,
        rpm: f64,
        omega: f64,
        u_0: f64,
        q_target: f64,
        n_ctrl: usize,
        s_cap: f64,
        label: &str,
        camber_dist: &[f64],
        // The thicknesses `law` has as its floor (see [`PassSeed::floor`]).
        floor: f64,
        alpha_base: &[f64],
        alpha_range: &[(f64, f64)],
        // Warm start for the first Nelder-Mead run: the previous torque
        // match's winning controls (`None` = start from the full chord).
        // The incumbent's pass re-optimizes from its previous optimum, so
        // consecutive matches' designs (and torque samples) stay close.
        x0_seed: Option<&[f64]>,
        // Search from `x0_seed` only.
        polish: bool,
        pb: &ProgressBar,
    ) -> Option<PassOutcome> {
        let m = rr.len();

        // Station elements: the seed chord law at each radius, twisted to a
        // first guess (the circulation solve sets the final twist).
        let mut elements: Vec<BladeElement<FoilFamily>> = Vec::with_capacity(m);
        for (i, &r) in rr.iter().enumerate() {
            let phi0 = u_0.atan2(omega * r).max(1.0e-3);
            let c = chord_law(param, n_blades, r, 0.0, s_cap);
            let foil =
                Rc::new(RefCell::new(station_foil(param, law, r, c, camber_dist[i])));
            let mut be =
                BladeElement::new(r, radial_res, foil, phi0 + 0.12, rpm, u_0, store.clone());
            be.fs.set_air(param.air());
            if plate_mode {
                be.set_plate_mode(true);
            }
            elements.push(be);
        }

        // Design variables `x ∈ [0,1]^n_ctrl` log-map to the control chords;
        // the common attack offset `da ∈ [DA_MIN, da_max]` over the best-L/D
        // angles is matched so the absorbed torque equals `q_target` by an
        // inner root search (`meet_torque` below), not optimized.
        // `alpha_i =
        // best_L/D_i + da` is prescribed (`twist = phi + alpha`), so there is
        // no twist<->induction feedback.  The
        // chord at any radius is the smooth PCHIP spline through the
        // controls at `ref_r` (clipped to the local geometric cap for
        // safety), so there are no taper/cap kinks.
        let state = RefCell::new(elements);
        // The last match's offset and d(relative torque)/d(da).
        let da_hint = RefCell::new((0.0_f64, 8.0_f64));
        let da_max = largest_offset(alpha_base, alpha_range);
        let ideal = IdealDisk::new(q_target * omega, u_0, param.radius, param.air().rho);

        // eval(controls, da): chord = smooth shape-preserving cubic (PCHIP)
        // spline through the N control values at `ref_r` (kink-free, clipped to
        // the geometrically-allowed chord for safety), attack angle prescribed.
        #[allow(clippy::type_complexity)]
        let eval = |controls: &[f64],
                    da: f64,
                    elems: &mut Vec<BladeElement<FoilFamily>>|
         -> lift_line::LiftLineResult {
            let unload = root_unload_ramp(rr, param.hub_radius);
            let alphas = attack_angles(alpha_base, alpha_range, da, &unload);
            let spl = Pchip::new(ref_r, controls);
            for i in 0..m {
                let cap_i = max_chord(param, n_blades, rr[i], alphas[i]).max(CH_FLOOR);
                let c = spl.eval(rr[i]).clamp(CH_FLOOR, cap_i);
                fit_station(&mut elems[i].foil.borrow_mut(), param, law, rr[i], c);
            }
            let stations: Vec<Station> = (0..m)
                .map(|i| Station {
                    r: rr[i],
                    c: elems[i].foil.borrow().chord(),
                    alpha: alphas[i],
                })
                .collect();
            let fs_refs: Vec<&FoilSimulator<FoilFamily>> = elems.iter().map(|be| &be.fs).collect();
            let res = lift_line::solve_annuli(&stations, omega, u_0, &fs_refs, annuli);
            for i in 0..m {
                elems[i].set_twist(res.phi[i] + alphas[i]);
            }
            res
        };

        // Outer optimizer over the N control values: for each candidate shape,
        // an inner root search in `da` matches the absorbed torque to
        // `q_target`, so the outer Nelder-Mead only needs to maximise the
        // thrust among shapes that absorb the target torque.
        // A converged solve is usable only while every station carries
        // non-negative circulation: the section models (and their polar
        // fits) can support spurious flow branches with an outboard
        // *brake* — negative gamma contributing negative torque and thrust.
        // Such states must never seed the running best: with the old
        // thrust-matched objective a brake dumps torque, so the garbage
        // branch *won* the competition (low Q at the matched T) — the
        // torque cliff between consecutive matches.  At a torque target a
        // brake wastes torque budget, but only if it is never adopted here.
        // A solve that did not close is not a state of the blade at all: its
        // torque may still bracket the target, but it is never adopted.
        let defect = |r: &lift_line::LiftLineResult| state_defect(r, rr, u_0, omega);

        // Find the offset at which the blade absorbs the target torque within
        // `tol`, starting from the last match.
        let meet_torque = |controls: &[f64],
                           elems: &mut Vec<BladeElement<FoilFamily>>,
                           tol: f64|
         -> TorqueMatch {
            let (hint, slope) = *da_hint.borrow();
            let mut best: Option<Matched> = None;
            let mut least_defect = f64::INFINITY;
            // Solve at one offset; returns the signed relative torque error.
            let mut sample = |da: f64, best: &mut Option<Matched>| -> f64 {
                let r = eval(controls, da, elems);
                let miss = (r.torque - q_target) / q_target.max(1.0e-9);
                let bad = defect(&r);
                least_defect = least_defect.min(bad);
                if bad == 0.0 && best.as_ref().is_none_or(|b| miss.abs() < b.err) {
                    *best = Some(Matched {
                        da,
                        err: miss.abs(),
                        t: r.thrust,
                        q: r.torque,
                        phis: r.phi,
                    });
                }
                miss
            };
            let met = |best: &Option<Matched>| best.as_ref().is_some_and(|b| b.err <= tol);

            let mut a = hint.clamp(DA_MIN, da_max);
            let mut fa = sample(a, &mut best);
            let mut slope_now = None;
            let mut root = None;
            if !met(&best) {
                // Step towards the target until the torque error changes
                // sign; the first step aims straight at it.
                let up = fa < 0.0;
                let mut step = (1.02 * fa.abs() / slope).clamp(1.0e-3, 0.15);
                while fa.is_finite() {
                    let b = (if up { a + step } else { a - step }).clamp(DA_MIN, da_max);
                    if b == a {
                        break; // the target lies beyond the bound
                    }
                    let fb = sample(b, &mut best);
                    if fb.is_finite() {
                        slope_now = Some((fb - fa) / (b - a));
                    }
                    if met(&best) || !fb.is_finite() {
                        break;
                    }
                    if (fb < 0.0) != up {
                        root = Some(
                            optimize::brent(
                                |da| sample(da, &mut best), (a, fa), (b, fb), tol, 1.0e-6, 24,
                            )
                            .0,
                        );
                        break;
                    }
                    (a, fa) = (b, fb);
                    step = (2.0 * step).min(0.15);
                }
            }
            // The torque closes on an unusable state (or the bound is one):
            // walk from the closest usable state towards it.
            if !met(&best) {
                if let Some(from) = best.as_ref().map(|b| b.da) {
                    let (mut ok, mut bad) = (from, root.unwrap_or(a));
                    for _ in 0..5 {
                        if (bad - ok).abs() < 1.0e-4 {
                            break;
                        }
                        let mid = 0.5 * (ok + bad);
                        sample(mid, &mut best);
                        if best.as_ref().is_some_and(|b| b.da == mid) {
                            ok = mid;
                        } else {
                            bad = mid;
                        }
                    }
                }
            }
            if let Some(b) = &best {
                let slope = slope_now.filter(|s| (0.5..100.0).contains(s)).unwrap_or(slope);
                *da_hint.borrow_mut() = (b.da, slope);
            }
            match best {
                Some(b) if b.err <= tol => TorqueMatch::Met(b),
                Some(b) => TorqueMatch::OutOfReach(b),
                None => TorqueMatch::Unusable(least_defect),
            }
        };

        let controls_at = |x: &[f64]| -> Vec<f64> {
            (0..n_ctrl)
                .map(|k| CH_FLOOR * (cap_ctl[k] / CH_FLOOR).powf(x[k].clamp(0.0, 1.0)))
                .collect()
        };
        // The best blade seen, with the state it was measured in.  Its flag
        // says whether it keeps to the torque (see [`ranks_before`]).
        let best_seen = RefCell::new(None::<(bool, f64, Vec<f64>, Matched)>);
        let obj = |x: &[f64]| -> f64 {
            let matched = meet_torque(&controls_at(x), &mut state.borrow_mut(), TORQUE_TOL);
            pb.inc(1);
            let score = matched.score(q_target, &ideal);
            let (met, b) = match matched {
                TorqueMatch::Met(b) => (true, b),
                TorqueMatch::OutOfReach(b) => (false, b),
                TorqueMatch::Unusable(_) => return score,
            };
            pb.set_message(format!("{}: T={:.3} Q={:.4}", label, b.t, b.q));
            let mut best = best_seen.borrow_mut();
            let keeps = keeps_to_torque(met, b.q, q_target);
            if best.as_ref().is_none_or(|(k, s, ..)| ranks_before((keeps, score), (*k, *s))) {
                let x = x.iter().map(|v| v.clamp(0.0, 1.0)).collect();
                *best = Some((keeps, score, x, b));
            }
            score
        };

        // The torque match leaves ~1e-4 of noise in the score: finer simplex
        // steps than this only grind on it.
        let nm = optimize::NelderMead {
            maxiter: 120,
            xatol: 2.0e-3,
            fatol: 2.0e-4,
            initial_step: Some(0.15),
            ..Default::default()
        };
        let bounds: Vec<Option<(f64, f64)>> = vec![Some((0.0, 1.0)); n_ctrl];
        // First run: warm start from the previous operating point's controls
        // when this is the incumbent design (the torque target is the same
        // and only the thickness law moved between the pipeline's two runs),
        // else the full chord — the torque-capable geometry.  When a seed
        // was used, a second run from the full chord anchors reachability,
        // so the search cannot be trapped in a thin region.  The full chord
        // is a corner of the box, so a mid-range start runs as well.
        let full_chord: Vec<f64> = vec![1.0; n_ctrl];
        let seeded: Vec<f64> = x0_seed
            .filter(|s| s.len() == n_ctrl)
            .map(|s| s.to_vec())
            .unwrap_or_else(|| full_chord.clone());
        let mut runs: Vec<Vec<f64>> = vec![seeded];
        if runs[0]
            .iter()
            .zip(&full_chord)
            .any(|(a, b)| (a - b).abs() > 1.0e-12)
        {
            runs.push(full_chord);
        }
        runs.push(vec![MID_START; n_ctrl]);
        if polish {
            runs.truncate(1);
        }
        let mut best_x: Vec<f64> = vec![1.0; n_ctrl];
        let mut best_f = f64::INFINITY;
        for x0 in runs {
            let (x, f) = nm.minimize(obj, &x0, &bounds);
            crate::dprintln!(
                "lift-line [{}] start [{}]: score {:.5}",
                label,
                x0.iter().map(|v| format!("{v:.2}")).collect::<Vec<_>>().join(" "),
                f
            );
            if f < best_f {
                best_f = f;
                best_x = x;
            }
        }
        // Warm-chained scaled restarts around the running best (they keep
        // working the promising region, and the shared torque-match hint
        // — da_hint — is already near the solution).  A restart that
        // cannot beat the running best stops the chain: the simplex is
        // already in the solution's basin, and a scaled copy would only
        // re-grind it (the log showed ~half of all evaluations repeating
        // the previous one).
        for scale in [0.85, 0.7] {
            let x0: Vec<f64> = best_x
                .iter()
                .map(|&v| (scale * v).clamp(0.0, 1.0))
                .collect();
            let before = best_f;
            let (x, f) = nm.minimize(obj, &x0, &bounds);
            if f < best_f {
                best_f = f;
                best_x = x;
            }
            if f >= before {
                break;
            }
        }
        let Some((keeps, mut f, design_x, mut b)) = best_seen.borrow_mut().take() else {
            crate::dprintln!("lift-line camber {}: no usable design", label);
            return None;
        };
        let mut met = b.err <= TORQUE_TOL;

        // Measure the winner with a tighter torque match, so that the
        // candidates compete on thrust at the same torque.  The match can
        // land past a jump of a stalling section: keep the state the search
        // found unless the new one is as good.
        let mut elements = std::mem::take(&mut *state.borrow_mut());
        let controls = controls_at(&design_x);
        da_hint.borrow_mut().0 = b.da;
        if let TorqueMatch::Met(again) = meet_torque(&controls, &mut elements, TORQUE_TOL_FINAL) {
            let score = design_score(again.t, again.q, q_target, &ideal);
            if !keeps || score <= f + 1.0e-3 {
                (met, f, b) = (true, score, again);
            }
        }
        // Leave the elements on the adopted state, not the last sample.
        eval(&controls, b.da, &mut elements);
        let chords: Vec<f64> = elements.iter().map(|be| be.foil.borrow().chord()).collect();
        crate::dprintln!(
            "lift-line camber {}: T={:.4} Q={:.4} (err {:.2}%{}, score {:.5}) da={:.3} of {:.3}, x=[{}]",
            label,
            b.t,
            b.q,
            100.0 * b.err,
            if met { "" } else { ", torque out of reach" },
            f,
            b.da,
            da_max,
            design_x.iter().map(|v| format!("{v:.3}")).collect::<Vec<_>>().join(" ")
        );
        Some(PassOutcome {
            f,
            met,
            q: b.q,
            t: b.t,
            label: label.to_string(),
            da: b.da,
            alpha_base: alpha_base.to_vec(),
            alpha_range: alpha_range.to_vec(),
            phis: b.phis,
            chords,
            camber_dist: camber_dist.to_vec(),
            floor,
            design_x,
        })
    }

    /// Design a blade with the lifting line that absorbs exactly
    /// `q_target` of torque at `rpm` and maximises the resulting thrust
    /// (i.e. the efficiency: the shaft power Q·ω is fixed by the operating
    /// point).  One design pass — no iteration over a thrust target.
    ///
    /// `ar` optionally forces a minimum blade aspect ratio
    /// `(R - hub) / mean_chord`, which thins the blade (lowers induced loss
    /// and raises efficiency).  Returns `(torque, thrust, relative torque
    /// error)` of the converged design: the error is small when the
    /// geometry can absorb the demanded torque, and larger (with the
    /// closest design returned) when chord/depth caps limit the loading.
    pub fn lift_line_design(&mut self, rpm: f64, q_target: f64, ar: Option<f64>) -> (f64, f64, f64) {
        let u_0 = self.param.forward_airspeed;
        let omega = optimize::rpm2omega(rpm);
        let r_hub = self.param.hub_radius;
        let r_tip = self.param.radius;
        let n_blades = self.n_blades;
        let m = self.radial_steps.max(2);
        let rr: Vec<f64> = (0..m)
            .map(|i| r_hub + (r_tip - r_hub) * i as f64 / (m - 1) as f64)
            .collect();
        // The root-unload ramp shared by every alpha prescription in the
        // export/verification path (the pass applies its own).
        let unload: Vec<f64> = root_unload_ramp(&rr, r_hub);

        // --- Chord is a smooth (shape-preserving cubic / PCHIP) spline ---
        // through `chord_spline_n` control values at radii spread hub->tip.
        // Those control values are the design variables, so the optimum
        // *shape* (not just a global scale) is found.  `--ar` only caps the
        // upper bound each control may take.
        let shape: f64 = rr
            .iter()
            .map(|&r| chord_law(&self.param, n_blades, r, 0.0, 1.0))
            .sum::<f64>()
            / m as f64;
        let ar_shape = (r_tip - r_hub) / shape;
        const S_FLOOR: f64 = 0.2;
        let s_cap = ar
            .map(|a| (ar_shape / a).clamp(S_FLOOR, 1.0))
            .unwrap_or(1.0);
        let n_ctrl = self.param.chord_spline_n.max(2);
        let ref_r: Vec<f64> = (0..n_ctrl)
            .map(|k| r_hub + (r_tip - r_hub) * k as f64 / (n_ctrl.max(2) - 1) as f64)
            .collect();
        // The trailed-wake influence depends only on the station radii and the
        // blade count, so build it once and share it across the passes.
        let annuli = lift_line::annuli(&rr, n_blades);
        // Per-control upper bound: the geometrically-allowed chord (taper
        // capped by blade spacing) at each reference radius, thinned by `s_cap`
        // when a minimum aspect ratio was requested.
        let cap_ctl: Vec<f64> = ref_r
            .iter()
            .map(|&r| (s_cap * self.get_max_chord(r, 0.0)).max(CH_FLOOR))
            .collect();

        // --- Camber: one full design pass per candidate, best wins -------
        // An explicit `camber` parameter pins a single value; otherwise the
        // [`CAMBER_CANDIDATES`] set is scanned (see its docs for why a fixed
        // set rather than a continuous variable) plus a composed per-station
        // distribution: the best section L/D at each radius, smoothed.
        let cambers: Vec<f64> = match self.param.camber {
            Some(m) => vec![m],
            None => CAMBER_CANDIDATES.to_vec(),
        };

        let floor = self.param.thickness_floor;

        // Measure every candidate's sections first: the seeds are plain
        // per-station data (the passes build their own blade elements:
        // `Rc`-based elements cannot cross threads).
        let chords: Vec<f64> =
            rr.iter().map(|&r| chord_law(&self.param, n_blades, r, 0.0, s_cap)).collect();
        let speeds: Vec<f64> =
            rr.iter().map(|&r| ((u_0 * u_0) + (omega * r).powi(2)).sqrt()).collect();
        let measure = |sections: &[(Vec<f64>, f64)], what: &str| -> Vec<SectionRow> {
            self.measure_sections(&rr, &chords, &speeds, sections, what)
        };
        let uniform: Vec<_> = cambers.iter().map(|&m_c| (vec![m_c; m], floor)).collect();
        let measured = measure(&uniform, "seeding warm-up");
        let mut seeds: Vec<PassSeed> = uniform
            .into_iter()
            .zip(&measured)
            .zip(&cambers)
            .map(|(((camber, floor), row), m_c)| {
                PassSeed::new(format!("m={:.2}", m_c), &rr, camber, floor, row)
            })
            .collect();

        // The composed per-station distribution: best candidate at each
        // radius (thick root sections prefer little or no camber, thin
        // outboard sections benefit from it), smoothed and quantised to the
        // 0.01 polar-hash grid, competing against the uniform candidates on
        // the same objective.
        if self.param.camber.is_none() {
            let lds: Vec<Vec<f64>> = measured.iter().map(|row| row.ld.clone()).collect();
            let (m_dist, winners) = compose_camber(&rr, &lds, &cambers);
            crate::dprintln!(
                "lift-line composed camber m(r): [{}]",
                m_dist
                    .iter()
                    .map(|&m| format!("{:.2}", m))
                    .collect::<Vec<_>>()
                    .join(" ")
            );
            // Each station keeps its winning candidate's attack angles.
            let row = SectionRow {
                alpha: (0..m).map(|i| measured[winners[i]].alpha[i]).collect(),
                ld: Vec::new(),
                lift: (0..m).map(|i| measured[winners[i]].lift[i]).collect(),
            };
            seeds.push(PassSeed::new("m(r) per-station".into(), &rr, m_dist, floor, &row));
        }

        // The previous operating point's winning design re-competes as the
        // incumbent, warm-started from its own controls: the pipeline's
        // second run (the mechanical-thickness law sized on the first
        // run's loads) then starts from the first run's geometry instead of
        // the full chord — the two designs stay on one branch.  Its sections
        // are measured again: the new law changes their thickness, and with it
        // the angles they stall at.
        if let Some(prev) = self.prev_win.as_ref() {
            if prev.camber_dist.len() == m && prev.design_x.len() == n_ctrl {
                let section = [(prev.camber_dist.clone(), prev.floor)];
                let row = &measure(&section, "incumbent warm-up")[0];
                let [(camber, floor)] = section;
                let mut seed = PassSeed::new("prev".into(), &rr, camber, floor, row);
                seed.start = Some(prev.design_x.clone());
                seeds.insert(0, seed);
            }
        }

        // --- One full design pass per candidate, in parallel --------------
        // The passes are independent (separate elements, attack angles and
        // torque-match hint), so they run on scoped threads; the best score (the
        // one the optimizer minimises, see [`design_score`]) wins, so camber
        // competes with chord shape on equal terms.
        let param = &self.param;
        let law = self.mech_thickness_law.as_ref();
        let store = self.store.clone();
        let radial_res = self.radial_resolution;
        let plate_mode = self.plate_mode;
        // Each pass's Nelder-Mead evaluations carry full circulation solves
        // and, on a cold cache, fresh polar simulations (the moved chords
        // hit new Reynolds buckets), so minutes can pass between printed
        // improvements: one shared evaluation counter across the parallel
        // passes keeps the phase visibly moving (hidden when stderr is not
        // a TTY).
        let eval_pb = ProgressBar::new_spinner();
        eval_pb.set_style(
            ProgressStyle::with_template(
                "{spinner:.green} [{elapsed_precise}] {pos} design evaluations ({msg})",
            )
            .unwrap(),
        );
        eval_pb.set_message("camber candidate passes");
        let pass = |seed: PassSeed| -> Option<PassOutcome> {
            Self::run_design_pass(
                param,
                law.map(|l| l.with_floor(seed.floor)).as_ref(),
                n_blades,
                plate_mode,
                &store,
                radial_res,
                &rr,
                &ref_r,
                &cap_ctl,
                &annuli,
                rpm,
                omega,
                u_0,
                q_target,
                n_ctrl,
                s_cap,
                &seed.label,
                &seed.camber,
                seed.floor,
                &seed.alpha_base,
                &seed.alpha_range,
                seed.start.as_deref(),
                seed.polish,
                &eval_pb,
            )
        };
        let run_passes = |seeds: Vec<PassSeed>| -> Vec<PassOutcome> {
            if worker_count() > 1 {
                thread::scope(|s| {
                    let handles: Vec<_> = seeds.into_iter().map(|seed| s.spawn(|| pass(seed))).collect();
                    handles
                        .into_iter()
                        .filter_map(|h| h.join().expect("design pass panicked"))
                        .collect()
                })
            } else {
                // No thread support (wasm) or a single core: the candidate
                // passes run inline, in seed order.  Identical results — the
                // passes are independent by construction.
                seeds.into_iter().filter_map(&pass).collect()
            }
        };
        let outcomes = run_passes(seeds);

        let keeps = |o: &PassOutcome| keeps_to_torque(o.met, o.q, q_target);
        let better = |a: &PassOutcome, b: &PassOutcome| ranks_before((keeps(a), a.f), (keeps(b), b.f));
        let mut win = match outcomes.into_iter().reduce(|a, b| if better(&b, &a) { b } else { a }) {
            Some(w) => w,
            // No candidate produced a usable design (every pass failed to
            // match the torque target); nothing to report or export, and an
            // earlier design's blade must not pass for this one's.
            None => {
                self.clear_lift_line_design();
                return (0.0, 0.0, 1.0);
            }
        };

        // --- Section thickness and camber, around the winner --------------
        // The bending law only says how thin a section may be.  Try thicker
        // ones and other cambers, each with its own zero and maximum lift, and
        // the chord re-optimised from the winner's; move to the best until
        // none gains.
        if self.mech_thickness_law.is_some() {
            let free_camber = self.param.camber.is_none() && !self.param.arad;
            // The scan has tried the uniform cambers at the design's own floor.
            let mut tried: Vec<Vec<i64>> =
                cambers.iter().map(|&m_c| section_key(&vec![m_c; m], self.param.thickness_floor)).collect();
            tried.push(section_key(&win.camber_dist, win.floor));
            for _ in 0..SECTION_MOVES {
                let mut trials =
                    section_neighbours(&win.camber_dist, win.floor, self.param.thickness_floor, free_camber);
                trials.retain(|(camber, floor)| {
                    let key = section_key(camber, *floor);
                    let new = !tried.contains(&key);
                    tried.push(key);
                    new
                });
                let rows = measure(&trials, "section warm-up");
                let seeds = trials
                    .into_iter()
                    .zip(&rows)
                    .map(|((camber, floor), row)| {
                        let label = format!("m={:.2}..{:.2} t>={:.2}", camber[0], camber[m - 1], floor);
                        let mut seed = PassSeed::new(label, &rr, camber, floor, row);
                        seed.start = Some(win.design_x.clone());
                        seed.polish = true;
                        seed
                    })
                    .collect();
                let best = run_passes(seeds).into_iter().reduce(|a, b| if better(&b, &a) { b } else { a });
                match best {
                    Some(b) if better(&b, &win) && (b.f < win.f - SECTION_MIN_GAIN || !keeps(&win)) => win = b,
                    _ => break,
                }
            }
        }
        eval_pb.finish();
        crate::dprintln!(
            "Lifting-line design: camber {} da={:.3} T={:.4} Q={:.4}",
            win.label, win.da, win.t, win.q
        );
        // The blade's thickness law from here on is the winner's.
        self.mech_thickness_law = self.mech_thickness_law.as_ref().map(|l| l.with_floor(win.floor));
        // The exported camber is a solved smooth spline too: the composed
        // m(r) candidate is quantised to the 0.01 polar-hash grid, leaving
        // small steps between adjacent stations.  Fit a low-order
        // polynomial over the span (least squares — the solved spline
        // parameters) and clamp it to the data's own range so the fit
        // cannot overshoot at the ends.
        let camber_smooth: Vec<f64> = {
            let lo = win.camber_dist.iter().cloned().fold(f64::INFINITY, f64::min);
            let hi = win
                .camber_dist
                .iter()
                .cloned()
                .fold(f64::NEG_INFINITY, f64::max);
            let deg = 3.min(m.saturating_sub(1));
            let fit = polyfit(&rr, &win.camber_dist, deg);
            (0..m)
                .map(|i| polyval(&fit, rr[i]).clamp(lo, hi))
                .collect()
        };

        // Rebuild the winning elements on this thread from the pass's plain
        // geometry outcome (chord and twist per station).
        crate::dprintln!("Lifting-line blade stations");
        let mut elements: Vec<BladeElement<FoilFamily>> = Vec::with_capacity(m);
        for (i, &ri) in rr.iter().enumerate() {
            let phi0 = u_0.atan2(omega * ri).max(1.0e-3);
            let c = chord_law(&self.param, n_blades, ri, 0.0, s_cap);
            let foil = Rc::new(RefCell::new(station_foil(
                &self.param,
                self.mech_thickness_law.as_ref(),
                ri,
                c,
                camber_smooth[i],
            )));
            let mut be = BladeElement::new(
                ri,
                self.radial_resolution,
                foil,
                phi0 + 0.12,
                rpm,
                u_0,
                self.store.clone(),
            );
            be.fs.set_air(self.param.air());
            if self.plate_mode {
                be.set_plate_mode(true);
            }
            fit_station(&mut be.foil.borrow_mut(), &self.param, self.mech_thickness_law.as_ref(), ri, win.chords[i]);
            elements.push(be);
        }
        // The exported blade is a smooth realisation of the design: the
        // chord's geometric cap can kink where the optimizer's spline
        // meets it, so the exported chord re-fits the winning chord over
        // the span and the re-match below settles the operating point
        // on this smoothed blade (the analysis stations then use these
        // chords).
        let chord_shape: Vec<f64>;
        {
            // The exported chord is a solved smooth spline: least-squares
            // polynomial parameters over the span (degree 5), clamped to
            // the data's range so the fit cannot overshoot at the ends.
            // This rounds the geometric-cap knee that the design spline
            // otherwise kinks on, and smooths the unloaded hub station
            // (the optimizer pinches it).  Its scale is left free: the
            // operating-point solve below picks it so the smoothed blade
            // absorbs exactly the target torque.
            let raw: Vec<f64> = elements
                .iter()
                .map(|be| be.foil.borrow().chord())
                .collect();
            let lo = raw.iter().cloned().fold(f64::INFINITY, f64::min);
            let hi = raw.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
            let deg = 5.min(m.saturating_sub(1));
            let fit = polyfit(&rr, &raw, deg);
            chord_shape = (0..m).map(|i| polyval(&fit, rr[i]).clamp(lo, hi)).collect();
        }
        // The exported blade's own operating point: smoothing changed the
        // chords, so match `da` again for them, and export and report that
        // state.  It also gives the per-station flow diagnostics and the
        // station loads the mechanical law sizes on.
        let eval_at =
            |da: f64,
             elems: &mut Vec<BladeElement<FoilFamily>>|
             -> (lift_line::LiftLineResult, Vec<f64>) {
                let alphas = attack_angles(&win.alpha_base, &win.alpha_range, da, &unload);
                let stations: Vec<lift_line::Station> = (0..m)
                    .map(|i| lift_line::Station {
                        r: rr[i],
                        c: elems[i].foil.borrow().chord(),
                        alpha: alphas[i],
                    })
                    .collect();
                let fs_refs: Vec<&FoilSimulator<FoilFamily>> =
                    elems.iter().map(|be| &be.fs).collect();
                let res = lift_line::solve_annuli(&stations, omega, u_0, &fs_refs, &annuli);
                (res, alphas)
            };
        // The exported flow must also be *attached*: outside the inner hub
        // zone the inflow angle and the induced axial velocity cannot blow
        // up (see [`induction_excess`]) — the wake model's
        // small-perturbation assumption is gone past those bounds and the
        // solved state (huge phi, wild exported twists) is not a physical
        // loading.
        let physical =
            |r: &lift_line::LiftLineResult| -> bool { state_defect(r, &rr, u_0, omega) == 0.0 };
        let da_max = largest_offset(&win.alpha_base, &win.alpha_range);
        let target = q_target.max(1.0e-9);
        // Solve the exported spline's scale so the smoothed blade absorbs
        // exactly the target torque: the scale is the spline's one free
        // parameter and Q scales almost linearly with chord, so a short
        // multiplicative iteration on the measured Q (each step a full
        // da re-match) converges in a few rounds.  The reported
        // operating point is then the smoothed, scaled blade's own state.
        //
        // The chord caps hold for the exported blade too: the scale stops
        // where a station reaches its cap.  Smoothing alone can leave the
        // chord a few percent over it; scaling must not add to that.
        let scale_max = (0..m)
            .map(|i| {
                let cap = max_chord(&self.param, n_blades, rr[i], 0.0).max(CH_FLOOR);
                cap / chord_shape[i].max(CH_FLOOR)
            })
            .fold(2.0, f64::min)
            .max(1.0);
        let set_chords = |elems: &mut Vec<BladeElement<FoilFamily>>, scale: f64| {
            for (i, be) in elems.iter_mut().enumerate() {
                fit_station(&mut be.foil.borrow_mut(), &self.param, self.mech_thickness_law.as_ref(), rr[i], chord_shape[i] * scale);
            }
        };
        let rematch =
            |elems: &mut Vec<BladeElement<FoilFamily>>| -> (lift_line::LiftLineResult, Vec<f64>, f64, f64, bool) {
            let mut da = win.da;
            let (mut res, mut alphas) = eval_at(da, elems);
            let mut err = (res.torque - q_target).abs() / target;
            let mut exported = physical(&res);
            let sample =
                |sda: f64, elems: &mut Vec<BladeElement<FoilFamily>>| -> (lift_line::LiftLineResult, Vec<f64>, bool) {
                    let (r2, a2) = eval_at(sda, elems);
                    let ok = physical(&r2);
                    (r2, a2, ok)
                };
            if exported && err > 2.0e-3 {
                // Expand a bracket around the pass's da until the torque
                // straddles the target, then bisect.  Unusable samples are not
                // adopted but still bracket.
                let mut best = None;
                let (mut lo, mut hi) = (da, da);
                let (mut q_lo, mut q_hi) = (res.torque, res.torque);
                // A failed sample marks its end unusable (INF); the expansion
                // keeps walking that direction, since usable states may
                // reappear past the dead spot.
                for _ in 0..10 {
                    let bracketed = q_lo.is_finite()
                        && q_hi.is_finite()
                        && (q_lo - q_target) * (q_hi - q_target) <= 0.0
                        && lo < hi;
                    if bracketed {
                        break;
                    }
                    if ((q_hi.is_finite() && q_hi < q_target) || !q_hi.is_finite())
                        && hi < da_max
                    {
                        lo = hi;
                        q_lo = q_hi;
                        hi = (hi + 0.02).min(da_max);
                        let (r2, _a2, ok) = sample(hi, elems);
                        q_hi = if ok { r2.torque } else { f64::INFINITY };
                    } else if ((q_lo.is_finite() && q_lo > q_target) || !q_lo.is_finite())
                        && lo > DA_MIN
                    {
                        hi = lo;
                        q_hi = q_lo;
                        lo = (lo - 0.02).max(DA_MIN);
                        let (r2, _a2, ok) = sample(lo, elems);
                        q_lo = if ok { r2.torque } else { f64::NEG_INFINITY };
                    } else {
                        break;
                    }
                }
                // Bisect only a true bracket: both ends physical and the
                // target between their torques.
                if q_lo.is_finite()
                    && q_hi.is_finite()
                    && (q_lo - q_target) * (q_hi - q_target) <= 0.0
                {
                    best = bisect_torque(q_target, lo, hi, |sda| {
                        let (r2, _a2, ok) = sample(sda, elems);
                        (r2.torque, ok)
                    });
                }
                if let Some((e2, da2)) = best {
                    if e2 < err {
                        let (r3, a3, ok3) = sample(da2, elems);
                        if ok3 {
                            da = da2;
                            err = (r3.torque - q_target).abs() / target;
                            (res, alphas) = (r3, a3);
                            exported = true;
                        }
                    }
                }
            }
            (res, alphas, da, err, exported)
        };
        let (mut res, mut alphas, mut da, mut err, mut exported);
        {
            let mut scale = 1.0;
            // The smoothed chord shape is the exported blade's chord: apply
            // it before the first solve so the re-match below measures
            // (and reports) the blade that is actually exported — even when
            // the raw design already sits on the target torque.
            set_chords(&mut elements, scale);
            (res, alphas, da, err, exported) = rematch(&mut elements);
            for _ in 0..6 {
                if !exported || err <= 2.0e-3 {
                    break;
                }
                let next = (scale * q_target / res.torque.max(1.0e-9)).clamp(0.5, scale_max);
                if (next - scale).abs() / scale < 2.0e-3 {
                    break;
                }
                let prev_scale = scale;
                scale = next;
                set_chords(&mut elements, scale);
                let (r2, a2, d2, e2, x2) = rematch(&mut elements);
                if x2 && e2 < err {
                    (res, alphas, da, err, exported) = (r2, a2, d2, e2, true);
                } else {
                    // The scaled state was no better than the one the report
                    // keeps: restore its chords so the exported geometry and
                    // the reported operating point still describe one blade.
                    set_chords(&mut elements, prev_scale);
                    break;
                }
            }
        }
        // The exported blade: twist follows the solved inflow at the matched
        // `da`, so the geometry, the trace and the reported operating point
        // all describe the same state.  Smoothing the chord can leave a blade
        // near its limit without a usable state; export the state the
        // optimizer measured then, with its twists and operating point.
        let (q, t) = if !exported {
            let pass_alphas = attack_angles(&win.alpha_base, &win.alpha_range, win.da, &unload);
            for (i, be) in elements.iter_mut().enumerate() {
                be.set_twist(win.phis[i] + pass_alphas[i]);
            }
            da = win.da;
            let err_pass = (win.q - q_target).abs() / target;
            crate::deprintln!(
                "proply: the smoothed winning blade has no usable state; exporting the optimizer's (T={:.4} Q={:.4}, err {:.2}%)",
                win.t,
                win.q,
                100.0 * err_pass
            );
            crate::dprintln!(
                "Lifting-line blade stations (optimizer's state: T={:.4} Q={:.4}, err {:.2}%)",
                win.t,
                win.q,
                100.0 * err_pass
            );
            err = err_pass;
            // The optimizer's state carries no station loads, and the last re-solve
            // is not a physical one: size the blade on the design's thrust
            // spread evenly over the disk.
            if self.param.mech_thickness {
                for (be, load) in elements.iter_mut().zip(uniform_disk_loads(&rr, win.t)) {
                    be.thrust_n = Some(load);
                }
            }
            // The station rows below describe the last re-solve, not the
            // exported geometry's flow.
            (win.q, win.t)
        } else {
            for (i, be) in elements.iter_mut().enumerate() {
                be.set_twist(res.phi[i] + alphas[i]);
            }
            if self.param.mech_thickness {
                for (i, be) in elements.iter_mut().enumerate() {
                    be.thrust_n = Some(res.d_thrust[i]);
                }
            }
            crate::dprintln!(
                "Lifting-line blade stations (T={:.4} Q={:.4}, err {:.2}%)",
                res.thrust,
                res.torque,
                100.0 * err
            );
            (res.torque, res.thrust)
        };
        // Smooth the exported twist too: the per-station flow solve adds
        // station-to-station noise to the inflow angles (twist = phi +
        // alpha), so re-fit it with a penalized least-squares spline (see
        // [`smooth_twist_spline`]).
        let raw: Vec<f64> = elements.iter().map(|be| be.get_twist()).collect();
        let twist = smooth_twist_spline(&raw);
        // Smoothing moves the twist by up to a few degrees, so the state
        // solved above is not quite this blade's.  Analyse the blade as it
        // is exported (chord and twist fixed, attack angles solved), and
        // turn it by the small collective pitch that restores its torque.
        // The report, and the loads the mechanical law sizes on, are this
        // blade's own.
        let q_trim = if err <= TOL_LIFT_LINE { q_target } else { q };
        let mut analyse = |pitch: f64| -> Option<lift_line::LiftLineResult> {
            let stations: Vec<Station> = (0..m)
                .map(|i| Station {
                    r: rr[i],
                    c: elements[i].foil.borrow().chord(),
                    alpha: twist[i] + pitch,
                })
                .collect();
            let fs_refs: Vec<&FoilSimulator<FoilFamily>> =
                elements.iter().map(|be| &be.fs).collect();
            let r = lift_line::analyse_annuli(&stations, omega, u_0, &fs_refs, &annuli);
            crate::dprintln!(
                "exported blade, pitch {:+.3} deg: T={:.4} Q={:.4} (converged: {})",
                pitch.to_degrees(), r.thrust, r.torque, r.converged
            );
            physical(&r).then_some(r)
        };
        let trimmed = trim_pitch(q_trim, &mut analyse);
        self.unverified = trimmed.is_none();
        // At the undisturbed speed: the induced velocity can put a station near
        // a Reynolds bucket's edge in the next one.
        self.simulated_thrust_share = trimmed.as_ref().map(|(_, r)| {
            let total: f64 = r.d_thrust.iter().map(|dt| dt.abs()).sum();
            let own: f64 = (0..m)
                .map(|i| {
                    let v = (omega * rr[i]).hypot(u_0);
                    r.d_thrust[i].abs() * elements[i].fs.simulated_share(v)
                })
                .sum();
            own / total.max(1.0e-12)
        });
        if let Some(share) = self.simulated_thrust_share {
            crate::dprintln!(
                "{:.1}% of the thrust comes from simulated polars, the rest from filled ones or the flat plate",
                100.0 * share
            );
        }
        self.stalled_stations = trimmed.as_ref().map(|(_, r)| {
            let stalled: Vec<String> = (0..m)
                .filter(|&i| rr[i] >= STALL_FROM * r_tip)
                .filter_map(|i| {
                    let (_, top) = elements[i].fs.lift_range((omega * rr[i]).hypot(u_0))?;
                    let over = r.alpha[i] - top;
                    (over > STALL_MARGIN)
                        .then(|| format!("{:.2}R (+{:.2} deg)", rr[i] / r_tip, over.to_degrees()))
                })
                .collect();
            crate::dprintln!("stations past maximum lift: {} [{}]", stalled.len(), stalled.join(", "));
            stalled.len()
        });
        let (q, t) = match trimmed {
            Some((pitch, r)) => {
                for (i, be) in elements.iter_mut().enumerate() {
                    be.set_twist(twist[i] + pitch);
                    if self.param.mech_thickness {
                        be.thrust_n = Some(r.d_thrust[i]);
                    }
                }
                crate::dprintln!(
                    "Exported blade: T={:.4} Q={:.4} (before twist smoothing T={:.4} Q={:.4}), pitch trim {:+.3} deg",
                    r.thrust, r.torque, t, q, pitch.to_degrees()
                );
                alphas = r.alpha.clone();
                let point = (r.torque, r.thrust);
                res = r;
                point
            }
            None => {
                for (be, &tw) in elements.iter_mut().zip(&twist) {
                    be.set_twist(tw);
                }
                (q, t)
            }
        };
        err = (q - q_target).abs() / target;
        for (i, &ri) in rr.iter().enumerate() {
            crate::dprintln!(
                "r={} camber={} alpha_base={} alpha={} phi={} twist={} chord={} ",
                ri,
                camber_smooth[i],
                win.alpha_base[i].to_degrees(),
                alphas[i].to_degrees(),
                res.phi[i].to_degrees(),
                elements[i].get_twist().to_degrees(),
                elements[i].foil.borrow().chord()
            );
            crate::dprintln!(
                "st{:2}: gamma={:8.3} ui={:7.2} vi={:7.2} dT={:8.4} dQ={:8.5}",
                i,
                res.gamma[i],
                res.u_i[i],
                res.v_i[i],
                res.d_thrust[i],
                res.d_torque[i]
            );
        }
        self.blade_elements = elements;
        // Remember the winning design so the pipeline's second run (the
        // mechanical-thickness law) can warm-start its incumbent pass from it.
        win.da = da;
        win.q = q;
        win.t = t;
        self.prev_win = Some(win);
        (q, t, err)
    }
}

/// The note a design carries when its exported blade could not be analysed:
/// the reported operating point is the optimizer's, before the twist was
/// smoothed.
const UNVERIFIED_NOTE: &str = "the exported blade has no converged attached-flow solution at the design point, so the reported thrust and torque are the optimizer's estimate";

/// Find the offset between `lo` and `hi`, whose torques lie on either side of
/// `q_target`, at which the blade absorbs it.  `sample(da)` returns the torque
/// and whether the state is usable; an unusable one narrows the bracket but is
/// not adopted.  Returns the usable state closest to the target, as (relative
/// torque error, offset).
fn bisect_torque(
    q_target: f64,
    mut lo: f64,
    mut hi: f64,
    mut sample: impl FnMut(f64) -> (f64, bool),
) -> Option<(f64, f64)> {
    let mut best: Option<(f64, f64)> = None;
    for _ in 0..12 {
        let mid = 0.5 * (lo + hi);
        let (q, usable) = sample(mid);
        let err = (q - q_target).abs() / q_target.max(1.0e-9);
        if usable && best.is_none_or(|(least, _)| err < least) {
            best = Some((err, mid));
        }
        if q <= q_target {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    best
}

/// Largest collective pitch change [`trim_pitch`] makes (rad).
const TRIM_MAX: f64 = 0.10;

/// Find the collective pitch (rad, added to the whole blade) at which the
/// blade absorbs `q_target`.  `analyse(pitch)` returns the blade's flow
/// state, or `None` when it has no usable one.  Returns the closest state
/// found, or `None` when the untrimmed blade itself has no usable state.
fn trim_pitch(
    q_target: f64,
    analyse: &mut dyn FnMut(f64) -> Option<lift_line::LiftLineResult>,
) -> Option<(f64, lift_line::LiftLineResult)> {
    /// Relative torque error to stop at.
    const TOL: f64 = 1.0e-3;
    /// Largest single pitch step (rad): small enough to follow the torque curve.
    const STEP: f64 = 0.02;
    let error = |r: &lift_line::LiftLineResult| (r.torque - q_target) / q_target.abs().max(1.0e-9);
    let mut best = (0.0, analyse(0.0)?);
    // Relative torque change per radian: a typical value until measured.
    let mut slope = 10.0;
    let mut limit = STEP;
    for _ in 0..12 {
        let e = error(&best.1);
        if e.abs() <= TOL {
            break;
        }
        let next = (best.0 + (-e / slope).clamp(-limit, limit)).clamp(-TRIM_MAX, TRIM_MAX);
        if (next - best.0).abs() < 1.0e-6 {
            break;
        }
        match analyse(next) {
            Some(r) => {
                let s = (error(&r) - e) / (next - best.0);
                // Near stall the torque can fall with pitch: follow the
                // measured sign.
                if s.is_finite() && s.abs() > 0.5 {
                    slope = s;
                }
                if error(&r).abs() < e.abs() {
                    best = (next, r);
                } else {
                    limit *= 0.5;
                }
            }
            None => limit *= 0.5,
        }
    }
    Some(best)
}

/// The note a design carries when it could not absorb the demanded torque:
/// the closest design reached, with its torque as a percentage *of the
/// target* (100% would be an exact match).
fn unmatched_warning(rpm: f64, q_target: f64, q: f64, t: f64) -> String {
    format!(
        "design torque {:.4} Nm at {:.0} rpm not achievable: the closest design absorbs {:.4} Nm ({:.1}% of the target) at {:.2} N thrust",
        q_target,
        rpm,
        q,
        100.0 * q / q_target,
        t
    )
}

/// The ratio of the largest to the second largest circulation, over the
/// largest a smooth loading may have ([`CIRC_SPIKE_RATIO`]): above 1 a station
/// carries a spurious spike.  A converged discrete solve can sit on a root
/// where one station holds several times its neighbours' circulation (seen up
/// to ~9x on low-aspect-ratio blades at 30+ stations), far above any smooth
/// loading (those peak at ~1.5x).  Such states distort the induced inflow and
/// the exported twist, so they are rejected wherever the brake branches are.
fn circulation_spike(gamma: &[f64]) -> f64 {
    let mut s: Vec<f64> = gamma.iter().copied().filter(|g| g.is_finite()).collect();
    if s.len() < 3 {
        return 0.0;
    }
    s.sort_by(f64::total_cmp);
    s[s.len() - 1] / (CIRC_SPIKE_RATIO * s[s.len() - 2].max(1.0e-9) + 1.0e-6)
}

/// [`circulation_spike`]'s largest/second-largest ratio bound.
const CIRC_SPIKE_RATIO: f64 = 4.0;

/// The thrust `t` split over equally spaced stations as uniform disk loading
/// (each annulus in proportion to its radius).
fn uniform_disk_loads(rr: &[f64], t: f64) -> Vec<f64> {
    let sum: f64 = rr.iter().sum();
    rr.iter().map(|r| t * r / sum).collect()
}

/// Attached-flow check on the solved induced axial velocity (m/s): the
/// largest `|u_i|` outside the hub zone, over the most it may be of the local
/// speed ([`lift_line::UI_RATIO_MAX`]).  Above 1 the flow is not attached.
fn induction_excess(u_i: &[f64], rr: &[f64], u_0: f64, omega: f64) -> f64 {
    let hub_zone = lift_line::hub_zone_radius(rr[0], rr[rr.len() - 1]);
    u_i.iter()
        .zip(rr)
        .filter(|(_, &r)| r >= hub_zone)
        .map(|(ui, r)| ui.abs() / (lift_line::UI_RATIO_MAX * (u_0 + omega * r) + 1.0e-6))
        .fold(0.0, f64::max)
}

/// Negative circulation allowed at a station, as a share of the peak.  A root
/// station may lift slightly the wrong way on a good blade, and its loss is in
/// the thrust and torque; really braking blades are past 10%.
const BRAKING_TOL: f64 = 0.02;

/// How far a solved state is from being usable: 0 for a usable one, else a
/// sum over the reasons it is rejected, each between 0 and 1 plus how badly
/// it fails.  A usable state closed, absorbs torque, has no braking station,
/// no circulation spike and attached flow.  Only a braking station can fail to
/// balance its annulus momentum once closed, so all but the slightest of those
/// ([`BRAKING_TOL`]) are rejected too.
fn state_defect(r: &lift_line::LiftLineResult, rr: &[f64], u_0: f64, omega: f64) -> f64 {
    if !r.torque.is_finite() || !r.gamma.iter().all(|g| g.is_finite()) {
        return 10.0;
    }
    let grade = |x: f64| if x.is_nan() { 1.0 } else { x.max(0.0) / (1.0 + x.max(0.0)) };
    let mut defect = 0.0;
    if !r.closed {
        defect += 1.0 + grade(r.residual);
    }
    if r.torque <= 0.0 {
        defect += 1.0;
    }
    let lowest = r.gamma.iter().copied().fold(0.0, f64::min);
    let peak = r.gamma.iter().fold(0.0f64, |a, g| a.max(g.abs()));
    if -lowest > BRAKING_TOL * peak {
        defect += grade(-lowest / peak);
    }
    for excess in [circulation_spike(&r.gamma), induction_excess(&r.u_i, rr, u_0, omega)] {
        if excess.is_nan() || excess > 1.0 {
            defect += grade(excess - 1.0);
        }
    }
    defect
}

/// A usable state of a candidate blade.
struct Matched {
    /// Attack offset (rad) over the best-L/D angles.
    da: f64,
    /// Relative torque error.
    err: f64,
    t: f64,
    q: f64,
    phis: Vec<f64>,
}

/// What looking for a blade's target torque led to.
enum TorqueMatch {
    /// The blade absorbs the target torque.
    Met(Matched),
    /// It cannot; this is its usable state closest to the target.
    OutOfReach(Matched),
    /// It has no usable state; the smallest [`state_defect`] found.
    Unusable(f64),
}

impl TorqueMatch {
    /// The value the search minimises, finite and ordered in every case.
    fn score(&self, q_target: f64, ideal: &IdealDisk) -> f64 {
        match self {
            TorqueMatch::Met(b) | TorqueMatch::OutOfReach(b) => {
                design_score(b.t, b.q, q_target, ideal)
            }
            TorqueMatch::Unusable(defect) => SCORE_UNUSABLE + defect.min(1.0e3),
        }
    }
}

/// Piecewise-linear interpolation (scipy `interp1d(x, y, "linear")`).
fn lin_interp(x: &[f64], y: &[f64], t: f64) -> f64 {
    if t <= x[0] {
        return y[0];
    }
    let n = x.len();
    if t >= x[n - 1] {
        return y[n - 1];
    }
    let mut i = 0;
    while x[i + 1] < t {
        i += 1;
    }
    let f = (t - x[i]) / (x[i + 1] - x[i]);
    y[i] + f * (y[i + 1] - y[i])
}

/// Least-squares smoothing (degree-4 polynomial) of a per-station angle
/// distribution: absorbs quantisation and polar-bucket steps while still
/// tracking the data (the BEM path applies the same idea to the twist).
fn smooth_alpha_curve(rr: &[f64], alpha: &[f64]) -> Vec<f64> {
    let deg = 4.min(rr.len().saturating_sub(1));
    let poly = polyfit(rr, alpha, deg);
    rr.iter().map(|&r| polyval(&poly, r)).collect()
}

/// Solved smooth spline for the exported twist: the per-station flow solve
/// adds station-to-station noise to the inflow angles (twist = phi +
/// alpha), so re-fit the per-station values with a penalized
/// least-squares spline — Whittaker smoothing — and export the solved
/// values themselves.  A low-degree global polynomial cannot track steep
/// local gradients without overshooting at the ends (flywoo's hover
/// inflow rises ~30 deg across three stations mid-blade: a degree-6 fit
/// undershot the peak by 11 deg and overshot the tip by 8 deg), so the
/// roughness penalty is on the second *differences* (locally adaptive),
/// not on a polynomial's curvature.  No clamping: it would put a corner
/// exactly where the curve turns.
fn smooth_twist_spline(twist: &[f64]) -> Vec<f64> {
    let n = twist.len();
    if n <= 4 {
        return twist.to_vec();
    }
    // Minimise Σ(x_i - y_i)² + λ Σ((x_{i+1}-x_i) - (x_i - x_{i-1}))², i.e.
    // solve (I + λ DᵀD) x = y with D the (n-2) x n second-difference
    // matrix.  The station spacing is uniform (hub → tip), so the
    // penalty needs no radius weights.
    let lam = TWIST_SMOOTH_LAM;
    let mut a = vec![0.0; n * n];
    for i in 0..n {
        a[i * n + i] = 1.0;
    }
    let row = [1.0, -2.0, 1.0];
    for i in 0..n - 2 {
        for (ii, s) in row.iter().enumerate() {
            for (jj, t) in row.iter().enumerate() {
                a[(i + ii) * n + (i + jj)] += lam * s * t;
            }
        }
    }
    // Cholesky decomposition (A is symmetric positive definite).
    let mut l = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..=i {
            let mut sum = a[i * n + j];
            for k in 0..j {
                sum -= l[i * n + k] * l[j * n + k];
            }
            if i == j {
                l[i * n + j] = sum.sqrt();
            } else {
                l[i * n + j] = sum / l[j * n + j];
            }
        }
    }
    // Forward and back substitution.
    let mut z = vec![0.0; n];
    for i in 0..n {
        let mut sum = twist[i];
        for k in 0..i {
            sum -= l[i * n + k] * z[k];
        }
        z[i] = sum / l[i * n + i];
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut sum = z[i];
        for k in (i + 1)..n {
            sum -= l[k * n + i] * x[k];
        }
        x[i] = sum / l[i * n + i];
    }
    x
}

/// Whittaker second-difference penalty strength for the exported twist:
/// strong enough to round the solve's station-to-station noise (raw
/// profiles zigzag up to 5-12 deg), weak enough that real gradients that
/// span a few stations (flywoo's mid-blade inflow rise) stay within a few
/// degrees of the solved values.
const TWIST_SMOOTH_LAM: f64 = 2.0;

/// The sections one step away from (`camber`, `floor`): thicker or thinner, more
/// or less camber, and thicker with more camber.  Thicknesses stay between
/// `thinnest`, the design's own minimum, and [`SECTION_THICKEST`]; without
/// `free_camber` the camber stays.
fn section_neighbours(camber: &[f64], floor: f64, thinnest: f64, free_camber: bool) -> Vec<(Vec<f64>, f64)> {
    let (dt, dm) = SECTION_STEP;
    // On the polars' grid, so that equal sections are recognised as such.
    let bend = |d: f64| -> Vec<f64> {
        let moved = |m: &f64| (100.0 * (m + d).clamp(0.0, SECTION_CAMBER_MAX)).round() / 100.0;
        camber.iter().map(moved).collect()
    };
    let thick = |d: f64| (floor + d).clamp(thinnest, SECTION_THICKEST.max(thinnest));
    let mut out = vec![(camber.to_vec(), thick(dt)), (camber.to_vec(), thick(-dt))];
    if free_camber {
        out.extend([(bend(dm), floor), (bend(-dm), floor), (bend(dm), thick(dt))]);
    }
    out
}

/// A section choice on the polars' 0.01 grid, to recognise one tried before.
fn section_key(camber: &[f64], floor: f64) -> Vec<i64> {
    camber.iter().chain([&floor]).map(|v| (100.0 * v).round() as i64).collect()
}

/// Compose a per-station camber distribution from `lds[c][i]`, the section
/// L/D of candidate camber `c` at station `i`: each station takes its best
/// candidate's camber, the resulting step distribution is smoothed with a
/// low-order polynomial fit (like the attack angles), clamped to the
/// candidate range, and quantised to the 0.01 polar-hash grid — the built
/// foil then hashes to exactly the polars it was selected on.  Returns the
/// camber per station and each station's winning candidate index (for its
/// attack-angle seed).
fn compose_camber(rr: &[f64], lds: &[Vec<f64>], candidates: &[f64]) -> (Vec<f64>, Vec<usize>) {
    let n = rr.len();
    let mut winners = vec![0usize; n];
    let mut raw = vec![candidates[0]; n];
    for i in 0..n {
        let mut best = f64::NEG_INFINITY;
        for (c, l) in lds.iter().enumerate() {
            if l[i] > best {
                best = l[i];
                winners[i] = c;
                raw[i] = candidates[c];
            }
        }
    }
    let deg = 3.min(n.saturating_sub(1));
    let poly = polyfit(rr, &raw, deg);
    let hi = candidates.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let m_dist = rr
        .iter()
        .map(|&r| {
            let v = polyval(&poly, r).clamp(0.0, hi);
            (100.0 * v).round() / 100.0
        })
        .collect();
    (m_dist, winners)
}

/// What the polars say of one candidate's sections, per station.
struct SectionRow {
    /// Angle (rad) of the best lift/drag, and that lift/drag.
    alpha: Vec<f64>,
    ld: Vec<f64>,
    /// Angles of zero and of maximum lift ([`FoilSimulator::lift_range`]).
    lift: Vec<Option<(f64, f64)>>,
}

/// One section candidate (camber and minimum thickness) to run a design pass on.
struct PassSeed {
    label: String,
    /// Camber per station.
    camber: Vec<f64>,
    /// Smoothed best-L/D attack angle per station, floored at zero lift.
    alpha_base: Vec<f64>,
    /// Smallest and largest attack angle per station (see [`attack_range`]).
    alpha_range: Vec<(f64, f64)>,
    /// Minimum thickness/chord under the mechanical law.
    floor: f64,
    /// Warm-start controls for the first Nelder-Mead run: for the previous
    /// operating point's incumbent design (see [`Prop::prev_win`]) and for
    /// the section search.
    start: Option<Vec<f64>>,
    /// Search from `start` only: the chord moves little with the section.
    polish: bool,
}

impl PassSeed {
    /// The raw best-L/D angles are jagged station-to-station: quantised to
    /// whole degrees by the scan, and stepped wherever the Reynolds number
    /// crosses a polar bucket or the low-Re flat-plate cutoff.  Re and Mach
    /// vary smoothly with r, so the underlying optimum does too: use a
    /// least-squares fit (as the BEM path does for the twist) everywhere
    /// downstream.  The smoothed angles are floored at zero: a *negative*
    /// best-L/D (or a polynomial edge overshoot below it) would prescribe a
    /// negative-lift section — a tip brake — and polars can produce spurious
    /// negative-alpha optima on thin low-Re outboard sections.  A real
    /// section's best L/D sits at positive lift; the floor keeps the design
    /// out of the negative-lift flow branch entirely.
    fn new(label: String, rr: &[f64], camber: Vec<f64>, floor: f64, row: &SectionRow) -> Self {
        let alpha_base: Vec<f64> =
            smooth_alpha_curve(rr, &row.alpha).iter().map(|&a| a.max(0.0)).collect();
        let alpha_range = attack_range(rr, &alpha_base, &row.lift);
        Self { label, camber, alpha_base, alpha_range, floor, start: None, polish: false }
    }
}

/// One camber candidate's converged design pass: its [`design_score`], the
/// measured operating point and the per-station geometry.  Plain data so the
/// passes can run on worker threads; the caller rebuilds the winning blade
/// elements from it.
#[derive(Clone)]
struct PassOutcome {
    f: f64,
    /// Whether the design meets the torque target.
    met: bool,
    q: f64,
    t: f64,
    label: String,
    da: f64,
    alpha_base: Vec<f64>,
    alpha_range: Vec<(f64, f64)>,
    phis: Vec<f64>,
    chords: Vec<f64>,
    camber_dist: Vec<f64>,
    /// See [`PassSeed::floor`].
    floor: f64,
    /// The winning chord-spline controls (`x ∈ [0, 1]`, the Nelder-Mead
    /// design variables) — kept so the next torque match can warm-start
    /// from this design instead of the full chord.
    design_x: Vec<f64>,
}

#[cfg(test)]
mod tests {
    use super::*;

    fn test_prop() -> Prop {
        let param = DesignParameters::default();
        let store = Arc::new(Mutex::new(PolarStore::load("/nonexistent/cache.json")));
        Prop::new(param, 0.002, store)
    }

    #[test]
    fn unmatched_warning_reports_torque_as_a_share_of_the_target() {
        // Regression: the relative *error* used to be printed as "% of the
        // target" (490.7 of 244.3 Nm read 100.8% instead of 200.8%).
        let over = unmatched_warning(5473.0, 244.3254, 490.7030, 2957.04);
        assert!(over.contains("(200.8% of the target)"), "{over}");
        let under = unmatched_warning(2975.0, 14.0481, 5.8831, 40.0);
        assert!(under.contains("(41.9% of the target)"), "{under}");
    }

    #[test]
    fn ideal_disk_takes_the_whole_shaft_power() {
        let (power, radius) = (4376.0, 0.35);
        let two_rho_a = 2.0 * lift_line::RHO * std::f64::consts::PI * radius * radius;
        for u_0 in [0.0, 5.0, 25.0, 60.0] {
            let disk = IdealDisk::new(power, u_0, radius, lift_line::RHO);
            let v = -0.5 * u_0 + (0.25 * u_0 * u_0 + disk.thrust / two_rho_a).sqrt();
            assert!((disk.thrust * (u_0 + v) / power - 1.0).abs() < 1.0e-9);
            // The exponent is the slope of ln(thrust) against ln(power).
            let up = IdealDisk::new(power * 1.001, u_0, radius, lift_line::RHO);
            let slope = (up.thrust / disk.thrust).ln() / 1.001_f64.ln();
            assert!((slope - disk.exponent).abs() < 1.0e-3, "{slope} vs {}", disk.exponent);
        }
        assert!((IdealDisk::new(power, 0.0, radius, lift_line::RHO).exponent - 2.0 / 3.0).abs() < 1.0e-9);
    }

    #[test]
    fn design_score_ranks_blades_by_thrust_at_the_torque() {
        // turnigy_CA_120's operating point.
        let q_target = 14.048;
        let ideal = IdealDisk::new(q_target * 311.5, 25.0, 0.35, lift_line::RHO);
        let score = |t: f64, q: f64| design_score(t, q, q_target, &ideal);
        // At the target torque more thrust wins, whatever is left of the
        // torque error within the tolerance.
        assert!(score(80.0, q_target) < score(79.0, q_target));
        assert!(score(80.0, q_target * 0.9985) < score(79.5, q_target * 1.0015));
        // Regression: of these two blades short of the torque, the one with
        // more thrust from less torque lost, ranked by its torque error.
        assert!(score(99.76, 12.38) < score(81.20, 13.18));
        // Regression: a nearly stalled blade that met the torque beat this
        // one, with half as much thrust again from less torque.
        let rank = |t: f64, q: f64, met| (keeps_to_torque(met, q, q_target), score(t, q));
        assert!(ranks_before(rank(114.72, 13.128, false), rank(74.70, q_target, true)));
        // At similar thrust the blade that meets the torque wins.
        assert!(ranks_before(rank(115.0, q_target, true), rank(114.72, 13.128, false)));
        // A blade within the torque ranks before one that overloads the motor.
        assert!(ranks_before((true, -0.2), (false, -0.6)));
        assert!(!ranks_before((false, -0.6), (true, -0.2)));
        assert!(ranks_before((false, -0.6), (false, -0.2)));
        // Missing the target never pays, even at the best possible rate: an
        // ideal rotor's thrust follows its power.
        let mut last = score(ideal.thrust, q_target);
        for miss in [0.01, 0.05, 0.2, 0.5, 2.0] {
            let over = IdealDisk::new(q_target * (1.0 + miss) * 311.5, 25.0, 0.35, lift_line::RHO).thrust;
            let s = score(over, q_target * (1.0 + miss));
            assert!(s > last, "{miss}: {s} vs {last}");
            last = s;
        }
    }

    #[test]
    fn unusable_blades_score_finite_and_ordered() {
        let rr: Vec<f64> = (0..10).map(|i| 0.01 + 0.01 * i as f64).collect();
        let (u_0, omega, q_target) = (5.0, 1000.0, 0.05);
        let ideal = IdealDisk::new(q_target * omega, u_0, 0.1, lift_line::RHO);
        let good = lift_line::LiftLineResult {
            gamma: vec![0.1; 10],
            u_i: vec![3.0; 10],
            torque: 0.04,
            thrust: 1.0,
            converged: true,
            closed: true,
            ..Default::default()
        };
        // Regression: a root station at -0.3% of the peak circulation made
        // every 4%-camber blade of dys_2814_910kv unusable.
        let peak = good.gamma.iter().copied().fold(0.0, f64::max);
        let root = |share: f64| {
            let mut r = good.clone();
            r.gamma[0] = -share * peak;
            state_defect(&r, &rr, u_0, omega)
        };
        assert_eq!(root(0.003), 0.0);
        assert!(root(0.1) > 0.0);
        assert_eq!(state_defect(&good, &rr, u_0, omega), 0.0);
        let bad = |change: &dyn Fn(&mut lift_line::LiftLineResult)| {
            let mut r = good.clone();
            change(&mut r);
            state_defect(&r, &rr, u_0, omega)
        };
        // Every kind of rejection is graded: worse states score higher.
        let pairs = [
            (bad(&|r| r.gamma[5] = -0.01), bad(&|r| r.gamma[5] = -0.05)),
            (bad(&|r| r.gamma[5] = 0.5), bad(&|r| r.gamma[5] = 2.0)),
            (bad(&|r| r.u_i[9] = 150.0), bad(&|r| r.u_i[9] = 900.0)),
            (
                bad(&|r| (r.closed, r.residual) = (false, 0.01)),
                bad(&|r| (r.closed, r.residual) = (false, 0.8)),
            ),
        ];
        for (k, (mild, severe)) in pairs.iter().enumerate() {
            assert!(*mild > 0.0 && mild < severe, "pair {k}: {mild} {severe}");
        }
        assert!(bad(&|r| r.gamma[3] = f64::NAN).is_finite());
        // They rank behind every usable blade, however far off its torque.
        let far = design_score(0.01, 1.0e6, q_target, &ideal);
        let scores: Vec<f64> = [0.1, 0.5, 3.0]
            .iter()
            .map(|&d| TorqueMatch::Unusable(d).score(q_target, &ideal))
            .collect();
        assert!(far < scores[0] && scores[0] < scores[1] && scores[1] < scores[2]);
        assert!(TorqueMatch::Unusable(f64::INFINITY).score(q_target, &ideal).is_finite());
    }

    #[test]
    fn attack_angles_stop_at_zero_and_at_maximum_lift() {
        let rr: Vec<f64> = (0..6).map(|i| 0.02 * (i + 1) as f64).collect();
        let base = vec![0.05; 6];
        let range = attack_range(&rr, &base, &[Some((-0.03, 0.14)); 6]);
        let da_max = largest_offset(&base, &range);
        assert!((da_max - 0.09).abs() < 1.0e-9);
        for a in attack_angles(&base, &range, da_max + 0.2, &[1.0; 6]) {
            assert!((a - 0.14).abs() < 1.0e-9);
        }
        // Shedding load never turns a station into a brake.
        for a in attack_angles(&base, &range, DA_MIN, &[1.0; 6]) {
            assert!((a + 0.03).abs() < 1.0e-9);
        }
        // Without a simulated polar the margin over best L/D applies.
        let range = attack_range(&rr, &base, &[None; 6]);
        assert!((largest_offset(&base, &range) - DA_MAX_UNSIMULATED).abs() < 1.0e-9);
        assert!(attack_angles(&base, &range, DA_MIN, &[1.0; 6]).iter().all(|a| a.abs() < 1.0e-9));
    }

    #[test]
    fn max_chord_decreases_with_radius() {
        let p = test_prop();
        let c_root = p.get_max_chord(0.01, 0.0);
        let c_tip = p.get_max_chord(0.05, 0.0);
        assert!(c_root > c_tip, "{} vs {}", c_root, c_tip);
    }

    #[test]
    fn thickness_law_bounds() {
        let p = test_prop();
        let t_root = p.get_foil_thickness(p.param.hub_radius);
        let t_tip = p.get_foil_thickness(p.param.radius);
        // thickness_root = hub_depth, thickness_end = 0.1*hub_depth
        assert!((t_root - p.param.hub_depth).abs() < 1e-6, "root {}", t_root);
        assert!(
            (t_tip - 0.1 * p.param.hub_depth).abs() < 1e-6,
            "tip {}",
            t_tip
        );
    }

    #[test]
    fn uniform_disk_loads_carry_the_whole_thrust() {
        // Regression: a design exported in its warm state had no station
        // loads, so it was never mechanically sized.
        let loads = uniform_disk_loads(&[0.01, 0.02, 0.03], 6.0);
        for (got, want) in loads.iter().zip([1.0, 2.0, 3.0]) {
            assert!((got - want).abs() < 1.0e-12, "{loads:?}");
        }
    }

    #[test]
    fn mechanical_thickness_law_is_sized_from_the_loads() {
        // A synthetic converged blade (fixed induction, as a BEM design
        // leaves behind): the sizing installs a radius -> t/c law, and the
        // hub depth does not influence it — the load, chord and stiffness
        // decide, not the hub geometry (the TODO's requirement).
        let make = |hub_depth: f64| -> Prop {
            let param = DesignParameters {
                hub_depth,
                ..Default::default()
            };
            let store = Arc::new(Mutex::new(PolarStore::load("/nonexistent/cache.json")));
            let mut p = Prop::new(param, 0.002, store);
            p.n_blades = 2;
            p.set_plate_mode(true);
            for r in [0.006, 0.02, 0.04, 0.06, 0.0625] {
                let foil = Rc::new(RefCell::new(FoilFamily::Naca4(crate::foil::Naca4::new(
                    0.012, 0.12, 0.06, 0.4,
                ))));
                let mut be = BladeElement::new(r, 0.002, foil, 0.4, 10000.0, 1.0, p.store.clone());
                // A believable induction profile: dv falling toward the tip.
                be.set_bem(6.0 * (1.0 - r / 0.0625) + 1.0, 0.05);
                p.blade_elements.push(be);
            }
            p
        };
        let mut p1 = make(0.006);
        assert!(p1.size_mechanical_thickness());
        assert!(p1.mech_thickness_law.is_some());
        let tip_def = p1.mech_tip_deflection.unwrap();
        // The sizing closes on the allowed deflection (5% of R by default),
        // so the predicted deflection is at most the limit.
        assert!(tip_def <= 0.05 * p1.param.radius * (1.0 + 1.0e-9), "tip {tip_def}");

        // The mechanical law is installed for the design loop: a station
        // rebuilt with it is thicker, relative to its chord, the narrower
        // its chord.
        let law = p1.mech_thickness_law.as_ref().unwrap();
        let at = |law: &StiffnessLaw, r: f64, c: f64| station_foil(&p1.param, Some(law), r, c, 0.02).thickness();
        for r in [0.006, 0.02, 0.04] {
            let (wide, narrow) = (at(law, r, 0.012), at(law, r, 0.006));
            assert!((0.06 - 1.0e-12..=1.0).contains(&wide), "t/c {wide} outside law range");
            assert!(narrow > wide || narrow == 0.06, "t/c {narrow} at half the chord of {wide}");
        }

        // hub_depth is not involved: a different hub depth sizes the same
        // (radius, chord, load) blade identically.
        let mut p2 = make(0.012);
        assert!(p2.size_mechanical_thickness());
        let law2 = p2.mech_thickness_law.unwrap();
        for r in [0.006, 0.02, 0.04, 0.06, 0.0625] {
            assert!(
                (at(law, r, 0.012) - at(&law2, r, 0.012)).abs() < 1.0e-12,
                "hub_depth leaked: {} vs {} at {}",
                at(law, r, 0.012),
                at(&law2, r, 0.012),
                r
            );
        }
    }

    #[test]
    fn failed_mechanical_redesign_restores_the_first_design() {
        // Regression: the first design's numbers were reported with the
        // failed re-design's blade and a "mechanical" label.
        let mut p = test_prop();
        p.param.hub_depth = 0.003;
        p.radial_steps = 10;
        p.set_plate_mode(true);
        let first = p.design_for_torque(12000.0, 0.01, None);
        let shape = |p: &Prop| -> Vec<(f64, f64, f64)> {
            p.blade_elements
                .iter()
                .map(|be| (be.get_twist(), be.foil.borrow().chord(), be.foil.borrow().thickness()))
                .collect()
        };
        let before = shape(&p);
        let (q, t) = (first.torque, first.thrust);
        let res = p.redesign_mechanical(first, |p| {
            assert!(p.mech_thickness_law.is_some(), "the re-design runs on the sized law");
            p.full_optimize(12000.0, 0.1); // leaves another blade behind
            DesignResult {
                torque: 0.0,
                thrust: 0.0,
                warning: Some("failed".to_string()),
                converged_stations: 0,
                total_stations: 10,
            }
        });
        assert_eq!((res.torque, res.thrust), (q, t));
        assert!(res.warning.unwrap().contains("geometric thickness law"));
        assert_eq!(shape(&p), before);
        assert!(p.mech_thickness_law.is_none());
        assert!(p.mech_tip_deflection.is_none());
    }

    #[test]
    fn mechanical_designs_meet_the_deflection_limit() {
        // Regression: the reported deflection was the one the law was sized
        // to, on chords the re-design no longer had.
        let mut p = test_prop();
        p.param.lifting_line = true;
        p.param.mech_thickness = true;
        p.param.hub_depth = 0.003;
        p.radial_steps = 10;
        p.set_plate_mode(true);
        let first = p.design_for_torque(12000.0, 0.02, None);
        let res = p.redesign_mechanical(first, |p| p.design_for_torque(12000.0, 0.02, None));
        let w = p.tip_deflection().unwrap();
        assert_eq!(p.mech_tip_deflection, Some(w));
        assert!(w <= p.param.deflection_fraction * p.param.radius, "{w} {:?}", res.warning);
        assert!(p.blade_elements.iter().all(|be| be.foil.borrow().thickness() <= 1.0));
    }

    #[test]
    fn a_failed_design_leaves_nothing_of_the_one_before() {
        // Regression: the blade and the diagnostics of an earlier design
        // stayed in place beside a reported 0 N and 0 Nm.
        let mut p = test_prop();
        p.param.lifting_line = true;
        p.param.hub_depth = 0.003;
        p.radial_steps = 10;
        p.set_plate_mode(true);
        let good = p.design_for_torque(12000.0, 0.02, None);
        assert!(good.torque > 0.0 && !p.blade_elements.is_empty());
        let twists = |p: &Prop| -> Vec<f64> { p.blade_elements.iter().map(|be| be.get_twist()).collect() };
        let (twist, stalled, share) = (twists(&p), p.stalled_stations, p.simulated_thrust_share);
        assert!(stalled.is_some() && share.is_some());

        // No blade has a usable state at a speed that is not a number.
        let fail = |p: &mut Prop| p.design_for_torque(f64::NAN, 0.02, None);

        // A failed mechanical re-design puts all of the first one back.
        let res = p.redesign_mechanical(good, |p| {
            let res = fail(p);
            assert_eq!((res.torque, res.thrust), (0.0, 0.0));
            assert!(p.blade_elements.is_empty() && p.prev_win.is_none());
            res
        });
        assert!(res.torque > 0.0 && p.prev_win.is_some());
        assert_eq!(twists(&p), twist);
        assert_eq!((p.stalled_stations, p.simulated_thrust_share), (stalled, share));

        let res = fail(&mut p);
        assert!(res.warning.is_some() && res.total_stations == 0);
        assert!(p.blade_elements.is_empty() && p.prev_win.is_none());
        assert_eq!((p.stalled_stations, p.simulated_thrust_share, p.unverified), (None, None, false));
        // There is no blade to settle the motor on.
        let motor = p.param.electric_motor().unwrap();
        assert!(p.settling_rpm(&motor, p.param.motor_volts).is_none());
    }

    #[test]
    fn bisection_gets_past_unusable_states() {
        // Regression: an unusable midpoint moved neither end, so the same one
        // was solved twelve times and nothing was found.
        let torque = |da: f64| 1.0 + 4.0 * (da - 0.013);
        let (err, da) = bisect_torque(1.0, 0.0, 0.08, |da| {
            (torque(da), !(0.03..0.05).contains(&da))
        })
        .unwrap();
        assert!(err < 2.0e-4 && (da - 0.013).abs() < 1.0e-4, "{err} at {da}");
        // With the target inside the band, the closest usable state counts.
        let (_, da) = bisect_torque(1.0, 0.0, 0.08, |da| (torque(da), da < 0.011)).unwrap();
        assert!((0.005..0.011).contains(&da), "{da}");
        assert!(bisect_torque(1.0, 0.0, 0.08, |da| (torque(da), false)).is_none());
    }

    #[test]
    fn trim_finds_the_pitch_that_absorbs_the_torque() {
        let state = |q: f64| lift_line::LiftLineResult { torque: q, ..Default::default() };
        // A curved response with its root at 0.05 rad, more than one step away.
        let mut f = |p: f64| Some(state(1.0 + 8.0 * (p - 0.05) + 20.0 * (p - 0.05).powi(2)));
        let (pitch, r) = trim_pitch(1.0, &mut f).unwrap();
        assert!((r.torque - 1.0).abs() <= 1.0e-3, "Q {}", r.torque);
        assert!((pitch - 0.05).abs() < 1.0e-3, "pitch {pitch}");
        // A blade past its torque peak needs less pitch for more torque.
        let mut stalled = |p: f64| Some(state(1.0 - 6.0 * (p + 0.01)));
        let (pitch, _) = trim_pitch(1.0, &mut stalled).unwrap();
        assert!((pitch + 0.01).abs() < 1.0e-3, "pitch {pitch}");
        // States past 0.03 rad are unusable: the closest usable one is kept.
        let mut g = |p: f64| (p <= 0.03).then(|| state(1.0 + 8.0 * (p - 0.05)));
        let (pitch, _) = trim_pitch(1.0, &mut g).unwrap();
        assert!((0.02..=0.03).contains(&pitch), "pitch {pitch}");
        // No usable state at all.
        assert!(trim_pitch(1.0, &mut |_| None).is_none());
    }

    #[test]
    fn mechanical_thickness_nothing_to_size_keeps_geometric_law() {
        let mut p = test_prop();
        p.set_plate_mode(true);
        // No blade elements at all: sizing is a no-op, the geometric law
        // stays active.
        assert!(!p.size_mechanical_thickness());
        assert!(p.mech_thickness_law.is_none());

        // Elements with zero induction (lifting-line geometry before its
        // loads are stored): zero thrust, nothing to size.
        for r in [0.02, 0.04, 0.06] {
            let foil = Rc::new(RefCell::new(FoilFamily::Naca4(crate::foil::Naca4::new(
                0.012, 0.12, 0.06, 0.4,
            ))));
            let be = BladeElement::new(r, 0.002, foil, 0.4, 10000.0, 1.0, p.store.clone());
            p.blade_elements.push(be);
        }
        assert!(!p.size_mechanical_thickness());
        assert!(p.mech_thickness_law.is_none());
    }

    #[test]
    fn scimitar_offset_zero_at_ends() {
        let mut p = test_prop();
        let at_hub = p.get_scimitar_offset(p.param.hub_radius);
        let at_tip = p.get_scimitar_offset(p.param.radius);
        assert!(at_hub.abs() < 1e-9, "hub {}", at_hub);
        assert!(at_tip.abs() < 1e-9, "tip {}", at_tip);
    }

    #[test]
    fn tip_loss_is_one_at_mid_radius() {
        let p = test_prop();
        let l = p.tip_loss(0.03, 0.2);
        assert!(l > 0.9 && l <= 1.0, "tip loss {}", l);
    }

    #[test]
    fn smooth_alpha_curve_removes_staircase() {
        // A jagged best-L/D distribution: a low-Re flat-plate region at the
        // hub, then whole-degree quantised angles with neighbour flips.
        let rr: Vec<f64> = (0..40).map(|i| 0.006 + 0.069 * i as f64 / 39.0).collect();
        let raw: Vec<f64> = rr
            .iter()
            .enumerate()
            .map(|(i, _)| {
                if i < 6 {
                    0.10 // low-Re flat-plate fallback region
                } else {
                    (5.0 + ((i * 7) % 3) as f64 * 0.5).to_radians()
                }
            })
            .collect();
        let s = smooth_alpha_curve(&rr, &raw);

        // Smooth: small second differences station-to-station.
        let mut max_d2 = 0.0_f64;
        for i in 1..s.len() - 1 {
            let d2 = (s[i + 1] - 2.0 * s[i] + s[i - 1]).abs();
            max_d2 = max_d2.max(d2);
        }
        assert!(max_d2 < 1.0e-4, "second differences too large: {}", max_d2);

        // Still tracks the data it was fit to.
        let dev: f64 = s
            .iter()
            .zip(raw.iter())
            .map(|(a, b)| (a - b).abs())
            .sum::<f64>()
            / s.len() as f64;
        assert!(
            dev < 1.0_f64.to_radians(),
            "fit drifted from data: {} rad",
            dev
        );
    }

    #[test]
    fn compose_camber_smooths_and_quantises() {
        // A span where the thick root prefers no camber and the outboard
        // sections prefer 0.04: the composed distribution must rise
        // smoothly from ~0 at the root to ~0.04 outboard, quantised to the
        // 0.01 polar-hash grid and clamped to the candidate range.
        let n = 30;
        let rr: Vec<f64> = (0..n)
            .map(|i| 0.006 + 0.062 * i as f64 / (n - 1) as f64)
            .collect();
        let candidates = [0.0_f64, 0.02, 0.04];
        // lds[c][i]: the flat candidate wins the inner ~20% of the span,
        // the cambered one the rest (the middle candidate never wins).
        let lds: Vec<Vec<f64>> = [0, 1, 2]
            .iter()
            .map(|&c| {
                rr.iter()
                    .map(|&r| {
                        let x = (r - 0.006) / 0.062;
                        match c {
                            0 => 55.0 - 25.0 * x,
                            1 => 30.0,
                            _ => 45.0 + 25.0 * x,
                        }
                    })
                    .collect()
            })
            .collect();

        let (m_dist, winners) = compose_camber(&rr, &lds, &candidates);
        // Root region takes the flat candidate, outboard the cambered one.
        assert_eq!(winners[0], 0);
        assert_eq!(winners[n - 1], 2);
        // Quantised to the 0.01 grid, clamped to [0, 0.04].
        for &m in &m_dist {
            let on_grid = (m * 100.0).fract().abs() < 1.0e-9;
            assert!(on_grid && (0.0..=0.04).contains(&m), "m = {}", m);
        }
        // Monotone rise (small tolerance for fit wiggle at the ends).
        assert!(
            m_dist[n - 1] > m_dist[0] + 0.02,
            "no rise: {} -> {}",
            m_dist[0],
            m_dist[n - 1]
        );
    }

    #[test]
    fn section_neighbours_stay_in_bounds_and_on_the_grid() {
        let all = section_neighbours(&[0.04, 0.05], 0.06, 0.06, true);
        assert_eq!(all.len(), 5);
        assert!(all.contains(&(vec![0.06, 0.06], 0.06)), "camber stops at the largest: {all:?}");
        assert!(all.contains(&(vec![0.02, 0.03], 0.06)));
        assert!(all.iter().all(|(_, t)| (0.06..=SECTION_THICKEST).contains(t)), "{all:?}");
        // The design's own minimum thickness holds, even one over the search's range.
        let pinned = section_neighbours(&[0.04, 0.05], 0.25, 0.25, false);
        assert!(pinned.iter().all(|s| *s == (vec![0.04, 0.05], 0.25)), "{pinned:?}");
        assert_ne!(section_key(&[0.04], 0.06), section_key(&[0.04], 0.09));
    }

    #[test]
    fn blade_element_camber_is_applied() {
        // The camber candidate must reach the foil (it keys the polar
        // cache, so a wrong m silently designs a different blade).
        let mut p = test_prop();
        let be = p.new_blade_element_with_chord(0.02, 1000.0, 0.1, 0.008, 0.04);
        let f = be.foil.borrow();
        let m = match &*f {
            FoilFamily::Naca4(n) => n.m,
            FoilFamily::Cst(_) | FoilFamily::Arad(_) => {
                panic!("expected a NACA4 foil (default family)")
            }
        };
        assert!((m - 0.04).abs() < 1.0e-12, "camber not applied");
    }

    #[test]
    fn blade_element_cst_family_is_applied() {
        // With the CST family selected, stations carry Cst foils re-sized to
        // the station laws: the camber candidate mapped onto the LEM weight,
        // and the thickness law (thickness/chord at this station) reaching
        // the foil exactly.
        let mut p = test_prop();
        p.param.cst = true;
        p.param.hub_depth = 0.006; // nonzero root depth: thickness law > 0
        let be = p.new_blade_element_with_chord(0.02, 1000.0, 0.1, 0.008, 0.04);
        let f = be.foil.borrow();
        match &*f {
            FoilFamily::Cst(c) => {
                assert!(
                    (c.params.leading_edge_weight).abs() > 0.1,
                    "LEM weight {}",
                    c.params.leading_edge_weight
                );
                let t_law = p.get_foil_thickness(0.02) / 0.008;
                assert!(
                    (c.thickness() - t_law).abs() < 1e-6,
                    "thickness {} vs law {}",
                    c.thickness(),
                    t_law
                );
            }
            FoilFamily::Naca4(_) => panic!("expected a CST foil with param.cst set"),
            FoilFamily::Arad(_) => panic!("expected a CST foil with param.cst set"),
        }
    }

    #[test]
    fn blade_element_arad_family_is_applied() {
        // With the ARA-D family selected, stations carry Arad foils sized to
        // the station thickness law (thickness/chord reaching the foil
        // exactly).  The camber candidate does not apply: the ARA-D tables
        // carry their own camber, so every candidate yields the same foil.
        let mut p = test_prop();
        p.param.arad = true;
        p.param.hub_depth = 0.006; // nonzero root depth: thickness law > 0
        let be = p.new_blade_element_with_chord(0.02, 1000.0, 0.1, 0.008, 0.04);
        let f = be.foil.borrow();
        match &*f {
            FoilFamily::Arad(a) => {
                let t_law = p.get_foil_thickness(0.02) / 0.008;
                assert!(
                    (a.thickness() - t_law).abs() < 1e-12,
                    "thickness {} vs law {}",
                    a.thickness(),
                    t_law
                );
                assert!(a.camber() > 0.01, "inherent camber {}", a.camber());
            }
            _ => panic!("expected an ARA-D foil with param.arad set"),
        }
    }

    #[test]
    fn lift_line_design_finite_and_torque_matching() {
        // Plate polar (no rust-foil) so this is fast; checks the
        // lifting-line produces a finite thrust while absorbing the target
        // torque at the design RPM.
        let mut prop = test_prop();
        // coarser grid for speed
        prop.radial_steps = 12;
        prop.set_plate_mode(true);
        // The plate test propeller's full-chord torque ceiling is ~0.06 Nm
        // at 12000 rpm (see the design's saturated ceiling below), so pick
        // a target inside the absorbable range.
        let q_target = 0.03;
        let (q, t, err) = prop.lift_line_design(12000.0, q_target, Some(4.0));
        assert!(t.is_finite() && t > 0.0, "thrust {} not finite/positive", t);
        assert!(q.is_finite() && q > 0.0, "torque {} not finite/positive", q);
        // The target must actually be met (a u/v-swap in the force projection
        // once made the model thrust ~v/u times too small, so the design
        // could never converge onto the target).
        assert!(
            err < 0.05,
            "torque error {:.4} vs the {:.3} Nm target",
            err,
            q_target
        );
        assert!(q < 0.5, "torque {} not bounded", q);
    }

    #[test]
    fn thin_air_scales_the_loads_and_raises_the_settling_rpm() {
        let mut prop = test_prop();
        prop.radial_steps = 12;
        prop.set_plate_mode(true);
        let (_, _, err) = prop.lift_line_design(12000.0, 0.01, None);
        assert!(err < 0.01, "err {err}");
        // A motor at its peak-efficiency point for this torque and speed.
        let motor = crate::motor::Motor::new(1400.0, 0.5, 0.2);
        let volts = 11.0;
        let at_sea = prop.settling_rpm(&motor, volts).unwrap();

        // There the blade's torque is the motor's.
        let q_sea = motor.torque_at(at_sea, volts);
        let air = crate::air::Air::at_altitude(4000.0);
        prop.param.altitude = 4000.0;
        for be in &mut prop.blade_elements {
            be.fs.set_air(air);
        }
        let high = prop.settling_rpm(&motor, volts).unwrap();
        assert!(high > at_sea * 1.001, "{high} rpm at 4000 m, {at_sea} at sea level");
        // The flat plate does not depend on the Reynolds number, so the torque
        // goes as rho n^2; the forward speed bends that a little.
        let q_high = motor.torque_at(high, volts);
        let expect = air.rho / crate::air::RHO_0 * (high / at_sea).powi(2);
        assert!((q_high / q_sea / expect - 1.0).abs() < 0.1, "{} vs {expect}", q_high / q_sea);
        assert!(prop.tip_mach(at_sea) > 0.0 && prop.tip_mach(high) > prop.tip_mach(at_sea));
    }

    #[test]
    fn exported_blade_keeps_to_its_chord_cap() {
        // Regression: a blade that could not absorb the torque within its
        // chord cap was exported with up to twice the chord (rotax_912_uls:
        // 26% over its `tip_chord` limit) instead of being reported short.
        let mut prop = test_prop();
        prop.radial_steps = 12;
        prop.set_plate_mode(true);
        let (q, _t, err) = prop.lift_line_design(12000.0, 0.2, None);
        assert!(q > 0.0 && err > 0.05, "torque {q} (error {err}) should be out of reach");
        for be in &prop.blade_elements {
            let cap = max_chord(&prop.param, prop.n_blades, be.r, 0.0).max(CH_FLOOR);
            let chord = be.foil.borrow().chord();
            assert!(chord < 1.1 * cap, "r = {}: chord {chord} over its cap {cap}", be.r);
        }
    }

    #[test]
    fn bem_design_matches_target_torque() {
        // Plate polars (no rust-foil) so this is fast: the operating-point
        // match must land the absorbed torque on the target at the design
        // RPM, converging from the internal momentum-theory seed.
        let mut p = test_prop();
        p.param.hub_depth = 0.003; // nonzero thickness law, as real props have
        p.radial_steps = 10;
        p.set_plate_mode(true);
        let (q0, _t0) = p.full_optimize(12000.0, 2.0);
        assert!(q0 > 0.0, "reference torque {} not positive", q0);
        let q_target = 0.8 * q0;
        let res = p.design_for_torque(12000.0, q_target, None);
        assert!(
            (res.torque - q_target).abs() / q_target < 0.01,
            "Q {} vs target {}",
            res.torque,
            q_target
        );
        assert!(
            res.thrust.is_finite() && res.thrust > 0.0,
            "thrust {}",
            res.thrust
        );
        // A feasible design converges onto the operating point without a
        // warning (the unachievable-operating-point warning must stay off).
        assert!(res.warning.is_none(), "unexpected warning {:?}", res.warning);
        assert_eq!(res.converged_stations, res.total_stations);
        // The converged geometry stays in place for the STEP/YAML writers.
        assert!(!p.blade_elements.is_empty());
    }

    #[test]
    fn lifting_line_design_matches_target_torque() {
        // The direct operating-point design through the lifting
        // line: `design_for_torque` must absorb the target torque at the
        // design RPM in a single pass (no thrust-target iteration).
        let mut p = test_prop();
        p.param.lifting_line = true;
        p.param.hub_depth = 0.003; // nonzero thickness law, as real props have
        p.radial_steps = 10;
        p.set_plate_mode(true);
        // Reference torque at a working scale: the legacy BEM design for
        // the same propeller at 2 N (the lifting line's absorbed-torque
        // range covers this operating point).
        let (q0, _t0) = p.full_optimize(12000.0, 2.0);
        assert!(q0 > 0.0, "reference torque {} not positive", q0);
        let q_target = 0.7 * q0;
        let res = p.design_for_torque(12000.0, q_target, None);
        assert!(
            (res.torque - q_target).abs() / q_target < 0.01,
            "Q {} vs target {}",
            res.torque,
            q_target
        );
        assert!(
            res.thrust.is_finite() && res.thrust > 0.0,
            "thrust {}",
            res.thrust
        );
        assert!(res.warning.is_none(), "unexpected warning {:?}", res.warning);
    }

    #[test]
    fn unreachable_torque_target_reports_warning() {
        // Regression (browser_demo plate-vs-full-polar discrepancy): when
        // the geometry cannot absorb the design torque, `design_for_torque`
        // must say so — a warning with the closest design and the station
        // coverage — instead of silently reporting a broken (near-zero
        // torque) design as if it had converged.  A zero `hub_depth` makes
        // every station's max chord zero, so no station can carry any load:
        // the loop stalls at Q = 0 on the first pass.
        let mut p = test_prop();
        p.param.hub_depth = 0.0; // degenerate depth law: no chord allowed
        p.radial_steps = 10;
        p.set_plate_mode(true);
        let res = p.design_for_torque(12000.0, 0.05, None);
        assert!(res.torque == 0.0, "torque {}", res.torque);
        assert!(res.thrust == 0.0, "thrust {}", res.thrust);
        let w = res
            .warning
            .expect("unreachable operating point must carry a warning");
        assert!(w.contains("not achievable"), "warning: {}", w);
        assert!(
            res.converged_stations <= res.total_stations && res.total_stations > 0,
            "coverage {} / {}",
            res.converged_stations,
            res.total_stations
        );
    }
}
