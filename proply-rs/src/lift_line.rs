// Copyright (c) Tim Molteno tim@elec.ac.nz 2026
//! Propeller lifting-line analysis and design.
//!
//! Each blade carries a bound circulation `Gamma(r)` and trails a helical
//! vortex sheet.  Averaged around the circle, a helix of uniform pitch induces
//! at the disk only inside its own radius, so the trailed vortices of a whole
//! blade induce at a station just what its own circulation sets: the stations
//! are independent annuli, and the average induction is that of momentum
//! theory.  With few blades the induction *at the blade* is higher than the
//! average, most of all near the tip; Prandtl's factor `F` ([`tip_loss`])
//! gives the ratio.
//!
//! At each station, with `q = B Gamma v / (4 pi r F)`:
//!  * axial: `u_i (u_0 + u_i) = q` (annulus momentum),
//!  * swirl: `v_i = B Gamma / (4 pi r F)` (annulus angular momentum),
//!  * circulation: `Gamma = h 1/2 c V cl(alpha)`, with a hub-loss factor `h`
//!    tapering it to zero at the root ([`hub_loss`]).
//!
//! These reduce to one equation in the inflow angle `phi`, which is bracketed
//! and solved per station ([`solve_station`]).  No constant is fitted.
//!
//! Forces follow Kutta–Joukowski plus profile drag: lift is perpendicular to
//! the relative velocity, so thrust goes with the tangential speed `v` and
//! torque with the axial speed `u`, summed over all `B` blades.
//!
//! Sign conventions match the BEMT (`blade_element.rs`):
//!  * `u = u_0 + u_i` (axial; induced `u_i > 0` accelerates the slipstream),
//!  * `v = omega r - v_i` (`v_i > 0` is swirl that reduces the relative
//!    tangential speed),
//!  * `phi = atan(u/v)`, `alpha = theta - phi`.
//!
//! `experiments/helical-wake` compares this model with measured propellers
//! and with a helical vortex wake.

use crate::foil::FoilLike;
use crate::optimize::brent;
use crate::simulator::FoilSimulator;
use std::f64::consts::PI;

pub const RHO: f64 = 1.225;

/// Magnitude bound on the prescribed attack angle (rad).  20 deg = the range
/// the polar sweeps cover; from 18 deg the section model blends into the
/// flat plate.
pub const ALPHA_MAX: f64 = 0.35;

/// Fraction of the blade span over which the root loading ramps up from
/// zero (the hub-loss ramp, see [`hub_loss`]).
pub const HUB_RAMP_FRAC: f64 = 0.3;

/// Hub-loss factor: the bound circulation must vanish at the root, where the
/// blade meets the hub/spinner, and ramps smoothly (smoothstep) back to full
/// loading over the first [`HUB_RAMP_FRAC`] of the span — the root analogue
/// of the tip-loss factor.
fn hub_loss(r: f64, r_in: f64, r_out: f64) -> f64 {
    let span = (r_out - r_in).max(1.0e-9);
    let x = ((r - r_in) / (HUB_RAMP_FRAC * span)).clamp(0.0, 1.0);
    x * x * (3.0 - 2.0 * x)
}

/// Prandtl's tip-loss factor: the induced velocity averaged around the circle
/// at `r`, over that at the blades.
fn tip_loss(n_blades: usize, r: f64, r_tip: f64, sin_phi: f64) -> f64 {
    /// Only keeps the division by it finite.
    const FLOOR: f64 = 1.0e-3;
    let f = 0.5 * n_blades as f64 * (r_tip - r) / (r * sin_phi.abs().max(1.0e-9));
    (2.0 / PI * (-f).exp().acos()).max(FLOOR)
}

/// One radial station of the blade for the lifting-line analysis.
///
/// The local geometric angle of attack `alpha` is *prescribed* by the design
/// (the twist is then `phi + alpha`, computed from the converged inflow angle
/// `phi`).  Because `alpha = twist - phi`, prescribing `alpha` makes the solve
/// independent of the twist/induction feedback that otherwise limits-cycles.
#[derive(Clone, Copy)]
pub struct Station {
    pub r: f64,
    pub c: f64,
    pub alpha: f64,
}

/// Result of a lifting-line solve.
#[derive(Clone, Default)]
pub struct LiftLineResult {
    pub gamma: Vec<f64>,    // bound circulation per blade (m^2/s)
    pub u_i: Vec<f64>,      // axial induced velocity (m/s), slipstream sense
    pub v_i: Vec<f64>,      // tangential induced velocity / swirl (m/s), reduces v
    pub alpha: Vec<f64>,    // local angle of attack (rad)
    pub phi: Vec<f64>,      // local inflow angle (rad)
    pub d_thrust: Vec<f64>, // element thrust (N)
    pub d_torque: Vec<f64>, // element torque (N m)
    pub thrust: f64,
    pub torque: f64,
    /// Whether this is a solution: every station closed ([`Self::closed`]) and
    /// balances its annulus momentum.  When false the numbers must not be
    /// reported as the blade's performance.
    pub converged: bool,
    /// Whether every station closed, with no more swirl than momentum theory
    /// allows ([`SWIRL_MAX`]).  Unlike [`Self::converged`] this allows stations
    /// that brake harder than annulus momentum can ([`axial_induction`]): the
    /// sign of their load is right, so such a state can bracket a solution.
    pub closed: bool,
    /// How far the worst station is from closing (0 when closed).
    pub residual: f64,
}

/// Largest mean swirl at the disk, as a fraction of the blade speed `omega r`:
/// far downstream it doubles, and the wake cannot turn faster than the rotor.
const SWIRL_MAX: f64 = 0.5;

/// What the station angle ([`Station::alpha`]) prescribes.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Incidence {
    /// The attack angle: the design problem (the twist follows the inflow).
    Attack,
    /// The blade's pitch: the analysis problem (the attack angle is what the
    /// inflow leaves of it).
    Pitch,
}

impl Incidence {
    /// The attack angle at inflow angle `phi`, clamped to the polar range
    /// (see [`ALPHA_MAX`]).
    fn attack(self, angle: f64, phi: f64) -> f64 {
        match self {
            Incidence::Attack => angle,
            Incidence::Pitch => angle - phi,
        }
        .clamp(-ALPHA_MAX, ALPHA_MAX)
    }
}

/// Largest attached-flow ratio of the induced axial velocity to the local
/// speed `u_0 + ωr` outside the hub zone: beyond ~this the wake model's
/// small-perturbation assumption fails and the solved state is not a
/// physical loading.  The spurious states it rejects are far past any
/// sane value — flywoo's unattached hover state reached ~1.2-1.9, and a
/// diverged solve (turnigy's mechanical re-design) reached ~8600; healthy
/// designs sit well below 1.0.
pub const UI_RATIO_MAX: f64 = 1.0;

/// Hub-zone width as a fraction of the blade span: inside it the root /
/// hub-loss region legitimately sees reversed or extreme inflow, so the
/// attached-flow checks start only past this radius.
pub const HUB_ZONE_FRAC: f64 = 0.15;

/// Outer radius of the hub zone of a blade spanning `r_in..r_out`.
pub fn hub_zone_radius(r_in: f64, r_out: f64) -> f64 {
    r_in + HUB_ZONE_FRAC * (r_out - r_in)
}

/// The highest speed the polars are looked up at for the station at `r`: the
/// section speed when the induced axial velocity sits at the attached-flow
/// limit ([`UI_RATIO_MAX`]).  Trial inflow angles and over-loaded candidates
/// go far past it, and looking those up would simulate polars at Reynolds
/// numbers no accepted blade reaches.  Only the
/// polar lookup is limited, not the flow solution.  The hub zone, which has
/// no attached-flow limit, uses the value at its outer edge.
fn polar_speed_limit(r: f64, r_in: f64, r_out: f64, u_0: f64, omega: f64) -> f64 {
    let v = omega * r.max(hub_zone_radius(r_in, r_out));
    (u_0 + UI_RATIO_MAX * (u_0 + v)).hypot(v)
}

/// The annuli of a blade: each station's share of the disk.
pub struct Annuli {
    n_blades: usize,
    /// Width of each element (m).  They fill the span exactly: the first and
    /// last stations sit at the hub and the tip and own half an element.
    dr: Vec<f64>,
    /// Centre of each element (m), where the tip loss is taken.
    centre: Vec<f64>,
}

/// The [`Annuli`] of stations at radii `r` (increasing, hub to tip).
pub fn annuli(r: &[f64], n_blades: usize) -> Annuli {
    let m = r.len();
    assert!(m >= 2, "lifting line needs >= 2 stations");
    let edge = |k: usize| match k {
        0 => r[0],
        k if k == m => r[m - 1],
        k => 0.5 * (r[k - 1] + r[k]),
    };
    Annuli {
        n_blades,
        dr: (0..m).map(|i| edge(i + 1) - edge(i)).collect(),
        centre: (0..m).map(|i| 0.5 * (edge(i) + edge(i + 1))).collect(),
    }
}

/// Axial velocity, over the blade speed, within which a station is solved.
const CLOSED: f64 = 1.0e-6;

/// The flow at one station.
#[derive(Clone, Copy)]
struct Flow {
    u_i: f64,
    v_i: f64,
    phi: f64,
    alpha: f64,
    /// Relative speed (m/s).
    vv: f64,
    gamma: f64,
    /// How far this is from closing; 0 when it closes.
    excess: f64,
    /// The station brakes harder than annulus momentum can: see
    /// [`axial_induction`].
    over_braked: bool,
}

/// Axial induced velocity from `u_i (u_0 + u_i) = q`, and the speed (m/s) by
/// which that misses a solution.  The left side is lowest, `-u_0^2/4`, at
/// `u_i = -u_0/2`, where the wake comes to rest far downstream; momentum theory
/// ends there.  A station that brakes harder is held at `-u_0/2` and does not
/// balance its momentum.  (The flow through the disk itself would only stop at
/// `u_i = -u_0`.)
fn axial_induction(u_0: f64, q: f64) -> (f64, f64) {
    let square = 0.25 * u_0 * u_0 + q;
    (-0.5 * u_0 + square.max(0.0).sqrt(), (-square).max(0.0).sqrt())
}

/// One station, as a function of its inflow angle.
struct StationProblem<'a, F: FoilLike> {
    fs: &'a FoilSimulator<F>,
    angle: f64,
    incidence: Incidence,
    /// Blade speed `omega r` (m/s).
    speed: f64,
    u_0: f64,
    /// Highest speed the polar is looked up at.
    v_max: f64,
    /// Hub-loss factor times the chord (m).
    chord: f64,
    /// `B / (4 pi r)`.
    swirl: f64,
    n_blades: usize,
    centre: f64,
    r_tip: f64,
}

impl<F: FoilLike> StationProblem<'_, F> {
    /// The flow at inflow angle `phi`: swirl, circulation and lift agree.
    /// Also returns by how much its axial velocity exceeds what annulus
    /// momentum gives for that circulation, over the blade speed: zero at the
    /// solution.
    fn at(&self, phi: f64) -> (Flow, f64) {
        let alpha = self.incidence.attack(self.angle, phi);
        let k = self.swirl / tip_loss(self.n_blades, self.centre, self.r_tip, phi.sin());
        // v = omega r - k Gamma with Gamma = 1/2 c V cl gives V for a known
        // cl; cl depends on V only through the Reynolds number, so iterating
        // converges by a factor of ten or more a step.
        let mut vv = self.speed.hypot(self.u_0);
        let mut half = 0.0;
        for _ in 0..12 {
            half = 0.5 * self.chord * self.fs.get_cl(vv.min(self.v_max), alpha);
            let next = self.speed / (phi.cos() + k * half).max(1.0e-3);
            let change = (next - vv).abs();
            vv = next;
            if change < 1.0e-9 * vv {
                break;
            }
        }
        let gamma = half * vv;
        let v_i = k * gamma;
        let (u_i, missing) = axial_induction(self.u_0, v_i * vv * phi.cos());
        let over_braked = missing > CLOSED * self.speed;
        let excess = (vv * phi.sin() - self.u_0 - u_i) / self.speed;
        (Flow { u_i, v_i, phi, alpha, vv, gamma, excess: 0.0, over_braked }, excess)
    }

    /// Solve for the inflow angle.  A lifting station turns the inflow up
    /// from its unloaded angle, a braking one down.
    fn solve(&self) -> Flow {
        const TOP: f64 = 0.5 * PI - 1.0e-4;
        /// Step of the search for the solution of a fixed pitch (rad).
        const STEP: f64 = 0.01;
        let f = |phi: f64| self.at(phi).1;
        let free = self.u_0.atan2(self.speed);
        let f_free = f(free);
        let bracket = if f_free.abs() < 1.0e-12 {
            return self.at(free).0;
        } else if f_free > 0.0 {
            // Braking.
            self.walk_down(free, f_free, 0.0, STEP)
        } else {
            match self.incidence {
                Incidence::Attack => Some(((free, f_free), (TOP, f(TOP)))),
                // A stalling section can have several solutions.  Take the one
                // with the lowest attack angle, where the flow is attached:
                // come down from where the section lifts the wrong way.
                Incidence::Pitch => {
                    let start = (self.angle + ALPHA_MAX).clamp(free, TOP);
                    let f_start = f(start);
                    if f_start > 0.0 {
                        self.walk_down(start, f_start, free, STEP)
                    } else {
                        Some(((start, f_start), (TOP, f(TOP))))
                    }
                }
            }
        };
        match bracket {
            Some((a, b)) if a.1 <= 0.0 && b.1 > 0.0 => {
                let phi = brent(f, a, b, 1.0e-11, 1.0e-13, 80).0;
                let (mut flow, left) = self.at(phi);
                // A jump of the polar can change the sign without a zero.
                if left.abs() > CLOSED {
                    flow.excess = left.abs();
                }
                flow
            }
            // Loaded beyond anything the annulus can carry.
            _ => {
                let (mut flow, left) = self.at(TOP);
                flow.excess = left.abs().max(CLOSED);
                flow
            }
        }
    }

    /// Step down from `hi`, where the excess `f_hi` is positive, to the first
    /// interval over which it changes sign.
    #[allow(clippy::type_complexity)]
    fn walk_down(
        &self,
        mut hi: f64,
        mut f_hi: f64,
        end: f64,
        step: f64,
    ) -> Option<((f64, f64), (f64, f64))> {
        while hi > end {
            let lo = (hi - step).max(end);
            let f_lo = self.at(lo).1;
            if f_lo <= 0.0 {
                return Some(((lo, f_lo), (hi, f_hi)));
            }
            (hi, f_hi) = (lo, f_lo);
        }
        None
    }
}

/// Solve one operating point for prescribed attack angles (the design
/// problem).  `stations[i].c` must equal `fs[i].chord()`, and the radii those
/// `annuli` was built with.
pub fn solve_annuli<F: FoilLike>(
    stations: &[Station],
    omega: f64,
    u_0: f64,
    fs: &[&FoilSimulator<F>],
    annuli: &Annuli,
) -> LiftLineResult {
    solve_flow(stations, omega, u_0, fs, annuli, Incidence::Attack)
}

/// Analyse a blade of fixed geometry: as [`solve_annuli`], but
/// `stations[i].alpha` is the blade's *pitch* (twist) at the station and the
/// attack angles are part of the solution (`LiftLineResult::alpha`).
pub fn analyse_annuli<F: FoilLike>(
    stations: &[Station],
    omega: f64,
    u_0: f64,
    fs: &[&FoilSimulator<F>],
    annuli: &Annuli,
) -> LiftLineResult {
    solve_flow(stations, omega, u_0, fs, annuli, Incidence::Pitch)
}

fn solve_flow<F: FoilLike>(
    stations: &[Station],
    omega: f64,
    u_0: f64,
    fs: &[&FoilSimulator<F>],
    annuli: &Annuli,
    incidence: Incidence,
) -> LiftLineResult {
    let rho = fs.first().map_or(RHO, |f| f.air().rho);
    let m = stations.len();
    let (r_in, r_out) = (stations[0].r, stations[m - 1].r);
    let nb = annuli.n_blades as f64;
    let mut res = LiftLineResult { converged: true, closed: true, ..Default::default() };
    for (i, s) in stations.iter().enumerate() {
        let problem = StationProblem {
            fs: fs[i],
            angle: s.alpha,
            incidence,
            speed: omega * s.r,
            u_0,
            v_max: polar_speed_limit(s.r, r_in, r_out, u_0, omega),
            chord: hub_loss(s.r, r_in, r_out) * s.c,
            swirl: nb / (4.0 * PI * s.r.max(1.0e-6)),
            n_blades: annuli.n_blades,
            centre: annuli.centre[i],
            r_tip: r_out,
        };
        let flow = problem.solve();
        let mean_swirl = problem.swirl * flow.gamma / problem.speed;
        let excess = flow.excess.max(mean_swirl - SWIRL_MAX);
        if excess > 0.0 {
            res.closed = false;
            res.residual = res.residual.max(excess);
        }
        res.converged &= excess <= 0.0 && !flow.over_braked;
        // --- Kutta-Joukowski + profile drag forces ---
        // Lift is perpendicular to the relative velocity V = (u, v), so its
        // axial (thrust) component goes with `v` and its tangential (torque)
        // component with `u`; drag is anti-parallel to V (axial with `u`,
        // tangential with `v`).  `gamma` is the circulation of ONE blade.
        let (u, v) = (flow.vv * flow.phi.sin(), flow.vv * flow.phi.cos());
        let cd = fs[i].get_cd(flow.vv.min(problem.v_max), flow.alpha);
        let drag = 0.5 * rho * flow.vv * s.c * cd;
        let dt = nb * (rho * flow.gamma * v - drag * u) * annuli.dr[i];
        let dq = nb * (rho * flow.gamma * u + drag * v) * s.r * annuli.dr[i];
        res.gamma.push(flow.gamma);
        res.u_i.push(flow.u_i);
        res.v_i.push(flow.v_i);
        res.phi.push(flow.phi);
        res.alpha.push(flow.alpha);
        res.d_thrust.push(dt);
        res.d_torque.push(dq);
        res.thrust += dt;
        res.torque += dq;
    }
    res
}

/// [`solve_annuli`] on stations used once.
#[cfg(test)]
fn solve<F: FoilLike>(
    stations: &[Station],
    n_blades: usize,
    omega: f64,
    u_0: f64,
    fs: &[&FoilSimulator<F>],
) -> LiftLineResult {
    let r: Vec<f64> = stations.iter().map(|s| s.r).collect();
    solve_annuli(stations, omega, u_0, fs, &annuli(&r, n_blades))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A plate-polar blade: `alpha` is uniform and below the clamp, chord
    /// uniform, so the converged solution is easy to reason about.
    fn plate_setup(
        radii: &[f64],
        chord: f64,
        alpha: f64,
    ) -> (
        Vec<Station>,
        Vec<crate::simulator::FoilSimulator<crate::foil::Naca4>>,
    ) {
        use crate::cache::PolarStore;
        use crate::foil::Naca4;
        use std::cell::RefCell;
        use std::rc::Rc;
        use std::sync::{Arc, Mutex};

        let mut sims = Vec::new();
        let mut stations = Vec::new();
        for &r in radii {
            let foil = Rc::new(RefCell::new(Naca4::new(chord, 0.10, 0.0, 0.4)));
            let mut fs = FoilSimulator::new(
                foil,
                Arc::new(Mutex::new(PolarStore::load("/nonexistent/cache.json"))),
            );
            fs.set_plate_mode(true);
            stations.push(Station { r, c: chord, alpha });
            sims.push(fs);
        }
        (stations, sims)
    }

    #[test]
    fn polar_lookups_stay_within_the_attached_flow_speed() {
        // Regression: rejected trial states looked polars up at Mach 0.95 on
        // blades whose tips turn at Mach 0.4, which simulated hundreds of
        // polars nothing used.
        let (omega, r_in, r_out) = (1166.0, 0.012, 0.114);
        for u_0 in [0.0, 10.0] {
            for i in 0..=20 {
                let r = r_in + (r_out - r_in) * i as f64 / 20.0;
                let limit = polar_speed_limit(r, r_in, r_out, u_0, omega);
                // Every state the attached-flow check accepts is below it.
                let v = omega * r;
                let fastest = (u_0 + UI_RATIO_MAX * (u_0 + v)).hypot(v);
                assert!(limit >= fastest - 1.0e-9, "r = {r}: {limit} < {fastest}");
                assert!(limit <= polar_speed_limit(r_out, r_in, r_out, u_0, omega));
            }
        }
        // In hover the tip limit is sqrt(2) times the tip speed.
        let tip = polar_speed_limit(r_out, r_in, r_out, 0.0, omega);
        assert!((tip - 2.0_f64.sqrt() * omega * r_out).abs() < 1.0e-9);
    }

    #[test]
    fn hub_loss_tapers_root_circulation() {
        // The bound circulation must vanish at the root, where the blade
        // ends at the hub (hub-loss factor).
        let radii: Vec<f64> = (0..6).map(|i| 0.02 + 0.01 * i as f64).collect();
        let (stations, sims) = plate_setup(&radii, 0.010, 0.10);
        let fs_refs: Vec<&FoilSimulator<crate::foil::Naca4>> = sims.iter().collect();
        let res = solve(
            &stations,
            2,
            crate::optimize::rpm2omega(9000.0),
            5.0,
            &fs_refs,
        );
        assert!(res.gamma[0].abs() < 1.0e-9, "root gamma {}", res.gamma[0]);
        assert!(
            res.gamma[1] > 0.0 && res.gamma[1] < res.gamma[3],
            "ramp {} vs {}",
            res.gamma[1],
            res.gamma[3]
        );
        // The factor itself is a smoothstep: mid-ramp is exactly one half.
        let r_mid = 0.02 + 0.5 * HUB_RAMP_FRAC * (0.07 - 0.02);
        let f_mid = hub_loss(r_mid, 0.02, 0.07);
        assert!((f_mid - 0.5).abs() < 1.0e-12, "mid-ramp {}", f_mid);
        assert!(hub_loss(0.02, 0.02, 0.07).abs() < 1.0e-12);
        assert!((hub_loss(0.07, 0.02, 0.07) - 1.0).abs() < 1.0e-12);
    }

    #[test]
    fn cruise_blades_see_no_upwash() {
        // Regression: an earlier wake model reversed the induced flow at the
        // root of cruise blades (-31 m/s at 45 m/s airspeed on rotax_912_uls),
        // and the twist rippled by 38 deg with it.
        let (r_in, r_out, m) = (0.1, 0.6, 36);
        let radii: Vec<f64> =
            (0..m).map(|i| r_in + (r_out - r_in) * i as f64 / (m - 1) as f64).collect();
        let (stations, sims) = plate_setup(&radii, 0.15, 0.10);
        let fs_refs: Vec<&FoilSimulator<crate::foil::Naca4>> = sims.iter().collect();
        let omega = crate::optimize::rpm2omega(1950.0);
        for u_0 in [35.0, 45.0, 60.0] {
            let res = solve(&stations, 3, omega, u_0, &fs_refs);
            assert!(res.converged, "u_0 = {u_0}");
            for i in 0..m {
                assert!(res.u_i[i] >= -1.0e-9, "u_0 = {u_0}: u_i {} at {i}", res.u_i[i]);
                // Tip loss does raise the inflow at the very tip.
                assert!(
                    i == 0 || i > m - 5 || res.phi[i] < res.phi[i - 1] + 0.5_f64.to_radians(),
                    "u_0 = {u_0}: inflow angle rises at {i}"
                );
            }
        }
    }

    #[test]
    fn analysis_at_the_solved_twist_recovers_the_design_state() {
        // Design (prescribed attack angle) and analysis (prescribed pitch)
        // are the same equations: feeding the solved twist back must return
        // the same circulation and forces, from a cold start.
        let radii: Vec<f64> = (0..10).map(|i| 0.02 + 0.01 * i as f64).collect();
        let omega = crate::optimize::rpm2omega(9000.0);
        for u_0 in [0.0, 8.0] {
            let (stations, sims) = plate_setup(&radii, 0.012, 0.08);
            let fs_refs: Vec<&FoilSimulator<crate::foil::Naca4>> = sims.iter().collect();
            let rings = annuli(&radii, 2);
            let design = solve_annuli(&stations, omega, u_0, &fs_refs, &rings);
            assert!(design.converged, "design solve at u_0 = {u_0}");
            let blade: Vec<Station> = stations
                .iter()
                .zip(design.phi.iter().zip(&design.alpha))
                .map(|(s, (phi, alpha))| Station { r: s.r, c: s.c, alpha: phi + alpha })
                .collect();
            let an = analyse_annuli(&blade, omega, u_0, &fs_refs, &rings);
            assert!(an.converged, "analysis at u_0 = {u_0}");
            assert!((an.thrust / design.thrust - 1.0).abs() < 2.0e-3, "{} vs {}", an.thrust, design.thrust);
            assert!((an.torque / design.torque - 1.0).abs() < 2.0e-3, "{} vs {}", an.torque, design.torque);
            for i in 0..radii.len() {
                assert!((an.alpha[i] - 0.08).abs() < 1.0e-3, "alpha {}", an.alpha[i]);
            }
        }
    }

    #[test]
    fn an_unsolvable_blade_is_flagged() {
        // Regression: an overloaded blade returned the no-induction
        // circulation with nothing to tell it from a solution.
        let radii: Vec<f64> = (0..10).map(|i| 0.02 + 0.01 * i as f64).collect();
        let (stations, sims) = plate_setup(&radii, 1.0, 0.3);
        let fs_refs: Vec<&FoilSimulator<crate::foil::Naca4>> = sims.iter().collect();
        let omega = crate::optimize::rpm2omega(9000.0);
        let res = solve(&stations, 6, omega, 0.0, &fs_refs);
        assert!(!res.converged, "T = {}", res.thrust);
    }

    #[test]
    fn forces_match_blade_element_projection() {
        // The Kutta-Joukowski force on each element must equal the textbook
        // blade-element projection with cos(phi)=v/V, sin(phi)=u/V:
        //   dT = B 1/2 rho V^2 c (cl cos(phi) - cd sin(phi)) dr
        //   dQ = B r 1/2 rho V^2 c (cl sin(phi) + cd cos(phi)) dr
        // (i.e. thrust goes with the *tangential* speed, torque with the
        // *axial* speed).  This pins the projection independently of the
        // implementation in `solve`.
        let radii: Vec<f64> = (0..6).map(|i| 0.02 + 0.01 * i as f64).collect();
        let (stations, sims) = plate_setup(&radii, 0.010, 0.10);
        let fs_refs: Vec<&FoilSimulator<crate::foil::Naca4>> = sims.iter().collect();
        let omega = crate::optimize::rpm2omega(9000.0);
        let u_0 = 5.0;
        let n_blades = 2;
        let res = solve(&stations, n_blades, omega, u_0, &fs_refs);

        let rings = annuli(&radii, n_blades);
        let mut t_ref = 0.0;
        let mut q_ref = 0.0;
        for (i, s) in stations.iter().enumerate() {
            let u = u_0 + res.u_i[i];
            let v = omega * s.r - res.v_i[i];
            let vv = (u * u + v * v).sqrt();
            let (cosphi, sinphi) = (v / vv, u / vv);
            // The hub-loss factor scales the circulation (lift) target only;
            // profile drag still acts at zero circulation.
            let f = hub_loss(s.r, radii[0], radii[radii.len() - 1]);
            let cl = f * 2.0 * std::f64::consts::PI * res.alpha[i];
            let cd = 1.28 * res.alpha[i].sin();
            let dr = rings.dr[i];
            let dt = n_blades as f64 * 0.5 * RHO * vv * vv * s.c * (cl * cosphi - cd * sinphi) * dr;
            let dq = n_blades as f64
                * s.r
                * 0.5
                * RHO
                * vv
                * vv
                * s.c
                * (cl * sinphi + cd * cosphi)
                * dr;
            assert!(
                (res.d_thrust[i] - dt).abs() < 1.0e-9 * dt.abs().max(1.0e-9),
                "dT[{}] {} vs {}",
                i,
                res.d_thrust[i],
                dt
            );
            assert!(
                (res.d_torque[i] - dq).abs() < 1.0e-9 * dq.abs().max(1.0e-9),
                "dQ[{}] {} vs {}",
                i,
                res.d_torque[i],
                dq
            );
            t_ref += dt;
            q_ref += dq;
        }
        assert!(
            (res.thrust - t_ref).abs() < 1.0e-9,
            "{} vs {}",
            res.thrust,
            t_ref
        );
        assert!(
            (res.torque - q_ref).abs() < 1.0e-9,
            "{} vs {}",
            res.torque,
            q_ref
        );
    }

    #[test]
    fn thrust_survives_the_hover_limit() {
        // u_0 -> 0: the relative wind is almost purely tangential, so the
        // Kutta-Joukowski thrust (rho Gamma v) stays large.  A projection
        // that sends thrust with `u` instead collapses to ~rho Gamma u_i and
        // under-predicts the thrust by ~v/u (order 10-40 here).
        let radii: Vec<f64> = (0..6).map(|i| 0.02 + 0.01 * i as f64).collect();
        let (stations, sims) = plate_setup(&radii, 0.010, 0.10);
        let fs_refs: Vec<&FoilSimulator<crate::foil::Naca4>> = sims.iter().collect();
        let omega = crate::optimize::rpm2omega(9000.0);
        let res = solve(&stations, 2, omega, 0.001, &fs_refs);
        assert!(res.thrust > 0.3, "hover thrust {} collapsed", res.thrust);
    }

    #[test]
    fn doubling_blades_doubles_thrust() {
        // gamma is per-blade: at light loading (large u_0) the converged
        // circulation barely changes with blade count, so the total forces
        // must scale with B.
        let radii: Vec<f64> = (0..6).map(|i| 0.02 + 0.01 * i as f64).collect();
        let (stations, sims) = plate_setup(&radii, 0.006, 0.06);
        let fs_refs: Vec<&FoilSimulator<crate::foil::Naca4>> = sims.iter().collect();
        let omega = crate::optimize::rpm2omega(6000.0);
        let r1 = solve(&stations, 1, omega, 15.0, &fs_refs);
        let r2 = solve(&stations, 2, omega, 15.0, &fs_refs);
        let ratio = r2.thrust / r1.thrust;
        assert!(
            (ratio - 2.0).abs() < 0.3,
            "thrust ratio {} for B=2 vs B=1",
            ratio
        );
        let qratio = r2.torque / r1.torque;
        assert!(
            (qratio - 2.0).abs() < 0.3,
            "torque ratio {} for B=2 vs B=1",
            qratio
        );
    }


    #[test]
    fn each_annulus_balances_momentum() {
        // Thrust and torque of the lift alone, against the momentum the
        // annulus gives the air: dT = 4 pi r rho u u_i F dr and
        // dQ = 4 pi r^2 rho u v_i F dr, from hover to cruise.
        let radii: Vec<f64> = (0..24).map(|i| 0.02 + 0.005 * i as f64).collect();
        let (stations, sims) = plate_setup(&radii, 0.012, 0.10);
        let fs_refs: Vec<&FoilSimulator<crate::foil::Naca4>> = sims.iter().collect();
        let omega = crate::optimize::rpm2omega(8000.0);
        for n_blades in [2, 5] {
            for u_0 in [0.0, 2.0, 8.0, 20.0] {
                let res = solve(&stations, n_blades, omega, u_0, &fs_refs);
                assert!(res.converged, "B = {n_blades}, u_0 = {u_0}");
                let rings = annuli(&radii, n_blades);
                for i in 1..radii.len() {
                    let (u, v) = (u_0 + res.u_i[i], omega * radii[i] - res.v_i[i]);
                    let f = tip_loss(n_blades, rings.centre[i], radii[23], res.phi[i].sin());
                    let lift = n_blades as f64 * RHO * res.gamma[i];
                    let mass = 4.0 * PI * radii[i] * RHO * u * f;
                    let at = format!("B = {n_blades}, u_0 = {u_0}, station {i}");
                    assert!((lift * v / (mass * res.u_i[i]) - 1.0).abs() < 1.0e-6, "{at}: thrust");
                    assert!((lift * u / (mass * res.v_i[i]) - 1.0).abs() < 1.0e-6, "{at}: torque");
                    assert!((res.phi[i] - u.atan2(v)).abs() < 1.0e-8, "{at}: inflow angle");
                }
            }
        }
    }

    #[test]
    fn results_do_not_depend_on_the_number_of_stations() {
        // Regression: the fitted wake constant made the induced velocity grow
        // from 1.23 to 1.36 times momentum theory from 6 to 40 stations.
        let omega = crate::optimize::rpm2omega(8000.0);
        for u_0 in [0.0, 10.0] {
            let run = |m: usize| {
                let radii: Vec<f64> =
                    (0..m).map(|i| 0.02 + 0.10 * i as f64 / (m - 1) as f64).collect();
                let (stations, sims) = plate_setup(&radii, 0.012, 0.10);
                let fs_refs: Vec<&FoilSimulator<crate::foil::Naca4>> = sims.iter().collect();
                let res = solve(&stations, 2, omega, u_0, &fs_refs);
                (res.thrust, res.torque)
            };
            let fine = run(160);
            for m in [24, 40] {
                let (t, q) = run(m);
                assert!((t / fine.0 - 1.0).abs() < 0.01, "u_0 = {u_0}, m = {m}: {t} vs {}", fine.0);
                assert!((q / fine.1 - 1.0).abs() < 0.01, "u_0 = {u_0}, m = {m}: {q} vs {}", fine.1);
            }
        }
    }

    #[test]
    fn no_blade_beats_the_ideal_disk() {
        // Without profile drag the power can only fall to the ideal disk's.
        let radii: Vec<f64> = (0..40).map(|i| 0.02 + 0.10 * i as f64 / 39.0).collect();
        let (stations, sims) = plate_setup(&radii, 0.012, 0.10);
        let fs_refs: Vec<&FoilSimulator<crate::foil::Naca4>> = sims.iter().collect();
        let omega = crate::optimize::rpm2omega(8000.0);
        for u_0 in [0.0, 3.0, 10.0] {
            for n_blades in [2, 4, 12] {
                let res = solve(&stations, n_blades, omega, u_0, &fs_refs);
                let rings = annuli(&radii, n_blades);
                let lift = |f: &dyn Fn(usize) -> f64| -> f64 {
                    (0..40).map(|i| n_blades as f64 * RHO * res.gamma[i] * f(i) * rings.dr[i]).sum()
                };
                let thrust = lift(&|i| omega * radii[i] - res.v_i[i]);
                let power = omega * lift(&|i| (u_0 + res.u_i[i]) * radii[i]);
                let area = PI * (radii[39].powi(2) - radii[0].powi(2));
                let (u_i, _) = axial_induction(u_0, thrust / (2.0 * RHO * area));
                let ratio = thrust * (u_0 + u_i) / power;
                assert!((0.6..1.0).contains(&ratio), "B = {n_blades}, u_0 = {u_0}: {ratio}");
            }
        }
    }

    #[test]
    fn tip_loss_is_prandtls() {
        // f = B/2 (R - r)/(r sin phi) = ln 2 gives F = 2/pi acos(1/2) = 2/3.
        let (r, r_tip, n_blades) = (0.08, 0.1, 3);
        let sin_phi = 1.5 * (r_tip - r) / (r * 2.0_f64.ln());
        assert!((tip_loss(n_blades, r, r_tip, sin_phi) - 2.0 / 3.0).abs() < 1.0e-12);
        assert!(tip_loss(2, 0.02, 0.1, 0.1) > 0.9999);
        assert!(tip_loss(2, 0.0999, 0.1, 0.1) < 0.1);
        assert!(tip_loss(6, 0.09, 0.1, 0.1) > tip_loss(2, 0.09, 0.1, 0.1));
    }

    #[test]
    fn elements_fill_the_span() {
        let r = [0.02, 0.05, 0.08, 0.11];
        let a = annuli(&r, 2);
        assert!((a.dr.iter().sum::<f64>() - 0.09).abs() < 1.0e-12);
        assert!(a.centre[3] < r[3] && a.centre[0] > r[0]);
    }

    #[test]
    fn windmilling_and_idle_stations_are_solved() {
        // A flat pitch in fast flight brakes; zero lift leaves the inflow alone.
        let radii: Vec<f64> = (0..10).map(|i| 0.02 + 0.01 * i as f64).collect();
        let (mut stations, sims) = plate_setup(&radii, 0.012, 0.0);
        let fs_refs: Vec<&FoilSimulator<crate::foil::Naca4>> = sims.iter().collect();
        let omega = crate::optimize::rpm2omega(9000.0);
        let rings = annuli(&radii, 2);
        for u_0 in [0.0, 8.0] {
            let idle = solve_annuli(&stations, omega, u_0, &fs_refs, &rings);
            assert!(idle.converged && idle.u_i.iter().all(|u| u.abs() < 1.0e-9));
        }
        let mut brake = |below: f64| {
            for s in &mut stations {
                s.alpha = f64::atan2(8.0, omega * s.r) - below;
            }
            analyse_annuli(&stations, omega, 8.0, &fs_refs, &rings)
        };
        let mild = brake(0.02);
        assert!(mild.converged && mild.closed && mild.thrust < 0.0);
        assert!(mild.u_i.iter().all(|&u| (-4.0..=1.0e-9).contains(&u)), "{:?}", mild.u_i);
        // Regression: stations held at the end of momentum theory counted as
        // solved, although their loads do not balance the annulus momentum.
        let hard = brake(0.3);
        assert!(hard.closed && !hard.converged && hard.thrust < mild.thrust);
        assert!(hard.u_i.contains(&-4.0), "{:?}", hard.u_i);
    }
}
