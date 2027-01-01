// Copyright (c) Tim Molteno tim@elec.ac.nz 2026
//! Foil geometry, ported from `proply/foil.py`.
//!
//! `Foil` is the base class (a flat plate); `Naca4` generates the NACA
//! 4-series shape with cosine spacing and an optional trailing-edge gap;
//! `Cst` defines the shape directly from Kulfan (CST) parameters
//! (rust-foil's canonical geometry representation); `Arad` (in
//! [`crate::arad`]) is the table-driven ARA-D family.  [`FoilFamily`] is
//! the station-level dispatch over the foil families the design loop can
//! use.

pub use crate::arad::Arad;

/// Kinematic viscosity of air (m^2/s, 20 °C).
pub const NU_AIR: f64 = 15.11e-6;

/// Round a shape fraction to the 0.01 grid the NACA and ARA-D polars are
/// keyed on.
pub(crate) fn polar_grid(x: f64) -> f64 {
    (x * 100.0).round() / 100.0
}

/// [`polar_grid`] for a thickness, at least 1%: a zero-thickness section
/// cannot be simulated.
pub(crate) fn polar_grid_thickness(t: f64) -> f64 {
    polar_grid(t).max(0.01)
}

/// The trailing-edge gaps (fraction of chord) polars are simulated with.  The
/// gap is a fixed length, so its share changes with every chord the design
/// tries: a finer grid would multiply the polars.  One step costs a few
/// percent of the best lift/drag.
const POLAR_GAPS: [f64; 10] = [0.0, 0.01, 0.02, 0.03, 0.04, 0.06, 0.08, 0.12, 0.16, 0.20];

/// The [`POLAR_GAPS`] value nearest to `gap` that a section of thickness `t`
/// (on the polar grid) can have.
pub(crate) fn polar_grid_gap(gap: f64, t: f64) -> f64 {
    POLAR_GAPS
        .into_iter()
        .filter(|g| *g <= t + 1.0e-9)
        .min_by(|a, b| (a - gap).abs().total_cmp(&(b - gap).abs()))
        .unwrap_or(0.0)
}

/// A foil: chord (m), thickness (fraction of chord) and trailing-edge gap
/// (fraction of the *current* chord; the gap itself is a fixed length, see
/// [`Foil::set_trailing_edge`]).  The thickness is never less than the gap
/// (see [`Foil::fit_thickness`]).
#[derive(Debug, Clone)]
pub struct Foil {
    pub chord: f64,
    pub thickness: f64,
    pub trailing_edge: f64,
    /// The trailing-edge gap as a length (m).
    te_length: f64,
    /// The thickness asked for, before the gap's minimum.
    design_thickness: f64,
}

impl Foil {
    pub fn new(chord: f64, thickness: f64) -> Self {
        Self {
            chord,
            thickness,
            trailing_edge: 0.0,
            te_length: 0.0,
            design_thickness: thickness,
        }
    }

    /// Change the chord.  The thickness fraction is kept, unless the section
    /// becomes thinner than its trailing edge; the trailing-edge gap keeps
    /// its *length* (it is a manufacturing dimension).
    pub fn modify_chord(&mut self, c: f64) {
        self.chord = c;
        self.set_trailing_edge(self.te_length);
    }

    /// Set the trailing-edge gap from a length in metres.  The length holds
    /// through later chord changes.
    pub fn set_trailing_edge(&mut self, te: f64) {
        self.te_length = te;
        self.trailing_edge = if self.chord > 0.0 { te / self.chord } else { 0.0 };
        self.fit_thickness();
    }

    /// Set the thickness (fraction of chord), subject to the gap's minimum.
    pub(crate) fn set_design_thickness(&mut self, t: f64) {
        self.design_thickness = t;
        self.fit_thickness();
    }

    /// Thicken a section that is thinner than its trailing-edge gap: the gap
    /// is the thinnest edge that can be made, so nothing ahead of it may be
    /// thinner.  The minimum is rounded up to the 0.01 polar grid, so that a
    /// design loop trying many chords does not need a new polar for each.
    fn fit_thickness(&mut self) {
        self.thickness = if self.trailing_edge > self.design_thickness {
            ((self.trailing_edge * 100.0 - 1.0e-9).ceil() / 100.0)
                .min(1.0)
                .max(self.design_thickness)
        } else {
            self.design_thickness
        };
    }

    /// Reynolds number at velocity `v`: `v c / nu`.  (The Python multiplied
    /// by the density as well, although its viscosity is the kinematic one
    /// — a 22.5% overestimate.)
    pub fn reynolds(&self, v: f64) -> f64 {
        v * self.chord / NU_AIR
    }

    /// Mach number at velocity `v` at sea level.
    pub fn mach(&self, v: f64) -> f64 {
        v / crate::air::SOUND_0
    }

    /// Dynamic-pressure term: 0.5 rho v^2 chord.
    pub fn polar_aux(&self, v: f64) -> f64 {
        0.5 * 1.225 * v * v * self.chord
    }

    pub fn lift_per_unit_length(&self, v: f64, cl: f64) -> f64 {
        self.polar_aux(v) * cl
    }

    pub fn drag_per_unit_length(&self, v: f64, cd: f64) -> f64 {
        self.polar_aux(v) * cd
    }

    /// A unique hash for this foil (used as the polar cache key).
    ///
    /// The polar (from rust-foil, which normalizes to unit chord) depends only
    /// on the *shape* and the Reynolds number — not on the chord magnitude.
    /// `get_shape_points` scales coordinates by `chord`, so the hash is
    /// normalised by `chord` to identify the shape alone.  This lets a chord
    /// scale change reuse the same cached polar for the same Reynolds bucket
    /// (and makes the cache deterministic regardless of the order a design
    /// loop visits chord scales).
    pub fn hash(&self) -> String {
        let (_xl, yl, _xu, yu) = self.get_shape_points(10);
        let s: f64 = (yu.iter().skip(1).sum::<f64>() + yl.iter().skip(1).sum::<f64>())
            / self.chord.max(1.0e-12);
        format!("{}", s)
    }

    /// Shape points scaled by the chord: returns (xl, yl, xu, yu), each of
    /// length `n`.  Lower and upper surfaces both run LE -> TE.
    pub fn get_shape_points(&self, n: usize) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
        // Flat plate: y = +/- thickness * chord.
        let x: Vec<f64> = (0..n)
            .map(|i| self.chord * i as f64 / (n - 1) as f64)
            .collect();
        let y = self.thickness * self.chord;
        let xl = x.clone();
        let yl = vec![-y; n];
        let xu = x;
        let yu = vec![y; n];
        (xl, yl, xu, yu)
    }

    /// The two profiles (lower, upper) as 2-D point lists, rotated by
    /// `rotation_angle` around the point x0 = 0.67 * chord-span.
    pub fn get_points(&self, n: usize, rotation_angle: f64) -> (Vec<[f64; 2]>, Vec<[f64; 2]>) {
        let (xl, yl, xu, yu) = self.get_shape_points(n);
        let x0 = 0.67 * (max(&xu) - min(&xu));
        let y0 = 0.0;
        let l = rotate(&xl, &yl, x0, y0, rotation_angle);
        let u = rotate(&xu, &yu, x0, y0, rotation_angle);
        (l, u)
    }

    /// Lowest/highest extents of the rotated foil at angle `theta`.
    pub fn get_bounding_box(&self, theta: f64) -> (f64, f64, f64, f64) {
        let (l, u) = self.get_points(50, theta);
        let mut xs = Vec::with_capacity(100);
        let mut ys = Vec::with_capacity(100);
        for p in l.iter().chain(u.iter()) {
            xs.push(p[0]);
            ys.push(p[1]);
        }
        (min(&xs), max(&xs), min(&ys), max(&ys))
    }

    /// Largest chord that still fits the rotated foil in the box
    /// (x_limit, y_limit).
    pub fn get_max_chord(&self, x_limit: f64, y_limit: f64, theta: f64) -> f64 {
        let (x0, x1, y0, y1) = self.get_bounding_box(theta);
        let dy = y1 - y0;
        let dx = x1 - x0;
        let y_scale = y_limit / dy;
        let x_scale = x_limit / dx;
        self.chord * x_scale.min(y_scale)
    }

    /// Rotate a profile by `theta` around (x0, y0).
    pub fn rotate_points(points: &[[f64; 2]], x0: f64, y0: f64, theta: f64) -> Vec<[f64; 2]> {
        points
            .iter()
            .map(|p| {
                let x = p[0] - x0;
                let y = p[1] - y0;
                [
                    x * theta.cos() + y * theta.sin(),
                    -x * theta.sin() + y * theta.cos(),
                ]
            })
            .collect()
    }
}

impl std::fmt::Display for Foil {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "ch={}, a={}", self.chord, self.thickness)
    }
}

/// Bending-inertia shape factors of a section relative to its enclosing
/// rectangle, used by the mechanical-thickness law ([`crate::thickness`]).
///
/// `i_flat` is the section's second moment of area about the axis through
/// its **centroid** parallel to the chord line — the axis a beam bends
/// about — divided by the rectangle `c·t³/12`.  Camber raises it, because
/// the curved mean line spreads material either side of that axis; the
/// centroid's own offset from the chord line adds no stiffness.  `i_edge`
/// is the moment about the thickness axis through the area centroid,
/// divided by `t·c³/12` (camber leaves this one almost unchanged).  Real
/// sections are roughly half as stiff as their enclosing rectangle even
/// symmetric (`i ≈ 0.45–0.55` for the NACA 4-series), and camber raises
/// the flatwise factor, the more so the thinner the section (at 12%
/// thickness ≈ 0.49 with 2% camber, ≈ 0.59 with 6%).
#[derive(Debug, Clone, Copy)]
pub struct SectionShape {
    /// I about the centroid, parallel to the chord line, relative to `c·t³/12`.
    pub i_flat: f64,
    /// I about the thickness axis, relative to `t·c³/12`.
    pub i_edge: f64,
}

impl Default for SectionShape {
    /// The enclosing rectangle: `I = c t³/12` and `t c³/12`.
    fn default() -> Self {
        Self {
            i_flat: 1.0,
            i_edge: 1.0,
        }
    }
}

/// Common interface over the foil classes, mirroring the Python duck typing
/// (the simulator and blade element only ever touch these methods).
pub trait FoilLike {
    fn chord(&self) -> f64;
    fn thickness(&self) -> f64;
    /// The trailing-edge gap as a fraction of the chord.
    fn trailing_edge(&self) -> f64;
    fn modify_chord(&mut self, c: f64);
    fn set_trailing_edge(&mut self, te: f64);
    /// Identifies the section [`FoilLike::polar_section`] returns: the polar
    /// cache key.  The chord enters only through the trailing-edge gap's
    /// share of it ([`polar_grid_gap`]).
    fn hash(&self) -> String;
    /// The section whose polar stands for this foil: every foil with the
    /// same [`FoilLike::hash`] returns the same shape, so a cached polar
    /// does not depend on which of them was simulated first.  The
    /// trailing-edge gap is included, on its own coarse grid
    /// ([`polar_grid_gap`]): at 4% of chord it costs 15% of the best
    /// lift/drag (RESEARCH.md, experiment 3).  Always at unit chord: XFOIL normalizes the section itself, but the
    /// rounding left by the caller's chord is enough to change which points
    /// of a marginal sweep converge.
    fn polar_section(&self) -> Self
    where
        Self: Sized;
    /// Shape points scaled by the chord: (xl, yl, xu, yu), lower and upper,
    /// each running LE -> TE.
    fn get_shape_points(&self, n: usize) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>);
    fn get_points(&self, n: usize, rotation_angle: f64) -> (Vec<[f64; 2]>, Vec<[f64; 2]>);
    fn get_bounding_box(&self, theta: f64) -> (f64, f64, f64, f64);
    fn get_max_chord(&self, x_limit: f64, y_limit: f64, theta: f64) -> f64;
    fn reynolds(&self, v: f64) -> f64;
    fn mach(&self, v: f64) -> f64;

    /// Bending-inertia shape factors about the centroidal chordwise and
    /// thickness axes, relative to the enclosing rectangle (see
    /// [`SectionShape`]).  Computed from the shape points, so every family
    /// (NACA 4-series, CST, ARA-D) gets its own numbers — and a cambered
    /// (curved) section is genuinely stiffer than a flat one, because the
    /// curved mean line spreads area either side of the centroid.
    fn section_shape_factors(&self, n: usize) -> SectionShape {
        let (xl, yl, xu, yu) = self.get_shape_points(n);
        if n < 2 {
            return SectionShape::default();
        }
        // The section outline: upper surface LE -> TE, then the lower
        // surface back TE -> LE.  Polygon mass moments (shoelace): the
        // signed per-edge cross products carry the winding, so the
        // results are consistent and only need an absolute value at the
        // end.  `i_chord` starts as the moment about the chord line (y = 0)
        // and is moved to the centroid below; `i_thick` is
        // the moment about the thickness axis through the area centroid
        // (edgewise bending, unaffected by camber).
        let m = 2 * n;
        let vert = |k: usize| -> (f64, f64) {
            if k < n {
                (xu[k], yu[k])
            } else {
                (xl[m - 1 - k], yl[m - 1 - k])
            }
        };
        let mut area = 0.0;
        let mut cx_sum = 0.0;
        let mut cy_sum = 0.0;
        let mut i_chord = 0.0;
        let mut i_thick = 0.0;
        for k in 0..m {
            let (x1, y1) = vert(k);
            let (x2, y2) = vert((k + 1) % m);
            let cross = x1 * y2 - x2 * y1;
            area += 0.5 * cross;
            cx_sum += (x1 + x2) * cross;
            cy_sum += (y1 + y2) * cross;
            i_chord += (y1 * y1 + y1 * y2 + y2 * y2) * cross / 12.0;
            i_thick += (x1 * x1 + x1 * x2 + x2 * x2) * cross / 12.0;
        }
        let (c, t) = (self.chord().abs(), self.chord().abs() * self.thickness().abs());
        if c <= 1.0e-12 || t <= 1.0e-12 || area.abs() <= 1.0e-18 || !area.is_finite() {
            return SectionShape::default();
        }
        let cx = (cx_sum / (6.0 * area)).clamp(0.0, c);
        let i_thick_c = (i_thick - area * cx * cx).abs();
        let cy = cy_sum / (6.0 * area);
        let i_flat_c = (i_chord - area * cy * cy).abs();
        SectionShape {
            i_flat: (12.0 * i_flat_c / (c * t * t * t)).max(1.0e-6),
            i_edge: (12.0 * i_thick_c / (t * c * c * c)).max(1.0e-6),
        }
    }
}

impl FoilLike for Foil {
    fn chord(&self) -> f64 {
        self.chord
    }
    fn thickness(&self) -> f64 {
        self.thickness
    }
    fn trailing_edge(&self) -> f64 {
        self.trailing_edge
    }
    fn modify_chord(&mut self, c: f64) {
        Foil::modify_chord(self, c);
    }
    fn set_trailing_edge(&mut self, te: f64) {
        Foil::set_trailing_edge(self, te);
    }
    fn hash(&self) -> String {
        Foil::hash(&self.polar_section())
    }
    fn polar_section(&self) -> Self {
        Foil::new(1.0, self.thickness)
    }
    fn get_shape_points(&self, n: usize) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
        Foil::get_shape_points(self, n)
    }
    fn get_points(&self, n: usize, rotation_angle: f64) -> (Vec<[f64; 2]>, Vec<[f64; 2]>) {
        Foil::get_points(self, n, rotation_angle)
    }
    fn get_bounding_box(&self, theta: f64) -> (f64, f64, f64, f64) {
        Foil::get_bounding_box(self, theta)
    }
    fn get_max_chord(&self, x_limit: f64, y_limit: f64, theta: f64) -> f64 {
        Foil::get_max_chord(self, x_limit, y_limit, theta)
    }
    fn reynolds(&self, v: f64) -> f64 {
        Foil::reynolds(self, v)
    }
    fn mach(&self, v: f64) -> f64 {
        Foil::mach(self, v)
    }
}

impl FoilLike for Naca4 {
    fn chord(&self) -> f64 {
        self.base.chord
    }
    fn thickness(&self) -> f64 {
        self.base.thickness
    }
    fn trailing_edge(&self) -> f64 {
        self.base.trailing_edge
    }
    fn modify_chord(&mut self, c: f64) {
        self.base.modify_chord(c);
    }
    fn set_trailing_edge(&mut self, te: f64) {
        self.base.set_trailing_edge(te);
    }
    fn hash(&self) -> String {
        Naca4::hash(self)
    }
    fn polar_section(&self) -> Self {
        let t = polar_grid_thickness(self.base.thickness);
        let mut s = Naca4::new(1.0, t, polar_grid(self.m), polar_grid(self.p));
        s.base.set_trailing_edge(polar_grid_gap(self.base.trailing_edge, t));
        s
    }
    fn get_shape_points(&self, n: usize) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
        Naca4::get_shape_points(self, n)
    }
    fn get_points(&self, n: usize, rotation_angle: f64) -> (Vec<[f64; 2]>, Vec<[f64; 2]>) {
        // NACA4 uses the base Foil's point transforms on its own shape.
        let (xl, yl, xu, yu) = Naca4::get_shape_points(self, n);
        let x0 = 0.67 * (max(&xu) - min(&xu));
        let y0 = 0.0;
        let l = rotate(&xl, &yl, x0, y0, rotation_angle);
        let u = rotate(&xu, &yu, x0, y0, rotation_angle);
        (l, u)
    }
    fn get_bounding_box(&self, theta: f64) -> (f64, f64, f64, f64) {
        let (l, u) = self.get_points(50, theta);
        let mut xs = Vec::with_capacity(100);
        let mut ys = Vec::with_capacity(100);
        for p in l.iter().chain(u.iter()) {
            xs.push(p[0]);
            ys.push(p[1]);
        }
        (min(&xs), max(&xs), min(&ys), max(&ys))
    }
    fn get_max_chord(&self, x_limit: f64, y_limit: f64, theta: f64) -> f64 {
        let (x0, x1, y0, y1) = self.get_bounding_box(theta);
        let dy = y1 - y0;
        let dx = x1 - x0;
        let y_scale = y_limit / dy;
        let x_scale = x_limit / dx;
        self.base.chord * x_scale.min(y_scale)
    }
    fn reynolds(&self, v: f64) -> f64 {
        self.base.reynolds(v)
    }
    fn mach(&self, v: f64) -> f64 {
        self.base.mach(v)
    }
}

/// NACA 4-series foil: `m` max camber (fraction of chord), `p` position of
/// max camber (fraction of chord from the LE).
#[derive(Debug, Clone)]
pub struct Naca4 {
    pub base: Foil,
    pub m: f64,
    pub p: f64,
}

impl Naca4 {
    pub fn new(chord: f64, thickness: f64, m: f64, p: f64) -> Self {
        Self {
            base: Foil::new(chord, thickness),
            m,
            p,
        }
    }

    /// The polar cache key: camber, camber position and thickness on the
    /// 0.01 grid, and the trailing-edge gap — the parameters of [`FoilLike::polar_section`].
    pub fn hash(&self) -> String {
        let s = self.polar_section();
        let gap = s.base.trailing_edge;
        format!("{:5.2},{:5.2},{:5.2},{:5.2}", s.m, s.p, s.base.thickness, gap)
    }

    /// Shape points scaled by chord; NACA report 460 with cosine spacing.
    /// Returns (xl, yl, xu, yu), lower and upper, both LE -> TE.
    pub fn get_shape_points(&self, n: usize) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
        let n5 = n * 5;
        let t = self.base.thickness;
        let p = self.p;
        let m = self.m;

        let beta: Vec<f64> = (0..n5)
            .map(|i| std::f64::consts::PI * i as f64 / (n5 - 1) as f64)
            .collect();
        let x: Vec<f64> = beta.iter().map(|b| (1.0 - b.cos()) / 2.0).collect();
        let y_offset: Vec<f64> = (0..n5)
            .map(|i| self.base.trailing_edge / 2.0 * i as f64 / (n5 - 1) as f64)
            .collect();

        let yt: Vec<f64> = x
            .iter()
            .zip(y_offset.iter())
            .map(|(xi, yo)| {
                5.0 * t
                    * (0.2969 * xi.sqrt() - 0.1260 * xi - 0.3516 * xi * xi + 0.2843 * xi.powi(3)
                        - 0.1036 * xi.powi(4))
                    + yo
            })
            .collect();

        let yc: Vec<f64> = x
            .iter()
            .map(|xi| {
                if *xi > p {
                    (m / ((1.0 - p) * (1.0 - p))) * (1.0 - 2.0 * p + 2.0 * p * xi - xi * xi)
                } else {
                    (m / (p * p)) * (2.0 * p * xi - xi * xi)
                }
            })
            .collect();

        let dyc: Vec<f64> = x
            .iter()
            .map(|xi| {
                if *xi > p {
                    (2.0 * m * (p - xi)) / ((p - 1.0) * (p - 1.0))
                } else {
                    m * (2.0 * p - 2.0 * xi) / (p * p)
                }
            })
            .collect();

        let theta: Vec<f64> = dyc.iter().map(|d| d.atan()).collect();

        let xu: Vec<f64> = x
            .iter()
            .zip(yt.iter().zip(theta.iter()))
            .map(|(xi, (yti, th))| xi - yti * th.sin())
            .collect();
        let yu: Vec<f64> = yc
            .iter()
            .zip(yt.iter().zip(theta.iter()))
            .map(|(yci, (yti, th))| yci + yti * th.cos())
            .collect();
        let xl: Vec<f64> = x
            .iter()
            .zip(yt.iter().zip(theta.iter()))
            .map(|(xi, (yti, th))| xi + yti * th.sin())
            .collect();
        let yl: Vec<f64> = yc
            .iter()
            .zip(yt.iter().zip(theta.iter()))
            .map(|(yci, (yti, th))| yci - yti * th.cos())
            .collect();

        let c = self.base.chord;
        (
            xl.iter().step_by(5).map(|v| v * c).collect(),
            yl.iter().step_by(5).map(|v| v * c).collect(),
            xu.iter().step_by(5).map(|v| v * c).collect(),
            yu.iter().step_by(5).map(|v| v * c).collect(),
        )
    }
}

impl std::fmt::Display for Naca4 {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "ch={}, te={:4.3}, NACA{:02}{:02}{:2}",
            self.base.chord,
            self.base.trailing_edge,
            (self.m * 100.0) as i32,
            (self.p * 10.0) as i32,
            (self.base.thickness * 100.0) as i32
        )
    }
}

/// A CST (Kulfan) foil: the shape is defined by rust-foil's canonical
/// `KulfanParams` (unit-chord, 8 weights per side + LEM + TE), scaled by
/// the chord.  This is the design-loop entry point for the CST
/// parametrization: a station foil is the default 18-parameter shape,
/// optionally re-thicknessed (weights scaled linearly) and cambered (LEM
/// weight set) to match the design's radial laws.
#[derive(Debug, Clone)]
pub struct Cst {
    pub base: Foil,
    pub params: rust_foil::KulfanParams,
}

impl Cst {
    /// Max thickness (fraction of chord) of a unit-chord params shape.
    fn max_thickness(params: &rust_foil::KulfanParams) -> f64 {
        let mut tmax = 0.0f64;
        for i in 0..2000 {
            let x = i as f64 / 1999.0;
            tmax = tmax.max(params.upper_y(x) - params.lower_y(x));
        }
        tmax
    }

    /// Max of the LEM mode `x·(1−x)^(n+0.5)` — the camber contribution of a
    /// unit LEM weight when the shape weights are antisymmetric.
    fn lem_max(params: &rust_foil::KulfanParams) -> f64 {
        let n = params.upper_weights.len();
        let mut m = 0.0f64;
        for i in 0..2000 {
            let x = i as f64 / 1999.0;
            m = m.max(x * (1.0 - x).powf(n as f64 + 0.5));
        }
        m
    }

    pub fn new(chord: f64, params: rust_foil::KulfanParams) -> Self {
        let thickness = Self::max_thickness(&params);
        Self {
            base: Foil::new(chord, thickness),
            params,
        }
    }

    /// The AeroSandbox-default CST section (symmetric, ~15.4% thick).
    pub fn default(chord: f64) -> Self {
        Self::new(chord, rust_foil::KulfanParams::default())
    }

    /// A NACA 4/5-digit section as CST parameters (via rust-foil's fit).
    /// Returns the section name alongside the foil.
    pub fn from_naca(chord: f64, code: u32) -> Option<(Self, String)> {
        let (params, name) = rust_foil::KulfanParams::from_naca(code, false)?;
        Some((Self::new(chord, params), name))
    }

    /// Scale all shape weights so the max thickness becomes `t` (fraction of
    /// chord).  Thickness is linear in the weights, so this preserves the
    /// shape proportions.
    pub fn set_thickness(&mut self, t: f64) {
        let t0 = Self::max_thickness(&self.params);
        self.base.set_design_thickness(t);
        if t0 > 0.0 {
            self.scale_weights(self.base.thickness / t0);
        }
    }

    fn scale_weights(&mut self, s: f64) {
        for w in self.params.upper_weights.iter_mut() {
            *w *= s;
        }
        for w in self.params.lower_weights.iter_mut() {
            *w *= s;
        }
    }

    /// Bring the shape parameters in line after `base` changed from
    /// thickness `t_old`.
    fn follow_base(&mut self, t_old: f64) {
        if self.base.thickness != t_old && t_old > 0.0 {
            self.scale_weights(self.base.thickness / t_old);
        }
        self.params.te_thickness = self.base.trailing_edge;
    }

    /// Set the max camber to `m` (fraction of chord) via the leading-edge
    /// weight.  Exact when the shape weights are antisymmetric (upper = −
    /// lower, the default and NACA-symmetric cases); otherwise approximate.
    pub fn set_camber(&mut self, m: f64) {
        let lem = Self::lem_max(&self.params);
        self.params.leading_edge_weight = if lem > 0.0 { m / lem } else { 0.0 };
    }

    /// Max camber (fraction of chord) — the inverse of [`set_camber`], with
    /// the same exactness caveat.
    pub fn camber(&self) -> f64 {
        self.params.leading_edge_weight * Self::lem_max(&self.params)
    }

    /// Hash of the unit-chord shape: all parameters at 6 decimals, and the
    /// trailing-edge gap on its grid (see [`FoilLike::polar_section`]).
    /// Chord-independent, so a chord scale change reuses the same cached
    /// polar for the same Reynolds bucket.
    pub fn hash(&self) -> String {
        let mut s = String::new();
        for w in self
            .params
            .upper_weights
            .iter()
            .chain(self.params.lower_weights.iter())
        {
            s.push_str(&format!("{:.6},", w));
        }
        s.push_str(&format!(
            "{:.6},{:.6},{:.6},{:.2}",
            self.params.leading_edge_weight,
            self.params.n1,
            self.params.n2,
            polar_grid_gap(self.base.trailing_edge, self.base.thickness)
        ));
        s
    }

    /// Shape points scaled by the chord: returns (xl, yl, xu, yu), lower
    /// and upper, each running LE -> TE at `n` cosine-spaced stations
    /// (the same convention as `Naca4::get_shape_points`).
    pub fn get_shape_points(&self, n: usize) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
        let x: Vec<f64> = (0..n)
            .map(|i| 0.5 * (1.0 - (std::f64::consts::PI * i as f64 / (n - 1) as f64).cos()))
            .collect();
        let c = self.base.chord;
        let xu: Vec<f64> = x.iter().map(|xi| xi * c).collect();
        let yu: Vec<f64> = x.iter().map(|xi| self.params.upper_y(*xi) * c).collect();
        let xl = xu.clone();
        let yl: Vec<f64> = x.iter().map(|xi| self.params.lower_y(*xi) * c).collect();
        (xl, yl, xu, yu)
    }
}

impl std::fmt::Display for Cst {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "ch={}, te={:4.3}, CST t={:4.2}",
            self.base.chord, self.base.trailing_edge, self.base.thickness
        )
    }
}

impl FoilLike for Cst {
    fn chord(&self) -> f64 {
        self.base.chord
    }
    fn thickness(&self) -> f64 {
        self.base.thickness
    }
    fn trailing_edge(&self) -> f64 {
        self.base.trailing_edge
    }
    fn modify_chord(&mut self, c: f64) {
        let t = self.base.thickness;
        self.base.modify_chord(c);
        self.follow_base(t);
    }
    fn set_trailing_edge(&mut self, te: f64) {
        let t = self.base.thickness;
        self.base.set_trailing_edge(te);
        self.follow_base(t);
    }
    fn hash(&self) -> String {
        Cst::hash(self)
    }
    fn polar_section(&self) -> Self {
        // Keep the current thickness: with a smaller gap the section would
        // fall back to the design thickness.
        let t = self.base.thickness;
        let mut s = self.clone();
        s.base = Foil::new(1.0, t);
        s.set_trailing_edge(polar_grid_gap(self.base.trailing_edge, t));
        // The shape exactly as the hash names it.
        let p = &mut s.params;
        for w in p.upper_weights.iter_mut().chain(p.lower_weights.iter_mut()).chain([
            &mut p.leading_edge_weight,
            &mut p.n1,
            &mut p.n2,
        ]) {
            *w = (*w * 1.0e6).round() / 1.0e6;
        }
        s
    }
    fn get_shape_points(&self, n: usize) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
        Cst::get_shape_points(self, n)
    }
    fn get_points(&self, n: usize, rotation_angle: f64) -> (Vec<[f64; 2]>, Vec<[f64; 2]>) {
        let (xl, yl, xu, yu) = Cst::get_shape_points(self, n);
        let x0 = 0.67 * (max(&xu) - min(&xu));
        let y0 = 0.0;
        let l = rotate(&xl, &yl, x0, y0, rotation_angle);
        let u = rotate(&xu, &yu, x0, y0, rotation_angle);
        (l, u)
    }
    fn get_bounding_box(&self, theta: f64) -> (f64, f64, f64, f64) {
        let (l, u) = self.get_points(50, theta);
        let mut xs = Vec::with_capacity(100);
        let mut ys = Vec::with_capacity(100);
        for p in l.iter().chain(u.iter()) {
            xs.push(p[0]);
            ys.push(p[1]);
        }
        (min(&xs), max(&xs), min(&ys), max(&ys))
    }
    fn get_max_chord(&self, x_limit: f64, y_limit: f64, theta: f64) -> f64 {
        let (x0, x1, y0, y1) = self.get_bounding_box(theta);
        let dy = y1 - y0;
        let dx = x1 - x0;
        let y_scale = y_limit / dy;
        let x_scale = x_limit / dx;
        self.base.chord * x_scale.min(y_scale)
    }
    fn reynolds(&self, v: f64) -> f64 {
        self.base.reynolds(v)
    }
    fn mach(&self, v: f64) -> f64 {
        self.base.mach(v)
    }
}

/// The station foil family: which shape generator a blade element uses.
/// The design loop touches only this type, so switching families is a
/// per-prop choice (`DesignParameters::cst` / `DesignParameters::arad`)
/// instead of a code change.
#[derive(Debug, Clone)]
pub enum FoilFamily {
    Naca4(Naca4),
    Cst(Cst),
    Arad(Arad),
}

impl std::fmt::Display for FoilFamily {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            FoilFamily::Naca4(n) => write!(f, "{}", n),
            FoilFamily::Cst(c) => write!(f, "{}", c),
            FoilFamily::Arad(a) => write!(f, "{}", a),
        }
    }
}

impl FoilFamily {
    /// Set the section thickness to `t` (fraction of chord).  CST sections
    /// are keyed on their exact shape, so theirs is rounded up to the 0.01
    /// grid the other families' polars use; otherwise every chord the design
    /// tries would need polars of its own.
    pub fn set_thickness(&mut self, t: f64) {
        match self {
            FoilFamily::Naca4(n) => n.base.set_design_thickness(t),
            FoilFamily::Cst(c) => c.set_thickness((t * 100.0 - 1.0e-9).ceil() / 100.0),
            FoilFamily::Arad(a) => a.set_thickness(t),
        }
    }
}

impl FoilLike for FoilFamily {
    fn chord(&self) -> f64 {
        match self {
            FoilFamily::Naca4(n) => n.chord(),
            FoilFamily::Cst(c) => c.chord(),
            FoilFamily::Arad(a) => a.chord(),
        }
    }
    fn thickness(&self) -> f64 {
        match self {
            FoilFamily::Naca4(n) => n.thickness(),
            FoilFamily::Cst(c) => c.thickness(),
            FoilFamily::Arad(a) => a.thickness(),
        }
    }
    fn trailing_edge(&self) -> f64 {
        match self {
            FoilFamily::Naca4(n) => n.trailing_edge(),
            FoilFamily::Cst(c) => c.trailing_edge(),
            FoilFamily::Arad(a) => a.trailing_edge(),
        }
    }
    fn modify_chord(&mut self, c: f64) {
        match self {
            FoilFamily::Naca4(n) => n.modify_chord(c),
            FoilFamily::Cst(cst) => cst.modify_chord(c),
            FoilFamily::Arad(a) => a.modify_chord(c),
        }
    }
    fn set_trailing_edge(&mut self, te: f64) {
        match self {
            FoilFamily::Naca4(n) => n.set_trailing_edge(te),
            FoilFamily::Cst(c) => c.set_trailing_edge(te),
            FoilFamily::Arad(a) => a.set_trailing_edge(te),
        }
    }
    fn hash(&self) -> String {
        match self {
            FoilFamily::Naca4(n) => n.hash(),
            FoilFamily::Cst(c) => c.hash(),
            FoilFamily::Arad(a) => a.hash(),
        }
    }
    fn polar_section(&self) -> Self {
        match self {
            FoilFamily::Naca4(n) => FoilFamily::Naca4(n.polar_section()),
            FoilFamily::Cst(c) => FoilFamily::Cst(c.polar_section()),
            FoilFamily::Arad(a) => FoilFamily::Arad(a.polar_section()),
        }
    }
    fn get_shape_points(&self, n: usize) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
        match self {
            FoilFamily::Naca4(f) => f.get_shape_points(n),
            FoilFamily::Cst(c) => c.get_shape_points(n),
            FoilFamily::Arad(a) => a.get_shape_points(n),
        }
    }
    fn get_points(&self, n: usize, rotation_angle: f64) -> (Vec<[f64; 2]>, Vec<[f64; 2]>) {
        match self {
            FoilFamily::Naca4(f) => f.get_points(n, rotation_angle),
            FoilFamily::Cst(c) => c.get_points(n, rotation_angle),
            FoilFamily::Arad(a) => a.get_points(n, rotation_angle),
        }
    }
    fn get_bounding_box(&self, theta: f64) -> (f64, f64, f64, f64) {
        match self {
            FoilFamily::Naca4(f) => f.get_bounding_box(theta),
            FoilFamily::Cst(c) => c.get_bounding_box(theta),
            FoilFamily::Arad(a) => a.get_bounding_box(theta),
        }
    }
    fn get_max_chord(&self, x_limit: f64, y_limit: f64, theta: f64) -> f64 {
        match self {
            FoilFamily::Naca4(f) => f.get_max_chord(x_limit, y_limit, theta),
            FoilFamily::Cst(c) => c.get_max_chord(x_limit, y_limit, theta),
            FoilFamily::Arad(a) => a.get_max_chord(x_limit, y_limit, theta),
        }
    }
    fn reynolds(&self, v: f64) -> f64 {
        match self {
            FoilFamily::Naca4(f) => f.reynolds(v),
            FoilFamily::Cst(c) => c.reynolds(v),
            FoilFamily::Arad(a) => a.reynolds(v),
        }
    }
    fn mach(&self, v: f64) -> f64 {
        match self {
            FoilFamily::Naca4(f) => f.mach(v),
            FoilFamily::Cst(c) => c.mach(v),
            FoilFamily::Arad(a) => a.mach(v),
        }
    }
}

pub(crate) fn min(v: &[f64]) -> f64 {
    v.iter().copied().fold(f64::INFINITY, f64::min)
}

pub(crate) fn max(v: &[f64]) -> f64 {
    v.iter().copied().fold(f64::NEG_INFINITY, f64::max)
}

/// Rotate (x, y) by `theta` around (x0, y0) — the Python `Foil.rotate`.
pub(crate) fn rotate(x: &[f64], y: &[f64], x0: f64, y0: f64, theta: f64) -> Vec<[f64; 2]> {
    x.iter()
        .zip(y.iter())
        .map(|(xi, yi)| {
            let xr = xi - x0;
            let yr = yi - y0;
            [
                xr * theta.cos() + yr * theta.sin(),
                -xr * theta.sin() + yr * theta.cos(),
            ]
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn naca4_symmetry() {
        // A symmetric NACA 0012: upper and lower are mirror images.
        let f = Naca4::new(1.0, 0.12, 0.0, 0.4);
        let (xl, yl, xu, yu) = f.get_shape_points(42);
        assert_eq!(xl.len(), 42);
        for i in 0..42 {
            assert!((xu[i] - xl[i]).abs() < 1e-12, "x mismatch at {}", i);
            assert!((yu[i] + yl[i]).abs() < 1e-12, "y mismatch at {}", i);
        }
        // LE at x=0.  The decimated profile (n*5 points, every 5th kept) ends
        // at the sample before the TE: beta = pi*205/209 -> x = 0.9990965.
        assert!(xu[0].abs() < 1e-12);
        assert!(
            (xu[41] - 0.9990965).abs() < 1e-6,
            "TE sample x = {}",
            xu[41]
        );
    }

    #[test]
    fn hash_is_chord_independent() {
        // The polar cache key must identify the (unit-chord-normalised) shape
        // only, so that scaling the chord reuses the same polar for the same
        // Reynolds bucket.
        let a = Naca4::new(0.010, 0.12, 0.0, 0.4);
        let b = Naca4::new(0.020, 0.12, 0.0, 0.4);
        assert_eq!(a.hash(), b.hash(), "hash must not depend on chord");
        let mut c = Naca4::new(1.0, 0.12, 0.0, 0.4);
        c.modify_chord(0.005);
        assert_eq!(Naca4::new(0.005, 0.12, 0.0, 0.4).hash(), c.hash());
        // A different thickness (shape) must change the hash.
        assert_ne!(Naca4::new(0.01, 0.15, 0.0, 0.4).hash(), a.hash());
    }

    #[test]
    fn foils_sharing_a_hash_share_the_polar_section() {
        // Regression: 9.51% and 10.49% sections share a cache key but were
        // simulated with their own shapes, so the cached polar depended on
        // which one came first.
        fn check<F: FoilLike>(a: F, b: F) {
            assert_eq!(a.hash(), b.hash());
            assert_eq!(
                a.polar_section().get_shape_points(42),
                b.polar_section().get_shape_points(42)
            );
        }
        check(Naca4::new(0.02, 0.0951, 0.04, 0.4), Naca4::new(0.013, 0.1049, 0.04, 0.4));
        check(Arad::new(0.02, 0.0951), Arad::new(0.013, 0.1049));
        // Gaps of 2.5% and 3.3% of the chord share a grid value.
        fn gap<F: FoilLike>(mut f: F, te: f64) -> F {
            f.set_trailing_edge(te);
            f
        }
        check(
            gap(Naca4::new(0.02, 0.10, 0.04, 0.4), 0.00052),
            gap(Naca4::new(0.01, 0.10, 0.04, 0.4), 0.00033),
        );
        check(gap(Arad::new(0.02, 0.10), 0.00052), gap(Arad::new(0.01, 0.10), 0.00033));
        check(gap(Cst::default(0.02), 0.00052), gap(Cst::default(0.01), 0.00033));
        // CST weights are hashed at 6 decimals.
        let mut nudged = Cst::default(0.02);
        nudged.params.upper_weights[2] += 1.0e-8;
        nudged.params.leading_edge_weight += 1.0e-8;
        check(Cst::default(0.02), nudged);
    }

    #[test]
    fn polars_follow_the_trailing_edge_gap() {
        fn check<F: FoilLike>(mut f: F) {
            let closed = f.hash();
            f.set_trailing_edge(0.0002); // 1% of the chord
            assert_ne!(f.hash(), closed);
            assert!((f.polar_section().trailing_edge() - 0.01).abs() < 1.0e-12);
            // The same length on half the chord is twice the share.
            f.modify_chord(0.01);
            assert!((f.polar_section().trailing_edge() - 0.02).abs() < 1.0e-12);
            f.set_trailing_edge(1.0e-6);
            assert_eq!(f.hash(), closed);
        }
        check(Naca4::new(0.02, 0.10, 0.02, 0.4));
        check(Arad::new(0.02, 0.10));
        check(Cst::default(0.02));
        // Never thicker than the section, and never beyond the grid.
        assert_eq!(polar_grid_gap(0.055, 0.05), 0.04);
        assert_eq!(polar_grid_gap(0.50, 0.50), 0.20);
    }

    #[test]
    fn sections_are_at_least_as_thick_as_their_trailing_edge() {
        // Regression: a 0.5 mm trailing edge on a 3.2 mm chord, 6% section
        // (0.19 mm) opened towards the back.
        fn check<F: FoilLike>(mut f: F) {
            let (t, te) = (f.thickness(), 0.0005);
            f.set_trailing_edge(te);
            let wide = f.hash();
            for c in [0.0032, 0.0051, 0.0032] {
                f.modify_chord(c);
                assert!(f.thickness() * c >= te - 1.0e-12, "{} at {c}", f.thickness());
                assert!(f.thickness() * c <= te + 0.01 * c, "no thicker than needed");
                assert_ne!(f.hash(), wide, "the polar has to follow the shape");
                // The drawn section (which closes at the nose) agrees.
                let (_, yl, _, yu) = f.get_shape_points(42);
                let drawn = yl.iter().zip(&yu).map(|(l, u)| u - l).fold(0.0, f64::max);
                assert!(drawn >= te - 1.0e-9, "drawn {drawn}");
            }
            // A chord wide enough for the gap gets the design thickness back.
            f.modify_chord(0.02);
            assert!((f.thickness() - t).abs() < 1.0e-12);
            assert_eq!(f.hash(), wide);
        }
        check(Naca4::new(0.02, 0.06, 0.02, 0.4));
        check(Arad::new(0.02, 0.06));
        let mut cst = Cst::default(0.02);
        cst.set_thickness(0.06);
        check(cst);
    }

    #[test]
    fn trailing_edge_gap_keeps_its_length_when_the_chord_changes() {
        // Regression: the gap was stored as a chord fraction, so shrinking
        // the chord thinned a 0.4 mm trailing edge to as little as 0.02 mm.
        fn gap<F: FoilLike>(f: &F) -> f64 {
            let (_, yl, _, yu) = f.get_shape_points(42);
            yu[41] - yl[41]
        }
        fn check<F: FoilLike>(mut f: F) {
            let te = 0.0004;
            f.set_trailing_edge(te);
            for c in [0.03, 0.01, 0.0, 0.004] {
                f.modify_chord(c);
            }
            // (The last chordwise sample sits just ahead of the TE.)
            let g = gap(&f);
            assert!((g - te).abs() < 0.05 * te, "gap {g} should be {te}");
        }
        check(Naca4::new(0.02, 0.10, 0.0, 0.4));
        check(Cst::default(0.02));
        check(Arad::new(0.02, 0.10));
    }

    #[test]
    fn reynolds_number_uses_the_kinematic_viscosity() {
        let re = Foil::new(0.1, 0.1).reynolds(15.11);
        assert!((re - 1.0e5).abs() < 1.0e-6, "Re {re}");
    }

    #[test]
    fn naca4_max_thickness() {
        // NACA 0012 has max HALF-thickness 0.06 (full 0.12) near x=0.3.
        let f = Naca4::new(1.0, 0.12, 0.0, 0.4);
        let (_xl, _yl, xu, yu) = f.get_shape_points(42);
        let max_y = max(&yu);
        assert!((max_y - 0.06).abs() < 0.002, "max half thickness {}", max_y);
        let idx = argmax(&yu);
        let x_at_max = xu[idx];
        assert!((x_at_max - 0.3).abs() < 0.05, "x at max {}", x_at_max);
    }

    #[test]
    fn cambered_foil_lifts() {
        // A cambered foil (m=0.06, p=0.4) has max camber near x=p.
        let f = Naca4::new(1.0, 0.15, 0.06, 0.4);
        let (_xl, yl, _xu, yu) = f.get_shape_points(42);
        let mean: Vec<f64> = (0..42).map(|i| (yu[i] + yl[i]) / 2.0).collect();
        let idx = argmax(&mean);
        let camber = mean[idx];
        assert!((camber - 0.06).abs() < 0.01, "max camber {}", camber);
    }

    #[test]
    fn shape_factors_match_the_airfoil_integrals() {
        // NACA 0012 (symmetric, unit chord): I about the chord line is
        // 0.473x the rectangle c t^3/12; about the thickness axis 0.454x
        // t c^3/12 (independent numeric integration reference).
        let f = Naca4::new(1.0, 0.12, 0.0, 0.4);
        let s = f.section_shape_factors(1000);
        assert!((s.i_flat - 0.4706).abs() < 5.0e-3, "flat {}", s.i_flat);
        assert!((s.i_edge - 0.4442).abs() < 5.0e-3, "edge {}", s.i_edge);
    }

    #[test]
    fn camber_raises_the_flatwise_factor() {
        // A curved section is stiffer than a flat one, but only by what its
        // mean line spreads about the centroid.  Regression: the moment was
        // taken about the chord line, which credited the centroid's offset
        // too (1.3 at 6% camber).  References: independent strip integration.
        let factors = |t: f64, m: f64| Naca4::new(1.0, t, m, 0.4).section_shape_factors(1000);
        let flat = factors(0.12, 0.0);
        let curved = factors(0.12, 0.06);
        for (s, want) in [(factors(0.12, 0.02), 0.486), (factors(0.12, 0.04), 0.525), (curved, 0.590)] {
            assert!(s.i_flat > flat.i_flat);
            assert!((s.i_flat - want).abs() < 0.015, "flat factor {} vs {want}", s.i_flat);
        }
        // The edgewise factor barely moves with camber (the mean line
        // stays along the chord; normal-offset construction shifts it by
        // ~1% here).
        assert!(
            (curved.i_edge - flat.i_edge).abs() < 2.0e-2,
            "edge {} vs {}",
            curved.i_edge,
            flat.i_edge
        );
    }

    #[test]
    fn shape_factors_are_chord_and_thickness_scale_independent() {
        // The factor is a shape property: it must not depend on the chord
        // scale, nor (for self-similar thickness shapes like the NACA
        // 4-series) on t/c.
        let a = Naca4::new(0.10, 0.12, 0.0, 0.4).section_shape_factors(1000);
        let b = Naca4::new(1.0, 0.12, 0.0, 0.4).section_shape_factors(1000);
        assert!((a.i_flat - b.i_flat).abs() < 1.0e-9);
        assert!((a.i_edge - b.i_edge).abs() < 1.0e-9);
        let thin = Naca4::new(1.0, 0.06, 0.0, 0.4).section_shape_factors(1000);
        assert!((thin.i_flat - b.i_flat).abs() < 5.0e-3, "t/c scaling {}", thin.i_flat);
    }

    #[test]
    fn degenerate_section_falls_back_to_the_rectangle() {
        // Zero thickness: no shape to measure; the rectangle factor keeps
        // the sizing well defined.
        let f = Naca4::new(1.0, 0.0, 0.0, 0.4);
        let s = f.section_shape_factors(100);
        assert_eq!(s.i_flat, 1.0);
        assert_eq!(s.i_edge, 1.0);
    }

    fn argmax(v: &[f64]) -> usize {
        let mut bi = 0;
        let mut bv = f64::NEG_INFINITY;
        for (i, x) in v.iter().enumerate() {
            if *x > bv {
                bv = *x;
                bi = i;
            }
        }
        bi
    }

    #[test]
    fn trailing_edge_gap() {
        // With a trailing-edge setting, upper/lower TE are separated by
        // 2*yt*cos(theta) at the last decimated sample (beta = pi*205/209):
        // yt = 0.75*P(0.9991) + te/2*(205/209) = 0.049205, cos(theta)=0.98062.
        let mut f = Naca4::new(0.1, 0.15, 0.06, 0.4);
        f.base.set_trailing_edge(0.01);
        let (_xl, _yl, _xu, yu) = f.get_shape_points(42);
        let (_xl2, yl2, _xu2, _yu2) = f.get_shape_points(42);
        let te_gap = yu[41] - yl2[41];
        assert!((te_gap - 0.0096509).abs() < 1e-5, "te gap {}", te_gap);
    }

    #[test]
    fn hash_format() {
        let f = Naca4::new(0.1, 0.15, 0.06, 0.4);
        f.hash();
        // hash is stable across instances
        let g = Naca4::new(0.2, 0.15, 0.06, 0.4);
        assert_eq!(f.hash(), g.hash());
    }

    #[test]
    fn cst_default_shape() {
        // Default params: upper = −lower = 0.2·ones(8) → y = ±0.2·√x(1−x),
        // max thickness 0.4·√(1/3)·(2/3) ≈ 0.154 at x = 1/3.
        let f = Cst::default(1.0);
        assert!(
            (f.thickness() - 0.154).abs() < 2.0e-3,
            "thickness {}",
            f.thickness()
        );
        let (xl, yl, xu, yu) = f.get_shape_points(42);
        assert_eq!(xl.len(), 42);
        // Symmetric: upper = −lower at shared stations.
        for i in 0..42 {
            assert!((xu[i] - xl[i]).abs() < 1e-12);
            assert!((yu[i] + yl[i]).abs() < 1e-12);
        }
        // LE at x=0, TE at x=1 (scaled by chord).
        assert!(xu[0].abs() < 1e-12);
        assert!((xu[41] - 1.0).abs() < 1e-12);
    }

    #[test]
    fn cst_thickness_scaling() {
        let mut f = Cst::default(1.0);
        f.set_thickness(0.12);
        assert!((f.thickness() - 0.12).abs() < 1e-12);
        // The re-scaled shape keeps the ~15.4% proportions: same x of max.
        let (_xl, yl, xu, yu) = f.get_shape_points(400);
        let mut tmax = 0.0f64;
        let mut x_at = 0.0;
        for i in 0..400 {
            let t = yu[i] - yl[i];
            if t > tmax {
                tmax = t;
                x_at = xu[i];
            }
        }
        assert!((tmax - 0.12).abs() < 1e-3, "max thickness {}", tmax);
        assert!((x_at - 1.0 / 3.0).abs() < 0.02, "x at max {}", x_at);
    }

    #[test]
    fn cst_camber_mapping() {
        // Default (antisymmetric) shape: camber = LEM weight × max(LEM mode).
        let mut f = Cst::default(1.0);
        f.set_camber(0.02);
        let (_xl, yl, _xu, yu) = f.get_shape_points(400);
        let mut cmax = 0.0f64;
        for i in 0..400 {
            cmax = cmax.max(0.5 * (yu[i] + yl[i]));
        }
        assert!((cmax - 0.02).abs() < 1e-3, "max camber {}", cmax);
    }

    #[test]
    fn cst_from_naca_0012() {
        // NACA 0012 as CST parameters: symmetric, ~12% thick.
        let (f, name) = Cst::from_naca(1.0, 12).expect("NACA 0012 valid");
        assert_eq!(name, "NACA0012");
        assert!(
            (f.thickness() - 0.12).abs() < 2.0e-3,
            "thickness {}",
            f.thickness()
        );
        let (xl, yl, xu, yu) = f.get_shape_points(100);
        for i in 0..100 {
            assert!((yu[i] + yl[i]).abs() < 1e-4, "not symmetric at {}", i);
            assert!((xu[i] - xl[i]).abs() < 1e-12);
        }
    }

    #[test]
    fn cst_hash_is_chord_independent() {
        let a = Cst::default(0.010);
        let b = Cst::default(0.020);
        assert_eq!(a.hash(), b.hash());
        // A different shape (thickness) must change the hash.
        let mut c = Cst::default(1.0);
        c.set_thickness(0.15);
        assert_ne!(c.hash(), a.hash());
    }

    #[test]
    fn foil_family_dispatches() {
        let n = FoilFamily::Naca4(Naca4::new(0.1, 0.12, 0.02, 0.4));
        let c = FoilFamily::Cst(Cst::default(0.1));
        let a = FoilFamily::Arad(Arad::new(0.1, 0.12));
        assert!((n.thickness() - 0.12).abs() < 1e-12);
        assert!((c.thickness() - 0.154).abs() < 2.0e-3);
        assert!((a.thickness() - 0.12).abs() < 1e-12);
        // All produce the (xl, yl, xu, yu) contract.
        assert_eq!(n.get_shape_points(10).0.len(), 10);
        assert_eq!(c.get_shape_points(10).0.len(), 10);
        assert_eq!(a.get_shape_points(10).0.len(), 10);
        // Family switch is chord-independent via modify_chord.
        let mut cc = c.clone();
        cc.modify_chord(0.2);
        assert!((cc.chord() - 0.2).abs() < 1e-12);
        assert!((cc.get_shape_points(10).2[9] - 0.2).abs() < 1e-12);
    }
}
