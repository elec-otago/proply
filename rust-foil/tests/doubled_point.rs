// Copyright (c) Tim Molteno tim@elec.ac.nz 2026
//! Outlines whose leading-edge point is given twice, once by each surface.

use rust_foil::XFoil;

/// A NACA 4-digit section (`m` camber, `t` thickness, position 0.4) with a
/// closed trailing edge, `n` cosine-spaced points per side.
fn outline(m: f64, t: f64, n: usize, doubled_le: bool) -> (Vec<f64>, Vec<f64>) {
    let p = 0.4;
    let (mut lower, mut upper) = (Vec::new(), Vec::new());
    for i in 0..n {
        let x = 0.5 * (1.0 - (std::f64::consts::PI * i as f64 / (n - 1) as f64).cos());
        let half = 5.0 * t
            * (0.2969 * x.sqrt() - 0.1260 * x - 0.3516 * x * x + 0.2843 * x.powi(3)
                - 0.1036 * x.powi(4));
        let k = if x < p { p } else { 1.0 - p };
        let camber = if x < p {
            m / (k * k) * (2.0 * p * x - x * x)
        } else {
            m / (k * k) * (1.0 - 2.0 * p + 2.0 * p * x - x * x)
        };
        // Thickness normal to the camber line: on thick cambered sections
        // the upper surface then reaches ahead of the first point.
        let slope: f64 = 2.0 * m / (k * k) * (p - x);
        let (sin, cos) = slope.atan().sin_cos();
        upper.push((x - half * sin, camber + half * cos));
        lower.push((x + half * sin, camber - half * cos));
    }
    (*upper.last_mut().unwrap(), *lower.last_mut().unwrap()) = ((1.0, 0.0), (1.0, 0.0));
    let mut points: Vec<(f64, f64)> = upper.into_iter().rev().collect();
    points.extend(&lower[usize::from(!doubled_le)..]);
    points.into_iter().unzip()
}

fn lift(m: f64, t: f64, doubled_le: bool) -> (f64, bool) {
    let (x, y) = outline(m, t, 70, doubled_le);
    let mut xf = XFoil::new();
    xf.set_show_output(false);
    xf.set_airfoil(&x, &y);
    assert!(xf.has_sharp_te(), "the last trailing-edge point was lost");
    xf.set_reynolds(1.0e6);
    xf.set_max_iter(80);
    let (cl, _, _, _, converged) = xf.a(2.0);
    (cl, converged)
}

#[test]
fn a_doubled_leading_edge_point_does_not_change_the_flow() {
    // Regression: the spline of the first side ran on across the doubled
    // point (a division by zero), and the lift was NaN wherever the leading
    // edge lies past it: every section with 4% camber and 13% thickness or
    // more.  Stripping the point also dropped the last trailing-edge node.
    for (m, t) in [(0.0, 0.12), (0.02, 0.14), (0.04, 0.12), (0.04, 0.14), (0.04, 0.20)] {
        let (single, ok_single) = lift(m, t, false);
        let (doubled, ok_doubled) = lift(m, t, true);
        assert!(ok_single && ok_doubled, "m={m} t={t}: {ok_single} {ok_doubled}");
        // Two-dimensional lift curve: about 0.11 per degree of incidence and
        // of camber (4% camber: zero lift near -4 degrees).
        let thin = 0.11 * (2.0 + 100.0 * m);
        assert!((single / thin - 1.0).abs() < 0.25, "m={m} t={t}: cl {single} vs {thin}");
        assert!((doubled - single).abs() < 0.02, "m={m} t={t}: {doubled} vs {single}");
    }
}

#[test]
fn repeated_points_are_all_stripped() {
    // Regression: of three equal points two stayed, and a doubled end point
    // stopped the spline.
    let (x, y) = outline(0.02, 0.12, 70, false);
    let solve = |x: &[f64], y: &[f64]| {
        let mut xf = XFoil::new();
        xf.set_show_output(false);
        xf.set_airfoil(x, y);
        xf.a(2.0).0
    };
    let want = solve(&x, &y);
    for (at, copies) in [(69, 2), (69, 3), (0, 1), (0, 2), (x.len() - 1, 1), (x.len() - 1, 2)] {
        let (mut x, mut y) = (x.clone(), y.clone());
        for _ in 0..copies {
            x.insert(at, x[at]);
            y.insert(at, y[at]);
        }
        let got = solve(&x, &y);
        assert!((got - want).abs() < 1.0e-9, "{copies} copies of point {at}: {got} vs {want}");
    }
}
