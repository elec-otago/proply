# The blade-element momentum (BEM) method

How `proply-rs` sizes a propeller with classic blade-element momentum
theory, as implemented in `proply-rs/src/blade_element.rs`,
`proply-rs/src/optimize.rs` and the BEM branch of `proply-rs/src/prop.rs`
(ported from the legacy Python `proply`).  This is the `--bem` /
`"bem": true` design mode; the lifting-line alternative is documented
in [LIFTING_LINE.md](LIFTING_LINE.md).

## 1. Idea

The blade is split into radial elements.  Each element is treated as a
2-D airfoil in the local flow (the blade-element side), and the same
element is treated as a streamtube of the actuator-disk momentum balance
(the momentum side).  The induced velocity that makes both sides agree
is the operating state of the element:

- each station's annulus is independent, as in the lifting-line method;
- finite-blade effects enter through an empirical Prandtl tip/hub loss
  factor (no trailed vortex system is computed);
- airfoil polars (`cl(α, Re)`, `cd(α, Re)`) come from simulated XFOIL
  sweeps (rust-foil), cached per (foil, Reynolds) bucket — see
  `proply-rs/src/simulator.rs`.  Sweeps run −20°…+20° (0.5° steps) on a
  log-spaced Reynolds grid (30k … 2M), interpolated in α with a
  shape-preserving cubic (PCHIP); sweeps with a hole wider than 3° in the
  −4°…10° working range are rejected.  Lookups blend across Reynolds
  buckets, with an analytic fallback (flat plate plus the
  thickness drag of a separated section) for failed sweeps and below Re ≈ 10k.
  Transition uses Ncrit 9 throughout (see [RESEARCH.md](RESEARCH.md)).
  Sections are simulated with their blunt trailing edge, its share of the
  chord rounded to a coarse grid (0, 1, 2, 3, 4, 6, 8, 12, 16, 20%).
  `plate_mode` replaces the polars with the analytic `cl = 2πα`, `cd = 1.28 |sin α|` (tests).

## 2. Geometry and the annulus

The blade span is sampled at `radial_steps` stations of spacing `dr ≈
(R − r_hub)/element_count` (so `radial_steps ≈ element_count ·
R/(R − r_hub)`, rounded down; a default `element_count` of 30).  The
design sweeps stations tip → hub and stores them hub → tip.

An element at radius `r` with width `dr` owns the annulus outboard of
its radius, `r → r + dr`:

```text
A(r) = π [ (r + dr)² − r² ] = π (2r + dr) dr
```

The axial velocity at the disk is `u = u_0 + dv` (`dv` the induced axial
velocity; the far wake convects at `u_0 + 2 dv`), and the tangential
flow is `v = ω r (1 − a′)`, with `a′` the tangential induction factor
(swirl at the disk).  The momentum annulus then gives the element
thrust and torque (`d_t`, `d_m`):

```text
dT = 2 ρ A u dv                          = 2 ρ π (2r + dr) dr u dv
dQ = 2 ρ A u a′ ω r²                     = 2 ρ π (2r + dr) dr u a′ ω r²
```

(ρ = 1.225 kg/m³.)  Note these are *momentum* annulus relations — the
reported element loads, the force totals and the efficiency proxy all
use them once `(dv, a′)` is converged.

## 3. The blade-element side

At an element with geometric twist `θ` the local flow angle and attack
angle are

```text
φ = atan( u / v ),        α = θ − φ,        V = √(u² + v²)
```

and the polars give `cl = cl(α, V·c/ν)`, `cd = cd(α, V·c/ν)`.  The
element's Kutta–Joukowski-plus-drag forces, projected onto the annulus
(thrust ∝ cos φ, torque ∝ sin φ), must equal the momentum annulus
forces above.

## 4. The momentum iteration

One map from a state `(dv, a′)` to its momentum-consistent image
(`momentum_step`, `iterate`) equates the two sides:

```text
dv*  = B c V ( cl ωr (1 − a′) − cd u ) / ( 4 π (2r + dr) u )
a′*  = B c V ( cl u + cd ωr (1 − a′) ) / ( 4 π (2r + dr) ω r u )
```

(cancelling `dr` on both sides).  A converged element is a fixed point
`(dv, a′) = (dv*, a′*)`.  Rather than iterating this map (which can
limit-cycle on stall polars), the solver minimises the normalised
residual over `(dv, a′)`:

```text
lsq = ( a′* − a′ )² / (a′ + 0.01)²  +  ( dv* − dv )² / dv²
```

`bem_iterate` minimises `min_func2` (the residual through the map) with
box-constrained Nelder–Mead from `(dv_goal, 0.01)`, bounds
`dv ∈ (0, 3·dv_goal)`, `a′ ∈ (0, 0.3)`; if the best residual is above
0.1 the minimisation retries once (mirroring the Python COBYLA retry).
`BladeElement::bem` runs this per element; a station whose residual
stays above `err ≥ 0.01` is flagged `converged = false` — it keeps its
last induction state and is counted separately rather than silently
zeroed (`Forces::converged / total`, reported in the design summary).

## 5. Designing one element (`optimize_all`)

To design for a target induced velocity `dv_goal` at maximum efficiency,
the free variables are the element's twist `θ`, induced velocities and
chord, solved together over `(θ, dv, a′, chord)`:

```text
objective = momentum-residual(θ, dv, a′)  +  10 · ( (dv* − dv_goal)/(dv* + dv_goal) )²  +  50 · |Q/T|
```

The third term rewards large thrust at fixed torque (equivalently
efficiency, since the operating point fixes `Q·ω`).  Nelder–Mead runs
from five starts (perturbed around the ideal `φ = atan(u/v)` and the
goal state) with bounds

```text
θ     ∈ [ φ − 8°,  φ + 15° ]
dv    ∈ [ dv_goal/2,  2 · dv_goal ]
a′    ∈ [ 0,  0.2 ]
chord ∈ [ 0,  maxchord(r, θ) ]
```

(`maxchord` = the geometrically allowed chord — `tip_chord·R²/r²` capped
by the blade-count spacing — bounded by the foil's chord/depth box), and
the best start is polished with a final Nelder–Mead restart.  The
Nelder–Mead implementation (`NelderMead`, optimize.rs) enforces the box
bounds by quadratic penalty (projection would collapse the simplex),
treats NaN objectives as the worst vertex, and stops early when the
objective's value spread stops falling as the simplex shrinks (the
polar fits make the objective rough below a resolution floor).

## 6. Designing the whole blade (`full_optimize`)

Given a thrust target `T`, the blade is designed as:

1. The disk-average induced velocity from momentum on the *full disk*:

   ```text
   dv_goal = −u_0/2 + √( u_0²/4 + T / (2 ρ π R²) )
   ```

   (`dv_from_thrust`; this is the Froude ideal-disk value `T = 2ρA u dv`
   with `A = πR²`).
2. For every station (tip → hub): the per-station target is the
   disk-average value times the Prandtl tip/hub loss factor
   (`tip_loss`, evaluating `φ` from the uniform `u = u_0 + dv_goal`):

   ```text
   F = F_tip · F_hub
   F_tip = (2/π) acos( exp( −B (R − 0.96 r) / (2 r sin φ) ) )
   F_hub = (2/π) acos( exp( −B (r − 0.95 r_hub) / (2 r sin φ) ) )
   ```

   and the element is designed by `optimize_all` for
   `dv_modified = dv_goal · F`.
3. The station solutions are smoothed into a blade: twist by a degree-4
   polynomial least-squares fit over radius, chord by a Hanning-11
   smooth extended through hub control points and re-sampled through a
   shape-preserving cubic (PCHIP).
4. The finished blade is re-evaluated at the design RPM (`get_forces`):
   every element re-solves its BEM fixed point, and the reported totals
   sum the *converged* stations only, with the coverage
   (`converged/total`) reported.

## 7. Converging onto the operating point

The operating point is the motor's maximum-efficiency (torque, RPM)
pair — from the motor model (`motor.rs`: `Kv` in RPM/V with
`Kq = 30/(π·Kv)`, winding resistance and no-load current; or pinned
directly with `motor_torque` + `motor_RPM` in the JSON).  The design
then absorbs exactly `Q_target` at that RPM:

- the BEM path has no single global offset (unlike the lifting-line
  path, which matches torque with a common attack offset `da`), so it
  iterates the *thrust target* of §6: `bem_design_for_torque` re-runs
  the full `full_optimize` per iteration (up to 30), updating the target
  by a damped power law

  ```text
  T ← T · (Q_target / Q)^damp
  ```

  with damping `damp = 0.8` normally, adapted down toward
  `0.9/elasticity` (clamped to [0.25, 0.8]) from the locally measured
  thrust→torque response, and every step capped at ±25 %;
- the seed comes from momentum theory (`bem_thrust_seed`): hovering,
  `T = ½ (2 ρ A P²)^{1/3}` (the ideal-disk thrust for the shaft power
  `P = Q_target·ω`, halved for a real rotor); in forward flight the
  half-geometric-mean `½ ( (P/u_0)² · T_hover )^{1/3}` blends that with
  the cruise bound `P/u_0`;
- convergence is a relative torque error below 1 %; if no geometry can
  absorb the demanded torque (chord/depth caps limit the loading) the
  closest design is returned with an explicit `warning` (the summary and
  the CLI report it; the gallery keeps such warnings visible in the YAML
  summaries).

## 8. Verification

- Golden tests (`optimize.rs::tests`) compare the momentum equations,
  `dv_from_thrust` and the optimizer against reference values computed
  with numpy/scipy in `build/golden/gen_golden.py`; `bem_iterate` must
  reproduce the scipy SLSQP solution of the same objective.
- Nelder–Mead is exercised on Rosenbrock's valley, on bounded problems
  and on the degenerate corners the design objectives hit (zero chord
  and/or zero `a′` states must stay finite — regression:
  multistar_2209_980kv).
- Prop-level tests (`prop.rs::tests`) design real JSON props and check
  the absorbed torque matches the target (`bem_design_matches_target_torque`
  and siblings), and an unreachable torque target must produce the
  warning path.
- The shipped gallery runs the default lifting-line mode, whose exports
  cold-verify torque to ≤ 0.2 % — see LIFTING_LINE.md §7.

## 9. Assumptions and limitations

- **Independent annuli.**  Radial coupling (tip vortex, spanwise load
  redistribution) is not modelled; it is approximated by the Prandtl
  loss factor, which is why heavily loaded or hover-class rotors are
  better served by the lifting-line mode.
- **Momentum state.**  The accelerating propeller state never breaks
  down in momentum theory, so no turbulent-wake correction is applied in
  the loop.  The Buhl (2005) turbulent-wake `CT` curve (`ct_buhl`,
  `a_buhl`) is implemented as a *tool* only, in the decelerating-disk
  (wind-turbine) convention, for brake-state analysis — deliberately not
  part of the design (see its doc comment in optimize.rs).
- **Station autonomy.**  A station that cannot reach a momentum
  equilibrium is excluded from the totals with its convergence flag —
  read the `converged/total` coverage in a summary before trusting the
  totals.
- The element loads come from the momentum annulus relations, not from
  the direct blade-force projection; `BladeElement::d_t` / `d_m` are the
  momentum forms.  (The lifting-line path instead stores its
  circulation-solve thrust on the elements for the mechanical-thickness
  sizing — see [MECHANICAL.md](MECHANICAL.md).)
