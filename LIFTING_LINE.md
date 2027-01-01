# The lifting-line method (coupled vortex-lattice propeller design)

How `proply-rs/src/lift_line.rs` models the propeller blade and its wake,
how the circulation is solved, and how the design loop uses the result.
This is the `--lifting-line` / `"lifting_line": true` design mode
(`--bem` / `"bem": true` selects the classic annulus method instead —
see [BEM.md](BEM.md)).

The model is an Adkins–Liebeck-class lifting line.  Each blade carries a
radial distribution of bound circulation; the trailed (helical) wake
induces the axial and tangential velocities at every station, so the
radial stations couple and the finite-span induced loss emerges from the
vortex system itself — no empirical tip-loss factor (that factor belongs
to the [BEM](BEM.md) path).

## 1. The vortex system

### Stations, edges and circulation

The blade is discretised into `m` radial *stations* (element centres)
running hub → tip:

```text
r_i = r_hub + (R − r_hub) · i / (m − 1),     i = 0 … m − 1
```

with boundary (trailed-edge) radii `a_j`, `j = 0 … m` (`edges()`):
`a_0` half an element width inboard of the first station, `a_j` midway
between neighbouring stations, `a_m` half an element width outboard of
the tip.

The bound circulation `Γ(r)` is piecewise-constant: one value `Γ_i` per
station, carried by ONE blade.  Kelvin's theorem sheds trailed vortex
filaments at the edges, with strength equal to the jump in bound
circulation:

```text
dΓ_0 = −Γ_0          (root: circulation starts from zero)
dΓ_j = Γ_{j−1} − Γ_j (j = 1 … m−1)
dΓ_m = Γ_{m−1}       (tip: circulation ends at zero)
```

The model is linear in these trailed strengths: the *influence* of the
wake on a station depends only on the station radii and the blade count
`B`, not on the loading, so it is built once per (radius set, `B`) and
reused across thousands of solves (see §6).

### Hub loss

The bound circulation must vanish where the blade meets the hub (a
full-strength root vortex ring would dominate the innermost stations'
inflow with a near-singular angle).  `hub_loss(r)` is a smoothstep over
the first `HUB_RAMP_FRAC = 0.3` of the span (r_hub → R), and it scales
the circulation *target*:

```text
Γ_i = f_i · ½ c_i V_i cl_i,     f_i = hub_loss(r_i) ∈ [0, 1]
```

The design side additionally ramps the *prescribed attack angle* to zero
over the innermost `ROOT_UNLOAD_FRAC = 0.22` of the span
(`root_unload_ramp`, prop.rs) so the discrete root rings never form.

### Tangential (swirl) induction

The azimuth-averaged trailed sheet induces the tangential velocity

```text
v_i(r) = B · Γ(r) / (4 π r)
```

(the `vdiag` diagonal: `B/(4πr_i) · Γ_i`).  It opposes the rotor, so the
relative tangential speed is `v = ω r − v_i` (verified exactly in the
`swirl_is_b_gamma_over_4pi_r` test).

## 2. Axial induction — the wake model

The axial induced velocity is the *azimuth average* of the trailed
helical wake, and its form depends on the wake's pitch.

### 2.1 The failure of the single rotor-plane ring

An early model replaced every trailed filament with ONE coaxial vortex
ring in the rotor plane, evaluated a small distance downstream
(`WAKE_OFFSET_K · r = 0.1 r`), with a constant prefactor
`AXIAL_K = 2.22` calibrated so a lightly loaded blade's disk-averaged
`ui` matches the actuator-disk value in cruise
(`u_disk = w/2`, `w = −u_0 + √(u_0² + 2T/(ρA))`).

A single ring induces *upwash in the interior of the loaded band*: for
hover-class rotors the innermost stations saw `ui/(ωr) ≈ −0.99` and the
exported twist showed a −34° root washout swinging to +35° — not
prop-like.  The interior upwash is intrinsic to the ring representation
(it survives every circulation shape, ring offset and root-ramp
experiment), which is why it was replaced.

### 2.2 Tight wakes: the turn-stack of ring planes

A trailed helix of radius `a_j`, pitch `p_j = 2π a_j tan φ_j` (see §4 for
the pitch), azimuth-averages into a stack of coaxial ring planes one
pitch apart — the blade sits between turns:

```text
u_i(ρ)  ∝  Σ_j dΓ_j · Σ_{n≥0} K(ρ, a_j, z_n),     z_n = (n + ½) p_j
```

`K(ρ, a, z)` is the axial velocity induced at radius `ρ`, height `z`
above a unit-circulation ring of radius `a`, computed by Biot–Savart over
straight segments (`ring_axial_unit`; 256 segments in the table build)
with a Rankine vortex core of radius `0.15 · (R − r_hub)/m`.  A vortex
cylinder's interior is downwash — the actuator-disk sense — so inboard
stations now see physical slipstream `ui > 0`.

The ring kernels are precomputed once per `Influence` on a log-spaced
`z` table (`N_ZGRID = 72` samples from `0.05 · min(dr)` to
`WAKE_REACH = 25` tip radii); a per-solve stack is then O(m² · planes)
log-interpolated lookups, not fresh Biot–Savart.  Each edge's stack runs
to `WAKE_REACH · R` with at least `WAKE_PLANES_MIN = 24` planes.

### 2.3 Loose wakes: the vortex cylinder

A loose wake has no turns close to the rotor plane, so a stack of rings is a
poor quadrature of it.  Its azimuth average is known in closed form instead:
a semi-infinite helix of pitch `2πh` (`h = u_p / ω`) averages to a
semi-infinite vortex cylinder.  At the rotor plane, where the cylinder
starts, the axial velocity is half that of the infinite one inside, and zero
outside.  Summed over the trailed edges, only the bound circulation at the
station's own radius remains:

```text
u_i(r) = B Γ(r) / (4 π h)          (cylinder_gain)
```

This is annulus momentum theory.  It has no calibration constant, and the
induced flow is never reversed under a lifting blade.
`cylinder_gain_is_the_azimuth_average_of_a_helix` checks it against
Biot–Savart along a helix.

Until 2026-12-31 this branch was the single ring of §2.1, with its interior
upwash.  In cruise it drove the root inflow of `rotax_912_uls` to −31 m/s at
45 m/s airspeed, and the twist, which follows the inflow, ran 42 → 29 → 68 →
46° from the hub outward.  The ring now only supplies the first guess of the
wake solve where the airspeed alone gives no usable pitch.

### 2.4 The regime blend

The two branches are blended on the wake-pitch ratio at the tip edge,

```text
x = p_tip / R = 2 π tan φ_tip · a_m / R ≈ 2 π u_p / (ω R)
```

with a smoothstep (`wake_tightness`) that is 1 (full turn-stack) for
`x ≤ WAKE_LOOSE_LO = 0.9` and 0 (vortex cylinder only) for
`x ≥ WAKE_LOOSE_HI = 1.6`:

```text
per (i, j):  S_ij = STACK_SCALE · Σ_n K̂_ij(z_n)
u_i = tight(x) · AXIAL_K · B/(2π) · Σ_j (S_{i,j+1} − S_{i,j}) · Γ_j
      + (1 − tight(x)) · B/(4πh) · Γ_i
```

The turn-stack branch carries its own hover calibration,
`STACK_SCALE = 4.3`, tuned so a hover plate blade's disk-averaged `ui`
matches the actuator disk (see §7).  Hover-class wakes run
`x ≈ 0.3–0.95` (flywoo sits at the band's lower edge), the cruise
calibration point `x ≈ 2.2`.

## 3. The circulation equation and its solver

With the axial (`u_i`) and tangential (`v_i`) induction known, each
station sees

```text
u = u_0 + u_i          v = ω r − v_i          V = √(u² + v²)
φ = atan2(u, v)        α = prescribed α_i     (clamped to ±ALPHA_MAX = ±0.35 rad)
```

and the circulation must satisfy the lifting-line residual

```text
R_i(Γ) = Γ_i − f_i · ½ c_i V_i cl_i(α_i) = 0,        f_i = hub_loss(r_i)
```

`newton_solve` drives `R → 0` by **damped Newton** with an analytic
dense Jacobian (the axial influence matrix enters as `∂u_i/∂Γ_j = u_mat`,
the swirl as `∂v_i/∂Γ_i = −vdiag_i`), Armijo backtracking line search,
up to 80 iterations and a residual tolerance of 1e-10.  It warm-starts
from a neighbouring converged circulation when one is offered (design
passes solve hundreds of nearby candidates).  Two guards:

- a runaway detector — if a subproblem's induction gain exceeds its
  circulation gain there is no finite fixed point (an over-loaded
  candidate); after 20 iterations with the residual still above 1e-2 the
  solve returns the deterministic *no-induction* circulation instead of a
  diverging iterate;
- polars are nonlinear through stall, which is exactly why a Gauss–Seidel
  fixed point (which limit-cycles here) is not used.

At a fixed pitch (the analysis of the exported blade) a stalling section can
hold Newton in a dip of its residual that never reaches zero.  If Newton
fails there, `bracket_solve` solves the stations in turn, each by bisection
on its own residual, and the result is kept only if every residual closes.

## 4. The wake-pitch fixed point

The stack plane spacing needs the wake pitch `p_j`, i.e. the convection
speed of the wake.  That is the *momentum slipstream of the converged
load*, uniform across the disk and prescribed from the previous round's
thrust — never from pointwise induced velocities:

```text
w    = −u_0 + √(u_0² + 2 T / (ρ A))          (far-wake axial velocity)
u_p  = u_0 + w/2                              (convection at the disk)
tan φ_j = u_p / (ω a_j),                      clamped to [TANP_MIN, TANP_MAX] = [0.02, 1.5]
```

with `ρ = 1.225` and `A` the momentum **loaded annulus**
(`momentum_area`: from the first fully-loaded station — where
`hub_loss = 1`, i.e. outboard of the 30% hub ramp — to the tip; the
hub-loss ramp carries no load, so counting its area would dilute the
hover slipstream ~10%).  The thrust `T` is the inviscid Kutta–Joukowski
closure of the current circulation,

```text
T = B ρ Σ_i Γ_i · (ω r_i − v_i) · dr_i          (v_i = BΓ_i/4πr_i; drag excluded)
```

and `solve_with_influence` alternates: solve circulation with the current
axial matrix → update `T` → update `tanp` → rebuild the matrix, for at
most **4 rounds**, breaking when the thrust changes by less than
`1e-3 · T`.  The circulation is nearly induction-independent (α is
prescribed), so the round converges in 1–2 steps.

> **Invariant (why the fixed point is single-basin):** pitch is
> prescribed ONLY from the disk-integral `T → u_p`.  Pointwise
> `ui → pitch` feedback inside a solve is unstable at tight pitch — it
> has two attractors (a negative-root state and a ~14× oscillation).  Any
> refinement (radially varying slipstream, per-edge pitch) must likewise
> be prescribed from the previous round's converged state, never iterated
> pointwise within a round.

The `u_p = 0.3 m/s` floor only guards the zero-thrust edge of the design
space (feathered descent) against a zero-pitch singularity.

## 5. Forces

With the converged circulation, each station's flow is
`u = u_0 + u_i`, `v = ω r − v_i` (here `v_i = BΓ/4πr` is the swirl), and
its element forces are (per blade, scaled by `B`):

```text
dT_i = B ( ρ Γ_i v_i − ½ ρ V_i c_i cd_i u_i ) dr_i
dQ_i = B ( ρ Γ_i u_i + ½ ρ V_i c_i cd_i v_i ) r_i dr_i
```

— Kutta–Joukowski (lift perpendicular to the relative velocity: thrust
goes with the tangential speed `v`, torque with the axial `u`) minus the
profile-drag projection (`cd` at the solved α, from the same polar
model).  Sanity guards bound the induced velocities entering the force
projection (`v ≥ 0.05 ωr`, `vi ≤ 0.9 ωr`, `ui ≥ −0.9 u_0`); the reported
`u_i`, `v_i`, `φ`, `α` are the unclamped solved flow.  Total thrust and
torque are the sums (this is what the exported performance numbers are;
the `forces_match_blade_element_projection` test pins the projection
against the textbook `½ρV²c(cl cosφ − cd sinφ)` form).

## 6. API and design-loop integration

- `lift_line::solve(stations, n_blades, omega, u_0, fs, seed)` solves one
  operating point (builds the `Influence` first);
- `solve_with_influence(...)` reuses a prebuilt `Influence`
  (`r`, `edge`, legacy kernels `kmat`, the log-z table `kmat_z` +
  `zgrid`, `vdiag`, `n_blades`, `dr`) — the design loop builds it once
  per station set (prop.rs `lift_line_design`) and every geometry
  evaluation reuses it;
- `Station { r, c, alpha }` prescribes the attack angle; the exported
  twist is then `twist = φ + α` (design α from the best-L/D seeds, see
  below), so geometry follows the converged inflow.

`lift_line_design` (prop.rs) drives the actual propeller design:

- the chord is a shape-preserving cubic spline through
  `chord_spline_n` (default 3) control values at hub→tip reference
  radii — those controls are the design variables, capped by the
  geometrically-allowed chord (`tip_chord·R²/r²` capped by blade
  spacing, optionally thinned to a minimum aspect ratio `--ar`);
- camber: an explicit `camber` parameter pins one value, otherwise the
  fixed set `CAMBER_CANDIDATES = {0, 0.02, 0.04}` is scanned plus a
  composed per-station distribution (best local section L/D, smoothed) —
  a continuous camber is avoided because the polar cache hashes camber
  at 0.01 granularity;
- every station's attack-angle seed comes from a best-L/D scan of the
  (cached) polars at the station's Reynolds number, quantised to whole
  degrees and then smoothed (least-squares fit, floored at zero), with
  the root unload applied;
- each candidate geometry is solved with a *common attack offset* `da`,
  matched with Brent's method so the blade absorbs the demanded torque
  `Q_target` at the design RPM within 0.2% (torque is monotone in `da` over
  the attached range).  `da` starts at `DA_MIN = −0.45` rad; upwards each
  station stops at its own section's maximum lift (`attack_limits`), or
  0.12 rad above its best-L/D angle where that section has no simulated
  polar.  A blade that cannot reach the torque is returned as such, in its
  closest usable state (`TorqueMatch`);
- candidates are ranked by `design_score = 1.5 err − T/T_ideal`, with `err`
  the relative torque error beyond the 0.2% tolerance and `T_ideal` the
  thrust of an ideal actuator disk at the same shaft power.  Ideal thrust
  rises no faster than in proportion to torque, so with a weight above 1
  missing the target never pays; a much larger weight would rank blades by
  torque alone.  In the final choice a blade that meets the torque beats
  any that does not;
- the chord search is a Nelder–Mead from the full chord and from a mid-range
  chord, with every simplex vertex inside the bounds;
- circulation and flow sanity filters (`state_defect`) reject candidates
  whose solves left spurious states.  Rejected blades score behind all
  usable ones, ordered by how far their best state is from being usable;
- the exported chord is a smooth fit of the winning one, scaled to settle the
  torque but never up past the chord cap;
- the winning blade's exported geometry is verified by a cold re-solve
  (and a design-branch re-match when the cold state misses), with a
  fallback to the optimizer's warm state when no physical re-solve of
  the exported geometry reaches the target (reported explicitly);
- the exported blade is then analysed as it is exported: smoothing the
  twist moves it off the solved `phi + alpha`, so the same equations are
  solved with the *pitch* prescribed (`alpha = twist − phi`,
  `analyse_with_influence`) and the whole blade is turned by the small
  collective pitch that restores the design torque (`trim_pitch`).  The
  reported thrust and torque are this state's; if it has no usable
  solution the summary carries a warning and the optimizer's estimate;
- a solve that did not close (circulation residual or wake pitch,
  `LiftLineResult::converged`) is never adopted as a design;
- `--mech-thickness` sizes the section thickness from the converged
  station loads before the final pass — see
  [MECHANICAL.md](MECHANICAL.md).

## 7. Calibration and tests

All in `lift_line.rs::tests` (plate-polar blades, `cl = 2πα`,
`cd = 1.28 |sin α|`, so the model is what is being tested, not the polars):

| test | what it pins |
|---|---|
| `cylinder_gain_is_the_azimuth_average_of_a_helix` | the loose-wake induction vs Biot–Savart along a helix |
| `cruise_blades_see_no_upwash` | no reversed induced flow, and an inflow angle that falls from hub to tip |
| `bracketing_fallback_finds_newtons_solution` | the stalled-station fallback solves the same equations |
| `biot_savart_ring_matches_closed_form` / `ring_kernel_on_axis_is_one_over_2a` | Biot–Savart discretisation vs the closed form `a²/(2(a²+z²)^{3/2})` |
| `swirl_is_b_gamma_over_4pi_r` | the tangential induction exactly |
| `axial_induction_matches_actuator_disk` | **cruise check**: disk-averaged `ui` over the loaded stations matches `w/2` (25 % band) |
| `hover_axial_induction_matches_actuator_disk` | **hover calibration** (the turn-stack branch, `STACK_SCALE`): same check at `u_0 = 0` (25 % band) |
| `axial_induction_tracks_momentum_across_wake_regimes` | u_0 swept hover → cruise: at every step the disk-averaged `ui` stays within 0.5–1.5× the momentum `w/2` (probes the mid-blend band) |
| `hub_loss_tapers_root_circulation` | circulation vanishes at the root, smoothstep shape |
| `forces_match_blade_element_projection` | element dT/dQ equal the blade-element projection |
| `thrust_survives_the_hover_limit` | the `u → v` projection does not collapse at `u_0 → 0` |
| `doubling_blades_doubles_thrust` | blade-count scaling |
| `analysis_at_the_solved_twist_recovers_the_design_state` | design and fixed-pitch analysis agree |
| `an_unsolvable_blade_is_flagged` | an overloaded blade is not reported as solved |
| `newton_converges_to_zero_residual`, `kernel_does_not_amplify_circulation_steps` | solver and kernel robustness |

## 8. Assumptions and limitations

- **Frozen, azimuth-averaged wake.**  The wake helices are frozen at the
  momentum pitch and azimuth-averaged: no blade-to-blade phase, no
  unsteadiness, no slipstream contraction or turbulent mixing.
- **One momentum scalar.**  The pitch is uniform across the disk (a
  single `u_p`); radially varying slipstream is not modelled (and must
  not be added pointwise inside a solve — see the invariant above).
- **No blade-local tip loss in loose wakes.**  The azimuth average is what
  the blades see only in the limit of many blades.  With few, the induction
  at the blade is higher near the tip (Prandtl's factor), so cruise designs
  are somewhat optimistic there.
- **Two-regime blend.**  The tight branch is calibrated at hover
  (`AXIAL_K · STACK_SCALE`), the loose one is not calibrated; the middle of the blend band is covered by
  the sweep test but is a heuristic mixture of two differently-valid
  models.
- **Root region.**  Inboard of the hub-loss ramp the flow is a model
  construct (unloaded ramp + root-unload of the attack angle); exported
  root twist there is the smooth interior of the outer wake, not a
  physical blade-section loading.
- **Honest hover states.**  Because the interior now sees downwash,
  hover-class designs export lower thrust at the same torque than the
  legacy ring model — the legacy states exceeded the ideal-disk figure
  of merit (FM > 0.9 static) and were unphysical.
