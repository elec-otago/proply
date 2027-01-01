# The lifting-line method

How `proply-rs/src/lift_line.rs` models the propeller blade and its wake,
how the flow is solved, and how the design loop uses the result.
This is the `--lifting-line` / `"lifting_line": true` design mode
(`--bem` / `"bem": true` selects the legacy annulus method instead —
see [BEM.md](BEM.md)).

Each blade carries a radial distribution of bound circulation and trails a
helical vortex sheet.  The sheet's induction is taken as its average around
the circle, which makes every station an independent annulus, and is then
corrected with Prandtl's factor for the finite number of blades.  No constant
is fitted.

Until 2027-01-01 the hover wake was a stack of vortex rings with a fitted
constant.  Section 7 says why it was replaced.

## 1. Stations and circulation

The blade is discretised into `m` radial *stations* from hub to tip:

```text
r_i = r_hub + (R − r_hub) · i / (m − 1),     i = 0 … m − 1
```

Each owns the *element* between the midpoints to its neighbours.  The first and
last stations sit at the hub and the tip and own half an element, so the
elements fill the span exactly (`annuli`).

The bound circulation has one value `Γ_i` per station, carried by ONE blade.
It must vanish where the blade meets the hub.  `hub_loss(r)` is a smoothstep
over the first `HUB_RAMP_FRAC = 0.3` of the span, and scales the circulation:

```text
Γ_i = h_i · ½ c_i V_i cl_i,     h_i = hub_loss(r_i) ∈ [0, 1]
```

The design side additionally ramps the *prescribed attack angle* to zero
over the innermost `ROOT_UNLOAD_FRAC = 0.22` of the span
(`root_unload_ramp`, prop.rs).

## 2. Induced velocities

A semi-infinite helix of pitch `2πh` averages around the circle to a
semi-infinite vortex cylinder.  At the disk, where the cylinder starts, it
induces half the velocity of an infinite one inside its radius and nothing
outside.  Summed over the vortices a blade trails, only the circulation at the
station's own radius remains.  This is annulus momentum theory.

The average is what the blades see only in the limit of many blades.  With few,
the induction at the blades is higher, by Prandtl's factor (`tip_loss`):

```text
F = (2/π) · acos(e^−f),     f = (B/2) · (R − r) / (r · sin φ)
```

with `r` the centre of the element, so that the tip element has a finite `F`.
With `V` the relative speed, `v = ω r − v_i` and `u = u_0 + u_i`:

```text
axial:   u_i (u_0 + u_i) = B Γ v / (4 π r F)
swirl:   v_i             = B Γ / (4 π r F)
```

Multiplied out, each says that the lift on the blades equals the momentum the
annulus gives the air (`each_annulus_balances_momentum`).  `F` divides both, as
is usual in blade-element theory.

A braking station has `Γ < 0`.  Below `−u_0²/4` the axial equation has no
solution: momentum theory ends at `u_i = −u_0/2`, where the wake comes to rest far
downstream.  A station that brakes harder is held there.  It does not balance its
momentum, so the blade is then `closed` but not `converged`: good for bracketing a
solution (`settling_rpm`), not for reporting.

## 3. The solution at a station

Everything above is a function of the inflow angle `φ`:

```text
α = prescribed, or twist − φ                  (clamped to ±ALPHA_MAX = ±0.35 rad)
V = ω r / (cos φ + Γ B / (4 π r F V))         (Γ/V = h ½ c cl)
V sin φ − u_0 − u_i = 0                       the equation to solve
```

`StationProblem::solve` brackets the root and closes it with Brent's method.  A
lifting station turns the inflow up from its unloaded angle `atan(u_0/ωr)`, a
braking one down.  The stations do not affect each other, so there is no matrix,
no starting guess, and nothing that depends on what was solved before.

- **Prescribed attack angle** (design): the root lies between the unloaded
  angle and 90°.
- **Prescribed pitch** (analysis of a finished blade): a stalling section can
  have several solutions.  The search comes down from the angle where the
  section lifts the wrong way, which finds the one with attached flow.

A solve is `converged` when every station closes and the mean swirl at the disk
stays below `SWIRL_MAX = 0.5` of the blade speed: it doubles downstream, and the
wake cannot turn faster than the rotor.  An unconverged result only says how
overloaded the blade is.

## 4. Forces

With each station's flow solved, its element forces are (per blade, scaled by
`B`):

```text
dT_i = B ( ρ Γ_i v − ½ ρ V c_i cd_i u ) dr_i
dQ_i = B ( ρ Γ_i u + ½ ρ V c_i cd_i v ) r_i dr_i
```

— Kutta–Joukowski (lift perpendicular to the relative velocity: thrust
goes with the tangential speed `v`, torque with the axial `u`) minus the
profile-drag projection (`cd` at the solved α, from the same polar
model).  `forces_match_blade_element_projection` pins the projection against
the textbook `½ρV²c(cl cosφ − cd sinφ)` form.

## 5. API and design-loop integration

- `annuli(radii, n_blades)` holds the element widths and centres; the design
  loop builds it once per station set (prop.rs `lift_line_design`);
- `solve_annuli(stations, omega, u_0, fs, annuli)` solves one operating point
  at prescribed attack angles, `analyse_annuli(...)` at prescribed pitch;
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
- under the mechanical thickness law the winner's section is then improved:
  the law only says how thin a section may be, and a thicker one often has
  more lift and less drag.  The design moves to the best of five
  neighbours — minimum thickness ±3% of chord, camber ±2%, or both up — as long as
  the score gains 0.001, up to 18% thickness and 6% camber.  Each
  neighbour gets its own attack-angle limits and a chord search from the
  current one.  A given `camber` is kept;
- every station's attack-angle seed comes from a best-L/D scan of the
  (cached) polars at the station's Reynolds number, quantised to whole
  degrees and then smoothed (least-squares fit, floored at zero), with
  the root unload applied;
- each candidate geometry is solved with a *common attack offset* `da`,
  matched with Brent's method so the blade absorbs the demanded torque
  `Q_target` at the design RPM within 0.2% (torque is monotone in `da` over
  the attached range).  `da` starts at `DA_MIN = −0.45` rad.  Each
  station stops at its own section's zero lift on the way down, so shedding
  load never makes it brake, and at its maximum lift on the way up
  (`attack_range`).  Where the section has no simulated polar these are zero
  and 0.12 rad above its best-L/D angle.  A blade that cannot reach the torque is returned as such, in its
  closest usable state (`TorqueMatch`);
- candidates are ranked by `design_score = 1.5 err − T/T_ideal`, with `err`
  the relative torque error beyond the 0.2% tolerance and `T_ideal` the
  thrust of an ideal actuator disk at the same shaft power.  Ideal thrust
  rises no faster than in proportion to torque, so with a weight above 1
  missing the target never pays; a much larger weight would rank blades by
  torque alone.  A blade that meets the torque or falls short of it beats
  any that exceeds it;
- the chord search is a Nelder–Mead from the full chord and from a mid-range
  chord, with every simplex vertex inside the bounds;
- circulation and flow sanity filters (`state_defect`) reject candidates
  whose solves left spurious states.  Rejected blades score behind all
  usable ones, ordered by how far their best state is from being usable;
- the exported chord is a smooth fit of the winning one, scaled to settle the
  torque but never up past the chord cap;
- the exported chord's attack offset is matched again, since smoothing changed
  the chord; if the smoothed blade has no usable state, the optimizer's is
  exported and the log says so;
- the exported blade is then analysed as it is exported: smoothing the
  twist moves it off the solved `phi + alpha`, so the same equations are
  solved with the *pitch* prescribed (`alpha = twist − phi`,
  `analyse_annuli`) and the whole blade is turned by the small
  collective pitch that restores the design torque (`trim_pitch`).  The
  reported thrust and torque are this state's; if it has no usable
  solution the summary carries a warning and the optimizer's estimate;
- a solve that did not close (`LiftLineResult::converged`) is never adopted as a design;
- `--mech-thickness` sizes the section thickness from the converged
  station loads before the final pass — see
  [MECHANICAL.md](MECHANICAL.md).

## 6. Tests

All in `lift_line.rs::tests` (plate-polar blades, `cl = 2πα`,
`cd = 1.28 |sin α|`, so the model is what is being tested, not the polars):

| test | what it pins |
|---|---|
| `each_annulus_balances_momentum` | axial and angular momentum at every station, hover to cruise, to 1e-6 |
| `results_do_not_depend_on_the_number_of_stations` | thrust and torque at 24 and 40 stations within 1% of 160 |
| `no_blade_beats_the_ideal_disk` | induced power never below the ideal disk's |
| `tip_loss_is_prandtls` | the factor itself |
| `elements_fill_the_span` | element widths add up to the span |
| `cruise_blades_see_no_upwash` | no reversed induced flow, and an inflow angle that falls from hub to tip |
| `windmilling_and_idle_stations_are_solved` | braking and zero-lift stations; one that brakes too hard for momentum theory is not `converged` |
| `hub_loss_tapers_root_circulation` | circulation vanishes at the root, smoothstep shape |
| `forces_match_blade_element_projection` | element dT/dQ equal the blade-element projection |
| `thrust_survives_the_hover_limit` | the projection does not collapse at `u_0 → 0` |
| `doubling_blades_doubles_thrust` | blade-count scaling |
| `analysis_at_the_solved_twist_recovers_the_design_state` | design and fixed-pitch analysis agree |
| `an_unsolvable_blade_is_flagged` | an overloaded blade is not reported as solved |

## 7. Comparison with measured propellers

[experiments/helical-wake](experiments/helical-wake/README.md) compares the
candidate wake models with the UIUC DA4002 and DA4022 propellers.  The numbers
are the mean error in power at the measured thrust, with the section drag
multiplied by 1.4 in every model:

| Model | Static | Forward flight, 18 cases |
|---|---|---|
| This one | 1.6% (4 cases) | 3.2% |
| The ring stack it replaced | 4.9% (the same 4) | 3.9% |
| Helical vortices, no contraction (prototype) | 13.2% (5 cases) | 2.8% |

Two static runs are left out because this model cannot reach their thrust.  No
model reaches that of the DA4002 with 6.75 in pitch.  The two-blade DA4022 is
deeply stalled inboard and peaks at 99.4% of the measured thrust; at its nominal
pitch it is 3.6% low.

The gain over the ring stack is small and may not be significant.  The reasons
for the change are that the ring stack needed a fitted constant, and that its
induced velocity grew from 1.23 to 1.36 times momentum theory between 6 and 40
stations.

That comparison chose the wake model and used polars at `N_crit` 5 below Re
100,000.  With `N_crit` 9 throughout and blunt trailing edges it needs no drag factor: 1.2% at rest
(5 cases, now with the two-blade DA4022) and 4.3% in forward flight (18 cases, on
average 3.5% too little power), against 7.4% and 9.0% before.  What remains is the
subject of [RESEARCH.md](RESEARCH.md).

## 8. Assumptions and limitations

- **Independent annuli.**  A change of loading at one radius does not change the
  flow at another.
- **Frozen, averaged wake.**  No slipstream contraction, no unsteadiness, no
  turbulent mixing.  Contraction in hover raises the inflow near the tip, which
  this model does not show.
- **Prandtl's factor is an approximation**, derived for a lightly loaded rotor
  and a rigid wake.  It is weakest for two blades at high advance ratio.
- **Root region.**  Inboard of the hub-loss ramp the flow is a model
  construct (unloaded ramp + root-unload of the attack angle).
- **Tip region.**  At a prescribed attack angle the inflow angle rises over the
  last few percent of the span, where `F` is small; the exported twist is
  smoothed.
