# Design review: lifting line and propeller optimisation

Reviewed at commit `9a5e518`: `lift_line.rs`, the lifting-line path of
`prop.rs`, `optimize.rs`, and the section and motor models they use.  Revised
2027-01-01 after [`REVIEW.md`](REVIEW.md); the last section lists what changed
and which points were not adopted.

Re-analysing the exported blades reproduces the reported thrust for 14 of the
15 gallery props (`ntm_propdrive_42_48_650kv`, the exception, already carries
an "unverified" warning).  The losses are in what the optimiser may change, how
it searches, and the data it searches on.

| # | Proposal | Evidence so far | Effort |
|---|---|---|---|
| 1 | Choose section thickness and camber for aerodynamics | turnigy 86 → 128 N at the same torque | large |
| 2 | Make the optimiser maximise thrust | better blades rejected; +8.5%, +1.2%, −0.8% on three props | medium |
| 3 | Correct the hover wake constant and add tip loss | hover induction 1.52× too strong | medium |
| 4 | Stop failed polars becoming flat plates | all 26 polars above 12% thick and Re 300k unusable | medium |
| 5 | Choose RPM together with the blade | dji: 9% less electrical power at equal thrust | large |

**All figures are model predictions.**  None has been checked against a real
propeller.  The code that produced them is in
[`experiments/design-review/`](experiments/design-review/).

## Order of work

1. **2**: nothing else can be judged while better blades are rejected.
2. **4**, starting with why the sweeps fail.
3. **5a**: independent fixes to motor reporting, Mach warnings and altitude.
4. **3a**: the wake constant and area, which are errors against exact theory.
5. **1**, for cruise props.  Their results barely depend on proposal 3.
6. **3b**: tip loss, checked against measurements.  Hold hover redesigns until
   then.
7. **5b**: the RPM search (dropped, see there).

## Search cost

One warm-cache design round of turnigy takes 21 s on two cores (1083
evaluations), and 29 s with the proposal 2 fixes (950 evaluations, each
needing more solves).  Cold polars dominate: complete cold designs on two cores
mostly exceeded 7 minutes.  The browser build runs on one thread.

- Proposal 2 must stay within about 1.5× today's warm time.
- Proposal 1 adds at most two variables, starting from the best of a coarse
  thickness and camber scan.
- Proposal 5b uses about five RPM points at reduced station count and one
  start, then one full design at the best.  Off by default in the browser.

---

## 1. Choose section thickness and camber for aerodynamics

**Problem.**  The bending law gives the *minimum* thickness, floored at 6% of
chord, and `fit_station` always uses exactly that minimum.  Nothing can choose
a thicker section because it works better.  `rotax_912_uls` and
`turnigy_CA_120` are at 6% from 0.3R outward, deflect only 6% and 12% of what
is allowed, and run at about 10-14° attack, past the stall of so thin a section.

Lift/drag from the project's own polars, near Re 1 million:

| Section | cl 0.6 | cl 0.9 | cl 1.1 |
|---|---|---|---|
| 6% thick, 2% camber (rotax today) | 82 | 48 | not reached |
| 12% thick, 4% camber | 109 | 131 | 132 |

**Test.**  Keep the exported chord and twist shape, change only the section,
and turn the blade to its design torque:

| Prop, wake model | Section | Thrust | Torque (target) | Efficiency |
|---|---|---|---|---|
| turnigy, today's | exported (6%, 0%) | 86.0 N | 14.04 (14.04) Nm | 0.49 |
| | 12%, 4% | **128.2 N** | 14.03 Nm | 0.73 |
| turnigy, proposal 3 | exported | 84.6 N | 14.03 Nm | 0.48 |
| | 12%, 4% | **125.9 N** | 14.04 Nm | 0.72 |
| rotax, today's | exported (6%, 2%) | 826 N | 334.9 (334.9) Nm | 0.54 |
| | 12%, 4% | 1015 N | *312.9 Nm: target not reached* | 0.71 |
| rotax, proposal 3 | exported | 795 N | 334.9 Nm | 0.52 |
| | 12%, 4% | **1031 N** | 334.6 Nm | 0.68 |

Turnigy gains 49% at matched torque under either wake model.  Rotax gains 30%
under the proposal 3 model.  Under today's model pitch alone cannot load it
fully, and its best state runs at 17.6° attack: it also needs more chord.

Expect less on small props: at Re 140k the thickness of a 4% camber section
matters little until about cl 1.1.

**Change.**
- Scan `thickness_floor` over {0.06, 0.09, 0.12} with camber first.  It is only
  a screen: it raises sections below the floor and leaves thicker roots alone.
- Then add minimum thickness/chord at two radii as design variables.
  `fit_station` uses the larger of the bending need and the chosen value.  The
  bending need, and the chord widening when it exceeds 1, always win.
- Search thickness in 1% steps.  NACA and ARA-D polars are keyed on that grid,
  so a continuous search sees flat steps.  CST polars are keyed on exact shape,
  so each new value would cost a sweep; round thickness there too.
- Extend `CAMBER_CANDIDATES` to 0.06.  Choose per-station camber at the lift
  each station carries, from the previous round's circulation and chord
  (`cl = 2Γ/(cV)`), and update it once per round.

**Check.**  Report thrust only where torque matches within 1%.  Define a
station as stalled when its attack angle is past maximum cl on its own polar
(needs a new accessor), and allow none outboard of 0.3R at the design point.
Blade mass would be useful, but needs a density parameter and a mass
calculation that do not exist yet.

## 2. Make the optimiser maximise thrust

**Problem.**
1. **Torque error swamps thrust.**  The objective is `1000*err - thrust`
   (`prop.rs:1399`, `:1553`), in newtons.  A 1% torque error costs 10 N, more
   than the whole thrust of dji_phantom3 (6.6 N).
2. **The torque match is loose.**  Trials reusing the previous attack offset
   are accepted at up to 3% error (`prop.rs:1292`), a penalty of up to 30.  The
   full search has only six bisection steps.
3. **The search starts outside its bounds.**  It starts at full chord
   (`x = 1`) and Nelder-Mead steps 5% upward (`optimize.rs:365`).  All four
   starting points are the same clamped blade; three carry a bound penalty of
   2500.  The first moves escape that penalty and learn nothing about chord.
4. **The attack offset has a wall too.**  `DA_MAX = 0.12` rad stops turnigy
   reaching its torque at full chord, whatever the camber.  `meet_torque` knows
   the target was not reached, but the objective discards that.
5. **Failure is flat.**  Trials with no usable state all score 1000.

**Evidence.**
- 14 of the 15 gallery blades sit at the `tip_chord` cap at 0.75R, where the
  search starts.  That is not evidence of an optimum.
- In turnigy's second round, 4% camber gave 99.8 N at 12.4 Nm.  It lost to 0%
  camber with 81.2 N at 13.2 Nm.  Both missed the 14.05 Nm target with the
  offset at `DA_MAX`, and the ranking picked the one with less thrust for more
  torque.

**Test.**  First design round, against the same round in the gallery logs:

| Prop | Now | Fixed | Change |
|---|---|---|---|
| test_prop | 1.624 N | 1.762 N | +8.5% |
| turnigy_CA_120 | 72.08 N | 72.94 N | +1.2% |
| dji_phantom3 | 7.042 N | 6.983 N | −0.8% |

The gain is uneven, and dji shows that local optima remain.  This fix covered
faults 1-3 only.

**Change.**
- Match torque to 0.2% with a bracketing solver (Brent's method), replacing the
  3% shortcut.  When the target cannot be bracketed, return that explicitly,
  with the closest torque.
- Allow the offset up to each section's own maximum lift instead of a fixed
  `DA_MAX`.  Proposal 1's stall check then says whether chord is what is short.
- Score `thrust / T_ideal - k·err`.  `T_ideal` is the actuator-disk thrust for
  shaft power `P = Q_target·ω`, from `T(u_0 + v_i) = P` and
  `v_i = -u_0/2 + √(u_0²/4 + T/(2ρA))`.
- Take `k` between 1 and 2.  Ideal thrust changes no faster than in proportion
  to torque, so `k ≥ 1` makes shedding torque unprofitable.  `k = 2` still
  ranks the two turnigy blades correctly; a very steep penalty brings the
  present fault back.  Tune it on the gallery.
- In the final choice, any blade that meets its torque beats any that does not.
- Step inward from a bound, and add a mid-range start.
- Grade failed trials, for every kind of rejection: unconverged (needs a
  residual field in `LiftLineResult`), circulation spikes and excess induction.
- Correct the `NelderMead` comment that all optima are interior, and the module
  comment that says trial points are projected onto the bounds.

**Check.**
- Among blades that meet the torque, more thrust always wins.
- Of two blades *short* of the torque, one with more thrust from less torque
  wins (the turnigy pair).
- Out-of-reach blades get finite, ordered scores.
- The best of several starts is stable within 1%.  Log the spread between
  starts as a diagnostic, since separate optima can be real.

## 3. Correct the hover wake constant and add tip loss

> **Update, 2027-01-01.**  3a and 3b were done together, as independent annuli
> with Prandtl's factor on both axial and swirl induction.  Measured propellers
> ([experiments/helical-wake](experiments/helical-wake/README.md)) show why they
> belong together: independent annuli alone miss static power by 9%, with the
> factor by 3.5%, against 4.1% for the old ring stack.  All of these need the
> section drag raised by 40%, which is the subject of
> [RESEARCH.md](RESEARCH.md).  A helical vortex wake was also tried, and was
> worse in hover.  The text below is the original proposal.

### 3a. Constant and area

A stack of rings averages to `B/(2p)` per unit circulation, the same as
`cylinder_gain`.  The code applies `AXIAL_K * STACK_SCALE / 2π = 1.52` times
that.  Computing the matrix directly gives 1.52 for uniform circulation in
tight wakes and 1.00 in loose ones.

`STACK_SCALE = 4.3` came from a 6-station test blade.  `momentum_area` runs
from the first fully loaded *station* to the last *station*, while thrust is
summed over elements reaching half a width past both ends.  The ratio of those
areas is 0.61 with 6 stations and 0.79 with 40.  The constant absorbed the
difference.  Induced velocity relative to momentum theory, both over the full
edge-to-edge area:

| Stations | Today | Exact constant only | Exact constant and edge area |
|---|---|---|---|
| 6 | 1.23 | 0.81 | 1.08 |
| 12 | 1.29 | 0.85 | 1.04 |
| 24 | 1.36 | 0.89 | 1.03 |
| 40 | 1.36 | 0.89 | **1.02** |

Today's error *grows* with refinement, as expected of a constant fitted on a
coarse grid.  Both fixes must land together.

**Change.**
- Use the geometric area between the outer element edges, `edge[0]` to
  `edge[m]`.
- Place stations at element centres, so the elements end at the hub and tip.
  Today the summed widths exceed the span by one element.
- Use `cylinder_gain` at every pitch.  This is a **change of model**: axial
  induction becomes local, that is, annulus momentum theory, with tip loss from
  a factor.  It is justified because it is the exact average of the wake the
  code already assumes (uniform pitch, frozen helix).  The ring stack's extra
  radial coupling comes from replacing that helix with separate rings.
- It also removes `AXIAL_K`, `STACK_SCALE`, the regime blend and the ring
  tables, which are the costly part of `influence()`.  The first guess becomes
  `cylinder_gain` at the pitch of the ideal-disk thrust.
- Rewrite `LIFTING_LINE.md` (introduction, §2, §7, §8) and the module comments,
  which present radial coupling as the reason for this method.

If keeping radial coupling matters more, keep the ring stack with the exact
constant.  The table above was measured that way.

### 3b. Tip loss

The azimuth average assumes many blades; these props have 2-5.  The test
divided axial induction by Prandtl's factor `F` *inside* the influence matrix,
so circulation and forces see the same flow, with the pitch taken from the
previous wake round.

| Prop | `F` at 0.75R | at 0.9R | at the last station |
|---|---|---|---|
| dji_phantom3 (hover) | 0.99 | 0.90 | 0.44 |
| turnigy_CA_120 (25 m/s) | 0.87 | 0.66 | 0.24 |
| rotax_912_uls (45 m/s) | 0.77 | 0.55 | 0.19 |

`F` is closest to 1 in hover, so cruise props feel it most.  This follows from
the formula rather than from a source that states it.  Prandtl replaced the wake
by parallel sheets `2πR·sin φ/B` apart, which gives [1, 2]

    F = (2/π)·acos(e^-f),   f = (B/2)·(R - r)/(R·sin φ)

with φ the flow angle at the tip.  In hover φ is small, so the sheets are close
together, `f` is large and `F` approaches 1.  `F` still falls to zero at the tip
itself: hover has tip loss, but in a narrower band.

**Caveat.**  The theory assumes a lightly loaded rotor whose wake is a rigid
helix that does not contract [1, 2].  A real hover wake contracts strongly, so
the trend is sound but the hover values of `F` are less certain than the table
suggests.  This is one reason 3b is checked against measurements.

The 0.05 floor in the test was never reached, and all 15 gallery blades still
solved.

Swirl was left unchanged.  Whether to divide it by `F` as well needs deciding:
the usual blade-element form applies `F` to both.  Compare with Goldstein's
exact factor for 2 and 3 blades at cruise pitch, where Prandtl's approximation
is weakest: it is reported as sufficiently accurate at high tip speed ratio with
more than two blades [2], and its mismatch with Goldstein is larger for two
blades than for four, mainly near the root [3].

References:

1. S. N. Walker, *Performance and Optimum Design Analysis/Computation for
   Propeller Type Wind Turbines*, PhD thesis, Oregon State University, 1976,
   section 1.5.  <https://ir.library.oregonstate.edu/downloads/9k41zh352>
2. R. E. Wilson, P. B. S. Lissaman and S. N. Walker, *Aerodynamic
   Performance of Wind Turbines*, final report, Oregon State University, June
   1976.  <https://www.osti.gov/servlets/purl/7315651/>
3. R. Modarres and D. A. Peters, *Efficient Solution of Goldstein's Equations
   for Propellers with Application to Rotor Induced-Power Efficiency*,
   Washington University in St. Louis.
   <https://dspace-erf.nlr.nl/bitstreams/9289a577-a8cf-4cc8-84d5-626664bc99b5/download>

Primary sources, cited by the above and not consulted directly: L. Prandtl,
appendix to A. Betz, *Göttinger Nachrichten*, 1919, p. 193; S. Goldstein, "On
the Vortex Theory of Screw Propellers", *Proc. R. Soc. A* 123, 440, 1929.

### Effect

The same exported blades, re-analysed at the same torque.  "3a" is the exact
constant plus edge area; stations were not moved and the ring stack was kept.

| Prop | Today | 3a | 3a + 3b |
|---|---|---|---|
| dji_phantom3 (hover) | 6.62 N | 8.25 N | 7.68 N |
| dys_2814_910kv (hover) | 8.96 N | 10.69 N | 10.09 N |
| multistar_1704_1900kv (hover) | 2.13 N | 2.60 N | 2.44 N |
| ntm_propdrive_28_36 (2 m/s) | 8.07 N | 7.44 N | 7.60 N |
| rotax_912_uls (45 m/s) | 826 N | 823 N | 795 N |

These correct the *prediction*, not the blade.  test_prop redesigned with this
model and the proposal 2 search makes 2.17 N, against 2.08 N for today's blade
in the same model (+4%, both changes together).

**Check.**
- *3a, by theory:* a uniformly loaded blade, without `F`, matches momentum
  theory within 3% at 24 and 40 stations, hover to cruise.  Tighten the two
  actuator-disk tests from 25%, and the sweep test from 0.5-1.5×, to match.
- *3b, by measurement, before any hover blade is redesigned on it:* compare
  static and cruise thrust with a published set (such as the UIUC propeller
  data) or a thrust stand, using a prop whose geometry is known.

## 4. Stop failed polars becoming flat plates

**Problem.**  When a sweep fails, the *whole* polar at that Reynolds number
becomes a flat plate (`cl = 2πα`) plus a thickness drag.  Of 405 polars
simulated for this review:

| Thickness | Unusable |
|---|---|
| up to 12% | 6 of 233 |
| 13-16% | 19 of 49 |
| 17-30% | 53 of 91 |
| over 30% | 28 of 32 |
| **over 12%, above Re 300k** | **26 of 26** |

- Thick sections look bad because they *failed to simulate*, which blocks
  proposal 1 beyond 12%.
- Polars are blended between Reynolds numbers, so one failure spoils its
  neighbour.  A 6%/2% section at Re 100k showed a best L/D of 11, although the
  good polar beside it reaches 48.

**Change, in this order.**
1. **Find the cause.**  rust-foil returns 0 points for ordinary 13-16%
   sections.  Paneling (42 points a side) and the starting solution are the
   first suspects.  Fixing this may make most of step 2 unnecessary.  Bump
   `POLAR_VERSION`, or cached failures will hide the fix.
2. **Fill what still fails**, after all native sweeps for a design finish, so
   the result does not depend on thread timing:
   - Interpolate cl and cd in (log Re, thickness) at the same camber.  Failures
     come in blocks along Re, so same-Re neighbours usually matter most.
   - Beyond the thickest good section, add the *difference* in section drag, so
     a 16% section is not given a 12% section's drag.
   - For a sweep with a hole, blend the filled part into the good points over a
     few degrees.
   - Keep filled polars out of the raw store, or mark them, so they are never
     mistaken for simulations.
3. **Report** the share of thrust carried by filled and flat-plate sections.

This needs a store lookup across thickness, which does not exist today.

**Check.**  Over 95% *native* coverage up to 16% thick, from Re 50k to 2
million, with filled coverage reported separately.  Hide some good polars, fill
them, and compare: L/D should agree within 10%.

## 5. Choose RPM together with the blade

**Problem.**  RPM is fixed at the motor's peak-efficiency point
(`Motor::get_qmax`) before the blade is designed.  That maximises motor
efficiency, not thrust per watt from the battery.

- `ntm_propdrive_42_48_650kv` must absorb 0.24 Nm at 10,600 RPM; its best blade
  absorbs 0.86 Nm (350%).  The motor would carry that load at about 9,980 RPM,
  so the reported operating point cannot occur.
- `silly_plane` turns its tips at 344 m/s, Mach 1.04 with the code's 330 m/s
  speed of sound.  Above Mach 0.97 sections silently become flat plates; below
  it there is no compressibility correction.
- `altitude` is accepted but unused.

**Test.**  Exported blades in the proposal 3 wake model, turned in pitch to
hold thrust constant as RPM falls.  This is **part throttle**: at each RPM the
motor supplies exactly the blade's torque, with `I = Q/Kq + I0`,
`V = n/Kv + I·Rm` and electrical power `V·I`.

| Prop | At design RPM | Best found | Change |
|---|---|---|---|
| dji_phantom3 | 111.7 W at 14.8 V | 101.2 W at 80% RPM, 12.1 V | −9% |
| multistar_1704_1900kv | 40.5 W at 11.0 V | none lower | 0 |
| test_prop | 40.5 W at 11.0 V | none lower | 0 |

So the benefit depends on the prop.  The blades were not redesigned for the
lower RPM.

**Change, 5a: independent fixes.**
- Report the RPM a mismatched blade would settle at, by solving
  `Q_blade(n) = Q_motor(n)` on the full-voltage line
  `n = Kv·(V − (Q/Kq + I0)·Rm)`.  The 9,980 RPM above holds torque constant, so
  it is only an estimate.
- `Motor::get_rpm` ignores voltage, resistance and no-load current.  Correct or
  remove it, along with the golden test that pins it to the Python.
- Warn when helical tip Mach, `√((ΩR)² + u²)/a`, passes 0.7.
- Use a standard atmosphere for `altitude`: density, viscosity and speed of
  sound together, passed to the solver, Reynolds number and Mach number.

**Change, 5b: the search.**  *Dropped on 2027-01-02: the motor's operating torque and RPM
are known, so thrust is maximized at that point.*
- *Most thrust at full voltage:* one variable.  Take RPM along the full-voltage
  line and design each blade to absorb the motor's torque there, so blade and
  motor agree by construction.
- *Least electrical power for a required thrust:* RPM is free and voltage
  follows from the equations above, limited to the battery's.  Matching thrust
  replaces matching torque.  This needs `thrust` to become a real parameter
  again; it is now ignored, with a test that says so.
- Skip the search when `motor_torque` and `motor_RPM` are given (rotax, honda).
- Cap tip Mach at about 0.7, and say so if that makes the design infeasible.
  Apply Prandtl-Glauert only to attached lift below the cap.  It does not
  model drag rise or transonic stall.

**Check.**  Blade and motor torque agree within 1% at every reported point,
including `ntm_propdrive_42_48_650kv`.

---

## Limits of the evidence

- Gallery figures come from the committed YAML files and local design logs.
  Re-running turnigy unmodified reproduced its logged first round exactly.
- The proposal 2 redesigns cover three props and one round each, without
  mechanical re-sizing.
- The proposal 1 test changes the section only.  Chord, twist shape and
  structure were not re-optimised.
- Sections past stall are the least certain part of the model, so the
  *baseline* thrust of rotax and turnigy is uncertain, and with it the exact
  size of the gain.

## Response to the review

**Corrected.**
- *Proposal 1's trim stopped at the pitch limit*, as the review suspected.  At
  matched torque turnigy makes 128 N (was 126 N at 5% less torque).  Rotax does
  not reach its torque under today's wake model, so the claim of more thrust
  "at lower torque" is gone.
- *Proposal 3's 1.00 was calculated, not measured.*  Measured, it is 1.02.
- The experiments are now in the repository.
- Also adopted: search cost, `DA_MAX`, the simplex description, the thickness
  grid, the scope of the wake change, root cause before filling, drag
  correction, the voltage law, the atmosphere model and splitting proposal 5.

**Not adopted, or adopted differently.**
- *"Prandtl's factor becomes small at hover pitch."*  It is the reverse: a
  tighter wake brings `F` closer to 1 (table in 3b).
- *A steep torque penalty, or ranking strictly by torque error.*  Neither
  turnigy blade met the torque, and ranking by error is what picked the worse
  one.  The penalty is scaled so that shedding torque never pays.
- *Dropping the "more thrust, less torque wins" test.*  Kept, but limited to
  blades that both fall short.
- *Measuring thrust before any of proposal 3 or 1.*  3a fixes an error against
  an exact result, which theory can check.  Proposal 1's turnigy gain is 49%
  under either wake model.  Measurement gates 3b and hover redesigns.
- *Momentum area from the first loaded element.*  Thrust is summed over every
  element, so the area should match.  The choice matters little: the same
  corrected solve gives 0.99 over the loaded part and 1.02 over the whole.
- *`Motor::get_rpm` is unused.*  Only by the design code; `tests/golden.rs`
  checks it.
- *Chords above the cap come from the design spline.*  That spline is clamped
  to the cap.  The excess appears later, when the exported chord is smoothed
  and rescaled (`prop.rs:1950-2039`), so the export can exceed its own limit
  by up to 6%.
