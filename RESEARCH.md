# Research question: section drag

**How should proply model section drag at Reynolds numbers of 30,000-300,000,
so that it predicts the power of real propellers in forward flight without a
fitted factor?**

## The problem

Turned to the pitch that gives the measured thrust, every wake model needs 9-11%
less power than the UIUC DA4002 and DA4022 propellers do in forward flight
([experiments/helical-wake](experiments/helical-wake/README.md)).  The wake can
hardly be the cause: induced losses are small there, and four different wake
models miss by about the same amount.  Raising the section drag by 40% removes
the average error, but that is a patch, not an explanation.

It matters for design as well as prediction.  Too little drag favours wide
blades and high speeds, and makes every predicted efficiency too good.

## What we know

**1. rust-foil is not the cause.**  With the same settings it gives the same drag
as the original XFOIL 6.99: on average over 15 sections with `N_crit` 5, the same
within 1% from 61,000 to 202,000 and within 5% at 302,000.

**2. The transition setting is a large part of it.**  `N_crit` sets how much a
disturbance must grow before the flow turns turbulent.  Early transition shortens
the laminar separation bubble, and with it the drag.  proply uses 5 up to Re
100,000 and 9 above.  Simulated over measured drag, for 15 thin sections from the
[UIUC low-speed airfoil tests](https://m-selig.ae.illinois.edu/uiuc_lsat.html) at
lift coefficients of 0.2-0.8:

| Re | `N_crit` 5 | `N_crit` 9 |
|---|---|---|
| 61,000 | **0.89** | 1.12 |
| 101,000 | **0.83** | 0.94 |
| 202,000 | 0.98 | **0.97** |
| 302,000 | 1.02 | **0.97** |

Bold is what proply used until 2027-01-01; it now uses 9 throughout.  Single sections scatter by 10-18% around these means.
Experiment 1 below adds 7, 8 and sections held out: the old choice is 22%
low on those at both 61,000 and 101,000, and 9 is within 8% throughout.

**3. The 5 is a workaround for convergence, not a physical estimate.**  It was
lowered because rust-foil often did not converge at 9: on NACA 2406-class sections
none of 81 angles did at Re 15,000 and 30,000.  As physics it has little support.
XFOIL's manual calls 9 the standard value,
for an average wind tunnel, and gives 4-8 for a dirty one.  Mack's formula,
`N = -8.43 - 2.4 ln(Tu)`, gives about 8 for the UIUC tunnel's turbulence of under
0.1% [1, 2].

The wholesale failure is gone in the current rust-foil: NACA 2406 now converges at
21-23 of 23 angles (-3 to 8 degrees) at `N_crit` 9, at every Reynolds number below.
Over twelve NACA sections, 4-18% thick with 0-6% camber:

| Re | `N_crit` 5 | 7 | 9 |
|---|---|---|---|
| 10,000 | 97% | 97% | 98% |
| 15,000 | 98% | 98% | 97% |
| 30,000 | 98% | 98% | 95% |
| 45,000 | 95% | 96% | 91% |
| 60,000 | 99% | 85% | 92% |
| 100,000 | 95% | 95% | 89% |

So convergence no longer forces 5, but it still limits the choice.  At 9 the 4%
thick sections lose up to 9 of 23 angles from 60,000 up (proply already uses 9
above 100,000).  At 7, NACA 4412 lost 16 in a row at 60,000.  These are single
sweeps of one outline; proply retries failed sweeps on two others.  With those
retries the problem is gone: see experiment 1.  Converged does not mean correct:
that is point 2.

**4. It is not all of it.**  Power missing from the prediction, as a share of the
computed profile power, for 71-72 forward-flight runs of six propellers:

| Speed (rpm) | Re at 0.75 R, static | `N_crit` 5 | 7 | 9 |
|---|---|---|---|---|
| 3,000 | 37,000 | 33% | 9% | -16% |
| 4,000 | 49,000 | 41% | 24% | 3% |
| 5,000 | 61,000 | 54% | 40% | 20% |

`N_crit` 9 removes the average error but not the trend: the shortfall grows with
speed by 21-36 points, whatever the setting.

**5. Part of that trend is in the sections too.**  At a fixed `N_crit` the
simulated drag falls faster with Reynolds number than the measured drag does.  At
`N_crit` 9, two sections give 1.35 and 1.54 times the measured drag at 40,000,
1.23 and 1.49 at 61,000, and 1.05 and 1.21 at 101,000.  That is only 2-3 points
per case.

**6. The remaining error follows Reynolds number and loading, not speed or size**
(experiment 4, which replaces the reading of experiment 2).

## Possible causes

| | Cause | For | Against |
|---|---|---|---|
| A | `N_crit` too low | **Confirmed on held-out sections** (experiment 1) | Leaves the trend with speed |
| B | XFOIL's bubble model has the wrong Reynolds trend | Point 5; one E387 study finds the computed bubble too small and the drag too low at Re 60,000 [3] | The average at 61,000 is not too low with `N_crit` 9; **now the best supported**: sections and propellers show the same trend (experiment 4) |
| C | The blades differ from the section: 3D-printed surface, trailing edge 1.1% of chord thick | The thickness is in the published outline [1] | Roughness at Re 6,500 *lowered* power by 5% [4]; the blunt edge changes the drag by under 8% at most of their Reynolds numbers (experiment 3) |
| D | The blades twist or bend under load | Grows with speed | Changes thrust more than power at a given thrust; the pitch needed to match the thrust does not grow with speed |
| E | Rotation changes the boundary layer | Known for stalled inboard sections | Cruise sections are not stalled |
| F | Torque measurement error | Torque is small (the shortfall is 1-3 mN m) | It is not a constant offset: it triples from 3,000 to 5,000 rpm; nor a constant share (experiment 2) |

## Experiments

In order; each is cheap compared with the next.  The scripts of 1-3 exist in
`experiments/section-drag` and `experiments/helical-wake`.  1 to 4 are done; their
results follow the list, with more sections in result 5.

1. **Choose `N_crit` on sections alone.**  Run 7, 8 and 9 on the 15 sections, then
   check the choice on sections of UIUC volume 3, which have not been looked at.
   Include Re 40,000 wherever it was measured.  Count the angles lost as well, with
   proply's own retries, on the thin sections the optimizer picks: a value that
   loses polars can steer the search.  *Settles A, measures B.*
2. **The 5 in and 9 in DA4002.**  Same shape, both measured.  At equal Reynolds
   number the small one turns about three times as fast.  If the error follows
   Reynolds number, the cause is the boundary layer (A, B); if it follows speed or
   load, it is D or F.  *This is the most informative test.*
3. **Blunt trailing edge.**  Simulate SDA1075 with its real blunt trailing edge.
   *Settles half of C.*
4. **Propellers not used so far.**  Repeat with other UIUC blades of known section,
   to see whether the answer holds beyond one airfoil.
5. **Our own blade.**  Print one gallery propeller, measure thrust and torque on a
   stand as printed and again sanded smooth.  *Settles the rest of C for the blades
   proply is used for.*

### Result 1: `N_crit` 9, and convergence allows it

Simulated over measured drag at lift coefficients of 0.2-0.8.  "Held out" are the
clean sections of volume 3 up to 13% thick with outlines not used before: 7 at
Re 61,000, 22 above.

| Re | 5 | 7 | 8 | 9 | held out: 5 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|---|---|
| 61,000 | 0.89 | 0.97 | 1.04 | 1.12 | 0.78 | 0.87 | 0.93 | 1.00 |
| 101,000 | 0.83 | 0.87 | 0.90 | 0.94 | 0.78 | 0.83 | 0.86 | 0.92 |
| 202,000 | 0.98 | 0.95 | 0.96 | 0.97 | 0.89 | 0.90 | 0.92 | 0.95 |
| 302,000 | 1.02 | 0.94 | 0.94 | 0.97 | 0.95 | 0.94 | 0.95 | 0.97 |

On the first 15 sections 8 was the choice, the only value within 10% everywhere.
It failed on the held-out ones, 14% low at 101,000.  9 passes there, and its one
miss is 12% high at 61,000 on the first set.  So 9 is the best of these, but it was
picked after seeing both sets; result 5 tests it on sections not used here.

Lost polars are not an obstacle.  Of 200 sections drawn at random from those the
optimizer simulated for the gallery (5-16% thick, Re 30,000-91,000), none is unusable
by proply's own rule at 5, 7, 8 or 9 when its retries are allowed.  None was under 5%
thick.  What designs would notice at 9 instead of 5: median drag at a lift
coefficient of 0.5 up by 43%, best lift/drag down by 6%, maximum lift unchanged.

### Result 2: Reynolds number is not the whole trend (superseded by result 4)

Missing power over computed profile power, on the 84 DA4002 runs solved at 5, 7 and 8:

| | 5 in, 4,000 rpm | 5,000 | 6,000 | 9 in, 2,000 | 3,000 | 4,000 | 5,000 |
|---|---|---|---|---|---|---|---|
| Re at 0.75 R | 15,000 | 19,000 | 23,000 | 25,000 | 37,000 | 49,000 | 62,000 |
| Tip speed, m/s | 27 | 33 | 40 | 24 | 36 | 48 | 60 |
| `N_crit` 5 | 14% | 19% | 22% | 9% | 29% | 45% | 59% |
| `N_crit` 8 | -7% | -10% | -16% | -21% | -7% | 10% | 26% |

- Fitted on both at `N_crit` 8, the ratio rises by 0.35 per factor e in tip speed (95%
  interval 0.12 to 0.60) and 0.11 in Reynolds number (-0.05 to 0.28).  With 5, 7 and
  9 the speed term is also clear of zero and the Reynolds term hardly or not.
- Blade size fits as well as speed, so the two cannot be told apart.  Against speed:
  within the 5 in runs there is no rise at 8.
- It is not twisting under load in any simple form: the pitch needed to match the
  thrust does not grow with speed on either propeller at 5 to 8.
- At rest, without any model, the 5 in blades have a 2-12% lower figure of merit than
  the 9 in ones at the same Reynolds number.  The pairs are not exact twins: 5x2.65
  has over 2 degrees less twist than 9x4.76.
- No `N_crit` removes the trend.  At 9 the 9 in propeller runs from 14% too much power
  at 2,000 rpm to 2% too little at 5,000.
- **New: lift fails at the lowest Reynolds numbers.**  At 15,000-25,000 a higher
  `N_crit` loses lift: at 9 the 5 in blades need 3 degrees more pitch, and half of the
  runs at Re 23,000 never reach their thrust.  The tested blades therefore do not
  support 9 below about 30,000.  proply simulates no polars there, but its lowest
  one is at 30,000.

### Result 3: the blunt edge is not the cause, but it matters for proply's blades

The published SDA1075 is 1.1% of chord thick at the trailing edge (0.005 in on the 5 in
blade), not 0.75% as stated here before.  Blunt against closed, its drag is 3-8% lower at
Re 37,000-47,000 and 2-8% higher above 70,000, at lift coefficients of 0.3-0.5.  Near
Re 25,000-30,000 the lift curve steepens earlier, and the drag at a given lift drops by up
to 26%.  XFOIL 6.99 agrees.  Over all propellers below, the mean error moves from 11.3% to
10.2%.

proply's own blades are far blunter than that, and its polars closed the edge.  At
0.75 R the gallery has 0.7-9.4% of chord, near the tip up to 15% (LD1510).  A section with
4.7% (SDA1100) loses 15-17% of its best lift/drag at Re 90,000-176,000 and 7% at 58,000,
and gains lift at 30,000.  So small gallery props were predicted for sections they do not have.

**Since 2027-01-02 proply simulates its sections with their edge** (`POLAR_GAPS`).
Of 8,125 polars with gaps of 1-4% of chord, 48 are unusable, almost all on thick root
sections, and of 1,510 with 6-8% below Re 115,000, 45 are.  Thicker edges fail more often,
at high Reynolds numbers nearly always (`blunt_naca.py` makes such sections).
Only one finished gallery design rests on failed
polars: LD1510, whose tip sections are as thick at the edge as anywhere else.

Open: the drag of thick edges is probably still too low.  At zero lift, a gap of 1-8% of
chord adds a seventh to a half of what Hoerner's base-drag formula
`0.135 (h/c) / (cd c/h)^(1/3)` gives, with `h` the gap and `cd` the closed section's drag.
A bluff edge sheds vortices, which a steady solver leaves out.  The formula was not made
for these Reynolds numbers, so measured blunt sections are needed to settle it.

### Result 4: four blade families agree on Reynolds number

Every UIUC propeller whose section is published: DA4002, DA4022 and DA4052 (SDA
sections) and NR640 (Clark Y, 8-37% thick), 5 and 9 in, 2-4 blades, 2,000-10,000 rpm.
454 cases, `N_crit` 9, blunt edges (1% assumed for NR640, whose edge is not published),
mean power error at the measured thrust:

| | 9 in | 5 in |
|---|---|---|
| DA4002 | 5.7% | 10.6% |
| DA4022 | 5.2% | 19.5% |
| DA4052 | 6.7% | 20.3% |
| NR640 | 6.3% | 10.9% |

- 388 cases have a solution.  Mean error 10.2%; above Re 30,000 it is 5.0%, with a mean
  of +1.5%.  Below, far too much power is predicted.  (That is this experiment's own
  simulation: proply simulates nothing below 30,000 and blends into a flat plate.)
- **The answer holds for another section**: NR640 behaves like the others in 9 in.
- **The trend is Reynolds number.**  The NR640 in 5 in reaches 66 m/s at low Reynolds
  number, which the DA4002 could not show.  Above Re 25,000 the missing power rises by
  54% of profile power per factor e in Reynolds number (95% interval 43 to 64) and by 0%
  (-13 to 13) in speed, with loading and blade family allowed for.  With closed edges or
  `N_crit` 7 it is 39-53% and 2-5%.  Size adds nothing either.  If loading and family
  are left out, some fits keep a small speed effect.  This makes causes D and F unlikely.
- **Loading matters too** at `N_crit` 9: lightly loaded blades need more power than
  predicted, heavily loaded ones less.  At `N_crit` 7 this is mostly gone.
- **Wind-tunnel sections show the same trend.**  Below Re 101,000, measured over simulated
  drag rises by 23% per factor e (14 to 31, 23 sections); from 61,000 to 302,000 it rises
  by only 2% (-2 to 6).  So XFOIL's boundary layer explains roughly half of the propellers' trend
  (more, with the data of result 5).

A correction from sections alone (measured over simulated: 0.71 at 39,000, 0.95 at 61,000,
1.09 at 101,000, 1.04-1.06 above) was tried on the propellers without fitting.  It cuts the
DA4002's spread between 2,000 and 5,000 rpm from 18 to 3 points, and the 9 in error from
7.1% to 6.0% (closed edges), but above Re 30,000 it gains nothing (5.6% to 5.8%) and makes
NR640 need 6-10% too little power.  Its effect comes from the value at 39,000, which rests on two sections.
Without that value almost nothing changes.  **Not adopted.**

### Result 5: `N_crit` 9 holds on 42 new sections, and most of the trend is section drag

[SoarTech 8](https://m-selig.ae.illinois.edu/uiuc_lsat/Airfoils-at-Low-Speeds.pdf) [5]
measured its sections in another tunnel (Princeton); volumes 4 and 5 of the UIUC tests add
more.  Clean sections up to 13% thick whose outline was not used before, simulated over
measured drag at lift coefficients of 0.2-0.8 (standard error 0.01-0.05; SD2030 was tested in both tunnels
and counts twice):

| Re | sections | `N_crit` 7 | 8 | 9 | 9, lift below 0.5 | 9, above 0.5 |
|---|---|---|---|---|---|---|
| 40,000 | 2 | 1.22 | 1.27 | 1.33 | 1.36 | 1.28 |
| 60,000 | 34 | 0.85 | 0.93 | **1.02** | 1.12 | 0.93 |
| 80,000 | 5 | 0.89 | 0.93 | **0.98** | 1.00 | 0.93 |
| 100,000 | 42 | 0.88 | 0.93 | **0.98** | 1.02 | 0.94 |
| 150,000 | 30 | 0.90 | 0.92 | **0.95** | 1.01 | 0.90 |
| 200,000 | 43 | 0.90 | 0.92 | **0.94** | 1.00 | 0.90 |
| 300,000 | 41 | 0.91 | 0.91 | **0.91** | 0.97 | 0.87 |

- **This is the untouched test that `N_crit` 9 lacked, and it passes**: within 10% on average
  from 60,000 to 300,000, and better than 7 or 8 up to 200,000.  Single sections scatter by 7-15%.
- **At 40,000 the simulated drag is far too high.**  The five tests there (GM15, AG12, AG16 and
  MA409 twice) average 1.33.  Lower `N_crit` hardly helps.  proply's lowest polar is at 30,000,
  where there is still no measurement.
- **New: the error depends on lift.**  From 100,000 up, over all 91 models old and new, the
  drag is right at lift coefficients of 0.2-0.4, but the measured drag is 11-14% higher than
  simulated at 0.6-0.8 and 21-37% at 0.8-1.0.  So proply slightly favours sections that work hard.

**Most of the propellers' trend follows from this.**  A correction from all sections, by Reynolds
number alone or also by lift, applied to the propellers of experiment 4 with nothing fitted to
them (`correction_by_lift.py`; 387 cases solved by all three, blunt edges):

| Power at the measured thrust | as simulated | by Re | by Re and lift |
|---|---|---|---|
| mean error, all | 10.2% | 7.7% | 6.7% |
| mean error above Re 30,000 | 5.0% | 5.3% | 4.9% |
| mean with sign, above 30,000 | +1.6% | -4.1% | -3.2% |
| 9 in, 2,000 to 5,000 rpm | +14 to -2% | +1 to -6% | +4 to -6% |
| change per factor e in Re, above 30,000 | -16 points | -3 | -7 |

So XFOIL's drag at Re 30,000-60,000 explains more than the half stated under result 4.  What
is left is mostly a steady 3-4% too little power.  The printed surface (cause C) could be the
reason; nothing here tests it.  **Not adopted**: above Re 30,000, where proply's blades
work, the average error is the same, and below 60,000 the correction rests on five tests.

**Blunt edges: between proply's simulation and Hoerner.**  SoarTech 8 also measured three of its
models with a wedge on the trailing edge, 0.72-0.84% of chord thick.  Drag added, as a share of
the thin model's, at lift coefficients of 0.3-0.8 (`thick_te.py`):

| Re | tests | measured | simulated | Hoerner |
|---|---|---|---|---|
| 100,000-150,000 | 5 | 2% | 0% | 5% |
| 200,000-300,000 | 6 | 10.5% | 6.0% | 9.8% |

At 200,000-300,000 the simulation finds just over half of the added drag (4.5 points short,
standard error 1.4) and Hoerner's formula fits.  Below, both are within the scatter of 2 points.
So the formula is a fair correction for the larger blades; for gaps above 1% of chord, which most small
gallery blades have, there is still no measurement here.

Two papers by Sant, Ayuso and Meseguer (Madrid) tested trailing edges 2-10% of chord thick at
low Reynolds numbers, but their host refuses automated downloads, so they have not been read:
<https://core.ac.uk/download/148664153.pdf>, <https://core.ac.uk/download/148662156.pdf>.

What would settle the rest, in order:

1. Those two papers, for thick edges.
2. Experiment 5, for the steady 3-4%.
3. Any measured section at Re 30,000-40,000.

## Candidate models

1. **`N_crit` 9 at every Reynolds number.  Adopted on 2027-01-01.**  One constant, standard
   practice, no fitting to propellers, and no jump at 100,000.  Experiment 1 supports
   it on drag and on convergence.  It does not remove the trend with speed.
2. **The same, plus a drag correction by Reynolds number** taken from the measured
   sections, never from propellers.  Tried in experiment 4, and with far more data in
   result 5: it removes most of the trend but not the average error above Re 30,000.
3. **A surface setting** (smooth or as printed) that lowers `N_crit` or trips the
   flow.  Only if experiment 5 shows a difference.

A constant factor of 1.4 is rejected: it has no basis in the section data, and it
is wrong at both ends of the speed range.

Any of these changes every stored polar (`POLAR_VERSION`) and every design.

## Done when

- Simulated section drag is within 10% of measurement on average at each Reynolds
  number from 60,000 to 300,000, on sections not used to choose the model.
- Propeller power at the measured thrust is within 5% on average in forward
  flight, with no trend with speed above 5 points of total power, and with nothing
  fitted to propellers.

Status on 2027-01-02, with `N_crit` 9: **the section criterion is met**, on 42 sections not used
to choose the value (result 5).  For propellers, the Rust
model, with blunt edges, is within 4.3% on the 18 forward-flight cases at about 5,000 rpm (`wake_check.rs`),
and over four blade families the mean error above Re 30,000 is 5.0% with blunt edges and
5.6% with closed ones.  The trend of up to 18 points with speed
remains, so the propeller criterion is not met.

Until then, comparisons between designs at similar Reynolds numbers are more
trustworthy than absolute power or efficiency.

## Sources

1. R. W. Deters, G. K. Ananda and M. S. Selig, *Reynolds Number Effects on the
   Performance of Small-Scale Propellers*, AIAA 2014-2151.
   <https://m-selig.ae.illinois.edu/pubs/DetersAnandaSelig-2014-AIAA-2014-2151.pdf>
   Tunnel turbulence, printed blades, trailing-edge thickness, twist error of
   1-2 degrees.
2. `N_crit` values: XFOIL 6.99 user guide (`xfoil_doc.txt`).  Mack's formula as
   quoted in TNO 2021 R12123,
   <https://publications.tno.nl/publication/34638919/BzmWKc/TNO-2021-R12123.pdf>
   equation 3.1.
3. T. Volkers, *Comparison of wind tunnel test results on the Eppler 387 airfoil
   with XFOIL Computations*, 2021,
   <https://home.hccnet.nl/d.f.volkers/LaminarSeparationBubble_Eppler387_2.pdf>
4. *Numerical and Experimental Study on the Addition of Surface Roughness to
   Micro-Propellers*, <https://arxiv.org/pdf/2306.17087> (search summary only).
5. M. S. Selig, J. F. Donovan and D. B. Fraser, *Airfoils at Low Speeds*, SoarTech 8, 1989.
   Text: <https://m-selig.ae.illinois.edu/uiuc_lsat/Airfoils-at-Low-Speeds.pdf>, data:
   <https://m-selig.ae.illinois.edu/uiuc_lsat/Stec8.zip>.  Thickened edges: figs. 5.1-5.3.
