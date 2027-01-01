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

Bold is what proply uses.  Single sections scatter by 10-18% around these means.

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
sweeps of one outline; proply retries failed sweeps on two others, which was not
tested here.  Converged does not mean correct: that is point 2.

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

## Possible causes

| | Cause | For | Against |
|---|---|---|---|
| A | `N_crit` too low | Points 2 and 3 | Leaves the trend with speed |
| B | XFOIL's bubble model has the wrong Reynolds trend | Point 5; one E387 study finds the computed bubble too small and the drag too low at Re 60,000 [3] | The average at 61,000 is too *high* with `N_crit` 9 |
| C | The blades differ from the section: 3D-printed surface, trailing edge 0.75% of chord thick | The thickness is in the published outline [1]; proply's polars close the trailing edge | Roughness at Re 6,500 *lowered* power by 5% [4] |
| D | The blades twist or bend under load | Grows with speed | Changes thrust more than power at a given thrust |
| E | Rotation changes the boundary layer | Known for stalled inboard sections | Cruise sections are not stalled |
| F | Torque measurement error | Torque is small (the shortfall is 1-3 mN m) | It is not a constant offset: it triples from 3,000 to 5,000 rpm |

## Experiments

In order; each is cheap compared with the next.  The scripts of 1-3 exist in
`experiments/section-drag` and `experiments/helical-wake`.

1. **Choose `N_crit` on sections alone.**  Run 7, 8 and 9 on the 15 sections, then
   check the choice on sections of UIUC volume 3, which have not been looked at.
   Include Re 40,000 wherever it was measured.  Count the angles lost as well, with
   proply's own retries, on the thin sections the optimizer picks: a value that
   loses polars can steer the search.  *Settles A, measures B.*
2. **The 5 in and 9 in DA4002.**  Same shape, both measured.  At equal Reynolds
   number the small one turns about three times as fast.  If the error follows
   Reynolds number, the cause is the boundary layer (A, B); if it follows speed or
   load, it is D or F.  *This is the most informative test.*
3. **Blunt trailing edge.**  Simulate SDA1075 with its real 0.75% trailing edge.
   *Settles half of C.*
4. **Propellers not used so far.**  Repeat with other UIUC blades of known section,
   to see whether the answer holds beyond one airfoil.
5. **Our own blade.**  Print one gallery propeller, measure thrust and torque on a
   stand as printed and again sanded smooth.  *Settles the rest of C for the blades
   proply is used for.*

## Candidate models

1. **`N_crit` 9 at every Reynolds number** (or the value from experiment 1).
   One constant, standard practice, no fitting to propellers.  This is the
   expected first step, provided the thin sections keep usable polars.  If they do
   not, mend the convergence rather than lower `N_crit` again: that changes the drag.
2. **The same, plus a drag correction by Reynolds number** taken from the measured
   sections, never from propellers.  Only if experiment 1 confirms point 5.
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
