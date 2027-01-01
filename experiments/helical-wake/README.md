# Wake models against measured propellers

Does a helical vortex wake predict thrust and power better than independent
annuli with Prandtl's tip loss?  **No, once the section drag is corrected.**

Blades: the DA4002 and DA4022 (9 in, 2-4 blades, SDA1075 section) from the
[UIUC propeller database](https://m-selig.ae.illinois.edu/props/volume-2/propDB-volume-2.html),
described in [Deters, Ananda and Selig 2014](https://m-selig.ae.illinois.edu/pubs/DetersAnandaSelig-2014-AIAA-2014-2151.pdf).
`sda1075.txt` is that paper's table 4.  All models use the same rust-foil polars.

## Result

Each blade is turned in pitch until it gives the measured thrust; the table is
the mean absolute error of the power it then absorbs.  One blade at rest
(DA4002, 6.75 in pitch) could not be matched by any model and is left out.

| Model | Static, 5 cases | Forward flight, 18 cases |
|---|---|---|
| Lifting line before this comparison (`STACK_SCALE = 4.3`) | 4.1% | 3.9% |
| Independent annuli | 9.0% | 3.7% |
| Independent annuli, Prandtl's `F` on axial and swirl | 3.5% | 2.8% |
| Helical vortices, no contraction | 13.2% | 2.8% |
| Helical vortices, contracting to 0.90 R | 9.7% | not run |
| Helical vortices, contracting to 0.78 R (Landgrebe) | 9.0% | not run |

The section drag is multiplied by 1.4 here.  Without that every model absorbs
9-11% too little power in forward flight, where induced losses are small.  The
factor was fitted on forward flight only, and is the largest one tried.  Its
cause is the subject of [RESEARCH.md](../../RESEARCH.md).

With uncorrected drag the helical wake looked best at rest (3% mean error in
figure of merit, `compare.py`): its excess induced loss hid the missing drag.
With contraction the answer runs from +9% to -9% with the radius assumed.

The model in the third row is now `proply-rs/src/lift_line.rs`.  `wake_check.rs`
gives 1.6% at rest and 3.2% in forward flight for it.  The static figure is for 4
cases, because the two-blade DA4022 peaks at 99.4% of its measured thrust; the
old lifting line has 4.9% on the same 4.

## Files

| File | |
|---|---|
| `wake.py` | the models; run alone it checks the helical wake against momentum theory |
| `cruise.py DATA POLARS [CASES]` | power at the measured thrust, all models; writes the case list |
| `drag.py DATA POLARS` | fits the drag factor on forward flight, judges the static runs |
| `contract.py DATA POLARS [1.4]` | static runs with contraction |
| `missing_power.py DATA POLARS` | how the missing power varies with speed and blade |
| `twins.py DATA9 DATA5` | the 5 in and 9 in DA4002 at equal Reynolds number, no model |
| `twin_power.py DATA9 DATA5 name=POLARS...`, `twin_fit.py DIR` | missing power of both against Reynolds number and speed (polars from `../section-drag/section_polar.rs`) |
| `known_sections.py`, `error_trends.py` | every UIUC propeller of published section, and what the error follows |
| `compare.py`, `sens.py` | first comparison, at the nominal twist (`UIUC` and `POLARS` in the environment) |
| `wake_check.rs` | the Rust lifting line on the same cases, and the polar export; exits with an error when the mean power error is over 5%; copy to `proply-rs/examples` |

`DATA` is a folder with the database's `da40*` text files.
