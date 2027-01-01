# Simulated against measured section drag

The evidence behind points 1, 2, 3 and 5 of [RESEARCH.md](../../RESEARCH.md).
Measured data: UIUC low-speed airfoil tests, volumes 1 and 2
(<https://m-selig.ae.illinois.edu/uiuc_lsat.html>).  The data files are GPL and are
not copied here.

| File | |
|---|---|
| `extract.py LSAT OUT` | design outlines and measured drag from the unpacked volumes |
| `outlines.py IN OUT N` | resample the outlines to N points a side, trailing edge closed |
| `section_polar.rs` | rust-foil polars; copy to `proply-rs/examples` to build |
| `xfoil_polar.py` | the same from XFOIL.  Debian's build stops on harmless floating-point exceptions: preload `nofpe.c` built as a shared library |
| `naca.py`, `converged.py` | twelve NACA outlines (into `conv/o`), and the share of angles that converged (from `conv/n5.csv`, `n7`, `n9`) |
| `held_out.py LSAT OUT` | the same as `extract.py` for volume 3, sections not used before |
| `opt_sections.rs`, `usable.py` | sections the optimizer simulated, with proply's retries, and how many are usable |
| `blunt_naca.py OUT` | proply's NACA sections with trailing-edge gaps of 0-12% of chord |
| `blunt_outlines.py`, `blunt_drag.py` | sections with blunt and closed trailing edges, Clark Y of several thicknesses, and the ratio of their drag |
| `section_correction.py` | drag correction by Reynolds number from sections alone |
| `compare.py measured.csv name=polars.csv...` | the ratio of simulated to measured drag at equal lift |
| `more_sections.py LSAT OUTLINES OUT` | SoarTech 8 and volumes 4 and 5 (result 5); `OUTLINES` holds `c_<name>` files from the UIUC coordinate database |
| `more_compare.py` | simulated over measured drag at seven Reynolds numbers, with standard errors; `-x` leaves out sections used before |
| `correction_by_lift.py` | drag correction by Reynolds number and lift, applied to the propellers' polars for `../helical-wake/known_sections.py` |
| `thick_te.py` | measured, simulated and Hoerner's drag of a thickened trailing edge |
