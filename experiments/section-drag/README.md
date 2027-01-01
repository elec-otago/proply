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
| `compare.py measured.csv name=polars.csv...` | the ratio of simulated to measured drag at equal lift |
