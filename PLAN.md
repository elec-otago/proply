# Action plan for PROPOSALS.md

Each step is its own branch and commit series, and starts only when the previous step's check passes.

0. **Baseline.** Record thrust, torque, efficiency and warm design time for all 15 gallery props at `9a5e518`; build `experiments/design-review` with STEP export on.
1. **Proposal 2: optimiser** (`prop.rs`, `optimize.rs`)
   - Match torque to 0.2% with Brent; return "target not reached" with the closest torque.
   - Replace `DA_MAX` with each section's maximum-lift limit.
   - Score `thrust/T_ideal - k·err`, `k` between 1 and 2; grade every kind of failure.
   - Step inward from bounds, add a mid-range start, correct the two false comments.
   - *Done when:* the ranking tests pass, best-of-starts is stable within 1%, and warm time is at most 1.5× baseline.
2. **Proposal 4: polars** (`rust-foil` first, then `proply-rs`, tested separately)
   - Find why 13-16% sections return 0 points; fix it and bump `POLAR_VERSION`.
   - Fill only what still fails, after all sweeps, marked as filled; report the thrust share it carries.
   - *Done when:* native coverage exceeds 95% up to 16% thick (Re 50k-2M), and hidden good polars are recovered within 10% L/D.
3. **Proposal 5a: motor and air** Settling RPM, `get_rpm` and its golden test, tip Mach warning, standard atmosphere for `altitude`.
   - *Done when:* sea-level results change only by the corrected speed of sound, and ntm_42_48 reports a consistent operating point.
4. **Proposals 3a and 3b together: independent annuli with Prandtl's tip loss** (`lift_line.rs`) Replaces the ring stack and its fitted constant; `F` on both axial and swirl induction; elements end at the hub and tip; rewrite `LIFTING_LINE.md`. Done as one step because 3a alone predicts hover worse (9% power error against 4%). A helical vortex wake was tried instead and did worse in hover (`experiments/helical-wake`).
   - *Done when:* every annulus balances momentum, results at 24 and 40 stations are within 1% of 160, and errors against the UIUC propellers are no worse than before.
5. **Proposal 1: sections** **Done on 2027-01-02.** After the camber scan the design improves the winner's minimum thickness (3% steps) and camber (2% steps, to 6%), for every prop. A minimum thickness at two radii gained less than 0.1% and was left out; camber chosen per station at the lift it carries was not tried, as a whole percent of camber is worth only 0.5-1%.
   - *Done when:* turnigy and rotax gain thrust with torque within 1%, and no station outboard of 0.3R is stalled.
6. **Section drag** ([RESEARCH.md](RESEARCH.md)) Every wake model needed about 10% too little power in forward flight. **Partly done on 2027-01-01:** `N_crit` is 9 at every Reynolds number, which brings the power at the measured thrust within 1.2% at rest and 4.3% in forward flight for 9 in propellers at about 5,000 rpm. Sections are simulated with their real blunt trailing edge since 2027-01-02. **Checked on 2027-01-02** against 42 more measured sections: the mean drag is within 10% from Re 60,000 to 300,000, but about a third too high at 40,000 and 10-12% too low at lift coefficients of 0.6-0.8. Still open: 3-4% too little power that section data do not explain, and the drag of edges thicker than 1% of chord.
   - *Done when:* simulated section drag is within 10% of the UIUC wind-tunnel data on average at Re 60k-300k, and propeller power at the measured thrust within 5% without a fitted factor.
7. **Proposal 5b: RPM search** **Dropped on 2027-01-02.** The motor's operating torque and RPM are known, so a design maximizes thrust at that torque and RPM, as proply already does: blade and motor torque agree within 0.1% for the whole gallery.

**After every step that changes designs:** re-simulate the gallery and compare with the baseline; then `make wasm` and `make build-date` before committing.

**Decisions needed from you**
- Settled on 2027-01-01: step 4 as above, checked against UIUC data.
- Settled on 2027-01-02: torque and RPM are the inputs and thrust is maximized, so `thrust` does not become an input.
