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
4. **Proposal 3a: wake constant** Exact constant, edge-to-edge area and element-centred stations, landed together; rewrite `LIFTING_LINE.md`.
   - *Done when:* a uniformly loaded blade is within 3% of momentum theory at 24 and 40 stations, hover to cruise.
5. **Proposal 1: sections, cruise props only** Scan thickness floor and camber (to 0.06), then add minimum thickness at two radii.
   - *Done when:* turnigy and rotax gain thrust with torque within 1%, and no station outboard of 0.3R is stalled.
6. **Proposal 3b: tip loss** `F` inside the influence matrix; settle swirl; compare with Goldstein and measured propeller data.
   - *Done when:* predictions agree better with measurements than without `F`. Only then redesign hover props.
7. **Proposal 5b: RPM search** Full-voltage and required-thrust modes, five coarse points then one full design; off by default in the browser.
   - *Done when:* blade and motor torque agree within 1% at every reported point.

**After steps 1, 2, 4, 5, 6 and 7:** re-simulate the gallery and compare with the baseline; then `make wasm` and `make build-date` before committing.

**Decisions needed from you**
- Before step 4: accept losing radial coupling (simpler, faster), or keep the ring stack with the exact constant? I recommend the first.
- Before step 6: UIUC data, or your own thrust-stand measurements?
- Before step 7: may `thrust` become a real input again?
