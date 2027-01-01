# Design-review experiments

The code behind the numbers in [`PROPOSALS.md`](../../PROPOSALS.md).  It is
experimental: apply it to a separate worktree of commit `9a5e518`, not to
`master`.

```sh
git worktree add ../proply-review 9a5e518
R=$PWD/experiments/design-review
cd ../proply-review
patch -p1 < $R/design-review.patch
cp $R/examples/*.rs proply-rs/examples/
cargo build --release -p proply-rs --examples --bins
```

With no variables set, the patched design code should behave as before.
Switches:

| Variable | Effect |
|---|---|
| `EXP_OBJ=1` | proposal 2: 0.2% torque match, scaled penalty, inward simplex, extra start |
| `EXP_STACK=2.8303` | exact hover wake constant (default 4.3) |
| `EXP_AREA=1` | momentum area from the outer element edges, `edge[0]`..`edge[m]` |
| `EXP_TIPLOSS=1` | divide axial induction by Prandtl's factor, inside the influence matrix |
| `EXP_LOG=1` | log error, thrust and torque of every objective evaluation |

Examples (run from a scratch folder: polars are cached in the working folder,
and the first run of each prop simulates them):

| Command | Measures |
|---|---|
| `wake` | wake matrix against the exact helix average |
| `refine` / `refine full` | induction against momentum theory as stations are refined, with today's / the edge-to-edge area |
| `reeval <yml> <json>` | an exported blade under three wake models, trimmed to its torque |
| `T=0.12 M=0.04 OFF=-3 reeval <yml> <json>` | the same with minimum thickness, camber and a starting pitch offset (degrees) |
| `rpm <yml> <json>` | electrical power against RPM at constant thrust |

`reeval` trims by at most 5.7° from its starting pitch, so try several `OFF`
values and check that the printed torque matches the target.

For speed, the original runs used a copy with STEP export stubbed out and LTO
off.  The patch applies cleanly to `9a5e518`, but it has not been built with
STEP export enabled.
