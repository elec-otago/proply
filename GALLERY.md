# Prop Gallery

Every propeller in [`props/`](props/) designed by `proply-rs` with the
lifting-line design loop (STEP output; see
[proply-rs/README.md](proply-rs/README.md)) and rendered headlessly by
[`render-step`](render-step/): the design pipeline writes a triangle mesh
(`.ply`) beside each STEP, and the software renderer rasterises it to the
PNG with no CAD kernel or display.

To regenerate everything after changing a prop JSON, the design code, or the
render script:

```sh
make gallery
```

This designs each prop into `build/out/<name>.step` and renders it to
`images/<name>.png`. Each entry links the prop's JSON parameters and its
YAML design summary (`build/out/<name>.yml`: motor operating point,
performance totals — RPM, thrust, torque, power, efficiencies — and the
per-station section list), and gives the motor's operating point (the RPM every
design runs at and the torque available there), the thrust the design reaches,
and V, the forward airspeed it is designed for. Electric motors run at their
maximum-efficiency point, engines at the one in the JSON. Diameter is twice the
design radius. Props are listed below alphabetically.

The captions repeat figures from the YAML summaries; the test
`proply-rs/tests/gallery.rs` fails when they no longer match.

## LD1510_2200kv

[![LD1510_2200kv](images/LD1510_2200kv.png)](images/LD1510_2200kv.png)

2 blades, Ø 125 mm — LD1510 2200 Kv @ 7.4 V.
15,062 RPM / 0.0107 N m, 0.748 N thrust, V = 10 m/s.
[JSON](props/LD1510_2200kv.json) · [YAML](build/out/LD1510_2200kv.yml)

## dji_phantom3

[![dji_phantom3](images/dji_phantom3.png)](images/dji_phantom3.png)

2 blades, Ø 228 mm — DJI Phantom 3 stock motor, 800 Kv @ 14.8 V.
11,134 RPM / 0.0847 N m, 7.86 N thrust, static.
[JSON](props/dji_phantom3.json) · [YAML](build/out/dji_phantom3.yml)

## dys_1806_2300kv

[![dys_1806_2300kv](images/dys_1806_2300kv.png)](images/dys_1806_2300kv.png)

3 blades, Ø 127 mm — DYS 1806 2300 Kv @ 11 V.
22,724 RPM / 0.022 N m, 3.21 N thrust, static.
[JSON](props/dys_1806_2300kv.json) · [YAML](build/out/dys_1806_2300kv.yml)

## dys_2814_910kv

[![dys_2814_910kv](images/dys_2814_910kv.png)](images/dys_2814_910kv.png)

2 blades, Ø 240 mm — DYS 2814 910 Kv @ 11 V.
9,265 RPM / 0.13 N m, 10.1 N thrust, static.
[JSON](props/dys_2814_910kv.json) · [YAML](build/out/dys_2814_910kv.yml)

## flywoo_robo_rb1202.5_11500kv

[![flywoo_robo_rb1202.5_11500kv](images/flywoo_robo_rb1202.5_11500kv.png)](images/flywoo_robo_rb1202.5_11500kv.png)

3 blades, Ø 40 mm — Flywoo Robo RB1202.5 11500 Kv @ 3.7 V (1S).
41,417 RPM / 0.00228 N m, 0.449 N thrust, static.
[JSON](props/flywoo_robo_rb1202.5_11500kv.json) · [YAML](build/out/flywoo_robo_rb1202.5_11500kv.yml)

## honda_gx35

[![honda_gx35](images/honda_gx35.png)](images/honda_gx35.png)

3 blades, Ø 536 mm — Honda GX35 engine.
5,500 RPM / 1.6 N m, 34.5 N thrust, V = 20 m/s.
[JSON](props/honda_gx35.json) · [YAML](build/out/honda_gx35.yml)

## multistar_1704_1900kv

[![multistar_1704_1900kv](images/multistar_1704_1900kv.png)](images/multistar_1704_1900kv.png)

2 blades, Ø 127 mm — Multistar 1704 1900 Kv @ 11 V.
18,064 RPM / 0.016 N m, 2.3 N thrust, static.
[JSON](props/multistar_1704_1900kv.json) · [YAML](build/out/multistar_1704_1900kv.yml)

## multistar_2209_980kv

[![multistar_2209_980kv](images/multistar_2209_980kv.png)](images/multistar_2209_980kv.png)

3 blades, Ø 165 mm — Multistar 2209 980 Kv @ 11 V.
9,734 RPM / 0.0454 N m, 1.72 N thrust, V = 20 m/s.
[JSON](props/multistar_2209_980kv.json) · [YAML](build/out/multistar_2209_980kv.yml)

## ntm_28_26_1200Kv

[![ntm_28_26_1200Kv](images/ntm_28_26_1200Kv.png)](images/ntm_28_26_1200Kv.png)

5 blades, Ø 125 mm — NTM 28-26 1200 Kv @ 12 V.
13,063 RPM / 0.0389 N m, 3.24 N thrust, V = 2 m/s.
[JSON](props/ntm_28_26_1200Kv.json) · [YAML](build/out/ntm_28_26_1200Kv.yml)

## ntm_propdrive_28_36

[![ntm_propdrive_28_36](images/ntm_propdrive_28_36.png)](images/ntm_propdrive_28_36.png)

2 blades, Ø 200 mm — NTM Propdrive 28-36 750 Kv @ 16.7 V.
11,239 RPM / 0.122 N m, 9.05 N thrust, V = 2 m/s.
[JSON](props/ntm_propdrive_28_36.json) · [YAML](build/out/ntm_propdrive_28_36.yml)

## ntm_propdrive_42_48_650kv

[![ntm_propdrive_42_48_650kv](images/ntm_propdrive_42_48_650kv.png)](images/ntm_propdrive_42_48_650kv.png)

2 blades, Ø 400 mm — NTM Propdrive 42-48 650 Kv @ 16.7 V.
10,600 RPM / 0.244 N m, 3.93 N thrust, V = 40 m/s.
[JSON](props/ntm_propdrive_42_48_650kv.json) · [YAML](build/out/ntm_propdrive_42_48_650kv.yml)

## rotax_912_uls

[![rotax_912_uls](images/rotax_912_uls.png)](images/rotax_912_uls.png)

3 blades, Ø 1200 mm — Rotax 912 ULS aircraft engine.
1,950 RPM / 335 N m, 1,057 N thrust, V = 45 m/s.
[JSON](props/rotax_912_uls.json) · [YAML](build/out/rotax_912_uls.yml)

## silly_plane

[![silly_plane](images/silly_plane.png)](images/silly_plane.png)

2 blades, Ø 1200 mm — paraglider motor (MP202/80 KV28).
5,473 RPM / 244 N m, 2,207 N thrust, V = 40 m/s. The tip runs at Mach 1.02, which the model does not cover.
[JSON](props/silly_plane.json) · [YAML](build/out/silly_plane.yml)

## test_prop

[![test_prop](images/test_prop.png)](images/test_prop.png)

3 blades, Ø 136 mm — Multistar 1706-class 5 in prop on 3S (1900 Kv @ 11 V).
18,064 RPM / 0.016 N m, 2.01 N thrust, V = 3 m/s.
[JSON](props/test_prop.json) · [YAML](build/out/test_prop.yml)

## turnigy_CA_120

[![turnigy_CA_120](images/turnigy_CA_120.png)](images/turnigy_CA_120.png)

3 blades, Ø 700 mm — Turnigy CA120 150 Kv (100 cc equivalent).
2,975 RPM / 14 N m, 129 N thrust, V = 25 m/s.
[JSON](props/turnigy_CA_120.json) · [YAML](build/out/turnigy_CA_120.yml)
