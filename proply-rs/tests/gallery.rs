// Copyright (c) Tim Molteno tim@elec.ac.nz 2027
//! Checks on the committed gallery summaries (`build/out/*.yml`).  They cost
//! nothing to run, and catch a re-simulated gallery that got worse.

use std::path::Path;

#[test]
fn every_gallery_blade_absorbs_the_motor_torque() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("..");
    let mut checked = 0;
    for entry in std::fs::read_dir(root.join("props")).unwrap() {
        let prop = entry.unwrap().path();
        if prop.extension().is_none_or(|e| e != "json") {
            continue;
        }
        let stem = prop.file_stem().unwrap().to_str().unwrap();
        let path = root.join(format!("build/out/{stem}.yml"));
        let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path:?}: {e}"));
        let s: serde_yaml::Value = serde_yaml::from_str(&text).unwrap();
        let blade = s["performance"]["torque_nm"].as_f64().unwrap();
        let motor = s["motor"]["optimum_torque_nm"].as_f64().unwrap();
        assert!((blade / motor - 1.0).abs() < 1.0e-3, "{stem}: {blade} of {motor} Nm");
        checked += 1;
    }
    assert!(checked > 0);
}
