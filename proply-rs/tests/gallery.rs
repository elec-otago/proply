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

#[test]
fn gallery_captions_match_the_summaries() {
    // Regression: GALLERY.md gave the three-bladed rotax_912_uls two blades.
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("..");
    let gallery = std::fs::read_to_string(root.join("GALLERY.md")).unwrap();
    for entry in std::fs::read_dir(root.join("props")).unwrap() {
        let prop = entry.unwrap().path();
        if prop.extension().is_none_or(|e| e != "json") {
            continue;
        }
        let stem = prop.file_stem().unwrap().to_str().unwrap();
        let caption = gallery
            .split("\n## ")
            .find(|s| s.lines().next() == Some(stem))
            .unwrap_or_else(|| panic!("{stem} is not in GALLERY.md"));
        let text = std::fs::read_to_string(root.join(format!("build/out/{stem}.yml"))).unwrap();
        let s: serde_yaml::Value = serde_yaml::from_str(&text).unwrap();
        let get = |group: &str, key: &str| s[group][key].as_f64().unwrap();
        let size = format!(
            "{} blades, Ø {:.0} mm",
            get("design", "blades"),
            2000.0 * get("design", "radius_m")
        );
        assert!(caption.contains(&size), "{stem}: expected \"{size}\"");
        let v = get("design", "forward_airspeed_mps");
        let flight = if v == 0.0 { "static".to_string() } else { format!("V = {v} m/s") };
        assert!(caption.contains(&flight), "{stem}: expected \"{flight}\"");
        // The number before a unit, without thousands separators.
        let number = |unit: &str| -> f64 {
            let before = caption.split(unit).next().unwrap();
            before.split_whitespace().last().unwrap().replace(',', "").parse().unwrap()
        };
        for (unit, want) in [
            (" RPM / ", get("motor", "optimum_rpm")),
            (" N m, ", get("motor", "optimum_torque_nm")),
            (" N thrust", get("performance", "thrust_n")),
        ] {
            let got = number(unit);
            assert!((got / want - 1.0).abs() < 0.01, "{stem}: {got}{unit}, the summary has {want}");
        }
    }
}
