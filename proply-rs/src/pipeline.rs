// Copyright (c) Tim Molteno tim@elec.ac.nz 2026
//! The portable design pipeline shared by the CLI and the WebAssembly
//! build.
//!
//! Everything between "parsed parameters" and "output text" lives here so
//! the browser entry point runs exactly the code the CLI does: no file
//! I/O, just the design compute and the STEP/YAML text.

use std::sync::{Arc, Mutex};

use crate::cache::PolarStore;
use crate::design_parameters::DesignParameters;
use crate::prop::Prop;
use crate::step_out;
use crate::yaml_out;

/// A finished design: everything the CLI writes to files, as text.
pub struct DesignOutcome {
    /// The propeller as a STEP (AP242) document.
    pub step: String,
    /// The design summary (`yaml_out::summary`).
    pub yaml: String,
    /// Triangle-mesh (PLY) of the propeller, when requested (`--mesh-file`);
    /// rendered headlessly by the `render-step` utility.
    pub mesh: Option<String>,
    /// Absorbed torque at the design point (N m).
    pub torque: f64,
    /// Produced thrust at the design point (N).
    pub thrust: f64,
    /// Design rotation rate (rpm).
    pub rpm: f64,
    /// Power at the motor operating point (W).
    pub power: f64,
    /// Set when the design could not absorb the demanded torque: an explicit
    /// note describing the closest design that was reached (CLI, YAML and
    /// browser demo all surface it).  `None` for a converged operating point.
    pub warning: Option<String>,
}

/// Helical tip Mach number above which a design carries a warning: the
/// section model has no compressibility.
const TIP_MACH_MAX: f64 = 0.7;

/// Run one full propeller design from parsed parameters against `store`,
/// returning the STEP and YAML output text.  This is exactly the pipeline
/// the CLI runs after parsing: build the [`Prop`], converge the design onto
/// the motor operating point, then serialize.
pub fn run_design(
    param: &DesignParameters,
    store: Arc<Mutex<PolarStore>>,
) -> Result<DesignOutcome, String> {
    run_design_mesh(param, store, false)
}

/// [`run_design`], with optional triangle-mesh output alongside the STEP
/// (the `--mesh-file` CLI path): the same geometry `step_out` writes, as a
/// mesh the headless `render-step` previewer can draw.
pub fn run_design_mesh(
    param: &DesignParameters,
    store: Arc<Mutex<PolarStore>>,
    want_mesh: bool,
) -> Result<DesignOutcome, String> {
    param.validate()?;
    let mut p = Prop::new(param.clone(), param.element_width(), store);
    p.n_blades = param.blades;
    p.set_plate_mode(param.plate);

    // An explicitly specified operating point (motor_torque + motor_RPM in
    // the design file, e.g. an engine) overrides the electric motor model's
    // maximum-efficiency point.
    let (optimum_torque, optimum_rpm, power) = param.motor_operating_point();

    // The design converges onto the motor operating point: it absorbs the
    // design torque at the design RPM and maximises efficiency (thrust, at
    // the fixed shaft power) there — directly for the lifting-line loop,
    // by iterating the thrust target for the legacy BEM loop.  When the
    // geometry cannot absorb the demanded torque, the result carries a
    // warning describing the closest design.
    let mut res = p.design_for_torque(optimum_rpm, optimum_torque, param.ar);

    // The mechanical thickness law is sized on the converged design's
    // station loads (the blade as a cantilever beam under its own thrust),
    // and the design then re-runs on that law so the reported operating
    // point and geometry match the mechanically sized blade.
    if param.mech_thickness {
        res = p.redesign_mechanical(res, |p| {
            p.design_for_torque(optimum_rpm, optimum_torque, param.ar)
        });
    }
    let (q, t) = (res.torque, res.thrust);
    // A blade that misses its torque does not turn at the design RPM: say
    // where the motor and the blade do agree.
    let missed = (q - optimum_torque).abs() > 0.01 * optimum_torque;
    let settling_rpm = match param.electric_motor() {
        Some(motor) if missed && param.lifting_line => p.settling_rpm(&motor, param.motor_volts),
        _ => None,
    };
    if let Some(rpm) = settling_rpm {
        let note = format!("at full voltage the motor and this blade settle at {rpm:.0} rpm");
        res.warning = Some(crate::prop::join_notes(res.warning.take(), &note));
    }
    let tip_mach = p.tip_mach(optimum_rpm);
    if tip_mach > TIP_MACH_MAX {
        let note = format!(
            "the tip runs at Mach {tip_mach:.2}; above {TIP_MACH_MAX} the sections lose lift and gain drag in ways this model leaves out"
        );
        crate::dprintln!("proply: WARNING {}", note);
        res.warning = Some(crate::prop::join_notes(res.warning.take(), &note));
    }

    let step = step_out::write_prop(&mut p, param.n)?;
    let motor_info = yaml_out::MotorInfo {
        kv_rpm_per_volt: param.motor_Kv,
        voltage_v: param.motor_volts,
        winding_resistance_ohm: param.motor_winding_resistance,
        no_load_current_a: param.motor_no_load_current,
        optimum_rpm,
        optimum_torque_nm: optimum_torque,
        max_power_w: power,
    };
    let yaml = yaml_out::summary(&p, optimum_rpm, t, q, &motor_info, settling_rpm, res.warning.as_deref());
    let mesh = if want_mesh {
        Some(crate::mesh_out::ply_prop(&mut p, param.n))
    } else {
        None
    };

    Ok(DesignOutcome {
        step,
        yaml,
        mesh,
        torque: q,
        thrust: t,
        rpm: optimum_rpm,
        power,
        warning: res.warning,
    })
}
