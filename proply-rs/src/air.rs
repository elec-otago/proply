// Copyright (c) Tim Molteno tim@elec.ac.nz 2027
//! The air a propeller works in, by the International Standard Atmosphere.

/// Density (kg/m^3) at sea level.
pub const RHO_0: f64 = 1.225;

/// Kinematic viscosity (m^2/s) at sea level.
pub const NU_0: f64 = crate::foil::NU_AIR;

/// Speed of sound (m/s) at sea level (15 C).
pub const SOUND_0: f64 = 340.294;

/// Highest altitude (m) the model covers: the top of the troposphere.
pub const ALTITUDE_MAX: f64 = 11_000.0;

/// Air properties at one altitude.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Air {
    /// Density (kg/m^3).
    pub rho: f64,
    /// Kinematic viscosity (m^2/s).
    pub nu: f64,
    /// Speed of sound (m/s).
    pub sound: f64,
}

impl Air {
    pub const SEA_LEVEL: Air = Air {
        rho: RHO_0,
        nu: NU_0,
        sound: SOUND_0,
    };

    /// The standard atmosphere at `altitude` (m), held constant beyond
    /// -1000 m and [`ALTITUDE_MAX`].  The sea-level values are scaled, so the
    /// viscosity stays the code's own (a 20 C one) at zero altitude.
    pub fn at_altitude(altitude: f64) -> Air {
        const T_0: f64 = 288.15;
        const LAPSE: f64 = 0.0065;
        const SUTHERLAND: f64 = 110.4;
        let h = altitude.clamp(-1000.0, ALTITUDE_MAX);
        let theta = 1.0 - LAPSE * h / T_0;
        let density = theta.powf(4.25588);
        let t = T_0 * theta;
        let viscosity = theta.powf(1.5) * (T_0 + SUTHERLAND) / (t + SUTHERLAND);
        Air {
            rho: RHO_0 * density,
            nu: NU_0 * viscosity / density,
            sound: SOUND_0 * theta.sqrt(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matches_the_standard_atmosphere() {
        assert_eq!(Air::at_altitude(0.0), Air::SEA_LEVEL);
        // ISA tables at 5000 m: 0.7364 kg/m^3, 320.5 m/s, and a kinematic
        // viscosity 2.211e-5 against 1.461e-5 at sea level.
        let a = Air::at_altitude(5000.0);
        assert!((a.rho - 0.7364).abs() < 5e-4, "rho {}", a.rho);
        assert!((a.sound - 320.5).abs() < 0.1, "sound {}", a.sound);
        assert!((a.nu / NU_0 - 2.211 / 1.461).abs() < 2e-3, "nu {}", a.nu / NU_0);
    }
}
