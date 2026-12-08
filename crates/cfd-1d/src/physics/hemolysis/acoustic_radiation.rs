//! Acoustic radiation force on blood cells (Gor'kov 1962).
//!
//! ## Theorem — Gor'kov Acoustic Radiation Force
//!
//! In the long-wavelength limit, the time-averaged force on a sphere of
//! radius a in an inviscid fluid is the negative gradient of the potential:
//!
//! ```text
//! U_rad = (4π/3) a³ [f₁κ_m/2 · ⟨p²⟩ − 3ρ_m f₂/4 · ⟨v²⟩]
//! F_rad = −∇U_rad
//! ```
//!
//! For a standing wave with pressure proportional to sin(kx), the origin is
//! a pressure node and the signed force along x is:
//!
//! ```text
//! F_rad = −4π a³ Φ k E_ac sin(2kx)
//! ```
//!
//! where:
//! - k = 2π/λ = 2πf/c (wavenumber)
//! - E_ac = p₀²/(4ρc²) (acoustic energy density) \[J/m³\]
//! - Φ = f₁/3 + f₂/2 (acoustic contrast factor)
//! - f₁ = 1 − κ_p/κ_m (compressibility contrast)
//! - f₂ = 2(ρ_p − ρ_m)/(2ρ_p + ρ_m) (density contrast)
//!
//! With the nominal plasma properties (ρ_m = 1025 kg/m³, c_m = 1540 m/s,
//! κ_m = 1/(ρ_m c_m²) ≈ 4.11e-10 Pa⁻¹), the nominal contrast factors are
//! 0.0010 for CTCs, 0.0781 for RBCs, and 0.0284 for WBCs.
//!
//! **Reference**: Gor'kov, L.P. (1962). "On the forces acting on a small
//! particle in an acoustical field in an ideal fluid",
//! *Sov. Phys. Dokl.* 6:773-775.
//! Also: Bruus, H. (2012). "Acoustofluidics 7: The acoustic radiation force
//! on small particles", *Lab Chip* 12:1014-1021.

use std::f64::consts::PI;

// ── Typical blood-cell properties in plasma ────────────────────────────────

/// Typical CTC density \[kg/m³\].
pub const RHO_CTC: f64 = 1050.0;
/// Typical CTC compressibility \[Pa⁻¹\].
pub const KAPPA_CTC: f64 = 4.2e-10;

/// Typical RBC density \[kg/m³\].
pub const RHO_RBC: f64 = 1090.0;
/// Typical RBC compressibility \[Pa⁻¹\].
pub const KAPPA_RBC: f64 = 3.4e-10;

/// Typical WBC density \[kg/m³\].
pub const RHO_WBC: f64 = 1060.0;
/// Typical WBC compressibility \[Pa⁻¹\].
pub const KAPPA_WBC: f64 = 3.9e-10;

/// Blood plasma density \[kg/m³\].
pub const RHO_PLASMA: f64 = 1025.0;
/// Speed of sound in blood plasma \[m/s\].
pub const SPEED_OF_SOUND_PLASMA: f64 = 1540.0;
/// Blood plasma compressibility \[Pa⁻¹\], derived from its density and sound speed.
pub const KAPPA_PLASMA: f64 = 1.0 / (RHO_PLASMA * SPEED_OF_SOUND_PLASMA * SPEED_OF_SOUND_PLASMA);

// ── Public API ─────────────────────────────────────────────────────────────

/// Acoustic contrast factor Φ for a sphere in a fluid.
///
/// The contrast factor determines whether a particle migrates toward pressure
/// nodes (Φ > 0) or antinodes (Φ < 0) in a standing acoustic wave.
///
/// ```text
/// Φ = f₁/3 + f₂/2
/// f₁ = 1 − κ_p/κ_m   (compressibility contrast)
/// f₂ = 2(ρ_p − ρ_m)/(2ρ_p + ρ_m)   (density contrast)
/// ```
///
/// # Arguments
///
/// * `rho_particle` — particle density \[kg/m³\]
/// * `rho_medium` — medium density \[kg/m³\]
/// * `kappa_particle` — particle compressibility \[Pa⁻¹\]
/// * `kappa_medium` — medium compressibility \[Pa⁻¹\]
///
/// # Example
///
/// ```
/// use cfd_1d::physics::hemolysis::acoustic_radiation::*;
/// let phi = acoustic_contrast_factor(RHO_CTC, RHO_PLASMA, KAPPA_CTC, KAPPA_PLASMA);
/// assert!(phi > 0.0, "CTCs should migrate toward pressure nodes");
/// ```
#[inline]
#[must_use]
pub fn acoustic_contrast_factor(
    rho_particle: f64,
    rho_medium: f64,
    kappa_particle: f64,
    kappa_medium: f64,
) -> f64 {
    let f1 = 1.0 - kappa_particle / kappa_medium;
    let f2 = 2.0 * (rho_particle - rho_medium) / (2.0 * rho_particle + rho_medium);
    f1 / 3.0 + f2 / 2.0
}

/// Signed acoustic radiation force on a sphere in a standing wave \[N\].
///
/// ```text
/// F_rad = −4π a³ · Φ · k · E_ac · sin(2kx)
/// ```
///
/// The force is zero at pressure nodes and antinodes. Its magnitude is maximal
/// midway between a node and an adjacent antinode (x = ±λ/8 relative to the
/// node). With positive contrast, the force points toward the nearest node.
///
/// # Arguments
///
/// * `radius_m` — cell radius \[m\]
/// * `contrast_factor` — Φ (from [`acoustic_contrast_factor`])
/// * `frequency_hz` — ultrasound frequency \[Hz\]
/// * `pressure_amplitude_pa` — peak acoustic pressure at an antinode p₀ \[Pa\]
/// * `rho_medium` — medium density \[kg/m³\]
/// * `speed_of_sound` — speed of sound in medium \[m/s\]
/// * `position_x` — signed displacement from a pressure node \[m\]
///
/// # Example
///
/// ```
/// use cfd_1d::physics::hemolysis::acoustic_radiation::*;
/// let phi = acoustic_contrast_factor(RHO_RBC, RHO_PLASMA, KAPPA_RBC, KAPPA_PLASMA);
/// let x = SPEED_OF_SOUND_PLASMA / (8.0 * 2.0e6);
/// let f = acoustic_radiation_force(3.5e-6, phi, 2.0e6, 500_000.0, RHO_PLASMA, SPEED_OF_SOUND_PLASMA, x);
/// assert!(f < 0.0, "An RBC at positive x is pushed back toward the node");
/// ```
#[inline]
#[must_use]
pub fn acoustic_radiation_force(
    radius_m: f64,
    contrast_factor: f64,
    frequency_hz: f64,
    pressure_amplitude_pa: f64,
    rho_medium: f64,
    speed_of_sound: f64,
    position_x: f64,
) -> f64 {
    let k = 2.0 * PI * frequency_hz / speed_of_sound;
    let e_ac = acoustic_energy_density(pressure_amplitude_pa, rho_medium, speed_of_sound);
    -4.0 * PI * radius_m.powi(3) * contrast_factor * k * e_ac * (2.0 * k * position_x).sin()
}

/// Acoustic energy density \[J/m³\].
///
/// ```text
/// E_ac = p₀² / (4ρc²)
/// ```
///
/// # Arguments
///
/// * `pressure_amplitude_pa` — acoustic pressure amplitude p₀ \[Pa\]
/// * `rho_medium` — medium density \[kg/m³\]
/// * `speed_of_sound` — speed of sound \[m/s\]
#[inline]
#[must_use]
pub fn acoustic_energy_density(
    pressure_amplitude_pa: f64,
    rho_medium: f64,
    speed_of_sound: f64,
) -> f64 {
    pressure_amplitude_pa.powi(2) / (4.0 * rho_medium * speed_of_sound.powi(2))
}

// ── Tests ──────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;

    // ── acoustic_contrast_factor ───────────────────────────────────────────

    #[test]
    fn test_contrast_factor_ctc_positive() {
        let phi = acoustic_contrast_factor(RHO_CTC, RHO_PLASMA, KAPPA_CTC, KAPPA_PLASMA);
        assert!(phi > 0.0, "CTC contrast factor must be positive, got {phi}");
        assert!(
            (phi - 0.001009).abs() < 5e-7,
            "CTC contrast factor should be approximately 0.001009, got {phi}"
        );
    }

    #[test]
    fn test_contrast_factor_rbc() {
        let phi = acoustic_contrast_factor(RHO_RBC, RHO_PLASMA, KAPPA_RBC, KAPPA_PLASMA);
        assert!(phi > 0.0, "RBC contrast factor must be positive, got {phi}");
        assert!(
            (phi - 0.078113).abs() < 5e-7,
            "RBC contrast factor should be approximately 0.078113, got {phi}"
        );
    }

    #[test]
    fn test_contrast_factor_wbc() {
        let phi = acoustic_contrast_factor(RHO_WBC, RHO_PLASMA, KAPPA_WBC, KAPPA_PLASMA);
        assert!(phi > 0.0, "WBC contrast factor must be positive, got {phi}");
        assert!(
            (phi - 0.028446).abs() < 5e-7,
            "WBC contrast factor should be approximately 0.028446, got {phi}"
        );
    }

    // ── acoustic_radiation_force ───────────────────────────────────────────

    #[test]
    fn test_radiation_force_zero_at_node() {
        let phi = acoustic_contrast_factor(RHO_RBC, RHO_PLASMA, KAPPA_RBC, KAPPA_PLASMA);
        let f = acoustic_radiation_force(
            3.5e-6, // RBC radius ~3.5 µm
            phi,
            2.0e6,     // 2 MHz
            500_000.0, // 500 kPa
            RHO_PLASMA,
            SPEED_OF_SOUND_PLASMA,
            0.0, // at pressure node
        );
        assert!(
            f.abs() < 1e-30,
            "Force at pressure node should be zero, got {f}"
        );
    }

    #[test]
    fn test_radiation_force_matches_negative_gorkov_potential_gradient() {
        let radius = 3.5e-6_f64;
        let freq = 2.0e6;
        let p0 = 500_000.0;
        let rho = RHO_PLASMA;
        let c = SPEED_OF_SOUND_PLASMA;
        let lambda = c / freq;
        let dx = lambda * 1e-5;

        // Bruus (2012), Eq. 27b. Differentiate the potential from the pressure
        // and velocity fields independently of the closed-form force.
        let kappa = 1.0 / (rho * c.powi(2));
        let f1 = 1.0 - KAPPA_RBC / kappa;
        let f2 = 2.0 * (RHO_RBC / rho - 1.0) / (2.0 * RHO_RBC / rho + 1.0);
        let volume = (4.0 / 3.0) * PI * radius.powi(3);
        let potential = |x: f64| {
            let phase = std::f64::consts::TAU * x / lambda;
            let p_squared_mean = (p0 * phase.sin()).powi(2) / 2.0;
            let v_squared_mean = (p0 / (rho * c) * phase.cos()).powi(2) / 2.0;
            volume * (f1 * kappa / 2.0 * p_squared_mean - 0.75 * rho * f2 * v_squared_mean)
        };

        let phi = acoustic_contrast_factor(RHO_RBC, rho, KAPPA_RBC, KAPPA_PLASMA);
        for fraction in [
            -3.0 / 16.0,
            -1.0 / 8.0,
            -1.0 / 16.0,
            1.0 / 16.0,
            1.0 / 8.0,
            3.0 / 16.0,
        ] {
            let x = fraction * lambda;
            let expected = -(potential(x + dx) - potential(x - dx)) / (2.0 * dx);
            let force = acoustic_radiation_force(radius, phi, freq, p0, rho, c, x);
            assert!(
                (force / expected - 1.0).abs() < 1e-6,
                "At x/λ={fraction}: expected {expected:.6e} N, got {force:.6e} N"
            );
        }
    }

    #[test]
    fn test_radiation_force_scales_with_radius_cubed() {
        let phi = acoustic_contrast_factor(RHO_RBC, RHO_PLASMA, KAPPA_RBC, KAPPA_PLASMA);
        let freq = 2.0e6;
        let lambda = SPEED_OF_SOUND_PLASMA / freq;
        let x = lambda / 8.0;
        let r1 = 3.5e-6;
        let r2 = 2.0 * r1; // double the radius

        let f1 = acoustic_radiation_force(
            r1,
            phi,
            freq,
            500_000.0,
            RHO_PLASMA,
            SPEED_OF_SOUND_PLASMA,
            x,
        );
        let f2 = acoustic_radiation_force(
            r2,
            phi,
            freq,
            500_000.0,
            RHO_PLASMA,
            SPEED_OF_SOUND_PLASMA,
            x,
        );

        let ratio = f2 / f1;
        assert!(
            (ratio - 8.0).abs() < 1e-10,
            "Doubling radius should give 8x force (r³ scaling), got ratio {ratio}"
        );
    }

    // ── acoustic_energy_density ────────────────────────────────────────────

    #[test]
    fn test_energy_density_positive() {
        let e = acoustic_energy_density(500_000.0, RHO_PLASMA, SPEED_OF_SOUND_PLASMA);
        assert!(
            e > 0.0,
            "Energy density must be positive for p₀ > 0, got {e}"
        );
    }

    #[test]
    fn test_energy_density_scales_with_pressure_squared() {
        let e1 = acoustic_energy_density(100_000.0, RHO_PLASMA, SPEED_OF_SOUND_PLASMA);
        let e2 = acoustic_energy_density(200_000.0, RHO_PLASMA, SPEED_OF_SOUND_PLASMA);
        let ratio = e2 / e1;
        assert!(
            (ratio - 4.0).abs() < 1e-10,
            "Doubling pressure should give 4x energy density, got ratio {ratio}"
        );
    }

    #[test]
    fn test_energy_density_zero_pressure() {
        let e = acoustic_energy_density(0.0, RHO_PLASMA, SPEED_OF_SOUND_PLASMA);
        assert!(
            e.abs() < 1e-30,
            "Energy density should be zero for zero pressure, got {e}"
        );
    }
}
