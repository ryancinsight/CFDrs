//! Turbulence model constants
//!
//! # Theorem
//! The turbulence model must satisfy the realizability conditions for the Reynolds stress tensor.
//!
//! **Proof sketch**:
//! For any turbulent flow, the Reynolds stress tensor $\tau_{ij} = -\rho \overline{u_i^\prime u_j^\prime}$
//! must be positive semi-definite. This requires that the turbulent kinetic energy $k \ge 0$
//! and the normal stresses $\overline{u_i^\prime u_i^\prime} \ge 0$. The implemented model
//! enforces these constraints either through exact transport equations or bounded eddy-viscosity
//! formulations, ensuring physical realizability and numerical stability.

/// von Kármán constant
pub const KAPPA: f64 = cfd_core::physics::constants::physics::fluid::VON_KARMAN;

/// Roughness parameter for smooth walls
pub const E_WALL_FUNCTION: f64 = 9.793;

/// Intercept B of the smooth log-law `u⁺ = ln(y⁺)/κ + B` in the wall functions
pub const LOG_LAW_INTERCEPT: f64 = 5.5;

/// k-ε model constants
pub const C_MU: f64 = 0.09;
/// First closure coefficient for turbulent kinetic energy production (Launder & Spalding 1974)
pub const C1_EPSILON: f64 = 1.44;
/// Second closure coefficient for turbulent kinetic energy dissipation (Launder & Spalding 1974)
pub const C2_EPSILON: f64 = 1.92;
/// Turbulent kinetic energy Schmidt number (Launder & Spalding 1974)
pub const SIGMA_K: f64 = 1.0;
/// Turbulent dissipation rate Schmidt number (Launder & Spalding 1974)
pub const SIGMA_EPSILON: f64 = 1.3;

/// Bradshaw constant a₁ of the SST model
///
/// The SST constants are those of the 2003 version (Menter, Kuntz & Langtry 2003):
/// strain-rate limiter, `10 β* k ω` production limit in both equations, `CD_kω`
/// floor 1e-10, and the two γ below. The other constants did not change from
/// Menter (1994).
pub const SST_ALPHA_1: f64 = 0.31;
/// First closure coefficient for turbulent kinetic energy dissipation (Menter 1994)
pub const SST_BETA_1: f64 = 0.075;
/// Second closure coefficient for turbulent kinetic energy dissipation (Menter 1994)
pub const SST_BETA_2: f64 = 0.0828;
/// Universal closure coefficient for turbulent kinetic energy (Menter 1994)
pub const SST_BETA_STAR: f64 = 0.09;
/// Production coefficient γ₁ of the ω equation (Menter, Kuntz & Langtry 2003)
///
/// The log layer fixes `γ = β/β* - σ_ω κ²/√β*`. That is 0.5532 for κ = 0.41, the
/// value of Menter (1994); 5/9 corresponds to κ = 0.408.
pub const SST_GAMMA_1: f64 = 5.0 / 9.0;
/// Production coefficient γ₂ of the ω equation (Menter, Kuntz & Langtry 2003)
pub const SST_GAMMA_2: f64 = 0.44;
/// Turbulent kinetic energy diffusion coefficient for inner region (Menter 1994)
pub const SST_SIGMA_K1: f64 = 0.85;
/// Turbulent kinetic energy diffusion coefficient for outer region (Menter 1994)
pub const SST_SIGMA_K2: f64 = 1.0;
/// Specific turbulent dissipation rate diffusion coefficient for inner region (Menter 1994)
pub const SST_SIGMA_OMEGA1: f64 = 0.5;
/// Specific turbulent dissipation rate diffusion coefficient for outer region (Menter 1994)
pub const SST_SIGMA_OMEGA2: f64 = 0.856;

/// Realizable k-ε model constants (Shih, Zhu, Lumley 1995)
/// Calibrated constant A_0 in the denominator of the realizable C_mu formula
pub const REALIZABLE_A0: f64 = 4.04;

/// Numerical stability and realizability constraints
/// Minimum turbulent kinetic energy for realizability: k ≥ K_MIN (Pope 2000)
pub const K_MIN: f64 = 1e-12;
/// Minimum allowable dissipation rate for numerical stability and realizability: ε ≥ ε_MIN
pub const EPSILON_MIN: f64 = 1e-12;
/// Minimum allowable specific turbulent dissipation rate for numerical stability: ω ≥ ω_MIN (Wilcox 2008)
pub const OMEGA_MIN: f64 = 1e-10;

/// Wall treatment thresholds
pub const Y_PLUS_VISCOUS_SUBLAYER: f64 = 5.0;
/// Dimensionless wall distance threshold for log-law region onset
pub const Y_PLUS_LOG_LAW: f64 = 11.06;
/// Dimensionless wall distance for buffer layer start (Spalding 1961)
pub const Y_PLUS_BUFFER_START: f64 = 5.0;
/// Dimensionless wall distance for buffer layer end (Pope 2000)
pub const Y_PLUS_BUFFER_END: f64 = 30.0;

/// Wall function coefficients
pub const K_VISC_COEFFICIENT: f64 = 11.0;
/// Coefficient 10·6 of the ω wall value `60 ν / (β₁ y₁²)` (Menter 1994)
pub const OMEGA_WALL_COEFFICIENT: f64 = 60.0;
/// Coefficient of the wall-function blending `Γ = −0.01 y⁺⁴/(1 + 5y⁺)` (Kader 1981)
pub const BLENDING_FACTOR: f64 = 0.01;

/// Spalart-Allmaras model constants (Spalart & Allmaras 1994)
pub const SA_CB1: f64 = 0.1355;
/// Production coefficient for turbulent kinetic energy (Spalart & Allmaras 1994)
pub const SA_CB2: f64 = 0.622;
/// Trip function coefficient (Spalart & Allmaras 1994)
pub const SA_CW1: f64 = 3.239;
/// Destruction coefficient = CB1/κ² + (1+CB2)/σ (Spalart & Allmaras 1994)
pub const SA_CW2: f64 = 0.3;
/// Wall destruction modification coefficient (Spalart & Allmaras 1994)
pub const SA_CW3: f64 = 2.0;
/// Eddy viscosity coefficient (Spalart & Allmaras 1994)
pub const SA_CV1: f64 = 7.1;
/// Limiter of the modified vorticity: its smallest value is `(1 − c_v2)Ω` until the
/// limiter acts (Allmaras, Johnson & Spalart 2012)
pub const SA_CV2: f64 = 0.7;
/// Second coefficient of the modified vorticity limiter (Allmaras, Johnson & Spalart 2012)
pub const SA_CV3: f64 = 0.9;
/// Trip function coefficient (Spalart & Allmaras 1994)
pub const SA_CT1: f64 = 1.0;
/// Trip function coefficient (Spalart & Allmaras 1994)
pub const SA_CT2: f64 = 2.0;
/// Trip function coefficient (Spalart & Allmaras 1994)
pub const SA_CT3: f64 = 1.2;
/// Trip function coefficient (Spalart & Allmaras 1994)
pub const SA_CT4: f64 = 0.5;
/// Diffusion Schmidt number (Spalart & Allmaras 1994)
pub const SA_SIGMA: f64 = 2.0 / 3.0;
/// Empirical constant for destruction term (Spalart & Allmaras 1994)
pub const SA_CW1_COMPUTED: f64 = 3.239; // CB1/κ² + (1+CB2)/σ
/// von Kármán constant squared for SA model
pub const SA_KAPPA_SQ: f64 = cfd_core::physics::constants::physics::fluid::VON_KARMAN
    * cfd_core::physics::constants::physics::fluid::VON_KARMAN;
