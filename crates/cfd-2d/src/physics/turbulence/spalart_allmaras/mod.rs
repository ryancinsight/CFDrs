//! # Spalart-Allmaras One-Equation Turbulence Model
//!
//! ## Mathematical Foundation
//!
//! The Spalart-Allmaras (SA) model is a one-equation turbulence model that solves
//! a transport equation for a modified turbulent kinematic viscosity $\tilde{\nu}$.
//!
//! **Reference:** Spalart, P. R., & Allmaras, S. R. (1994). "A one-equation turbulence
//! model for aerodynamic flows." *La Recherche Aérospatiale*, 1, 5-21.
//!
//! This is the 1994 model without the trip term $f_{t1}$, and with the limiter of the
//! modified vorticity from Allmaras, Johnson & Spalart (2012). The NASA Turbulence
//! Modeling Resource calls it the standard version, "SA".
//!
//! ### Governing Transport Equation
//!
//! The SA model solves a single transport equation for the modified turbulent viscosity:
//!
//! ```math
//! \frac{D\tilde{\nu}}{Dt} = C_{b1} (1 - f_{t2}) \tilde{S} \tilde{\nu} - \left( C_{w1} f_w - \frac{C_{b1}}{\kappa^2} f_{t2} \right) \left( \frac{\tilde{\nu}}{\tilde{d}} \right)^2 + \frac{1}{\sigma} \left[ \nabla \cdot \left( (\nu + \tilde{\nu}) \nabla \tilde{\nu} \right) + C_{b2} |\nabla \tilde{\nu}|^2 \right]
//! ```
//!
//! where:
//! - $\tilde{S}$ is the modified vorticity magnitude
//! - $\tilde{d}$ is the distance to the nearest wall
//! - $f_w$ is the wall destruction function
//! - $f_{t2} = C_{t3} \exp(-C_{t4} \chi^2)$ is the laminar suppression function. It is
//!   negligible for $\chi \gtrsim 3$. Below $\chi \approx 0.6$ the production is
//!   negative, so a flow turns turbulent only from inlet or initial values of
//!   $\tilde{\nu} \approx 3\nu$ to $5\nu$.
//!
//! ### Turbulent Viscosity Calculation
//!
//! The eddy viscosity is computed from the modified viscosity using damping functions:
//!
//! ```math
//! \nu_t = \tilde{\nu} f_{v1}
//! ```
//!
//! where the damping function $f_{v1}$ is:
//!
//! ```math
//! f_{v1} = \frac{\chi^3}{\chi^3 + C_{v1}^3}, \quad \chi = \frac{\tilde{\nu}}{\nu}
//! ```
//!
//! ### Modified Vorticity Magnitude
//!
//! The modified vorticity $\tilde{S}$ adds a wall term $\bar{S}$ to the vorticity.
//! $f_{v2}$ is negative for $1 \lesssim \chi \lesssim 18$, and the limiter keeps
//! $\tilde{S} \geq (1 - C_{v3})\Omega$ there:
//!
//! ```math
//! \bar{S} = \frac{\tilde{\nu}}{\kappa^2 \tilde{d}^2} f_{v2}, \qquad
//! \tilde{S} = \begin{cases}
//!   \Omega + \bar{S} & \bar{S} \geq -C_{v2} \Omega \\
//!   \Omega + \dfrac{\Omega (C_{v2}^2 \Omega + C_{v3} \bar{S})}{(C_{v3} - 2 C_{v2}) \Omega - \bar{S}} & \text{otherwise}
//! \end{cases}
//! ```
//!
//! where:
//! - $\Omega = \sqrt{2 \Omega_{ij} \Omega_{ij}}$ is the vorticity magnitude
//! - $\kappa = 0.41$ is the von Kármán constant
//! - $f_{v2}$ is the secondary damping function:
//!
//! ```math
//! f_{v2} = 1 - \frac{\chi}{1 + \chi f_{v1}}
//! ```
//!
//! ## Model Functions and Terms
//!
//! ### Production Term
//!
//! The production of turbulent kinetic energy is modeled as:
//!
//! ```math
//! P = C_{b1} \tilde{S} \tilde{\nu}
//! ```
//!
//! ### Wall Destruction Function
//!
//! The wall destruction function $f_w$ provides the correct near-wall behavior:
//!
//! ```math
//! f_w = g \left[ \frac{1 + C_{w3}^6}{g^6 + C_{w3}^6} \right]^{1/6}
//! ```
//!
//! where:
//!
//! ```math
//! g = r + C_{w2} (r^6 - r), \quad r = \frac{\tilde{\nu}}{\tilde{S} \kappa^2 \tilde{d}^2}
//! ```
//!
//! ### Destruction Term
//!
//! The destruction term ensures decay near walls:
//!
//! ```math
//! D = C_{w1} f_w \left( \frac{\tilde{\nu}}{\tilde{d}} \right)^2
//! ```
//!
//! ## Model Constants
//!
//! ### Standard SA Constants (Spalart & Allmaras, 1994)
//!
//! | Constant | Value | Description |
//! |----------|-------|-------------|
//! | $C_{b1}$ | 0.1355 | Production coefficient |
//! | $C_{b2}$ | 0.622 | Cross-diffusion coefficient |
//! | $C_{v1}$ | 7.1 | Primary damping coefficient |
//! | $C_{v2}$ | 0.7 | Limiter of $\tilde{S}$ (2012) |
//! | $C_{v3}$ | 0.9 | Limiter of $\tilde{S}$ (2012) |
//! | $C_{w1}$ | $\frac{C_{b1}}{\kappa^2} + \frac{1 + C_{b2}}{\sigma}$ | Destruction coefficient |
//! | $C_{w2}$ | 0.3 | Wall destruction coefficient |
//! | $C_{w3}$ | 2.0 | Wall destruction coefficient |
//! | $\sigma$ | $\frac{2}{3}$ | Turbulent Prandtl number |
//! | $\kappa$ | 0.41 | von Kármán constant |
//!
//! ### Trip Terms (Optional)
//!
//! For transition modeling, additional trip terms can be included:
//!
//! ```math
//! F_{t1} = C_{t1} g_t \exp\left( -C_{t2} \frac{\omega_t^2}{\Delta U^2} - C_{t3} \sqrt{\frac{\omega_t}{\Delta U}} \tilde{d}^2 \right)
//! ```
//!
//! where $C_{t1} = 1$, $C_{t2} = 2$, $C_{t3} = 1.2$, $C_{t4} = 0.5$.
//!
//! ## Boundary Conditions
//!
//! ### Wall Boundary Conditions
//!
//! `SpalartAllmaras::set_boundaries` sets the condition of each side of the grid. A new
//! model has a wall on all four. At solid walls, the modified turbulent viscosity is set
//! to zero:
//!
//! ```math
//! \tilde{\nu}|_{wall} = 0
//! ```
//!
//! ### Inlet/Outlet Conditions
//!
//! Inlet conditions are specified based on experimental data or freestream values.
//! Outlet conditions use zero-gradient (Neumann) boundary conditions.
//!
//! ### Far-Field Conditions
//!
//! In the freestream, $\tilde{\nu}$ approaches a small positive value to maintain
//! numerical stability while ensuring negligible turbulent viscosity.
//!
//! ## Numerical Implementation
//!
//! ### Discretization
//!
//! The finite-volume kernel shared by the RANS models of this crate evaluates advection
//! and diffusion at the faces of the control volumes. Diffusion is conservative and
//! second-order accurate with the face coefficient
//! $(\nu + \frac{1}{2}(\tilde{\nu}_P + \tilde{\nu}_N))/\sigma$, and advection uses a
//! limited second-order upwind value. The destruction is linearised and implicit.
//!
//! ### Stability
//!
//! 1. **Time step**: `update` divides an interval longer than the stability limit
//!    $\Delta t \sum_f (|u_f| + \Gamma_f/d_f) A_f/V \leq 1$ into sub-steps.
//! 2. **Positivity**: $\tilde{\nu} \geq 0$ holds by construction within that limit.
//! 3. **Wall distance calculation**: Accurate $\tilde{d}$ computation is crucial
//!
//! ## Validation and Accuracy
//!
//! ### Theoretical Validation
//!
//! The SA model has been extensively validated against:
//! - Flat plate boundary layers
//! - Airfoil flows (NACA 0012, RAE 2822)
//! - Backward-facing step flows
//! - Jet flows and mixing layers
//! - High-lift configurations
//!
//! ### Key Strengths
//!
//! 1. **Computational efficiency**: Single transport equation
//! 2. **Wall treatment**: No wall functions required
//! 3. **Robustness**: Stable for wide range of flow conditions
//! 4. **Accuracy**: Good prediction of separation and reattachment
//! 5. **Convergence**: Fast convergence properties
//!
//! ### Limitations
//!
//! 1. **Freestream dependence**: Requires careful specification of freestream $\tilde{\nu}$
//! 2. **3D flows**: May require rotation/curvature corrections
//! 3. **Compressibility**: Needs modifications for high-speed flows
//! 4. **Transition**: No built-in transition modeling (requires extensions)
//!
//! ## Implementation Notes
//!
//! This implementation provides:
//! - The SA transport equation with convection, without the trip term $f_{t1}$
//! - Accurate wall distance calculation for 2D domains
//! - Proper boundary condition enforcement
//! - Numerical stability safeguards
//! - Comprehensive validation tests
//!
//! The SA model is particularly well-suited for:
//! - Aerospace applications (airfoils, wings, nacelles)
//! - External aerodynamics with complex geometries
//! - Flows with massive separation
//! - Industrial applications requiring robust turbulence modeling
//!
//! ## Extensions and Variants
//!
//! ### SA with Rotation/Curvature Correction (SARC)
//!
//! Adds terms to account for rotational and curvature effects:
//!
//! ```math
//! \frac{D\tilde{\nu}}{Dt} = \dots + C_{rot} \frac{\tilde{\nu}}{\tilde{d}^2} f_{r1} |\nabla \times \vec{U}|
//! ```
//!
//! ### Negative SA (SA-)
//!
//! Modified version with improved freestream behavior:
//!
//! ```math
//! \nu_t = \tilde{\nu} f_{v1}, \quad f_{v1} = \frac{\chi^3}{\chi^3 + C_{v1}^3} \cdot \frac{1 + \chi/C_{v1}}{1 + \chi}
//! ```
//!
//! ### SA with Quadratic Constitutive Relation (SA-QCR)
//!
//! Includes non-linear eddy viscosity terms for improved anisotropy prediction.
//!
//! ## References
//!
//! - Spalart, P. R., & Allmaras, S. R. (1992). "A one-equation turbulence model for aerodynamic flows." In *30th Aerospace Sciences Meeting* (p. 439).
//! - Spalart, P. R., & Allmaras, S. R. (1994). "A one-equation turbulence model for aerodynamic flows." *La Recherche Aérospatiale*, 1, 5-21.
//! - Allmaras, S. R., Johnson, F. T., & Spalart, P. R. (2012). "Modifications and clarifications for the implementation of the Spalart-Allmaras turbulence model." *7th International Conference on Computational Fluid Dynamics*, ICCFD7-1902.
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

mod model;
mod solver;
mod wall_distance;

pub use model::SpalartAllmaras;

#[cfg(test)]
mod tests;
