# Aequitas analytical-validation metrics

## Context

The public `cfd-validation::analytical::WomersleyFlow` configuration stored
radius, density, viscosity, angular frequency, and pressure-gradient amplitude
as raw generic scalars even though the canonical `cfd-1d` Womersley evaluator
already accepted typed values. The boundary therefore discarded dimensions
before validation and direct reuse.

## Decision

Store the fixed-dimension Womersley configuration with Aequitas:

- `Length` for radius;
- `MassDensity` for density;
- `DynamicViscosity` for viscosity;
- `ReciprocalTime` for angular frequency; and
- `PressureGradient` for the driving gradient.

Return `Dimensionless`, `Velocity`, `Length`, `Pressure`, and
`VolumetricFlowRate` from the corresponding derived metrics. Extract base
scalars only for the analytical Bessel/formula implementation and the
`AnalyticalSolution` mesh-coordinate boundary. The canonical `cfd-1d`
Womersley profile remains the single evaluator; no consumer wrapper or
parallel scalar API is retained.

## Eunomia compatibility

The public model remains constrained by Eunomia `RealField` because its
validation and classification metrics require ordered real values. The
canonical evaluator may use complex Bessel/phasor intermediates internally,
but those values do not cross the Aequitas physical boundary. Eunomia's
`Complex<T>` is the real-plus-quadrature representation; it does not define a
separate imaginary-unit physical quantity, and this model does not need one.

## Follow-on audit

The canonical published cavity reference is owned by
`benchmarks::cavity::LidDrivenCavity::ghia_u_centerline` alongside the other
benchmark problems. Dense sampled fields, coordinates, interpolation tables,
dimensionless coefficients, and runtime-exponent formula parameters remain
explicit scalar boundaries.

## Verification

The Womersley public-field residue scan, targeted Rustfmt, and `git diff
--check` pass. The pinned cfd-validation test-target check is currently
blocked before this crate by peer-dirty `cfd-math` unresolved `leto-ops`
symbols in `linear_solver/block_preconditioner.rs:26-28` and the missing
`factor_sparse_with_symbolic` method at line 769.

## Couette and Poiseuille

`CouetteFlow` stores wall velocity, gap height, pressure gradient, and
dynamic viscosity as Aequitas `Velocity`, `Length`, `PressureGradient`, and
`DynamicViscosity`. Its shear rate, wall stress, and Reynolds number return
`ReciprocalTime`, `Pressure`, and `Dimensionless` respectively. The wall
stresses are separate methods because a pressure gradient makes them differ.

Every pressure-driven reference flow takes the driving gradient `G = −dp/dx`
and returns `p(x) = −G·x`. The convention is part of the public documentation
of `cfd_validation::analytical`, and
`tests/main/analytical_governing_equations.rs` substitutes each flow into the
momentum equation, so velocity and pressure cannot drift apart.

`PoiseuilleFlow` stores its maximum velocity, characteristic length, pressure
gradient, and viscosity with the same typed boundary. Its velocity and
Reynolds calculations return `Velocity` and `Dimensionless`. The runtime
geometry is closed by `PoiseuilleFlowRate`: plates return
`AreaPerTime` (`m²/s`, flow per unit width), while pipes return
`VolumetricFlowRate` (`m³/s`). This preserves the distinction instead of
coercing both formulas to one scalar dimension.

The formula and `AnalyticalSolution` mesh-coordinate boundaries extract base
values explicitly. These validation contracts require Eunomia `RealField`;
complex intermediates and quadrature values are not physical-unit inputs for
this family, so no imaginary-unit quantity is introduced.

## Non-Newtonian Poiseuille flow

`PowerLawPoiseuille` stores channel half-width, pressure gradient, and channel
length as Aequitas `Length` and `PressureGradient`. Its centerline and profile
velocities, per-width flow rate, wall stress, wall shear rate, and generalized
Reynolds number return `Velocity`, `AreaPerTime`, `Pressure`,
`ReciprocalTime`, and `Dimensionless`. `CassonPoiseuille` stores the same typed
geometry plus its plug radius and returns typed velocity, wall stress, and
per-width flow rate. `RheologicalModel` uses typed shear rate, stress, and
dynamic viscosity values.

The power-law consistency coefficient uses the formula-bound
`PowerLawConsistency` newtype. Its `Pa·sⁿ` dimension depends on the runtime
flow exponent, so no single Aequitas fixed dimension is valid for arbitrary
`n`; scalar extraction is confined to the power-law/Casson formulas and the
numerical integration boundary. The public model remains real-valued under
Eunomia `RealField`; complex values and imaginary-unit quantities do not apply
to this ordered rheology contract.

## Legacy analytical benchmark consolidation

The former raw-scalar Couette, Poiseuille, and Taylor-Green implementations in
`analytical_benchmarks` duplicated the canonical analytical modules and have
been removed. The physics-validation consumer now constructs the canonical
Aequitas-backed models and matches their typed geometry-dependent result enums.
`benchmarks::cavity::LidDrivenCavity` owns the Ghia lid-driven-cavity reference
tables. The normalized dimensionless samples stay scalar because they are
benchmark data, not physical-unit model state. Eunomia real-field execution is
preserved and no complex or imaginary-unit metric is introduced.

## Stokes flow around a sphere

`StokesFlow` stores sphere radius, free-stream velocity, dynamic viscosity,
and density as Aequitas `Length`, `Velocity`, `DynamicViscosity`, and
`MassDensity`. Its drag law returns `Force`, the drag coefficient and Reynolds
number return `Dimensionless`, and the spherical stream function returns
`VolumetricFlowRate` because its definition is velocity times area.

The analytical vector and pressure methods retain raw mesh-coordinate values
at the `AnalyticalSolution` boundary. The physical configuration and direct
metrics remain real-valued under Eunomia `RealField`; no complex or
imaginary-unit quantity is introduced.

## Taylor-Green vortex

`TaylorGreenVortex` stores its characteristic length, velocity, kinematic
viscosity, and density with Aequitas `Length`, `Velocity`,
`KinematicViscosity`, and `MassDensity`. Its Reynolds number, decay rate, and
enstrophy return `Dimensionless`, `ReciprocalTime`, and
`ReciprocalTimeSquared`.

Dimensionality is part of the type. `TaylorGreenVortex` is the
two-dimensional exact solution and returns its kinetic energy per unit depth as
`Force`. `TaylorGreen3dInitial` is the three-dimensional initial condition and
returns `Energy`; it does not implement `AnalyticalSolution` because no closed
form exists for `t > 0`. `EthierSteinmanFlow` is the exact time-dependent
three-dimensional reference. The analytical and mesh boundaries extract base
scalars only for trigonometric formulas and coordinate arrays. The 3D DNS
benchmark converts its typed reference energy at the benchmark/report boundary.

The model remains real-valued under Eunomia `RealField`; no complex or
imaginary-unit quantity applies. Aequitas owns `ReciprocalTimeSquared` rather
than a consumer-local unit alias.

## Blasius boundary layer

`BlasiusBoundaryLayer` stores free-stream velocity, kinematic viscosity,
fluid density, and streamwise position as Aequitas `Velocity`,
`KinematicViscosity`, `MassDensity`, and `Length`. Local Reynolds number,
boundary-layer/displacement/momentum thickness, shape factor, wall shear
stress, skin friction, and similarity variables return typed
`Dimensionless`, `Length`, `Length`, `Length`, `Dimensionless`, `Pressure`,
`Dimensionless`, and `Dimensionless` values. `velocity_at` returns typed
`Velocity` for typed coordinate inputs.

The wall-shear formula derives dynamic viscosity as `rho * nu`; the previous
unit-density assumption is removed. Tabulated interpolation and the
`AnalyticalSolution` mesh-coordinate boundary extract scalar values
explicitly. The model remains real-valued under Eunomia `RealField`; no
complex or imaginary-unit quantity applies.
