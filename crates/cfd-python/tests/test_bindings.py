"""Value-semantic smoke tests for the installed cfdrs-python wheel."""

import importlib.metadata
import math

import cfd_python
import pytest


def test_module_version_matches_wheel_metadata() -> None:
    """The Python module reports the version encoded in its wheel."""
    assert cfd_python.__version__ == importlib.metadata.version("cfdrs-python")


def test_casson_viscosity_matches_its_constitutive_equation() -> None:
    """The binding preserves the input-sensitive Casson constitutive law."""
    blood = cfd_python.CassonBlood()
    shear_rate = 25.0
    expected = (
        math.sqrt(blood.yield_stress() / shear_rate)
        + math.sqrt(blood.viscosity_high_shear())
    ) ** 2

    assert math.isclose(
        blood.apparent_viscosity(shear_rate),
        expected,
        rel_tol=2.0e-15,
        abs_tol=0.0,
    )
    assert blood.apparent_viscosity(1.0) > blood.apparent_viscosity(100.0)


def test_womersley_number_matches_dimensionless_definition() -> None:
    """The binding computes alpha = R * sqrt(omega * rho / mu)."""
    radius = 5.0e-3
    omega = 2.0 * math.pi
    density = 1060.0
    viscosity = 4.0e-3
    womersley = cfd_python.WomersleyNumber(radius, omega, density, viscosity)
    expected = radius * math.sqrt(omega * density / viscosity)

    assert math.isclose(womersley.value(), expected, rel_tol=2.0e-15, abs_tol=0.0)
    assert womersley.flow_regime() == "Inertial"


def test_poiseuille_solver_returns_analytical_profile_values() -> None:
    """The installed binding returns the analytical channel-flow values."""
    height = 2.0e-3
    width = 1.0e-2
    length = 5.0e-2
    pressure_drop = 100.0
    # The Newtonian branch uses cfd_core's canonical infinite-shear blood
    # viscosity (0.00345 Pa·s; Cho & Kensey, 1991).
    viscosity = 3.45e-3
    solver = cfd_python.Poiseuille2DSolver(height, width, length, 9, 5)
    result = solver.solve(pressure_drop, "newtonian")
    expected_max = height**2 * (pressure_drop / length) / (8.0 * viscosity)
    expected_flow_rate = (2.0 / 3.0) * expected_max * height * width

    assert math.isclose(result.max_velocity, expected_max, rel_tol=2.0e-15)
    assert math.isclose(result.flow_rate, expected_flow_rate, rel_tol=2.0e-15)
    assert result.u_centerline[0] == 0.0
    assert math.isclose(result.u_centerline[2], result.max_velocity, rel_tol=2.0e-15)
    assert result.u_centerline[-1] == 0.0


def test_venturi_reports_the_flux_imbalance_of_the_solution() -> None:
    """The error is that of an iterative solution: small, but not exactly zero."""
    solver = cfd_python.VenturiSolver2D(
        w_inlet=200e-6,
        w_throat=100e-6,
        l_inlet=200e-6,
        l_converge=100e-6,
        l_throat=200e-6,
        l_diverge=200e-6,
        nx=28,
        ny=16,
    )
    result = solver.solve(0.01, "newtonian")

    assert 0.0 < result.mass_conservation_error < 0.01


@pytest.mark.parametrize(
    ("width", "length", "angle", "nx", "flow_rate"),
    [
        (0.0, 2.0e-3, 0.4, 40, 1.0e-4),
        (-1.0e-3, 2.0e-3, 0.4, 40, 1.0e-4),
        (math.nan, 2.0e-3, 0.4, 40, 1.0e-4),
        (1.0e-3, 0.0, 0.4, 40, 1.0e-4),
        (1.0e-3, -1.0e-3, 0.4, 40, 1.0e-4),
        (1.0e-3, 2.0e-3, math.nan, 40, 1.0e-4),
        (1.0e-3, 2.0e-3, 0.4, 0, 1.0e-4),
        (1.0e-3, 2.0e-3, 0.4, 1, 1.0e-4),
        (1.0e-3, 2.0e-3, 0.4, 2, 1.0e-4),
        (1.0e-3, 2.0e-3, 0.4, 40, math.inf),
    ],
)
def test_trifurcation_rejects_a_flow_it_cannot_solve(
    width: float, length: float, angle: float, nx: int, flow_rate: float
) -> None:
    """Without a flow there is no mass error, and least of all one of zero."""
    solver = cfd_python.TrifurcationSolver2D(width, length, angle, nx=nx)
    with pytest.raises(RuntimeError, match="Trifurcation solver error"):
        solver.solve(flow_rate, "newtonian")


def test_trifurcation_solves_the_given_flow() -> None:
    """The solver used to ignore its arguments and to return a fluid at rest."""
    width = 1.0e-3
    solver = cfd_python.TrifurcationSolver2D(width, 2.0e-3, 0.4, nx=40)

    for flow_rate in (1.0e-4, 2.0e-4):
        result = solver.solve(flow_rate, "newtonian")
        assert math.isclose(result.q_parent, flow_rate, rel_tol=0.05)
        assert result.q_out > 0.0
        error = abs(result.q_parent - result.q_out) / result.q_parent
        assert math.isclose(result.mass_conservation_error, error, rel_tol=1.0e-9)
        assert error < 0.01
