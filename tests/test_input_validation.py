"""Input validation and finite-state regression tests."""
import numpy as np
import pytest

from timoshenko_mixed import (
    Beam, solve_static, solve_dynamic, solve_reference_static,
    solve_reference_dynamic, load_multiplier, recover_element_stress,
    simply_supported_timoshenko_frequency, simply_supported_uniform_midspan,
    simply_supported_center_point_midspan, reference_first_frequencies,
)
from timoshenko_mixed.model import element_stiffness, assemble_stiffness
from timoshenko_mixed.dynamic import element_mass, assemble_mass
from timoshenko_mixed.reference import reference_element_matrices, assemble_reference, reference_load


@pytest.mark.parametrize("name", ["length", "width", "height", "young_modulus", "density", "shear_correction", "poisson_ratio"])
@pytest.mark.parametrize("value", [np.nan, np.inf, -np.inf])
def test_nonfinite_beam_properties(name, value):
    with pytest.raises(ValueError):
        Beam(**{name: value})


@pytest.mark.parametrize("element", [element_stiffness, element_mass, reference_element_matrices])
@pytest.mark.parametrize("length", [np.nan, np.inf, 0.0, -0.1])
def test_invalid_element_length(element, length):
    with pytest.raises(ValueError):
        element(Beam(), length)


@pytest.mark.parametrize("assemble", [assemble_stiffness, assemble_mass, assemble_reference])
@pytest.mark.parametrize("n", [3.0, True, 2, np.nan])
def test_invalid_node_count(assemble, n):
    with pytest.raises(ValueError, match="integer"):
        assemble(Beam(), n)


def test_numpy_integer_node_count_supported():
    for assemble in (assemble_stiffness, assemble_mass, assemble_reference):
        assert len(assemble(Beam(), np.int64(5))[0]) == 5


@pytest.mark.parametrize("solver", [solve_static, solve_dynamic, solve_reference_static, solve_reference_dynamic])
@pytest.mark.parametrize("name,value", [("distributed_intensity", np.nan), ("point_force", np.inf)])
def test_nonfinite_loads(solver, name, value):
    with pytest.raises(ValueError, match="finite"):
        solver(5, **{name: value})


@pytest.mark.parametrize("solver", [solve_dynamic, solve_reference_dynamic])
def test_tiny_noninteger_time_grid_rejected(solver):
    with pytest.raises(ValueError, match="integer"):
        solver(5, t_end=2.4e-13, dt=1e-13)


@pytest.mark.parametrize("t,duration", [(np.nan, 1.), (np.inf, 1.), (.5, np.nan), (.5, np.inf)])
def test_nonfinite_load_profile(t, duration):
    with pytest.raises(ValueError, match="finite"):
        load_multiplier(t, "constant", duration)


@pytest.mark.parametrize("nodes,moments", [
    ([0., np.nan], [1., 2.]),
    ([0., np.inf], [1., 2.]),
    ([0., 1.], 2.),
    ([0., 1.], [1., np.nan]),
])
def test_invalid_stress_data(nodes, moments):
    with pytest.raises(ValueError):
        recover_element_stress(nodes, moments)


@pytest.mark.parametrize("nodes", [[0., np.nan], [0., 0.], [0.], [[0., 1.]]])
def test_invalid_reference_coordinates(nodes):
    with pytest.raises(ValueError):
        reference_load(nodes, 1., 0., 0., 0.)


@pytest.mark.parametrize("mode", [True, 1.5, np.nan, 0])
def test_invalid_analytical_mode(mode):
    with pytest.raises(ValueError, match="integer"):
        simply_supported_timoshenko_frequency(Beam(), mode)


@pytest.mark.parametrize("count", [True, 1.5, 0, 100])
def test_invalid_frequency_count(count):
    with pytest.raises(ValueError, match="count"):
        reference_first_frequencies(Beam(), 5, count=count)


@pytest.mark.parametrize("function", [simply_supported_uniform_midspan, simply_supported_center_point_midspan])
def test_nonfinite_analytical_load(function):
    with pytest.raises(ValueError, match="finite"):
        function(Beam(), np.nan)
