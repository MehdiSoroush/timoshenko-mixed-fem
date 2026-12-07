"""Mixed modal benchmark and reproducible modal amplitude convention."""
import numpy as np
import pytest
from timoshenko_mixed import Beam, simply_supported_timoshenko_frequency
from timoshenko_mixed.modal import first_mixed_mode
from timoshenko_mixed.model import assemble_stiffness
from timoshenko_mixed.dynamic import assemble_mass, _free_dofs


@pytest.mark.parametrize("n", [9, 41, 65])
def test_first_mixed_mode_is_finite_normalized_and_constrained(n):
    b = Beam()
    omega, shape = first_mixed_mode(b, n)
    assert np.isfinite(omega) and omega > 0
    assert shape.shape == (2*n,)
    assert np.isfinite(shape).all()
    assert np.max(abs(shape[::2])) == pytest.approx(1.0)
    anchor = np.flatnonzero(abs(shape[::2]) >= 1-1e-10)[0]
    assert shape[2*anchor] > 0
    assert np.all(shape[[0,1,2*n-2,2*n-1]] == 0)
    _, K = assemble_stiffness(b,n)
    _, M = assemble_mass(b,n)
    free = _free_dofs(n,"pinned-pinned")
    k, m = K[free,:][:,free], M[free,:][:,free]
    v = shape[free]
    residual = k@v - omega**2*(m@v)
    scale = np.linalg.norm(k@v) + np.linalg.norm(omega**2*(m@v))
    assert np.linalg.norm(residual)/scale < 1e-5


def test_reported_41_node_frequency_is_reproducible():
    b=Beam()
    omega,_=first_mixed_mode(b,41)
    freq=omega/(2*np.pi)
    exact=simply_supported_timoshenko_frequency(b)
    assert freq == pytest.approx(24.7340902,rel=1e-6)
    assert abs(freq/exact-1)<.001
