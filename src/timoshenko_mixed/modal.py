"""Modal verification of the nonsymmetric mixed beam matrix pencil.

The lowest positive, numerically real eigenvalue is selected for the
specified support conditions. The returned shape has unit maximum
transverse-displacement amplitude and a deterministic positive dominant
displacement. The eigenpair describes the semidiscrete model, not an
independent continuum solution.
"""
from __future__ import annotations

import numpy as np
from scipy.linalg import eig

from .model import Beam, assemble_stiffness
from .dynamic import Boundary, assemble_mass, _free_dofs


def first_mixed_mode(beam: Beam, n_nodes: int, *,
                     boundary: Boundary = "pinned-pinned") -> tuple[float, np.ndarray]:
    """Return angular frequency (rad/s) and normalized full mixed DOF vector."""
    _, stiffness = assemble_stiffness(beam, n_nodes)
    _, mass = assemble_mass(beam, n_nodes)
    free = _free_dofs(n_nodes, boundary)
    k = stiffness[free, :][:, free].toarray()
    m = mass[free, :][:, free].toarray()
    eigenvalues, vectors = eig(k, m)
    candidates = np.flatnonzero(
        np.isfinite(eigenvalues) & (eigenvalues.real > 0)
        & (np.abs(eigenvalues.imag) < 1e-5 * eigenvalues.real)
    )
    if not candidates.size:
        raise ValueError("No positive numerically real mixed eigenvalue")
    idx = candidates[np.argmin(eigenvalues[candidates].real)]
    vector = np.zeros(2 * n_nodes, dtype=complex)
    vector[free] = vectors[:, idx]
    # The eigenvector phase is arbitrary. Anchor the phase at the
    # dominant transverse-displacement DOF, then normalize its magnitude.
    # A relative tie tolerance selects the first of symmetric near-equal peaks.
    displacement = np.abs(vector[::2])
    peak = float(displacement.max())
    if not np.isfinite(peak) or peak == 0:
        raise ValueError("Selected eigenmode has no finite transverse displacement")
    anchor = 2 * int(np.flatnonzero(displacement >= peak * (1 - 1e-10))[0])
    vector *= np.conj(vector[anchor]) / abs(vector[anchor])
    shape = vector.real / peak
    if not np.isfinite(shape).all():
        raise FloatingPointError("Non-finite normalized mixed eigenmode")
    return float(np.sqrt(eigenvalues[idx].real)), shape
