import numpy as np
from pyspinw import Site, UnitCell, Structure, RotationSupercell, Hamiltonian, HeisenbergExchange

def test_helix_multicell():
    """Test that a helix using the rotating frame with one or two atoms per cell is equivalent"""
    phi = 0.4 * np.pi
    uc = UnitCell(6.0, 8.0, 8.0)
    a = Site(0.0, 0, 0, 1, 0, 0, name='A')
    b = Site(0.5, 0, 0, np.cos(phi), np.sin(phi), 0, name='B')
    j1, j2 = -1.0, 1 / (4 * np.cos(phi))
    ham1 = Hamiltonian(Structure([a], uc, supercell=RotationSupercell(perpendicular=[0, 0, 1], propagation_vector=[0.2, 0, 0])),
                       [HeisenbergExchange(a, a, j1, (1, 0, 0)), HeisenbergExchange(a, a, j2, (2, 0, 0))])
    ham2 = Hamiltonian(Structure([a, b], uc, supercell=RotationSupercell(perpendicular=[0, 0, 1], propagation_vector=[0.4, 0, 0])),
                       [HeisenbergExchange(a, b, j1, (0, 0, 0)), HeisenbergExchange(b, a, j1, (1, 0, 0)),
                        HeisenbergExchange(a, a, j2, (1, 0, 0)), HeisenbergExchange(b, b, j2, (1, 0, 0))])

    e1, i1 = ham1._energies_and_intensities(np.array([[0.13, 0, 0]]), intensity_unit='spin', use_rust=False)
    e2, i2 = ham2._energies_and_intensities(np.array([[0.26, 0, 0]]), intensity_unit='spin', use_rust=False)
    id1, id2 = np.where((e1[0] > 0) & (i1[0] > 1e-6)), np.where((e2[0] > 0) & (i2[0] > 1e-6))
    np.testing.assert_allclose(e1[0][id1], e2[0][id2], atol=1e-5, rtol=0)
    np.testing.assert_allclose(i1[0][id1], i2[0][id2], atol=1e-5, rtol=0.02)
