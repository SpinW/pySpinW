"""Compare spinwave calculation implementations.

This file checks that the the Python and Rust implementations of
the spinwave calculation both return the same results for a set
of examples.

"""

import numpy as np
import pytest

from examples.raw_calculations.utils import py_classes, InternalClasses

try:
    from pyspinw.rust import spinwave_calculation as rs_spinwave, Coupling as RsCoupling, MagneticField as RsField
    rs_classes = InternalClasses(coupling=RsCoupling, field=RsField)
except ImportError:
    # we can use the --runxfail option for pytest to then ensure
    # that the Rust tests run and pass if we're expecting Rust to be installed
    pytestmark = pytest.mark.xfail(raises=NameError, reason="Rust module not installed.")

from pyspinw.calculations.spinwave import spinwave_calculation as py_spinwave
from pyspinw.hamiltonian import omegasum

from examples.raw_calculations.ferromagnetic_chain import heisenberg_ferromagnet
from examples.raw_calculations.ferromagnet_gtensor import ferromagnet_gtensor
from examples.raw_calculations.antiferro_chain import antiferro_chain
from examples.raw_calculations.antiferro_ef import antiferro_ef
from examples.raw_calculations.kagome import kagome_ferromagnet
from examples.raw_calculations.kagome_antiferro import kagome_antiferromagnet
from examples.raw_calculations.kagome_supercell import kagome_supercell
from examples.raw_calculations.triangular_antiferro import triangular_antiferro
from examples.raw_calculations.square_antiferro_nonherm import square_antiferro_nonherm
from examples.raw_calculations.antiferro_chain_nonequal import antiferro_chain_nonequal


@pytest.mark.rust
@pytest.mark.parametrize("example",
                         [heisenberg_ferromagnet,
                          ferromagnet_gtensor,
                          antiferro_chain,
                          antiferro_ef,
                          kagome_ferromagnet,
                          kagome_antiferromagnet,
                          triangular_antiferro,
                          square_antiferro_nonherm,
                          ])
def test_calc_impls(example):
    calc_impls(example)

def calc_impls(example):
    """Compare Rust and Python spinwave calculation implementations."""
    rs_energies, rs_sqw, _, _ = rs_spinwave(*example(classes=rs_classes))
    py_energies, py_sqw, _, _ = py_spinwave(*example(classes=py_classes))

    # we test to an absolute tolerance of 1e-6 in line with the MATLAB
    # np.sort only sorts by real part, so can have swapped values if have purely imaginary energies
    rs_energies, py_energies = (np.real(en) + np.imag(en) for en in [rs_energies, py_energies])
    np.testing.assert_allclose(np.sort(rs_energies), np.sort(py_energies), atol=1e-6, rtol=0)
    # remove very large values of intensity
    rs_sqw, py_sqw = (np.array(sqw)[np.where(np.array(sqw) < 100)] for sqw in [rs_sqw, py_sqw])
    np.testing.assert_allclose(np.sort(rs_sqw), np.sort(py_sqw), atol=1e-6, rtol=1.5e-3)
    return rs_energies, rs_sqw

@pytest.mark.rust
def test_kagome_supercell():
    rs_energies, rs_sqw = omegasum(*rs_spinwave(*kagome_supercell(classes=rs_classes))[:2])
    py_energies, py_sqw = omegasum(*py_spinwave(*kagome_supercell(classes=py_classes))[:2])
    np.testing.assert_allclose(rs_energies, py_energies, atol=1e-6, rtol=0)
    np.testing.assert_allclose(rs_sqw, py_sqw, atol=1e-6, rtol=1.5e-3)

@pytest.mark.rust
def test_antiferro_nonequal():
    """Test for ferrimagnetic chain should do additional checks of intensity and energies"""
    energies, sqw = calc_impls(antiferro_chain_nonequal)
    # Checks that lower energy mode has most intensity
    idx = np.argsort(energies[1])
    assert sqw[4+idx[2]] > sqw[4+idx[3]], "Intensity of lower energy mode should be larger"
    np.testing.assert_allclose(np.sort(energies[25]), [-5.2, -4.4, 4.4, 5.2], atol=1e-5, rtol=0) # See issue #296

