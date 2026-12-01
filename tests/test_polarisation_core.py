import numpy as np
import pytest

from pyspinw.components.polarisation import polarisation_tensor

def test_unpolarised():
    """ Test for pa=pp=0"""

    z = polarisation_tensor((0,0,0), (0,0,0))

    assert np.allclose(z[:,:,0], 0.5*np.eye(3))

@pytest.mark.parametrize("index", range(3))
def test_parallel(index):
    v = np.zeros((3, ))
    v[index] = 1.0

    z = polarisation_tensor(v, v)

    expected = np.zeros((3,3,1))
    expected[index, index, 0] = 1.0

    assert np.allclose(z, expected)

