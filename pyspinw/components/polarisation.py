import numpy as np
from numpy._typing import ArrayLike

from pyspinw.constants import LEVI_CIVITA


def polarisation_tensor(polariser: ArrayLike, analyser: ArrayLike):
    """Calculates the tensor needed to calculate polarised intensity.

    The polarised intensity will be calculated as

    $I = \sum_{ab} S^\perp_{ab} Z_{ab}$

    where $Z_{ij}$ is given by

    $Z_{ij} =[\frac{1}{16}(1+|\vec{p}_a|^2) (1+|\vec{p}_p|^2) - \frac{1}{4} \vec p_a\cdot \vec p_p] \delta_{ij}$
    $+ \frac{1}{4} \left(\vec p_{a,i}\vec p_{p,j} + \vec p_{a,j}\vec p_{p,i} \right)$
    $+ \frac{1}{8} i \epsilon_{ijk} ((1+|\vec{p}_p|^2)  \vec p_{a,k} - (1+|\vec{p}_a|^2) \vec p_{p,k}))$

    See dev note 012 for details

    """

    # Ultimately, we want to build a length n tensor

    pp = np.array(polariser, dtype=complex).reshape(3, -1)
    pa = np.array(analyser, dtype=complex).reshape(3, -1)

    # polarisation amplitudes 1 + |p|^2
    ap = 1 + np.sum(pp**2, axis=0)
    aa = 1 + np.sum(pa**2, axis=0)

    # There are five terms in the equation
    # 1) 1/16 (1+pa^2)(1+pp^2) delta
    # 2) -1/4 pa.pp delta
    # 3) 1/4 pa outer pp
    # 4) 1/4 pp outer pa
    # 5) 1/8 i ((1+pp^2)pa - (1+pa^2)pp) epsilon

    # We will return the Z_ij tensors with indices in the form
    # [i-axis, j-axis, q_point]

    # Term 1: 1/16 (1+pa^2)(1+pp^2) delta
    term1 = (ap*aa).reshape(1,1,-1) * ((1/16) * np.eye(3).reshape(3,3,1))

    # Term 2: -1/4 pa.pp delta
    term2 = np.sum(pp*pa, axis=0).reshape(1,1,-1) * (-0.25 * np.eye(3).reshape(3,3,1))

    # Term 3 and 4: 1/4 pa outer pp, and its transpose
    term3 = (0.25*pp.reshape(3,1,-1)) * pa.reshape(1,3,-1)
    term4 = term3.transpose(1,0,2)

    # Term 5: 1/8 i ((1+pp^2)pa - (1+pa^2)pp) epsilon
    #
    pre_epsilon = (0.125j)*(ap*pa + aa*pp) # shape is 3xn
    term5 = np.einsum("kn, ijk -> ijn", pre_epsilon, LEVI_CIVITA)

    # Return the sum of these
    return term1 + term2 + term3 + term4 + term5
