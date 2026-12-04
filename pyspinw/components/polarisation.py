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
    term1 = (ap*aa/16).reshape(1,1,-1) * np.eye(3).reshape(3,3,1)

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
    return 16*(term1 + term2 + term3 + term4 + term5)

def calculate_m_components():
    pass

def calculate_half_polarisation(s_ab, q_vectors, rlu_to_cart, z_dir):
    """


    S_ab should be 3x3xMxN
    q_vectors should be Nx3
    rlu_to_cart should be 3x3
    z_dir should be 3
    """


    #
    # Calculate the BM frame
    #

    x = q_vectors @ rlu_to_cart
    x /= np.sqrt(np.sum(x ** 2, axis=1)).reshape(-1, 1)

    x_dir = q_vectors @ rlu_to_cart
    x_dir /= np.sqrt(np.sum(x_dir ** 2, axis=1)).reshape(-1, 1)

    y_dir = np.cross(z_dir, x_dir)  # Right handed
    y_dir /= np.sqrt(np.sum(y_dir ** 2, axis=1)).reshape(-1, 1)

    z_dir = np.tile(np.array(z_dir).reshape(1, 3), (q_vectors.shape[0], 1))

    from_bm = np.array([x_dir, y_dir, z_dir])

    # Move q index from middle to front for inverse
    # then transpose the last two
    from_bm = from_bm.transpose(1, 0, 2)
    from_bm = from_bm.transpose(0, 2, 1)

    to_bm = np.linalg.inv(from_bm)

    # Move q index back to the end again
    from_bm = from_bm.transpose(1, 2, 0)
    to_bm = to_bm.transpose(1, 2, 0)

    #
    # Project S_ab in q direction, P S_ab P
    #

    eyes = np.tile(np.eye(3).reshape(3,3,1), (1,1,q_vectors.shape[0]))
    pr = eyes - np.einsum("ni,nj->ijn", x, x) # I - xx^T, 3x3xN

    s_perp = np.einsum("ain, ijmn, jbn -> abmn", pr, s_ab, pr)

    #
    # Calculate half-polarisation tensor for polariser in basis vectors in bm frame
    # Just need to use the bm coordinates as the polariser arguments for the tensor???
    #

    # With either the polariser or analyser set to zero, the polarisation tensor becomes
    #   z = 1/2 delta_ab +- i p_k epsilon_abk
    # p_k are the vectors

    # We will have z being a 3x3x3xN tensor, the first two being the contraction dimensions,
    # the third being the component we want the half polarisation for, and N indexing point we're
    # interested in

    # New eyes matrix for the deltas
    eyes = np.tile(0.5*np.eye(3).reshape(3,3,1,1), (1,1,3,q_vectors.shape[0]))

    # bm matrix is 3x3xN
    z = eyes + 1j*np.einsum("akn, ijk -> ijan",from_bm, LEVI_CIVITA)

    # apply the polarisation tensor

    polarisations = np.einsum("abmn, abkn -> kmn", s_perp, z)

    return polarisations[0,:,:], polarisations[1,:,:], polarisations[2,:,:]
