""" Single function version of the polarisation calculations """
import numpy as np


def perfect_polarisation_tensor(p_p, p_a):
    """ Calculate the polarisation tensor for unit vector polarisations, for clarity, this is not vectorised

    Z_{ab} = 1/4 [ (1 - p_a . p_p) delta_ab + p_a,a p_p,b + p_p,a p_a,b + i (p_a,k - p_p,k) epsilon_abk
    """

    term1 = (1 - np.dot(p_p, p_a)) * np.eye(3)
    term2 = p_a.reshape(1, 3) * p_p.reshape(3,1)
    term3 = term2.T
    term4 = 1j * np.einsum("k, ijk -> ij", p_a - p_p)

    return term1 + term2 + term3 + term4

def polarisation_tensor(p_p, p_a):
    """ Calculate the polarisation tensor

    Z_ab = k [ ((1 + |p_p|^2)(1 + |p_a|^2) - 4 p_a . p_p) + 4 p_a,a p_p,b + 4 p_p,a p_a,b +
    2 i (p_a,k - p_p,k) epsilon_abk]
    """

    p_p_mag_squared = np.dot(p_p, p_p)
    p_a_mag_squared = np.dot(p_a, p_a)

    p_p_mag = np.sqrt(p_p_mag_squared)
    p_a_mag = np.sqrt(p_a_mag_squared)

    k = ((1+p_a_mag)*(1+p_p_mag))**-2

    term1 = ((1+p_p_mag_squared)*(1+p_a_mag_squared) - 4*np.dot(p_a, p_p))*np.eye(3)
    term2 = 4*(p_a.reshape(1, 3) * p_p.reshape(3, 1))
    term3 = term2.T
    term4 = 2j * np.einsum("k, ijk -> ij", p_a - p_p)

    return k*(term1 + term2 + term3 + term4)