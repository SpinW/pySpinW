"""Example of ferrimagnet with spins of different lengths

See https://github.com/SpinW/pySpinW/issues/292 and #296
"""
import sys

import numpy as np

from examples.raw_calculations.utils import run_example, plot, py_classes

def antiferro_chain_nonequal(n_q = 101, classes = py_classes):
    """Antiferromagnetic chain with non-equal spins (ferrimagnet)"""
    rust_kw = {'dtype':complex, 'order':'F'}
    Coupling = classes.coupling

    rotations = [np.eye(3, **rust_kw), np.array([[1, 0, 0], [0, -1, 0], [0, 0, -1]], **rust_kw)]
    magnitudes = np.array([1.0, 2.0])
    positions = np.array([[0., 0., 0.], [0., 0.5, 0.]])

    couplings = [
        Coupling(0, 1, np.eye(3, **rust_kw), inter_site_vector=np.array([0., 0., 0.])),
        Coupling(0, 1, np.eye(3, **rust_kw), inter_site_vector=np.array([0., 1., 0.])),
        Coupling(1, 0, np.eye(3, **rust_kw), inter_site_vector=np.array([0., 0., 0.])),
        Coupling(1, 0, np.eye(3, **rust_kw), inter_site_vector=np.array([0., -1., 0.])),
        Coupling(0, 0, -0.3*np.eye(3, **rust_kw), inter_site_vector=np.array([0., -1., 0.])),
        Coupling(0, 0, -0.3*np.eye(3, **rust_kw), inter_site_vector=np.array([0., 1., 0.])),
        Coupling(1, 1, -0.3*np.eye(3, **rust_kw), inter_site_vector=np.array([0., 1., 0.])),
        Coupling(1, 1, -0.3*np.eye(3, **rust_kw), inter_site_vector=np.array([0., -1., 0.])),
    ]

    q_mags = np.linspace(0, 2, n_q).reshape(-1, 1)
    q_vectors = np.array([0, 1, 0]).reshape(1, 3) * q_mags

    return (rotations, magnitudes, q_vectors, couplings, positions)

if __name__ == "__main__":

    import matplotlib.pyplot as plt

    if len(sys.argv) > 1:
        use_rust = "py" not in sys.argv[1]
    else:
        use_rust = True

    _, energies, sqw = run_example(antiferro_chain_nonequal, use_rust)

    # Note: we get complex data types with real part zero

    plot(np.linspace(0, 1, 101).reshape(-1, 1), energies, sqw)
    plt.show()

