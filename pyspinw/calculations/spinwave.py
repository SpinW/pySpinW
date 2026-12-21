"""Spinwave Calculations."""
import logging
import multiprocessing
import platform
import traceback
from concurrent.futures import wait, ThreadPoolExecutor, ProcessPoolExecutor
from dataclasses import dataclass
from typing import Optional

import numpy as np
from scipy.linalg import ldl, solve

from pyspinw.constants import MU_B

# smallest energy not considered negligible (in meV)
ZERO_ENERGY_TOL = 1e-12
# tolerance of diagonal matrix elements to be considered singular
SINGULAR_TOL = 1e-7

# Disable linting for bad variable names, because they should match the docs
# ruff: noqa: E741

logger = logging.getLogger("spinwave")

@dataclass
class Coupling:
    """Temporary description of the coupling between atoms.

    Parameters
    ----------
    index1 : int
        Index of the first coupled site.
    index2 : int
        Index of the second coupled site.
    matrix : (3, 3) numpy.ndarray
        Exchange or anisotropy coupling matrix.
    inter_site_vector : (3,) numpy.ndarray
        Displacement vector between the two sites in fractional coordinates.
    """

    index1: int
    index2: int
    matrix: np.ndarray
    inter_site_vector: np.ndarray

    def __eq__(self, other):
        return self.index1 == other.index1 and self.index2 == other.index2 \
                and np.allclose(self.matrix, other.matrix) \
                and np.allclose(self.inter_site_vector, other.inter_site_vector)

@dataclass
class MagneticField:
    """Description of an external magnetic field.

    Parameters
    ----------
    vector : (3,) numpy.ndarray
        Magnetic field vector in Tesla.
    g_tensors : list of (3, 3) numpy.ndarray
        List of g-tensors for each site.
    """

    vector: np.ndarray
    g_tensors: list[np.ndarray]


@dataclass
class SpinwaveResult:
    r"""Results from a spinwave calculation.

    Parameters
    ----------
    q_vectors : (N_q, 3) numpy.ndarray
        Reciprocal-space wavevectors at which spinwaves were calculated.
    raw_energies : numpy.ndarray
        Calculated spinwave mode energies.
    intensities : numpy.ndarray or None, optional
        Unpolarised neutron scattering intensities $S^{\perp}(\mathbf{q}, \omega)$. Default is ``None``.
    sab : numpy.ndarray or None, optional
        Spin-spin correlation tensor $S^{\alpha\beta}(\mathbf{q}, \omega)$.
        Default is ``None``.
    """

    q_vectors: np.ndarray
    raw_energies: np.ndarray
    intensities: Optional[np.ndarray] = None
    sab: Optional[np.ndarray] = None

def _calc_q_independent(
        rotations: list[np.ndarray],
        magnitudes: np.ndarray,
        couplings: list[Coupling],
        field: MagneticField | None = None):
    r"""Calculate the q-independent matrices for the spinwave calculation.

    Returns the C matrix, the z-components of rotations, the spin coefficients matrix,
    and Zeeman term if relevant.

    Parameters
    ----------
    rotations : list of (3, 3) numpy.ndarray
        Local spin-frame rotation matrices for each site.
    magnitudes : (N_sites,) numpy.ndarray
        Spin magnitudes for each site.
    couplings : list of Coupling
        List of pairwise and single-ion couplings.
    field : MagneticField or None, optional
        External magnetic field specification. Default is ``None``.

    Returns
    -------
    C : (N_sites, N_sites) numpy.ndarray
        Diagonal q-independent matrix $C$ in the spinwave Hamiltonian.
    z : (N_sites, 3) numpy.ndarray
        Complex local transverse basis vectors $\mathbf{z}_i = \mathbf{R}_{i,0} + i \mathbf{R}_{i,1}$.
    spin_coefficients : (N_sites, N_sites) numpy.ndarray
        Matrix of spin magnitude prefactors $\sqrt{S_i S_j} / 2$.
    Az : (N_sites, N_sites) numpy.ndarray or None
        Diagonal Zeeman matrix contribution, or ``None`` if `field` is ``None``.
    sab_blocks : (3, 3) numpy.ndarray
        Precalculated q-independent block matrices for the spin-spin correlation tensor.
    """
    rotations = np.array(rotations)
    n_sites = rotations.shape[0]

    z = rotations[:, :, 0] + 1j * rotations[:, :, 1]  # n-by-3, complex
    eta = rotations[:, :, 2]  # n-by-3 real

    # Create the matrix sqrt(S_i S_j)/2
    root_mags = np.sqrt(0.5 * magnitudes)  # S_i / sqrt(2)
    spin_coefficients = np.outer(root_mags, root_mags)

    # calculate the C matrix for h(q), which is q-independent
    C = np.zeros((n_sites, n_sites), dtype=complex)
    for coupling in couplings:
        i, j = (coupling.index1, coupling.index2)
        C[i, i] += magnitudes[j] * eta[i, :].T @ coupling.matrix @ eta[j, :]
    # Adds a small delta to diagonal to ensure we don't have an exact degeneracies
    C -= np.diag(np.array(range(C.shape[0]))*1e-12)

    # calculate the Zeeman term for the A matrix (A^z in Toth & Lake)
    if field is not None:
        Az = np.array([field.vector @ g_tensor @ eta[i, :] for i, g_tensor in enumerate(field.g_tensors)])
        Az *= -1 / 2 * MU_B
        Az = np.diag(Az)
    else:
        Az = None

    # we store sab_blocks as a 3x3 array of arrays indexed over alpha, beta
    sab_blocks = np.zeros((3, 3), dtype=object)

    # note one can show:
    # Y*[alpha, beta] = Y[beta, alpha]
    # Z*[alpha, beta] = V[beta, alpha]
    # V*[alpha, beta] = Z[beta, alpha]
    # W*[alpha, beta] = W[beta, alpha]
    # thus we only need to calculate one triangle and can fill in the rest by conjugation
    for alpha in range(3):
        z_alphas = z[:, alpha]
        for beta in range(alpha + 1):
            z_betas = z[:, beta]

            # note V is conj(Z) and W is conj(Y) before we multiply by phase factors
            y_ab = np.outer(z_alphas, np.conj(z_betas))
            z_ab = np.outer(z_alphas, z_betas)
            v_ab = np.conj(z_ab)
            w_ab = np.conj(y_ab)

            sab_blocks[alpha, beta] = np.block([[y_ab, z_ab], [v_ab, w_ab]])

            if beta < alpha:
                y_ba = np.conj(y_ab.T)
                z_ba = np.conj(v_ab.T)
                v_ba = np.conj(z_ab.T)
                w_ba = np.conj(w_ab.T)

                sab_blocks[beta, alpha] = np.block([[y_ba, z_ba], [v_ba, w_ba]])

    return C, z, spin_coefficients, Az, sab_blocks


def _calc_spin_hamiltonian(
        q: np.ndarray,
        C: np.ndarray,
        n_sites: int,
        z: np.ndarray,
        spin_coefficients: np.ndarray,
        couplings: list[Coupling],
        Az: np.ndarray | None = None):
    r"""Calculate the square root of the 'Hamiltonian' h(q) for a single q-value.

    Parameters
    ----------
    q : (3,) numpy.ndarray
        Wavevector in reciprocal lattice units.
    C : (N_sites, N_sites) numpy.ndarray
        Diagonal q-independent Hamiltonian matrix term.
    n_sites : int
        Number of magnetic sites.
    z : (N_sites, 3) numpy.ndarray
        Complex local transverse basis vectors for each site.
    spin_coefficients : (N_sites, N_sites) numpy.ndarray
        Matrix of spin prefactors $\sqrt{S_i S_j} / 2$.
    couplings : list of Coupling
        List of magnetic couplings.
    Az : (N_sites, N_sites) numpy.ndarray or None, optional
        Diagonal Zeeman contribution matrix. Default is ``None``.

    Returns
    -------
    (2*N_sites, 2*N_sites) numpy.ndarray
        Bosonic spinwave Hamiltonian matrix $h(\mathbf{q})$.
    """
    A = np.zeros((n_sites, n_sites), dtype=complex)
    A_minus_q = np.zeros((n_sites, n_sites), dtype=complex)  # A(-q), which differs from A(q) if non-reciprocal
    B = np.zeros((n_sites, n_sites), dtype=complex)
    z_conj = z.conj()

    # Add the terms up to the total spin coefficient
    for coupling in couplings:
        phase_factor = np.exp((2j * np.pi) * np.dot(q, coupling.inter_site_vector))

        i = coupling.index1
        j = coupling.index2

        A[i, j] += z[i, :] @ coupling.matrix @ z_conj[j, :] * phase_factor
        A_minus_q[i, j] += z[i, :] @ coupling.matrix @ z_conj[j, :] * np.conj(phase_factor)
        B[i, j] += z[i, :] @ coupling.matrix @ z[j, :] * phase_factor

    A *= spin_coefficients
    A_minus_q *= spin_coefficients
    B *= spin_coefficients

    if Az is not None:
        A += Az
        A_minus_q += Az

    # The lower right block acts on the b_{-q} bosons, so it is A(-q)^T, not A(q)^dagger;
    # its eigenvalues give the energy-gain branch at q as -E(-q) (detailed balance)
    return np.block([[A - C, B], [B.conj().T, A_minus_q.T - C]])


def _solve_ham_hermitian(hamiltonian_matrix: np.ndarray, n_sites: int):
    r"""Solve the bosonic spinwave Hamiltonian using Cholesky or LDL decomposition.

    Parameters
    ----------
    hamiltonian_matrix : (2*n_sites, 2*n_sites) numpy.ndarray
        Hermitian bosonic spinwave Hamiltonian matrix $h(\mathbf{q})$.
    n_sites : int
        Number of magnetic sites.

    Returns
    -------
    eigvals : (2*n_sites,) numpy.ndarray
        Spinwave mode eigenvalues.
    T : (2*n_sites, 2*n_sites) numpy.ndarray
        Bogoliubov transformation matrix for the spin-spin correlation function.

    Notes
    -----
    We enforce the bosonic commutation properties by finding the 'square root'
    of the matrix (i.e. finding $K$ such that $K K^\dagger = H$) and then
    negating the second half. In matrix form:

    .. math::

        M = K^\dagger C K

    where $C$ is a diagonal matrix of length $2n$, with the first $n$ entries
    being $1$ and the remaining entries being $-1$. Note the adjoint is on the
    other side to the definition in the decomposition. We can also do this via
    an LDL decomposition if Cholesky decomposition fails.
    """
    try:
        sqrt_hamiltonian = np.linalg.cholesky(hamiltonian_matrix)
    except np.linalg.LinAlgError:  # Catch postive definiteness errors
        # l, d, perm = ldl(hamiltonian_matrix) # To LDL^\dagger (i.e. adjoint on right)
        l, d, p = ldl(hamiltonian_matrix)  # To LDL^\dagger (i.e. adjoint on right)
        # if there are off-diagonal elements of d (in 2x2 blocks) or if any diagonal elements are negative
        # then the hamiltonian matrix is not positive semi-definite and we must use another algorithm
        # see discussion in https://mathoverflow.net/questions/84420 and paper by Roy Mathias
        assert all(np.abs(np.diag(d, k=1)) <= SINGULAR_TOL) and all(np.diag(d) >= -SINGULAR_TOL), 'Singular matrix'
        sqrt_hamiltonian = l[p,:] @ np.sqrt(d)

    sqrt_hamiltonian_with_commutation = sqrt_hamiltonian.copy()
    sqrt_hamiltonian_with_commutation[n_sites:, :] *= -1  # This is C*K

    to_diagonalise = np.conj(sqrt_hamiltonian).T @ sqrt_hamiltonian_with_commutation

    eigvals, eigvecs = np.linalg.eigh(to_diagonalise)

    ## calculate transformation matrix for spin-spin correlation function
    # this is T = K^-1 U sqrt(E) where E is the diagonal 2 * n_sites matrix of eigenvalues
    # where the first n_sites entries are sqrt(eigval) and the remaining are sqrt(-eigval)
    # for the eigenvalues of the Hamiltonian
    sqrt_E = np.sqrt(np.abs(eigvals.copy()))
    sqrt_E[np.where(sqrt_E < ZERO_ENERGY_TOL)] = 0

    # sqrt_hamiltonian is triangular so is singular if any diagonal element is zero
    if any(np.diag(sqrt_hamiltonian) < SINGULAR_TOL):
        # if K is singular, then add a small amount to the diagonal.
        for jj in range(sqrt_hamiltonian.shape[0]):
            sqrt_hamiltonian[jj, jj] += 1e-7

    # rather than inverting K explicitly, calculate T by solving KT = U sqrt(E)
    T = solve(sqrt_hamiltonian.conj().T, eigvecs @ np.diag(sqrt_E))

    return eigvals, T


def _solve_ham_nonherm(hamiltonian_matrix: np.ndarray, n_sites:int):
    r"""Solve the bosonic spinwave Hamiltonian via general non-Hermitian diagonalisation.

    Parameters
    ----------
    hamiltonian_matrix : (2*n_sites, 2*n_sites) numpy.ndarray
        Bosonic spinwave Hamiltonian matrix $h(\mathbf{q})$.
    n_sites : int
        Number of magnetic sites.

    Returns
    -------
    eigvals : (2*n_sites,) numpy.ndarray
        Spinwave mode eigenvalues.
    T : (2*n_sites, 2*n_sites) numpy.ndarray
        Normalised eigenvector transformation matrix.
    """
    hamiltonian_matrix[n_sites:, :] *= -1  # gComm * ham
    eigvals, eigvecs = np.linalg.eig(hamiltonian_matrix)
    gV = eigvecs.copy()
    gV[:n_sites, n_sites:] *= -1
    gV[n_sites:, :n_sites] *= -1
    M = np.diag(gV.conj().T @ eigvecs)
    T = eigvecs @ np.diag(np.sqrt(1 / (M + SINGULAR_TOL)))

    return eigvals, T


def _get_q_chunks(q_vectors: np.ndarray, n_proc: int):
    """Split an array of q-vectors into chunks for parallel processing.

    Parameters
    ----------
    q_vectors : (N_q, 3) numpy.ndarray
        Array of reciprocal-space wavevectors.
    n_proc : int
        Number of chunks (processes/threads) to split into.

    Returns
    -------
    list of numpy.ndarray
        List of `n_proc` sub-arrays of `q_vectors`.
    """
    nq = int(np.floor(q_vectors.shape[0] / n_proc))
    return [q_vectors[i * nq : (i + 1) * nq] for i in range(n_proc - 1)] + [q_vectors[(n_proc - 1) * nq :]]


def get_Executor():
    """Get an Executor appropriate for the current system.

    Returns
    -------
    type of concurrent.futures.Executor
        ``ThreadPoolExecutor`` on Windows, or ``ProcessPoolExecutor`` on other platforms.
    """
    if platform.system() == "Windows":
        return ThreadPoolExecutor

    return ProcessPoolExecutor

def spinwave_calculation(
        rotations: list[np.ndarray],
        magnitudes: np.ndarray,
        q_vectors: np.ndarray,
        couplings: list[Coupling],
        positions: list[np.ndarray],
        rlu_to_cart: np.ndarray = np.eye(3),
        field: MagneticField | None = None,
        rotating_frame: list[np.ndarray] | None = None,
        save_sab: bool = False,
        save_wavefunctions: bool = False) -> tuple[np.ndarray, np.ndarray, Optional[np.ndarray], Optional[np.ndarray]]:
    r"""Calculate the energies and spin-spin correlation for a set of q-vectors.

    Parameters
    ----------
    rotations : list of (3, 3) numpy.ndarray
        Local spin-frame rotation matrices for each magnetic site.
    magnitudes : (N_sites,) numpy.ndarray
        Spin magnitudes for each site.
    q_vectors : (N_q, 3) numpy.ndarray
        Reciprocal-space wavevectors at which to evaluate the spinwaves.
    couplings : list of Coupling
        List of magnetic couplings between sites.
    positions : list of (3,) numpy.ndarray
        Fractional coordinates of the magnetic sites.
    rlu_to_cart : (3, 3) numpy.ndarray, optional
        Transformation matrix from reciprocal lattice units to Cartesian coordinates.
        Default is ``np.eye(3)``.
    field : MagneticField or None, optional
        External magnetic field specification. Default is ``None``.
    rotating_frame : list of numpy.ndarray or None, optional
        Propagation vector and rotation axis ``[km, nvec]`` for a rotating frame
        calculation. Default is ``None``.
    save_sab : bool, optional
        If ``True``, return the full spin-spin correlation tensor. Default is ``False``.
    save_wavefunctions : bool, optional
        If ``True``, return the Bogoliubov transformation matrices (wavefunctions).
        Default is ``False``.

    Returns
    -------
    energies : numpy.ndarray
        Calculated spinwave mode energies for each q-vector.
    intensities : numpy.ndarray
        Perpendicular spin-spin correlation intensities $S_\perp(\mathbf{q}, \omega)$.
    sab : numpy.ndarray or None
        Spin-spin correlation tensor if `save_sab` is ``True``, otherwise ``None``.
    wavefunctions : list of numpy.ndarray or None
        Transformation matrices for each q-vector if `save_wavefunctions` is ``True``,
        otherwise ``None``.
    """
    if rotating_frame is not None:
        km, nvec = tuple(rotating_frame)
        # Computes the transformation matrices for Sab after Toth & Lake, eq (39)
        nmat = np.array([[0, -nvec[2], nvec[1]], [nvec[2], 0, -nvec[0]], [-nvec[1], nvec[0], 0]])
        R2 = np.outer(nvec, nvec)
        R1 = (np.eye(3) - 1j*nmat - R2) / 2.
        rotating_frame = (nmat, R1, R2, km)

        # Transforms the coupling matrices after Toth & Lake, eq (21)
        for coupling in couplings:
            qdotr = 2 * np.pi * np.dot(km, coupling.inter_site_vector)
            Rq = (np.eye(3) * np.cos(qdotr)) + (nmat * np.sin(qdotr)) + (R2 * (1 - np.cos(qdotr))) # R(Q.r_n) eq (39)
            coupling.matrix = (coupling.matrix @ Rq + Rq @ coupling.matrix) / 2.

    C, z, spin_coefficients, Az, sab_blocks = _calc_q_independent(rotations, magnitudes, couplings, field)
    n_sites = len(rotations)

    # Linear algebra routines in numpy are already parallelised and usually use 4 cores
    # for a single process, so we want to reduce contention by using fewer processes,
    # and never more chunks than q-points, as an empty chunk cannot be concatenated with the rest
    n_proc = max(min(int(np.floor(multiprocessing.cpu_count() / 4)), q_vectors.shape[0]), 1)
    Executor = get_Executor()

    with Executor() as executor:
        q_calculations = [
            executor.submit(
                _calc_chunk_spinwave, q, C, n_sites, z, spin_coefficients, couplings, positions,
                sab_blocks, rlu_to_cart, rotating_frame, Az, save_sab, save_wavefunctions
            )
            for q in _get_q_chunks(q_vectors, n_proc)
        ]

    wait(q_calculations)

    results = []
    for future in q_calculations:
        try:
            results.append(future.result())
        except Exception as e:
            traceback.print_exception(type(e), e, e.__traceback__)

    energies = np.concat(tuple(result[0] for result in results))
    intensities = np.concat([result[1] for result in results])
    sab = None
    wavefunctions = None

    if save_sab:
        sab = np.concat([result[2] for result in results], axis=3)

    if save_wavefunctions:
        wavefunctions = []
        for result in results:
            wavefunctions += result[3]


    return energies, intensities, sab, wavefunctions

def _calc_chunk_spinwave(
        q_vectors: np.ndarray,
        C: np.ndarray,
        n_sites: int,
        z: np.ndarray,
        spin_coefficients: np.ndarray,
        couplings: list[Coupling],
        positions: list[np.ndarray],
        sab_blocks: np.ndarray,
        rlu_to_cart: np.ndarray,
        rotating_frame: list[np.ndarray] | None = None,
        Az: np.ndarray | None = None,
        save_sab: bool = False,
        save_wavefunctions: bool=False) \
            -> tuple[np.ndarray, np.ndarray, Optional[np.ndarray]]:
    r"""Calculate the energies and S'^alpha,beta for a chunk of q-values.

    Parameters
    ----------
    q_vectors : (N_chunk, 3) numpy.ndarray
        Subset of reciprocal-space wavevectors to evaluate.
    C : (N_sites, N_sites) numpy.ndarray
        Diagonal q-independent Hamiltonian matrix term.
    n_sites : int
        Number of magnetic sites.
    z : (N_sites, 3) numpy.ndarray
        Complex local transverse basis vectors for each site.
    spin_coefficients : (N_sites, N_sites) numpy.ndarray
        Matrix of spin prefactors $\sqrt{S_i S_j} / 2$.
    couplings : list of Coupling
        List of magnetic couplings.
    positions : list of (3,) numpy.ndarray
        Fractional positions of the magnetic sites.
    sab_blocks : (3, 3) numpy.ndarray
        Precalculated q-independent block matrices for the correlation tensor.
    rlu_to_cart : (3, 3) numpy.ndarray
        Transformation matrix from reciprocal lattice units to Cartesian coordinates.
    rotating_frame : tuple or list of numpy.ndarray or None, optional
        Rotating frame transformation data ``(nmat, R1, R2, km)``. Default is ``None``.
    Az : (N_sites, N_sites) numpy.ndarray or None, optional
        Diagonal Zeeman contribution matrix. Default is ``None``.
    save_sab : bool, optional
        If ``True``, return the correlation tensors for this chunk. Default is ``False``.
    save_wavefunctions : bool, optional
        If ``True``, return the transformation matrices for this chunk.
        Default is ``False``.

    Returns
    -------
    energies : list of numpy.ndarray
        Calculated spinwave energies for each q-vector in the chunk.
    intensities : list of numpy.ndarray
        Perpendicular scattering intensities for each q-vector in the chunk.
    sabs_out : numpy.ndarray or None
        Spin-spin correlation tensor for the chunk if `save_sab` is ``True``,
        otherwise ``None``.
    wavefunctions : list of numpy.ndarray or None
        Transformation matrices for the chunk if `save_wavefunctions` is ``True``,
        otherwise ``None``.
    """
    energies = []
    intensities = []

    if rotating_frame is not None:
        nmat, R1, nxn, km = tuple(rotating_frame)
        # Need to preserve the q-vectors for the phase factor in the rotating frame. See gh issue #297
        q_phase = np.vstack([q_vectors, q_vectors, q_vectors])
        q_vectors = np.vstack([q_vectors-km, q_vectors, q_vectors+km])
    else:
        q_phase = q_vectors

    sabs = np.empty((3, 3, 2*n_sites, q_vectors.shape[0]), dtype=complex)
    if save_wavefunctions:
        wavefunctions = np.empty((2*n_sites, 2*n_sites, q_vectors.shape[0]), dtype=complex)
    else:
        wavefunctions = None

    for ii, q in enumerate(q_vectors):
        hamiltonian = _calc_spin_hamiltonian(q, C, n_sites, z, spin_coefficients, couplings, Az)

        try:
            eigvals, T = _solve_ham_hermitian(hamiltonian, n_sites)
        except AssertionError:
            eigvals, T = _solve_ham_nonherm(hamiltonian, n_sites)

        if save_wavefunctions:
            wavefunctions[:, :, ii] = T

        energies.append(eigvals)

        ## calculate block matrices [ Y Z ; V W ] for S'^alpha,beta
        # here we calc only phase factor matrix where `phase_factors_matrix[i,j] = exp(i q (r_i - r_j))`
        # the other parts are q-indenpedent and pre-calculated as sab_blocks
        phase_factors = np.array([np.exp(2j * np.pi * (q_phase[ii] @ pos)) for pos in positions])
        phase_factors_matrix = np.outer(phase_factors, np.conj(phase_factors))

        coefficients = 2 * spin_coefficients * phase_factors_matrix
        coefficients = np.block([[coefficients, coefficients], [coefficients, coefficients]])

        # Apply transformation matrix to S'^alpha,beta block matrices T*[VW;YZ]T
        # and then we just take the diagonal elements as that's all we need for
        # S'^alpha,beta(k, omega) at each eigenvalue
        # this is a 3x3x2N array indexed by [alpha, beta, omega]
        sab = np.array([[np.diag(T.conj().T @ (sab_blocks[alpha, beta] * coefficients) @ T)
            for alpha in range(3)] for beta in range(3)])
        sab /= 2 * n_sites
        sabs[:,:,:,ii] = sab

    if rotating_frame is not None:

        # Convert back into lab frame (eq 37)
        sabs = 0.5 * (sabs - np.einsum("ij,jklm,kn->inlm", nmat, sabs, nmat)
                           + np.einsum("ij,jklm,kn->inlm", nxn-np.eye(3), sabs, nxn)
                           + np.einsum("ij,jklm,kn->inlm", nxn, sabs, 2*nxn-np.eye(3)))

        # Apply the rotation transformation (eq 40)
        nq = int(q_vectors.shape[0] / 3)
        sabs = np.concatenate([np.einsum("jikl,jm->imkl", sabs[:,:,:,:nq], R1.conj()),
                               np.einsum("jikl,jm->imkl", sabs[:,:,:,nq:2*nq], nxn),
                               np.einsum("jikl,jm->imkl", sabs[:,:,:,2*nq:], R1)], axis=2)

        energies = [np.hstack([energies[i], energies[nq+i], energies[2*nq+i]]) for i in range(nq)]

        # Wavefunctions
        if wavefunctions is not None:
            wavefunctions = [np.vstack([
                                wavefunctions[:, :, i],
                                wavefunctions[:, :, nq + i],
                                wavefunctions[:, :, 2 * nq + i]])
                             for i in range(nq)]


        # Set the q vectors for the loop that calculates the perpendicular component
        q_vectors = q_vectors[nq:2*nq,:]

    else:
        if wavefunctions is not None:
            wavefunctions = [wavefunctions[:,:,i] for i in range(wavefunctions.shape[2])]

    for ii, q in enumerate(q_vectors):
        # take perpendicular component s_perp of sab
        if np.linalg.norm(q) == 0:
            norm_q = np.array([0, 0, 0])
        else:
            norm_q = q @ rlu_to_cart
            norm_q /= np.sqrt(np.sum(norm_q**2))
        perp_factor = np.eye(3) - np.outer(norm_q, norm_q)
        # the einsum here performs elementwise multiplication and then sums over alpha, beta
        s_perp = np.einsum("ijk,ij->k", sabs[:,:,:,ii], perp_factor)
        intensities.append(s_perp.real)

    sabs_out = None

    if save_sab:
        sabs_out = sabs

    return energies, intensities, sabs_out, wavefunctions
