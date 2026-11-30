"""Strictly block-localized molecular orbital energy decomposition analysis (ALMO-xTB).

Implements variational ALMO-EDA2 for noncovalent molecular complexes (2 or more
fragments) at the GFN1-xTB and GFN2-xTB levels (gas phase or ALPB/GBSA
continuum solvation), backed by the exact ``libxtb`` density/Fock evaluation
ABI v1 (``xtb_rdkit_evalDensityFock``).

Energy decomposition (all terms in Hartree and kcal/mol, exact conservation):

.. math::

   \\Delta E_{\\text{INT}} = E_{\\text{SCF}}(AB\\dots) - \\sum_I E_I^{(0)}
   \\equiv \\Delta E_{\\text{FRZ}} + \\Delta E_{\\text{POL}} + \\Delta E_{\\text{CT}}

where:

- **Frozen interaction** :math:`\\Delta E_{\\text{FRZ}} = E[\\mathbf{P}_{\\text{FRZ}}] - \\sum_I E_I^{(0)}`
  uses the exact antisymmetrized (Lowdin-orthogonalized) determinant built from
  the unrelaxed isolated-monomer occupied orbitals, further partitioned via the
  strictly block-diagonal promolecule density :math:`\\mathbf{P}_0 = \\bigoplus_I \\mathbf{P}_I^{(0)}`
  (whose Mulliken charges and atomic multipoles match the isolated monomers to
  machine precision):

  .. math::

     \\Delta E_{\\text{FRZ}} = \\Delta E_{\\text{ES,frz}} + \\Delta E_{\\text{PAULI}}
     + \\Delta E_{\\text{DISP,frz}} + \\Delta E_{\\text{XB}} + \\Delta G_{\\text{SOLV,frz}}

  with :math:`\\Delta E_{\\text{PAULI}} = \\Delta E_{\\text{REP}} + \\Delta E_{\\text{ORTHO}} + \\Delta E_{H_0,\\text{promol}}`.

- **Variational polarization** :math:`\\Delta E_{\\text{POL}} = E[\\mathbf{P}_{\\text{ALMO}}] - E[\\mathbf{P}_{\\text{FRZ}}] \\le 0`
  optimizes strictly block-diagonal fragment-localized molecular orbitals
  :math:`\\mathbf{T} = \\bigoplus_I \\mathbf{T}_I` via Stoll's locally-projected
  SCF equations with DIIS acceleration and exact projected-gradient backtracking.

- **Variational charge transfer** :math:`\\Delta E_{\\text{CT}} = E_{\\text{SCF}} - E[\\mathbf{P}_{\\text{ALMO}}] \\le 0`
  (strictly non-positive at zero electronic Fermi entropy) relaxes the block
  locality constraint to the full delocalized SCF wavefunction, accompanied by
  the 2nd-order directional donor-acceptor stabilization matrix
  :math:`\\Delta E_{\\text{CT}}^{(2)}(I \\to J) \\le 0` and Mulliken/Lowdin
  charge-transfer diagnostics.
"""
from __future__ import annotations

from collections.abc import Callable, Sequence
import json
from numbers import Integral
from typing import Any

import numpy as np

from .backends.native import _run_xtb_native
from .constants import HARTREE_TO_EV, HARTREE_TO_KCAL_MOL
from .errors import XTBRunError
from .fragment_eda import _extract_submol
from .input import _effective_charge_uhf
from .options import XTBOptions

ALMO_EDA_PROTOCOL = 'eled-almo-eda-v1'

__all__ = [
    'ALMO_EDA_PROTOCOL',
    'CalcALMOEDA',
]


def _json_safe(payload: dict[str, Any]) -> dict[str, Any]:
    return json.loads(json.dumps(payload, allow_nan=False))


def _sym_inv_sqrt(mat: np.ndarray, tol: float = 1e-10) -> tuple[np.ndarray, np.ndarray]:
    """Return canonical orthonormalizer X (X^T M X = I) and kept eigenvalues for SPD/PSD M."""
    sym = 0.5 * (mat + mat.T)
    evals, evecs = np.linalg.eigh(sym)
    keep = evals > tol
    if not np.any(keep):
        return np.zeros((mat.shape[0], 0), dtype=np.float64), np.zeros(0, dtype=np.float64)
    vals = evals[keep]
    vecs = evecs[:, keep]
    return vecs / np.sqrt(vals)[None, :], vals


def _solve_generalized_eigh(
    F: np.ndarray,
    S: np.ndarray,
    tol: float = 1e-10,
) -> tuple[np.ndarray, np.ndarray]:
    """Solve F c = S c e via canonical orthogonalization of S."""
    X, _ = _sym_inv_sqrt(S, tol=tol)
    if X.shape[1] == 0:
        return np.zeros(0, dtype=np.float64), np.zeros((F.shape[0], 0), dtype=np.float64)
    F_orth = X.T @ F @ X
    F_orth = 0.5 * (F_orth + F_orth.T)
    evals, evecs = np.linalg.eigh(F_orth)
    return evals, X @ evecs


def _assemble_full_T(
    nao: int,
    T_blocks: Sequence[np.ndarray],
    frag_aos: Sequence[np.ndarray],
) -> tuple[np.ndarray, list[np.ndarray]]:
    """Embed per-fragment block matrices T_I (n_ao_I, n_occ_I) into full (nao, N_occ)."""
    total_occ = sum(int(block.shape[1]) for block in T_blocks)
    T = np.zeros((nao, total_occ), dtype=np.float64)
    occ_slices: list[np.ndarray] = []
    col = 0
    for aos, block in zip(frag_aos, T_blocks):
        n_occ = int(block.shape[1])
        if n_occ > 0:
            T[np.ix_(aos, np.arange(col, col + n_occ))] = block
        occ_slices.append(np.arange(col, col + n_occ, dtype=int))
        col += n_occ
    return T, occ_slices


def _spin_density_and_metric_inv(
    S: np.ndarray,
    T: np.ndarray,
    tol: float = 1e-10,
) -> tuple[np.ndarray, np.ndarray]:
    """Build exact antisymmetrized spin density P = T (T^T S T)^{-1} T^T."""
    nao = S.shape[0]
    n_occ = T.shape[1]
    if n_occ == 0:
        return np.zeros((nao, nao), dtype=np.float64), np.zeros((0, 0), dtype=np.float64)
    M = T.T @ S @ T
    M = 0.5 * (M + M.T)
    evals, evecs = np.linalg.eigh(M)
    if float(evals[0]) <= tol:
        raise XTBRunError(
            f'ALMO occupied-orbital overlap metric is singular (min eigenvalue {float(evals[0]):.3e}); '
            'check for overlapping atoms or linear dependence'
        )
    M_inv = (evecs / evals[None, :]) @ evecs.T
    P = T @ M_inv @ T.T
    P = 0.5 * (P + P.T)
    return P, M_inv


def _almo_gradient_blocks(
    S: np.ndarray,
    F: np.ndarray,
    T_blocks: Sequence[np.ndarray],
    frag_aos: Sequence[np.ndarray],
) -> tuple[list[np.ndarray], float]:
    """Compute exact block-restricted ALMO orbital gradient G_I = [Q^T F T M^{-1}]_{A_I, O_I}."""
    nao = S.shape[0]
    T, occ_slices = _assemble_full_T(nao, T_blocks, frag_aos)
    if T.shape[1] == 0:
        return [np.zeros_like(b) for b in T_blocks], 0.0
    P, M_inv = _spin_density_and_metric_inv(S, T)
    # Q = I - P S => Q^T = I - S P.
    FTM = F @ (T @ M_inv)
    full_grad = FTM - S @ (P @ FTM)
    grads: list[np.ndarray] = []
    max_abs = 0.0
    for aos, oslice in zip(frag_aos, occ_slices):
        if len(oslice) == 0:
            grads.append(np.zeros((len(aos), 0), dtype=np.float64))
        else:
            g_blk = full_grad[np.ix_(aos, oslice)]
            grads.append(g_blk)
            max_abs = max(max_abs, float(np.max(np.abs(g_blk))))
    return grads, max_abs


def _stoll_update_blocks(
    S: np.ndarray,
    F: np.ndarray,
    T_blocks: Sequence[np.ndarray],
    frag_aos: Sequence[np.ndarray],
    n_occ_list: Sequence[int],
) -> list[np.ndarray]:
    """Perform one Stoll locally-projected block-diagonal update across all fragments."""
    nao = S.shape[0]
    n_frags = len(frag_aos)
    new_blocks: list[np.ndarray] = []
    for idx in range(n_frags):
        n_occ_i = int(n_occ_list[idx])
        aos_i = frag_aos[idx]
        if n_occ_i == 0:
            new_blocks.append(np.zeros((len(aos_i), 0), dtype=np.float64))
            continue
        other_cols = []
        for j in range(n_frags):
            if j == idx or T_blocks[j].shape[1] == 0:
                continue
            Tj_full = np.zeros((nao, T_blocks[j].shape[1]), dtype=np.float64)
            Tj_full[frag_aos[j], :] = T_blocks[j]
            other_cols.append(Tj_full)
        if other_cols:
            T_bar = np.hstack(other_cols)
            P_bar, _ = _spin_density_and_metric_inv(S, T_bar)
            # U_I = (I - P_bar S)[:, A_I]
            U_i = -P_bar @ S[:, aos_i]
            U_i[aos_i, np.arange(len(aos_i))] += 1.0
        else:
            U_i = np.zeros((nao, len(aos_i)), dtype=np.float64)
            U_i[aos_i, np.arange(len(aos_i))] = 1.0
        S_eff = U_i.T @ S @ U_i
        F_eff = U_i.T @ F @ U_i
        evals, evecs = _solve_generalized_eigh(F_eff, S_eff, tol=1e-10)
        if evecs.shape[1] < n_occ_i:
            raise XTBRunError(
                f'Stoll projected subspace for fragment {idx} has rank {evecs.shape[1]} < {n_occ_i}'
            )
        block = evecs[:, :n_occ_i]
        # Re-normalize fragment columns under S_II for numerical cleanliness.
        S_ii = S[np.ix_(aos_i, aos_i)]
        X_norm, _ = _sym_inv_sqrt(block.T @ S_ii @ block, tol=1e-12)
        new_blocks.append(block @ X_norm)
    return new_blocks


def _diis_extrapolate(fock_hist: list[np.ndarray], err_hist: list[np.ndarray]) -> np.ndarray | None:
    """Pulay DIIS Fock extrapolation from (F, ALMO orbital gradient) history."""
    m = len(fock_hist)
    if m < 2:
        return None
    B = np.empty((m + 1, m + 1), dtype=np.float64)
    B[:m, :m] = 0.0
    for i in range(m):
        for j in range(i, m):
            val = float(np.dot(err_hist[i], err_hist[j]))
            B[i, j] = val
            B[j, i] = val
    B[:m, m] = -1.0
    B[m, :m] = -1.0
    B[m, m] = 0.0
    rhs = np.zeros(m + 1, dtype=np.float64)
    rhs[m] = -1.0
    try:
        coeff = np.linalg.solve(B, rhs)[:m]
    except np.linalg.LinAlgError:
        return None
    if not np.all(np.isfinite(coeff)) or float(np.max(np.abs(coeff))) > 1e3:
        return None
    F_extrap = np.zeros_like(fock_hist[0])
    for c_k, F_k in zip(coeff, fock_hist):
        F_extrap += float(c_k) * F_k
    return 0.5 * (F_extrap + F_extrap.T)



def _required_term(result: Any, attr: str) -> float:
    """Return a method-applicable energy term; a missing value is an engine contract error."""
    value = getattr(result, attr)
    if value is None:
        raise XTBRunError(f'ALMO-EDA requires {attr} from the extended properties ABI')
    return float(value)


def _solve_almo_scf(
    S: np.ndarray,
    eval_fn: Callable[[np.ndarray], dict[str, Any]],
    T_alpha_init: list[np.ndarray],
    T_beta_init: list[np.ndarray],
    frag_aos: list[np.ndarray],
    *,
    closed_shell: bool,
    max_iter: int = 100,
    energy_tol: float = 1e-9,
    grad_tol: float = 1e-6,
    diis_space: int = 8,
) -> dict[str, Any]:
    """Minimize the xTB electronic energy functional over strictly block-diagonal ALMOs.

    Combines Stoll's locally-projected SCF equations with Pulay DIIS and an exact
    projected-gradient backtracking safeguard so ``E_ALMO <= E_FRZ`` is strictly
    guaranteed.
    """
    nao = S.shape[0]
    n_occ_a = [int(b.shape[1]) for b in T_alpha_init]
    n_occ_b = [int(b.shape[1]) for b in T_beta_init]

    def _build_P(Ta_blks: list[np.ndarray], Tb_blks: list[np.ndarray]) -> np.ndarray:
        Ta, _ = _assemble_full_T(nao, Ta_blks, frag_aos)
        Pa, _ = _spin_density_and_metric_inv(S, Ta)
        if closed_shell:
            return 2.0 * Pa
        Tb, _ = _assemble_full_T(nao, Tb_blks, frag_aos)
        Pb, _ = _spin_density_and_metric_inv(S, Tb)
        return Pa + Pb

    def _grad(F_mat: np.ndarray, Ta_blks: list[np.ndarray], Tb_blks: list[np.ndarray]):
        ga, max_a = _almo_gradient_blocks(S, F_mat, Ta_blks, frag_aos)
        if closed_shell:
            vec = np.concatenate([g.ravel() for g in ga]) if any(g.size for g in ga) else np.zeros(0)
            return ga, ga, 2.0 * vec, 2.0 * max_a
        gb, max_b = _almo_gradient_blocks(S, F_mat, Tb_blks, frag_aos)
        parts = [g.ravel() for g in ga if g.size] + [g.ravel() for g in gb if g.size]
        vec = np.concatenate(parts) if parts else np.zeros(0)
        return ga, gb, vec, max(max_a, max_b)

    Ta_curr = [b.copy() for b in T_alpha_init]
    Tb_curr = [b.copy() for b in T_beta_init]
    P_curr = _build_P(Ta_curr, Tb_curr)
    res_curr = eval_fn(P_curr)
    E_curr = float(res_curr['energies']['e_total_ha'])
    F_curr = np.asarray(res_curr['fock'], dtype=np.float64)

    best_E = E_curr
    best_Ta = [b.copy() for b in Ta_curr]
    best_Tb = [b.copy() for b in Tb_curr]
    best_P = P_curr.copy()
    best_res = res_curr

    fock_hist: list[np.ndarray] = []
    err_hist: list[np.ndarray] = []
    converged = False
    used_backtracking = False
    last_de: float | None = None
    iterations = 0
    stop_reason = 'max_iterations'

    ga, gb, g_vec, g_max = _grad(F_curr, Ta_curr, Tb_curr)
    if g_max < grad_tol:
        converged = True
        stop_reason = 'initial_gradient_below_tolerance'

    for it in range(1, max_iter + 1):
        if converged:
            break
        iterations = it

        fock_hist.append(F_curr.copy())
        err_hist.append(g_vec.copy())
        if len(fock_hist) > diis_space:
            fock_hist.pop(0)
            err_hist.pop(0)

        F_trial = _diis_extrapolate(fock_hist, err_hist)
        if F_trial is None:
            F_trial = F_curr

        Ta_next = _stoll_update_blocks(S, F_trial, Ta_curr, frag_aos, n_occ_a)
        Tb_next = Ta_next if closed_shell else _stoll_update_blocks(S, F_trial, Tb_curr, frag_aos, n_occ_b)
        P_next = _build_P(Ta_next, Tb_next)
        res_next = eval_fn(P_next)
        E_next = float(res_next['energies']['e_total_ha'])

        # If DIIS overshot, retry plain Stoll step from current best Fock.
        if E_next > E_curr + 1e-11 and F_trial is not F_curr:
            Ta_plain = _stoll_update_blocks(S, F_curr, Ta_curr, frag_aos, n_occ_a)
            Tb_plain = Ta_plain if closed_shell else _stoll_update_blocks(S, F_curr, Tb_curr, frag_aos, n_occ_b)
            P_plain = _build_P(Ta_plain, Tb_plain)
            res_plain = eval_fn(P_plain)
            E_plain = float(res_plain['energies']['e_total_ha'])
            if E_plain < E_next:
                Ta_next, Tb_next, P_next, res_next, E_next = Ta_plain, Tb_plain, P_plain, res_plain, E_plain

        # If Stoll still failed to descend, safeguard via exact projected-gradient line search.
        if E_next > best_E + 1e-11:
            used_backtracking = True
            fock_hist.clear()
            err_hist.clear()
            # Recompute gradient at best state.
            F_best = np.asarray(best_res['fock'], dtype=np.float64)
            ga_b, gb_b, _, _ = _grad(F_best, best_Ta, best_Tb)
            descended = False
            step = 0.5
            while step >= 1e-6:
                try:
                    Ta_ls = [b - step * g for b, g in zip(best_Ta, ga_b)]
                    Tb_ls = Ta_ls if closed_shell else [b - step * g for b, g in zip(best_Tb, gb_b)]
                    P_ls = _build_P(Ta_ls, Tb_ls)
                    res_ls = eval_fn(P_ls)
                    E_ls = float(res_ls['energies']['e_total_ha'])
                except XTBRunError:
                    step *= 0.5
                    continue
                if E_ls < best_E:
                    Ta_next, Tb_next, P_next, res_next, E_next = Ta_ls, Tb_ls, P_ls, res_ls, E_ls
                    descended = True
                    break
                step *= 0.5
            if not descended:
                # No descent below the best energy at any step: stop on the best
                # state without claiming convergence; callers see stop_reason.
                stop_reason = 'line_search_no_descent'
                break

        last_de = abs(E_next - E_curr)
        Ta_curr, Tb_curr, P_curr, res_curr, E_curr = Ta_next, Tb_next, P_next, res_next, E_next
        F_curr = np.asarray(res_curr['fock'], dtype=np.float64)
        if E_curr <= best_E:
            best_E = E_curr
            best_Ta = [b.copy() for b in Ta_curr]
            best_Tb = [b.copy() for b in Tb_curr]
            best_P = P_curr.copy()
            best_res = res_curr

        ga, gb, g_vec, g_max = _grad(F_curr, Ta_curr, Tb_curr)
        if last_de < energy_tol and g_max < grad_tol:
            converged = True
            stop_reason = 'converged'
            break

    # Guarantee best variational state is returned (never worse than E_FRZ).
    F_final = np.asarray(best_res['fock'], dtype=np.float64)
    _, _, _, final_g_max = _grad(F_final, best_Ta, best_Tb)
    return {
        'T_alpha': best_Ta,
        'T_beta': best_Tb,
        'P': best_P,
        'eval': best_res,
        'converged': bool(converged),
        'iterations': int(iterations),
        # None when no completed iteration defines an energy change.
        'final_delta_e_ha': last_de,
        'stop_reason': stop_reason,
        'final_gradient_max': float(final_g_max),
        'used_backtracking': bool(used_backtracking),
    }


def _sym_sqrt(mat: np.ndarray) -> np.ndarray:
    """Return symmetric square root S^{1/2} for SPD/PSD matrix S."""
    sym = 0.5 * (mat + mat.T)
    evals, evecs = np.linalg.eigh(sym)
    evals = np.maximum(evals, 0.0)
    return (evecs * np.sqrt(evals)[None, :]) @ evecs.T


def _lowdin_orbital_atom_weights(
    S_half: np.ndarray,
    orbital_vec: np.ndarray,
    ao_atom_map: Sequence[int],
    natoms: int,
) -> dict[int, float]:
    """Return strictly non-negative Lowdin atom population weights summing to 1.0."""
    orth = S_half @ orbital_vec
    ao_w = orth * orth
    atom_w = np.zeros(natoms, dtype=np.float64)
    for mu, atom_idx in enumerate(ao_atom_map):
        atom_w[int(atom_idx)] += float(ao_w[mu])
    return {idx: float(w) for idx, w in enumerate(atom_w) if w > 1e-6}


def _compute_directional_ct(
    S: np.ndarray,
    F_almo: np.ndarray,
    T_alpha: list[np.ndarray],
    T_beta: list[np.ndarray],
    frag_aos: list[np.ndarray],
    *,
    closed_shell: bool,
    ao_atom_map: Sequence[int] | None = None,
    natoms: int | None = None,
    min_gap_ha: float = 1e-4,
) -> dict[str, Any]:
    """Compute 2nd-order perturbative directional CT and exact COVP channels.

    For each ordered fragment pair ``(I -> J)`` and spin channel, performs SVD
    of the 2nd-order transition amplitude matrix ``X_{ia} = -F_{ia} / Delta_{ia}``
    (Khaliullin–Bell–Head-Gordon COVP):

    - ``delta_q_k = w_sigma * sigma_k^2`` sums exactly to ``delta_q_ct2(I -> J)``
    - ``delta_e_k = w_sigma * sigma_k * (u_k^T F_IJ v_k)`` sums exactly to
      ``delta_e_ct2(I -> J)`` and satisfies ``delta_e_k <= 0`` for every channel.
    """
    nao = S.shape[0]
    n_frags = len(frag_aos)
    de_mat = np.zeros((n_frags, n_frags), dtype=np.float64)
    dq_mat = np.zeros((n_frags, n_frags), dtype=np.float64)
    near_degenerate = False
    S_half = _sym_sqrt(S) if (ao_atom_map is not None and natoms is not None) else None

    pair_covps: dict[tuple[int, int], list[dict[str, Any]]] = {
        (i, j): [] for i in range(n_frags) for j in range(n_frags) if i != j
    }

    channels = (
        [('closed', T_alpha, 2.0)]
        if closed_shell
        else [('alpha', T_alpha, 1.0), ('beta', T_beta, 1.0)]
    )
    for spin_label, T_blocks, spin_weight in channels:
        T_full, _ = _assemble_full_T(nao, T_blocks, frag_aos)
        P_spin, _ = _spin_density_and_metric_inv(S, T_full)
        # Q_spin = I - P_spin S projects strictly orthogonal to ALL occupied ALMOs.
        Q_spin = np.eye(nao, dtype=np.float64) - P_spin @ S

        occ_canon: list[tuple[np.ndarray, np.ndarray]] = []
        vir_canon: list[tuple[np.ndarray, np.ndarray]] = []
        for aos_i, T_blk in zip(frag_aos, T_blocks):
            if T_blk.shape[1] > 0:
                S_ii = S[np.ix_(aos_i, aos_i)]
                F_ii = F_almo[np.ix_(aos_i, aos_i)]
                eo, uo = _solve_generalized_eigh(T_blk.T @ F_ii @ T_blk, T_blk.T @ S_ii @ T_blk, tol=1e-10)
                T_c = np.zeros((nao, uo.shape[1]), dtype=np.float64)
                T_c[aos_i, :] = T_blk @ uo
                occ_canon.append((eo, T_c))
            else:
                occ_canon.append((np.zeros(0, dtype=np.float64), np.zeros((nao, 0), dtype=np.float64)))

            # Fragment virtuals projected strictly orthogonal to ALL occupied ALMOs.
            U_v = Q_spin[:, aos_i]
            S_v = U_v.T @ S @ U_v
            F_v = U_v.T @ F_almo @ U_v
            ev, uv = _solve_generalized_eigh(F_v, S_v, tol=1e-8)
            vir_canon.append((ev, U_v @ uv))

        for i in range(n_frags):
            eo_i, Ti = occ_canon[i]
            if Ti.shape[1] == 0:
                continue
            for j in range(n_frags):
                if i == j:
                    continue
                ev_j, Vj = vir_canon[j]
                if Vj.shape[1] == 0:
                    continue
                F_ij = Ti.T @ F_almo @ Vj
                gaps = ev_j[None, :] - eo_i[:, None]
                if float(np.min(gaps)) < 1e-3:
                    near_degenerate = True
                safe_gaps = np.maximum(gaps, min_gap_ha)
                X_ij = -F_ij / safe_gaps
                de_mat[i, j] += -spin_weight * float(np.sum((F_ij ** 2) / safe_gaps))
                dq_mat[i, j] += spin_weight * float(np.sum(X_ij ** 2))

                U, sigmas, Vt = np.linalg.svd(X_ij, full_matrices=False)
                for k, sigma in enumerate(sigmas):
                    u_k = U[:, k]
                    v_k = Vt[k, :]
                    dq_k = float(spin_weight * (sigma ** 2))
                    f_eff = float(u_k @ F_ij @ v_k)
                    de_k = float(spin_weight * sigma * f_eff)
                    e_don_ha = float((u_k * u_k) @ eo_i)
                    e_acc_ha = float((v_k * v_k) @ ev_j)
                    ch: dict[str, Any] = {
                        'spin': spin_label,
                        'singular_value': float(sigma),
                        'delta_e_ha': de_k,
                        'delta_e_kcalmol': float(de_k * HARTREE_TO_KCAL_MOL),
                        'delta_q_e': dq_k,
                        'donor_orbital_energy_ha': e_don_ha,
                        'donor_orbital_energy_ev': float(e_don_ha * HARTREE_TO_EV),
                        'acceptor_orbital_energy_ha': e_acc_ha,
                        'acceptor_orbital_energy_ev': float(e_acc_ha * HARTREE_TO_EV),
                        'orbital_gap_ev': float((e_acc_ha - e_don_ha) * HARTREE_TO_EV),
                    }
                    if S_half is not None and ao_atom_map is not None and natoms is not None:
                        phi_don = Ti @ u_k
                        phi_acc = Vj @ v_k
                        don_w = _lowdin_orbital_atom_weights(S_half, phi_don, ao_atom_map, natoms)
                        acc_w = _lowdin_orbital_atom_weights(S_half, phi_acc, ao_atom_map, natoms)
                        don_sorted = sorted(don_w.items(), key=lambda kv: kv[1], reverse=True)
                        acc_sorted = sorted(acc_w.items(), key=lambda kv: kv[1], reverse=True)
                        ch['donor_atom_weights'] = [
                            {'atom_index': int(a), 'weight': float(w)} for a, w in don_sorted
                        ]
                        ch['acceptor_atom_weights'] = [
                            {'atom_index': int(a), 'weight': float(w)} for a, w in acc_sorted
                        ]
                        ch['dominant_donor_atom'] = int(don_sorted[0][0]) if don_sorted else None
                        ch['dominant_acceptor_atom'] = int(acc_sorted[0][0]) if acc_sorted else None
                    pair_covps[(i, j)].append(ch)

    pairwise = []
    all_covps: list[dict[str, Any]] = []
    max_covp_e_err = 0.0
    max_covp_q_err = 0.0
    for i in range(n_frags):
        for j in range(n_frags):
            if i == j:
                continue
            chs = sorted(pair_covps[(i, j)], key=lambda item: item['delta_e_ha'])
            for rank, item in enumerate(chs):
                item['rank'] = int(rank)
                item['donor_fragment'] = int(i)
                item['acceptor_fragment'] = int(j)
            e_sum = sum(c['delta_e_ha'] for c in chs)
            q_sum = sum(c['delta_q_e'] for c in chs)
            max_covp_e_err = max(max_covp_e_err, abs(e_sum - float(de_mat[i, j])))
            max_covp_q_err = max(max_covp_q_err, abs(q_sum - float(dq_mat[i, j])))
            all_covps.extend(chs)
            pairwise.append({
                'donor_fragment': int(i),
                'acceptor_fragment': int(j),
                'delta_e_ct2_ha': float(de_mat[i, j]),
                'delta_e_ct2_kcalmol': float(de_mat[i, j] * HARTREE_TO_KCAL_MOL),
                'delta_q_ct2_e': float(dq_mat[i, j]),
                'covp_channels': chs,
            })
    all_covps.sort(key=lambda item: item['delta_e_ha'])
    total_ha = float(np.sum(de_mat))
    return {
        'delta_e_ct2_matrix_ha': [[float(v) for v in row] for row in de_mat],
        'delta_e_ct2_matrix_kcalmol': [[float(v * HARTREE_TO_KCAL_MOL) for v in row] for row in de_mat],
        'delta_q_ct2_matrix_e': [[float(v) for v in row] for row in dq_mat],
        'delta_e_ct2_total_ha': total_ha,
        'delta_e_ct2_total_kcalmol': float(total_ha * HARTREE_TO_KCAL_MOL),
        'pairwise': pairwise,
        'covp_summary': {
            'dominant_channel': all_covps[0] if all_covps else None,
            'num_channels': len(all_covps),
            'energy_conservation_error_ha': float(max_covp_e_err),
            'charge_conservation_error_e': float(max_covp_q_err),
        },
        'near_degenerate_gap': bool(near_degenerate),
    }


def _lowdin_fragment_charges(
    S: np.ndarray,
    P: np.ndarray,
    ao_atom_map: Sequence[int],
    nuclear_valence_by_atom: np.ndarray,
    fragments: Sequence[list[int]],
) -> list[float]:
    """Compute Lowdin net fragment charges from S^{1/2} P S^{1/2}."""
    S_half = _sym_sqrt(S)
    ao_pop = np.einsum('ij,jk,ki->i', S_half, P, S_half)
    natoms = len(nuclear_valence_by_atom)
    atom_pop = np.zeros(natoms, dtype=np.float64)
    for mu, atom_idx in enumerate(ao_atom_map):
        atom_pop[int(atom_idx)] += float(ao_pop[mu])
    atom_q = nuclear_valence_by_atom - atom_pop
    return [float(np.sum(atom_q[frag])) for frag in fragments]


def _normalize_fragments(
    mol: Any,
    fragments: Sequence[Sequence[int]],
    allow_covalent_cut: bool,
) -> list[list[int]]:
    if isinstance(fragments, (str, bytes)) or not isinstance(fragments, Sequence):
        raise TypeError('fragments must be a sequence of 2 or more atom-index sequences')
    if len(fragments) < 2:
        raise ValueError('CalcALMOEDA requires at least 2 fragments')
    natoms = int(mol.GetNumAtoms())
    cleaned: list[list[int]] = []
    seen: set[int] = set()
    atom_to_frag: dict[int, int] = {}
    for frag_idx, raw in enumerate(fragments):
        if isinstance(raw, (str, bytes)) or not isinstance(raw, Sequence):
            raise TypeError(f'fragment {frag_idx} must be a sequence of atom indices')
        indices = []
        for idx in raw:
            if isinstance(idx, bool) or not isinstance(idx, Integral):
                raise ValueError(f'fragment {frag_idx} contains non-integer atom index {idx!r}')
            val = int(idx)
            if val < 0 or val >= natoms:
                raise ValueError(f'atom index {val} out of range [0, {natoms})')
            if val in seen:
                raise ValueError(f'atom index {val} appears in multiple fragments or is duplicated')
            seen.add(val)
            atom_to_frag[val] = frag_idx
            indices.append(val)
        if not indices:
            raise ValueError(f'fragment {frag_idx} must be non-empty')
        cleaned.append(sorted(indices))
    if len(seen) != natoms:
        missing = sorted(set(range(natoms)) - seen)
        raise ValueError(
            f'fragments must partition all {natoms} atoms; missing atom indices: {missing[:10]}'
        )
    if not allow_covalent_cut:
        crossing = []
        for bond in mol.GetBonds():
            a = int(bond.GetBeginAtomIdx())
            b = int(bond.GetEndAtomIdx())
            if atom_to_frag[a] != atom_to_frag[b]:
                crossing.append((a, b))
        if crossing:
            raise ValueError(
                f'fragments cut {len(crossing)} covalent RDKit bond(s) (e.g. {crossing[0]}); '
                'CalcALMOEDA is intended for noncovalent complexes (use CalcFragmentEnergyPartition '
                'for covalent intramolecular fragments, or pass allowCovalentCut=True with explicit '
                'fragmentCharges and fragmentUnpaired)'
            )
    return cleaned


def _resolve_fragment_states(
    mol: Any,
    fragments: list[list[int]],
    total_charge: int,
    total_unpaired: int,
    fragment_charges: Sequence[int] | None,
    fragment_unpaired: Sequence[int] | None,
) -> tuple[list[int], list[int]]:
    n_frags = len(fragments)
    if fragment_charges is None:
        charges = [
            sum(int(mol.GetAtomWithIdx(i).GetFormalCharge()) for i in frag)
            for frag in fragments
        ]
    else:
        if len(fragment_charges) != n_frags:
            raise ValueError(f'fragmentCharges length ({len(fragment_charges)}) != number of fragments ({n_frags})')
        charges = []
        for q in fragment_charges:
            if isinstance(q, bool) or not isinstance(q, Integral):
                raise ValueError(f'fragment charge must be an integer, got {q!r}')
            charges.append(int(q))
    if sum(charges) != total_charge:
        raise ValueError(
            f'sum(fragmentCharges) = {sum(charges)} does not match complex charge {total_charge}'
        )

    if fragment_unpaired is None:
        unpaired = []
        for frag, q_i in zip(fragments, charges):
            z_sum = sum(int(mol.GetAtomWithIdx(i).GetAtomicNum()) for i in frag)
            ne_i = z_sum - q_i
            rad_sum = sum(int(mol.GetAtomWithIdx(i).GetNumRadicalElectrons()) for i in frag)
            u_i = rad_sum if rad_sum > 0 and (ne_i - rad_sum) % 2 == 0 else (ne_i % 2)
            unpaired.append(int(u_i))
    else:
        if len(fragment_unpaired) != n_frags:
            raise ValueError(
                f'fragmentUnpaired length ({len(fragment_unpaired)}) != number of fragments ({n_frags})'
            )
        unpaired = []
        for u in fragment_unpaired:
            if isinstance(u, bool) or not isinstance(u, Integral) or int(u) < 0:
                raise ValueError(f'fragment unpaired electrons must be a non-negative integer, got {u!r}')
            unpaired.append(int(u))
    if sum(unpaired) != total_unpaired:
        raise ValueError(
            f'sum(fragmentUnpaired) = {sum(unpaired)} does not match complex numUnpairedElectrons {total_unpaired}; '
            'pass explicit fragmentUnpaired and options.numUnpairedElectrons if needed'
        )
    for idx, (frag, q_i, u_i) in enumerate(zip(fragments, charges, unpaired)):
        z_sum = sum(int(mol.GetAtomWithIdx(i).GetAtomicNum()) for i in frag)
        ne_i = z_sum - q_i
        if ne_i < 0:
            raise ValueError(f'fragment {idx} has negative electron count ({ne_i})')
        if (ne_i - u_i) % 2 != 0 or u_i > ne_i:
            raise ValueError(
                f'fragment {idx} spin state inconsistent: {ne_i} total electrons with {u_i} unpaired'
            )
    return charges, unpaired


def CalcALMOEDA(
    mol: Any,
    fragments: Sequence[Sequence[int]],
    *,
    fragmentCharges: Sequence[int] | None = None,
    fragmentUnpaired: Sequence[int] | None = None,
    allowCovalentCut: bool = False,
    options: XTBOptions | None = None,
    maxAlmoIterations: int = 100,
    energyToleranceHa: float = 1e-9,
    gradientTolerance: float = 1e-6,
) -> dict[str, Any]:
    """Compute exact variational ALMO-EDA2 decomposition for a molecular complex.

    Requires an SCC Hamiltonian (``GFN1-xTB`` or ``GFN2-xTB``) and the verified
    ``libxtb`` ALMO-EDA ABI v1 extension.

    Parameters
    ----------
    mol:
        RDKit ``Mol`` with explicit hydrogens and 3D coordinates.
    fragments:
        Sequence of 2 or more disjoint non-empty atom-index sequences forming a
        complete partition of ``mol``.
    fragmentCharges:
        Optional integer formal charges for each fragment (must sum to the
        complex charge). Defaults to the sum of RDKit formal charges per fragment.
    fragmentUnpaired:
        Optional non-negative integer unpaired-electron counts for each fragment
        (must sum to the complex spin state).
    allowCovalentCut:
        If ``False`` (default), rejects RDKit bonds crossing between fragments.
    options:
        Optional :class:`XTBOptions`. When ``None``, defaults to
        ``XTBOptions(method='GFN2-xTB', electronicTemperature=0.0)`` so electronic
        Fermi entropy vanishes identically and variational bounds hold strictly.
    maxAlmoIterations:
        Maximum number of Stoll-DIIS / projected-gradient ALMO-SCF iterations.
    energyToleranceHa:
        Energy change convergence threshold (Hartree) for ALMO-SCF.
    gradientTolerance:
        Maximum absolute projected ALMO orbital gradient threshold (Hartree).
    """
    if not isinstance(allowCovalentCut, bool):
        raise ValueError('allowCovalentCut must be bool')
    if options is not None and not isinstance(options, XTBOptions):
        raise TypeError('options must be an XTBOptions instance or None')
    if isinstance(maxAlmoIterations, bool) or not isinstance(maxAlmoIterations, Integral) or int(maxAlmoIterations) < 1:
        raise ValueError('maxAlmoIterations must be a positive integer')
    if energyToleranceHa <= 0.0 or not np.isfinite(energyToleranceHa):
        raise ValueError('energyToleranceHa must be positive and finite')
    if gradientTolerance <= 0.0 or not np.isfinite(gradientTolerance):
        raise ValueError('gradientTolerance must be positive and finite')

    base_opts = XTBOptions(electronicTemperature=0.0) if options is None else options
    if base_opts.method not in ('GFN1-xTB', 'GFN2-xTB'):
        raise ValueError(
            f'CalcALMOEDA requires an SCC Hamiltonian (GFN1-xTB or GFN2-xTB), got {base_opts.method!r}; '
            'GFN0-xTB uses fixed EEQ charges without a variational Fock functional'
        )
    if base_opts.espPointsAngstrom or base_opts.realSpacePointsAngstrom:
        raise ValueError('CalcALMOEDA does not accept espPointsAngstrom or realSpacePointsAngstrom in options')

    frag_list = _normalize_fragments(mol, fragments, allowCovalentCut)
    total_charge, total_unpaired = _effective_charge_uhf(mol, base_opts.charge, base_opts.numUnpairedElectrons)
    frag_charges, frag_unpaired = _resolve_fragment_states(
        mol, frag_list, total_charge, total_unpaired, fragmentCharges, fragmentUnpaired
    )

    shared_kwargs = dict(
        method=base_opts.method,
        xtbLibrary=base_opts.xtbLibrary,
        keepOverlap=True,
        keepEnergyPartition=False,
        maxIterations=base_opts.maxIterations,
        accuracy=base_opts.accuracy,
        electronicTemperature=base_opts.electronicTemperature,
        solvent=base_opts.solvent,
        solvationModel=base_opts.solvationModel,
        solvationGrid=base_opts.solvationGrid,
    )

    # 1. Run isolated monomer single points at exact complex geometry.
    mono_records: list[dict[str, Any]] = []
    warnings_list: list[str] = []
    for frag_idx, (atom_indices, q_i, u_i) in enumerate(zip(frag_list, frag_charges, frag_unpaired)):
        submol = _extract_submol(mol, base_opts.confId, np.asarray(atom_indices, dtype=int))
        mono_hook_data: dict[str, Any] = {}

        def _make_mono_hook(storage: dict[str, Any]):
            def _hook(library, environment, results, nat_m, nao_m):
                import ctypes
                c_buf = (ctypes.c_double * (nao_m * nao_m))()
                occ_buf = (ctypes.c_double * nao_m)()
                library.get_orbital_coefficients(environment, results, c_buf)
                library.get_orbital_occupations(environment, results, occ_buf)
                library.check(environment, 'monomer orbital extraction for ALMO')
                C_m = np.frombuffer(c_buf, dtype=np.float64).reshape((nao_m, nao_m), order='F')
                occ_m = np.frombuffer(occ_buf, dtype=np.float64).copy()
                P_m = (C_m * occ_m[None, :]) @ C_m.T
                storage['eval'] = library.eval_density_fock(environment, results, nat_m, nao_m, P_m)
                storage['C'] = C_m.copy()
                storage['occ'] = occ_m
            return _hook

        mono_res = _run_xtb_native(
            submol,
            confId=0,
            charge=q_i,
            numUnpairedElectrons=u_i,
            _keep_almo_for_hook=True,
            _post_singlepoint_hook=_make_mono_hook(mono_hook_data),
            **shared_kwargs,
        )
        ne_val = int(mono_res.numElectrons)
        if (ne_val - u_i) % 2 != 0 or u_i > ne_val:
            raise XTBRunError(
                f'Monomer {frag_idx} valence electron count ({ne_val}) is incompatible with unpaired={u_i}'
            )
        n_beta_i = (ne_val - u_i) // 2
        n_alpha_i = n_beta_i + u_i
        C_m = mono_hook_data['C']
        occ_m = mono_hook_data['occ']
        # Check whether monomer had significant Fermi smearing.
        int_occ = np.zeros(C_m.shape[1], dtype=np.float64)
        int_occ[:n_beta_i] = 2.0
        int_occ[n_beta_i:n_alpha_i] = 1.0
        if float(np.max(np.abs(occ_m - int_occ))) > 1e-4:
            warnings_list.append(
                f'Monomer {frag_idx} exhibited fractional Fermi occupations (max deviation '
                f'{float(np.max(np.abs(occ_m - int_occ))):.3e}); ALMO uses integer occupied orbitals '
                '— set electronicTemperature=0.0 for strict variational consistency.'
            )
        mono_records.append({
            'res': mono_res,
            'eval': mono_hook_data['eval'],
            'C': C_m,
            'occ': occ_m,
            'T_alpha': C_m[:, :n_alpha_i].copy(),
            'T_beta': C_m[:, :n_beta_i].copy(),
            'n_alpha': n_alpha_i,
            'n_beta': n_beta_i,
            'atom_indices': atom_indices,
            'charge': q_i,
            'unpaired': u_i,
        })

    # 2. Run complex single point with live ALMO context hook to perform frozen/ALMO/CT evaluations.
    almo_box: dict[str, Any] = {}
    closed_shell = (total_unpaired == 0) and all(u == 0 for u in frag_unpaired)

    def _complex_hook(library, environment, results, nat_c, nao_c):
        import ctypes
        basis = library.basis_data(environment, results, nat_c, nao_c)
        S = np.asarray(basis['overlapMatrix'], dtype=np.float64)
        ao_atom_map = list(basis['aoAtomMap'])
        c_buf = (ctypes.c_double * (nao_c * nao_c))()
        occ_buf = (ctypes.c_double * nao_c)()
        etot_c = ctypes.c_double()
        library.get_orbital_coefficients(environment, results, c_buf)
        library.get_orbital_occupations(environment, results, occ_buf)
        library.get_energy(environment, results, ctypes.byref(etot_c))
        library.check(environment, 'complex orbital extraction for ALMO')
        C_scf = np.frombuffer(c_buf, dtype=np.float64).reshape((nao_c, nao_c), order='F')
        occ_scf = np.frombuffer(occ_buf, dtype=np.float64).copy()
        P_scf = (C_scf * occ_scf[None, :]) @ C_scf.T

        # Build atom -> complex AO index lists.
        atom_to_aos: list[list[int]] = [[] for _ in range(nat_c)]
        for mu, atom_idx in enumerate(ao_atom_map):
            atom_to_aos[int(atom_idx)].append(mu)

        frag_aos: list[np.ndarray] = []
        T_alpha_frz: list[np.ndarray] = []
        T_beta_frz: list[np.ndarray] = []
        P_promol = np.zeros((nao_c, nao_c), dtype=np.float64)

        for frag_idx, rec in enumerate(mono_records):
            m_res = rec['res']
            m_ao_atom = list(m_res.aoAtomMap)
            m_nat = len(rec['atom_indices'])
            m_atom_to_aos: list[list[int]] = [[] for _ in range(m_nat)]
            for m_mu, m_a in enumerate(m_ao_atom):
                m_atom_to_aos[int(m_a)].append(m_mu)

            complex_aos_i: list[int] = []
            mono_perm: list[int] = []
            for local_a, global_a in enumerate(rec['atom_indices']):
                c_slice = atom_to_aos[global_a]
                m_slice = m_atom_to_aos[local_a]
                if len(c_slice) != len(m_slice):
                    raise XTBRunError(
                        f'Basis mismatch on atom {global_a} between monomer {frag_idx} ({len(m_slice)} AOs) '
                        f'and complex ({len(c_slice)} AOs)'
                    )
                complex_aos_i.extend(c_slice)
                mono_perm.extend(m_slice)

            aos_arr = np.asarray(complex_aos_i, dtype=int)
            perm_arr = np.asarray(mono_perm, dtype=int)
            frag_aos.append(aos_arr)
            Ta_i = rec['T_alpha'][perm_arr, :]
            Tb_i = rec['T_beta'][perm_arr, :]
            T_alpha_frz.append(Ta_i)
            T_beta_frz.append(Tb_i)
            P_i_blk = Ta_i @ Ta_i.T + Tb_i @ Tb_i.T
            P_promol[np.ix_(aos_arr, aos_arr)] = P_i_blk

        if sum(len(a) for a in frag_aos) != nao_c:
            raise XTBRunError('Sum of monomer AO counts does not equal complex nao')

        def _eval_fn(P_mat: np.ndarray) -> dict[str, Any]:
            return library.eval_density_fock(environment, results, nat_c, nao_c, P_mat)

        # Evaluate complex SCF, promolecule P_0, and antisymmetrized frozen P_FRZ.
        scf_eval = _eval_fn(P_scf)
        promol_eval = _eval_fn(P_promol)

        Ta_full, _ = _assemble_full_T(nao_c, T_alpha_frz, frag_aos)
        Pa_frz, _ = _spin_density_and_metric_inv(S, Ta_full)
        if closed_shell:
            P_frz = 2.0 * Pa_frz
        else:
            Tb_full, _ = _assemble_full_T(nao_c, T_beta_frz, frag_aos)
            Pb_frz, _ = _spin_density_and_metric_inv(S, Tb_full)
            P_frz = Pa_frz + Pb_frz
        frz_eval = _eval_fn(P_frz)

        # Solve strictly block-localized ALMO-SCF.
        almo_sol = _solve_almo_scf(
            S,
            _eval_fn,
            T_alpha_frz,
            T_beta_frz,
            frag_aos,
            closed_shell=closed_shell,
            max_iter=int(maxAlmoIterations),
            energy_tol=float(energyToleranceHa),
            grad_tol=float(gradientTolerance),
        )
        almo_eval = almo_sol['eval']
        P_almo = almo_sol['P']
        F_almo = np.asarray(almo_eval['fock'], dtype=np.float64)

        # Compute directional perturbative CT and COVP channels at converged ALMO state.
        dir_ct = _compute_directional_ct(
            S,
            F_almo,
            almo_sol['T_alpha'],
            almo_sol['T_beta'],
            frag_aos,
            closed_shell=closed_shell,
            ao_atom_map=ao_atom_map,
            natoms=nat_c,
        )

        # Reconstruct atomic valence nuclear charges Z_val_A = q_A + Mulliken_pop_A from SCF.
        mull_pop_scf = np.einsum('ij,ji->i', P_scf, S)
        atom_mull_scf = np.zeros(nat_c, dtype=np.float64)
        for mu, atom_idx in enumerate(ao_atom_map):
            atom_mull_scf[int(atom_idx)] += float(mull_pop_scf[mu])
        z_val_atom = np.asarray(scf_eval['charges'], dtype=np.float64) + atom_mull_scf

        lowdin_q = {
            'promolecule': _lowdin_fragment_charges(S, P_promol, ao_atom_map, z_val_atom, frag_list),
            'frozen': _lowdin_fragment_charges(S, P_frz, ao_atom_map, z_val_atom, frag_list),
            'almo': _lowdin_fragment_charges(S, P_almo, ao_atom_map, z_val_atom, frag_list),
            'scf': _lowdin_fragment_charges(S, P_scf, ao_atom_map, z_val_atom, frag_list),
        }

        almo_box.update({
            'S_shape': list(S.shape),
            'frag_nao': [int(len(a)) for a in frag_aos],
            'scf_eval': scf_eval,
            'promol_eval': promol_eval,
            'frz_eval': frz_eval,
            'almo_eval': almo_eval,
            'almo_sol': almo_sol,
            'dir_ct': dir_ct,
            'lowdin_q': lowdin_q,
            'complex_energy_xtb': float(etot_c.value),
        })

    complex_res = _run_xtb_native(
        mol,
        confId=base_opts.confId,
        charge=total_charge,
        numUnpairedElectrons=total_unpaired,
        _keep_almo_for_hook=True,
        _post_singlepoint_hook=_complex_hook,
        **shared_kwargs,
    )

    # 3. Assemble exact energy decomposition and conservation audits.
    method_name = complex_res.method
    solvated = complex_res.solvent is not None
    scf_e = almo_box['scf_eval']['energies']
    promol_e = almo_box['promol_eval']['energies']
    frz_e = almo_box['frz_eval']['energies']
    almo_e = almo_box['almo_eval']['energies']
    almo_sol = almo_box['almo_sol']
    dir_ct = almo_box['dir_ct']

    e_complex_scf = float(complex_res.totalEnergyHartree)
    e_fermi_complex = e_complex_scf - float(scf_e['e_total_ha'])
    if abs(e_fermi_complex) > 1e-8:
        warnings_list.append(
            f'Complex SCF includes finite electronic Fermi entropy ({e_fermi_complex:.3e} Ha) '
            'from electronicTemperature > 0; set electronicTemperature=0.0 for exact integer-occupation ALMO-EDA.'
        )

    e_mono_sum = sum(float(rec['res'].totalEnergyHartree) for rec in mono_records)
    e_mono_eval_sum = sum(float(rec['eval']['energies']['e_total_ha']) for rec in mono_records)
    e_fermi_mono_sum = e_mono_sum - e_mono_eval_sum
    if abs(e_fermi_mono_sum) > 1e-8:
        warnings_list.append(
            f'Monomer sum includes finite electronic Fermi entropy ({e_fermi_mono_sum:.3e} Ha).'
        )

    # Total interaction energy and primary ALMO-EDA2 triad (exact conservation).
    delta_e_int = e_complex_scf - e_mono_sum
    delta_e_frz = float(frz_e['e_total_ha']) - e_mono_sum
    delta_e_pol = float(almo_e['e_total_ha']) - float(frz_e['e_total_ha'])
    delta_e_ct = e_complex_scf - float(almo_e['e_total_ha'])

    # Classical promolecule frozen terms.
    mono_es_sum = sum(
        float(rec['eval']['energies']['e_es_ha'])
        + float(rec['eval']['energies']['e_aes_ha'])
        + float(rec['eval']['energies']['e_axc_ha'])
        for rec in mono_records
    )
    promol_es = float(promol_e['e_es_ha']) + float(promol_e['e_aes_ha']) + float(promol_e['e_axc_ha'])
    delta_e_es_frz = promol_es - mono_es_sum

    # Dispersion (GFN2: scD4 2-body at P_0 + geometry-only 3-body ATM; GFN1: D3 geometry-only).
    mono_disp_sum = sum(_required_term(rec['res'], 'dispersionEnergyHartree') for rec in mono_records)
    if method_name == 'GFN2-xTB':
        complex_disp_3b = _required_term(complex_res, 'dispersionEnergyHartree') - float(scf_e['e_disp_2b_ha'])
        promol_disp = float(promol_e['e_disp_2b_ha']) + complex_disp_3b
    else:
        promol_disp = _required_term(complex_res, 'dispersionEnergyHartree')
    delta_e_disp_frz = promol_disp - mono_disp_sum

    # Halogen bond (GFN1 only; None in GFN2).
    missing: dict[str, str] = {}
    if method_name == 'GFN1-xTB':
        mono_xb_sum = sum(_required_term(rec['res'], 'halogenBondEnergyHartree') for rec in mono_records)
        delta_e_xb: float | None = _required_term(complex_res, 'halogenBondEnergyHartree') - mono_xb_sum
    else:
        delta_e_xb = None
        missing['delta_e_xb'] = 'not_applicable_to_gfn2'

    # Continuum solvation frozen shift (solvated only; None in gas phase).
    if solvated:
        mono_solv_sum = sum(float(rec['eval']['energies']['g_solv_ha']) for rec in mono_records)
        delta_g_solv_frz: float | None = float(promol_e['g_solv_ha']) - mono_solv_sum
    else:
        delta_g_solv_frz = None
        missing['delta_g_solv_frz'] = 'gas_phase_no_solvation'

    # Repulsion, Pauli orthogonalization, CN-dependent promolecule H0 shift, and total Pauli.
    mono_rep_sum = sum(_required_term(rec['res'], 'repulsionEnergyHartree') for rec in mono_records)
    delta_e_rep = _required_term(complex_res, 'repulsionEnergyHartree') - mono_rep_sum
    mono_h0_sum = sum(float(rec['eval']['energies']['e_h0_ha']) for rec in mono_records)
    delta_e_h0_promol = float(promol_e['e_h0_ha']) - mono_h0_sum
    delta_e_pauli_ortho = float(frz_e['e_el_ha']) - float(promol_e['e_el_ha'])
    delta_e_pauli = (
        delta_e_frz
        - delta_e_es_frz
        - delta_e_disp_frz
        - (delta_e_xb if delta_e_xb is not None else 0.0)
        - (delta_g_solv_frz if delta_g_solv_frz is not None else 0.0)
    )

    if not almo_sol['converged']:
        warnings_list.append(
            f'ALMO-SCF stopped without convergence (maxAlmoIterations={maxAlmoIterations}, '
            f'(stop_reason={almo_sol["stop_reason"]}, final |dE|='
            + ('undefined' if almo_sol['final_delta_e_ha'] is None else f'{almo_sol["final_delta_e_ha"]:.3e} Ha')
            + f', max|G|={almo_sol["final_gradient_max"]:.3e}).'
        )
    if dir_ct['near_degenerate_gap']:
        warnings_list.append(
            'Near-degenerate occupied/virtual ALMO energy gap (< 1e-3 Ha) detected in perturbative '
            'directional CT; inspect variational delta_e_ct_ha alongside delta_e_ct2.'
        )

    # Atomic and fragment charge analysis across all 4 states.
    q_promol = np.asarray(almo_box['promol_eval']['charges'], dtype=np.float64)
    q_frz = np.asarray(almo_box['frz_eval']['charges'], dtype=np.float64)
    q_almo = np.asarray(almo_box['almo_eval']['charges'], dtype=np.float64)
    q_scf = np.asarray(almo_box['scf_eval']['charges'], dtype=np.float64)

    q_mono_ref = np.zeros_like(q_promol)
    for rec in mono_records:
        q_m = np.asarray(rec['eval']['charges'], dtype=np.float64)
        for local_i, global_i in enumerate(rec['atom_indices']):
            q_mono_ref[global_i] = q_m[local_i]
    promol_charge_match_err = float(np.max(np.abs(q_promol - q_mono_ref)))

    mull_frag = {
        'promolecule': [float(np.sum(q_promol[frag])) for frag in frag_list],
        'frozen': [float(np.sum(q_frz[frag])) for frag in frag_list],
        'almo': [float(np.sum(q_almo[frag])) for frag in frag_list],
        'scf': [float(np.sum(q_scf[frag])) for frag in frag_list],
    }
    low_frag = almo_box['lowdin_q']
    dq_ct_mull = [float(qs - qa) for qs, qa in zip(mull_frag['scf'], mull_frag['almo'])]
    dq_ct_low = [float(qs - qa) for qs, qa in zip(low_frag['scf'], low_frag['almo'])]

    conservation_err = abs((delta_e_frz + delta_e_pol + delta_e_ct) - delta_e_int)
    frozen_conservation_err = abs(
        (
            delta_e_es_frz
            + delta_e_pauli
            + delta_e_disp_frz
            + (delta_e_xb if delta_e_xb is not None else 0.0)
            + (delta_g_solv_frz if delta_g_solv_frz is not None else 0.0)
        )
        - delta_e_frz
    )

    def _to_kcal(val: float | None) -> float | None:
        return None if val is None else float(val * HARTREE_TO_KCAL_MOL)

    energies_ha = {
        'complex_scf_ha': e_complex_scf,
        'monomer_sum_ha': float(e_mono_sum),
        'promolecule_ha': float(promol_e['e_total_ha']),
        'frozen_ha': float(frz_e['e_total_ha']),
        'almo_ha': float(almo_e['e_total_ha']),
        'delta_e_int_ha': float(delta_e_int),
        'delta_e_frz_ha': float(delta_e_frz),
        'delta_e_es_frz_ha': float(delta_e_es_frz),
        'delta_e_pauli_ha': float(delta_e_pauli),
        'delta_e_rep_ha': float(delta_e_rep),
        'delta_e_pauli_ortho_ha': float(delta_e_pauli_ortho),
        'delta_e_h0_promol_ha': float(delta_e_h0_promol),
        'delta_e_disp_frz_ha': float(delta_e_disp_frz),
        'delta_e_xb_ha': delta_e_xb,
        'delta_g_solv_frz_ha': delta_g_solv_frz,
        'delta_e_pol_ha': float(delta_e_pol),
        'delta_e_ct_ha': float(delta_e_ct),
        'fermi_entropy_ha': float(e_fermi_complex),
    }

    energies_kcalmol = {
        'delta_e_int_kcalmol': _to_kcal(delta_e_int),
        'delta_e_frz_kcalmol': _to_kcal(delta_e_frz),
        'delta_e_es_frz_kcalmol': _to_kcal(delta_e_es_frz),
        'delta_e_pauli_kcalmol': _to_kcal(delta_e_pauli),
        'delta_e_rep_kcalmol': _to_kcal(delta_e_rep),
        'delta_e_pauli_ortho_kcalmol': _to_kcal(delta_e_pauli_ortho),
        'delta_e_h0_promol_kcalmol': _to_kcal(delta_e_h0_promol),
        'delta_e_disp_frz_kcalmol': _to_kcal(delta_e_disp_frz),
        'delta_e_xb_kcalmol': _to_kcal(delta_e_xb),
        'delta_g_solv_frz_kcalmol': _to_kcal(delta_g_solv_frz),
        'delta_e_pol_kcalmol': _to_kcal(delta_e_pol),
        'delta_e_ct_kcalmol': _to_kcal(delta_e_ct),
    }

    frag_summaries = []
    for idx, (rec, nao_i) in enumerate(zip(mono_records, almo_box['frag_nao'])):
        frag_summaries.append({
            'fragment_index': int(idx),
            'atom_indices': [int(a) for a in rec['atom_indices']],
            'charge': int(rec['charge']),
            'unpaired': int(rec['unpaired']),
            'num_electrons': int(rec['res'].numElectrons),
            'num_ao': int(nao_i),
            'monomer_energy_ha': float(rec['res'].totalEnergyHartree),
        })

    payload = {
        'protocol': ALMO_EDA_PROTOCOL,
        'method': method_name,
        'solvent': complex_res.solvent,
        'solvation_model': complex_res.solvationModel,
        'num_fragments': len(frag_list),
        'fragments': frag_summaries,
        'energies_ha': energies_ha,
        'energies_kcalmol': energies_kcalmol,
        'directional_ct': dir_ct,
        'charge_analysis': {
            'mulliken_fragment_charges': mull_frag,
            'lowdin_fragment_charges': low_frag,
            'delta_q_ct_mulliken_by_fragment_e': dq_ct_mull,
            'delta_q_ct_lowdin_by_fragment_e': dq_ct_low,
            'atomic_charges_promol': [float(v) for v in q_promol],
            'atomic_charges_frz': [float(v) for v in q_frz],
            'atomic_charges_almo': [float(v) for v in q_almo],
            'atomic_charges_scf': [float(v) for v in q_scf],
        },
        'convergence': {
            'almo_converged': bool(almo_sol['converged']),
            'almo_iterations': int(almo_sol['iterations']),
            'almo_final_delta_e_ha': almo_sol['final_delta_e_ha'],
            'almo_stop_reason': almo_sol['stop_reason'],
            'almo_final_gradient_max': float(almo_sol['final_gradient_max']),
            'used_backtracking': bool(almo_sol['used_backtracking']),
        },
        'audit': {
            'conservation_error_ha': float(conservation_err),
            'frozen_conservation_error_ha': float(frozen_conservation_err),
            'scf_eval_error_ha': float(abs(e_fermi_complex)),
            'promolecule_charge_match_error': float(promol_charge_match_err),
            'variational_pol_satisfied': bool(delta_e_pol <= 1e-10),
            'variational_ct_satisfied': (
                bool(delta_e_ct <= 1e-10) if abs(e_fermi_complex) <= 1e-8 else None
            ),
        },
        'missing': missing,
        'warnings': warnings_list,
        'metadata': {
            'protocol': ALMO_EDA_PROTOCOL,
            'method': method_name,
            'almo_eda_api': 1,
            'electronic_temperature_k': float(base_opts.electronicTemperature),
            'allow_covalent_cut': bool(allowCovalentCut),
            'closed_shell': bool(closed_shell),
            'complex_num_atoms': int(mol.GetNumAtoms()),
            'complex_num_ao': int(almo_box['S_shape'][0]),
        },
    }
    return _json_safe(payload)
