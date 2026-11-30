"""Unit and real-engine physics tests for variational ALMO-xTB (CalcALMOEDA)."""
from __future__ import annotations

import math
import numpy as np
import pytest
from rdkit import Chem
from rdkit.Geometry import Point3D

import eled
from eled.almo_eda import (
    _almo_gradient_blocks,
    _assemble_full_T,
    _compute_directional_ct,
    _required_term,
    _solve_almo_scf,
    _spin_density_and_metric_inv,
)
from eled.errors import XTBRunError
from eled.runtime import _find_xtb_library, _native_almo_eda_build


def _has_almo_lib() -> bool:
    try:
        lib = _find_xtb_library()
    except Exception:
        return False
    return bool(_native_almo_eda_build(lib))


def _mol_from_xyz(atoms: list[tuple[int, float, float, float]], bonds: list[tuple[int, int]] = ()) -> Chem.Mol:
    rw = Chem.RWMol()
    for z, _, _, _ in atoms:
        atom = Chem.Atom(int(z))
        atom.SetNoImplicit(True)
        atom.SetNumExplicitHs(0)
        rw.AddAtom(atom)
    for a, b in bonds:
        rw.AddBond(int(a), int(b), Chem.BondType.SINGLE)
    mol = rw.GetMol()
    mol.UpdatePropertyCache(strict=False)
    conf = Chem.Conformer(len(atoms))
    conf.Set3D(True)
    conf.SetId(0)
    for i, (_, x, y, z) in enumerate(atoms):
        conf.SetAtomPosition(i, Point3D(float(x), float(y), float(z)))
    mol.AddConformer(conf, assignId=False)
    return mol


def _water_dimer(shift_x: float = 0.0) -> Chem.Mol:
    # Classic H-bonded water dimer: frag 0 = H-bond donor (O0-H1...O3), frag 1 = H-bond acceptor (O3).
    atoms = [
        (8, 0.0000, 0.0000, 0.0000),
        (1, 0.9600, 0.0000, 0.0000),
        (1, -0.2400, 0.9270, 0.0000),
        (8, 2.9000 + shift_x, 0.0000, 0.0000),
        (1, 3.4000 + shift_x, 0.4500, 0.6800),
        (1, 3.4000 + shift_x, 0.4500, -0.6800),
    ]
    bonds = [(0, 1), (0, 2), (3, 4), (3, 5)]
    return _mol_from_xyz(atoms, bonds)


def _nh3_bh3_complex() -> Chem.Mol:
    # Strong Lewis donor-acceptor complex: frag 0 = NH3 (0..3), frag 1 = BH3 (4..7) at N-B = 1.85 A.
    atoms = [
        (7, 0.000, 0.000, 0.000),
        (1, 0.940, 0.000, -0.380),
        (1, -0.470, 0.814, -0.380),
        (1, -0.470, -0.814, -0.380),
        (5, 0.000, 0.000, 1.850),
        (1, 1.150, 0.000, 2.150),
        (1, -0.575, 0.996, 2.150),
        (1, -0.575, -0.996, 2.150),
    ]
    bonds = [(0, 1), (0, 2), (0, 3), (4, 5), (4, 6), (4, 7)]
    return _mol_from_xyz(atoms, bonds)


def _ch3br_water() -> Chem.Mol:
    # Halogen-bonded CH3Br...OH2 (C-Br...O linear along z).
    atoms = [
        (6, 0.000, 0.000, 0.000),
        (35, 0.000, 0.000, 1.930),
        (1, 1.028, 0.000, -0.360),
        (1, -0.514, 0.890, -0.360),
        (1, -0.514, -0.890, -0.360),
        (8, 0.000, 0.000, 4.950),
        (1, 0.000, 0.758, 5.537),
        (1, 0.000, -0.758, 5.537),
    ]
    bonds = [(0, 1), (0, 2), (0, 3), (0, 4), (5, 6), (5, 7)]
    return _mol_from_xyz(atoms, bonds)


def _water_trimer() -> Chem.Mol:
    # Cyclic water trimer (3 noncovalent fragments).
    atoms = [
        (8, 0.000, 0.000, 0.000),
        (1, 0.950, 0.150, 0.000),
        (1, -0.250, -0.550, 0.720),
        (8, 2.800, 0.400, 0.000),
        (1, 2.250, 1.200, 0.000),
        (1, 3.300, 0.350, -0.810),
        (8, 1.200, 2.600, 0.000),
        (1, 0.650, 1.800, 0.000),
        (1, 1.250, 3.050, 0.840),
    ]
    bonds = [(0, 1), (0, 2), (3, 4), (3, 5), (6, 7), (6, 8)]
    return _mol_from_xyz(atoms, bonds)


def _rigid_transform(mol: Chem.Mol, angle_deg: float, shift: tuple[float, float, float]) -> Chem.Mol:
    out = Chem.Mol(mol)
    conf = out.GetConformer(0)
    th = math.radians(angle_deg)
    ct, st = math.cos(th), math.sin(th)
    R = np.array([
        [ct, -st, 0.0],
        [st, ct, 0.0],
        [0.0, 0.0, 1.0],
    ]) @ np.array([
        [1.0, 0.0, 0.0],
        [0.0, math.cos(0.41), -math.sin(0.41)],
        [0.0, math.sin(0.41), math.cos(0.41)],
    ])
    t = np.asarray(shift, dtype=float)
    for i in range(out.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        v = R @ np.array([p.x, p.y, p.z]) + t
        conf.SetAtomPosition(i, Point3D(float(v[0]), float(v[1]), float(v[2])))
    return out


# ---------------------------------------------------------------------------
# Pure unit tests (no libxtb required)
# ---------------------------------------------------------------------------

def test_synthetic_almo_gradient_and_stoll_solver_variational():
    """Verify exact analytical ALMO gradient and Stoll-DIIS solver on a nonlinear SCF toy model."""
    rng = np.random.default_rng(42)
    nao = 6
    frag_aos = [np.array([0, 1, 2]), np.array([3, 4, 5])]

    # SPD overlap S with inter-fragment overlap.
    A = np.eye(nao) + 0.08 * rng.standard_normal((nao, nao))
    S = A.T @ A
    d = np.sqrt(np.diag(S))
    S = S / np.outer(d, d)

    # Bare core Hamiltonian H0 + quadratic Mulliken-like Coulomb coupling J.
    H0 = rng.standard_normal((nao, nao))
    H0 = 0.5 * (H0 + H0.T) - np.diag([1.5, 0.6, 0.1, 1.4, 0.5, 0.2])
    J = rng.standard_normal((nao, nao))
    J = 0.25 * (J.T @ J) / nao
    z_ref = np.full(nao, 0.5)

    def eval_fn(P: np.ndarray):
        P_sym = 0.5 * (P + P.T)
        pop = np.einsum('ij,ji->i', P_sym, S)
        q = z_ref - pop
        shift = J @ q
        e_h0 = float(np.sum(P_sym * H0))
        e_es = 0.5 * float(q @ shift)
        # d(e_es)/dP_{ij} = -0.5 * S_{ij} * (shift_i + shift_j)
        F = H0 - 0.5 * S * (shift[:, None] + shift[None, :])
        F = 0.5 * (F + F.T)
        return {
            'energies': {'e_total_ha': e_h0 + e_es, 'e_el_ha': e_h0 + e_es},
            'fock': F,
            'charges': q,
        }

    # Isolated monomer initial orbitals (1 doubly-occupied MO per fragment).
    T_init = []
    for aos in frag_aos:
        evals, evecs = np.linalg.eigh(
            np.linalg.inv(np.linalg.cholesky(S[np.ix_(aos, aos)]))
            @ H0[np.ix_(aos, aos)]
            @ np.linalg.inv(np.linalg.cholesky(S[np.ix_(aos, aos)])).T
        )
        L = np.linalg.cholesky(S[np.ix_(aos, aos)])
        C_blk = np.linalg.solve(L.T, evecs)
        T_init.append(C_blk[:, :1])

    # 1. Finite-difference verification of exact analytical ALMO orbital gradient.
    T_full, _ = _assemble_full_T(nao, T_init, frag_aos)
    Pa, _ = _spin_density_and_metric_inv(S, T_full)
    res0 = eval_fn(2.0 * Pa)
    grads, _ = _almo_gradient_blocks(S, res0['fock'], T_init, frag_aos)
    dT = [rng.standard_normal(b.shape) * 0.1 for b in T_init]
    eps = 1e-6
    Tp, _ = _assemble_full_T(nao, [b + eps * db for b, db in zip(T_init, dT)], frag_aos)
    Tm, _ = _assemble_full_T(nao, [b - eps * db for b, db in zip(T_init, dT)], frag_aos)
    Ep = eval_fn(2.0 * _spin_density_and_metric_inv(S, Tp)[0])['energies']['e_total_ha']
    Em = eval_fn(2.0 * _spin_density_and_metric_inv(S, Tm)[0])['energies']['e_total_ha']
    fd = (Ep - Em) / (2.0 * eps)
    # Closed-shell: E = E[2 Pa], dE/dT = 4 * G.
    analytic = 4.0 * sum(float(np.sum(g * db)) for g, db in zip(grads, dT))
    assert abs(fd - analytic) < 1e-8

    # 2. Solve ALMO-SCF and verify convergence and variational ordering E_SCF <= E_ALMO <= E_FRZ.
    sol = _solve_almo_scf(
        S, eval_fn, T_init, T_init, frag_aos, closed_shell=True,
        max_iter=80, energy_tol=1e-12, grad_tol=1e-9,
    )
    assert sol['converged']
    assert sol['stop_reason'] == 'converged'
    assert sol['final_delta_e_ha'] is not None
    assert sol['final_gradient_max'] < 1e-8
    e_frz = res0['energies']['e_total_ha']
    e_almo = sol['eval']['energies']['e_total_ha']
    assert e_almo <= e_frz + 1e-12

    # Unconstrained SCF via damped diagonalization from P_ALMO.
    P_u = sol['P'].copy()
    L_full = np.linalg.cholesky(S)
    L_inv = np.linalg.inv(L_full)
    for _ in range(100):
        F_u = eval_fn(P_u)['fock']
        _, C_orth = np.linalg.eigh(L_inv @ F_u @ L_inv.T)
        C_u = L_inv.T @ C_orth
        P_new = 2.0 * C_u[:, :2] @ C_u[:, :2].T
        P_u = 0.5 * P_u + 0.5 * P_new
    e_scf = eval_fn(P_u)['energies']['e_total_ha']
    assert e_scf <= e_almo + 1e-11

    # 3. Directional perturbative CT & COVP channels are strictly non-positive and exactly conserved.
    ct = _compute_directional_ct(S, sol['eval']['fock'], sol['T_alpha'], sol['T_beta'], frag_aos, closed_shell=True)
    mat = np.asarray(ct['delta_e_ct2_matrix_ha'])
    assert mat[0, 0] == 0.0 and mat[1, 1] == 0.0
    assert mat[0, 1] <= 0.0 and mat[1, 0] <= 0.0
    covp_sum = ct['covp_summary']
    assert covp_sum['energy_conservation_error_ha'] < 1e-13
    assert covp_sum['charge_conservation_error_e'] < 1e-13
    for pair in ct['pairwise']:
        for ch in pair['covp_channels']:
            assert ch['delta_e_ha'] <= 1e-12
            assert ch['delta_q_e'] >= -1e-12


def test_almo_solver_stop_reasons_strict_convergence_and_required_terms():
    S = np.eye(4, dtype=np.float64)
    frag_aos = [np.array([0, 1]), np.array([2, 3])]
    T_init = [np.array([[1.0], [0.0]]), np.array([[1.0], [0.0]])]

    # 1. Initial gradient already below tolerance -> converged with undefined delta E (None).
    F_diag = np.diag([-1.0, 1.0, -1.0, 1.0])
    sol_init = _solve_almo_scf(
        S,
        lambda P: {'energies': {'e_total_ha': -2.0, 'e_el_ha': -2.0}, 'fock': F_diag},
        T_init,
        T_init,
        frag_aos,
        closed_shell=True,
        max_iter=10,
        energy_tol=1e-10,
        grad_tol=1e-6,
    )
    assert sol_init['converged'] is True
    assert sol_init['iterations'] == 0
    assert sol_init['final_delta_e_ha'] is None
    assert sol_init['stop_reason'] == 'initial_gradient_below_tolerance'

    # 2. Small non-zero gradient (within old 20x tolerance) where trial steps never descend:
    # must NOT be marked converged and must report line_search_no_descent.
    F_off = np.array([
        [-1.0, 5e-6, 0.0, 0.0],
        [5e-6, 1.0, 0.0, 0.0],
        [0.0, 0.0, -1.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ])
    calls = 0

    def non_descending_eval(P):
        nonlocal calls
        calls += 1
        energy = -2.0 if calls == 1 else -1.5
        return {'energies': {'e_total_ha': energy, 'e_el_ha': energy}, 'fock': F_off}

    sol_no_desc = _solve_almo_scf(
        S,
        non_descending_eval,
        T_init,
        T_init,
        frag_aos,
        closed_shell=True,
        max_iter=5,
        energy_tol=1e-10,
        grad_tol=1e-6,
    )
    assert sol_no_desc['converged'] is False
    assert sol_no_desc['stop_reason'] == 'line_search_no_descent'
    assert sol_no_desc['final_delta_e_ha'] is None
    assert sol_no_desc['used_backtracking'] is True

    # 3. max_iter=0 with non-zero gradient -> max_iterations with final_delta_e_ha=None.
    sol_max = _solve_almo_scf(
        S,
        lambda P: {'energies': {'e_total_ha': -2.0, 'e_el_ha': -2.0}, 'fock': F_off},
        T_init,
        T_init,
        frag_aos,
        closed_shell=True,
        max_iter=0,
        energy_tol=1e-10,
        grad_tol=1e-6,
    )
    assert sol_max['converged'] is False
    assert sol_max['stop_reason'] == 'max_iterations'
    assert sol_max['final_delta_e_ha'] is None

    # 4. Missing method-applicable energy terms raise XTBRunError instead of entering as 0.0.
    class _DummyRes:
        dispersionEnergyHartree = None
        repulsionEnergyHartree = 1.25

    assert _required_term(_DummyRes(), 'repulsionEnergyHartree') == pytest.approx(1.25)
    with pytest.raises(XTBRunError, match='dispersionEnergyHartree'):
        _required_term(_DummyRes(), 'dispersionEnergyHartree')


def test_almo_input_validation_guards():
    dimer = _water_dimer()
    # Reject GFN0-xTB cleanly.
    with pytest.raises(ValueError, match='GFN0-xTB'):
        eled.CalcALMOEDA(dimer, [[0, 1, 2], [3, 4, 5]], options=eled.XTBOptions(method='GFN0-xTB'))
    # Reject fewer than 2 fragments.
    with pytest.raises(ValueError, match='at least 2 fragments'):
        eled.CalcALMOEDA(dimer, [[0, 1, 2, 3, 4, 5]])
    # Reject incomplete atom partition.
    with pytest.raises(ValueError, match='partition all'):
        eled.CalcALMOEDA(dimer, [[0, 1, 2], [3, 4]])
    # Reject overlapping fragments.
    with pytest.raises(ValueError, match='multiple fragments'):
        eled.CalcALMOEDA(dimer, [[0, 1, 2, 3], [3, 4, 5]])
    # Reject covalent bond cutting by default.
    with pytest.raises(ValueError, match='covalent RDKit bond'):
        eled.CalcALMOEDA(dimer, [[0, 1], [2, 3, 4, 5]])
    # Reject mismatched fragment charges.
    with pytest.raises(ValueError, match='fragmentCharges'):
        eled.CalcALMOEDA(dimer, [[0, 1, 2], [3, 4, 5]], fragmentCharges=[1, 0])


# ---------------------------------------------------------------------------
# Real libxtb integration & physics tests
# ---------------------------------------------------------------------------

@pytest.mark.integration
@pytest.mark.skipif(not _has_almo_lib(), reason='verified libxtb ALMO-EDA extension unavailable')
@pytest.mark.parametrize('method', ['GFN2-xTB', 'GFN1-xTB'])
def test_water_dimer_almo_eda_exact_physics(method):
    dimer = _water_dimer()
    res = eled.CalcALMOEDA(
        dimer,
        [[0, 1, 2], [3, 4, 5]],
        options=eled.XTBOptions(method=method, electronicTemperature=0.0),
    )
    assert res['protocol'] == 'eled-almo-eda-v1'
    assert res['method'] == method
    assert res['convergence']['almo_converged'] is True
    assert res['convergence']['almo_final_gradient_max'] < 1e-6

    audit = res['audit']
    assert audit['conservation_error_ha'] < 1e-12
    assert audit['frozen_conservation_error_ha'] < 1e-12
    assert audit['scf_eval_error_ha'] < 1e-11
    assert audit['promolecule_charge_match_error'] < 1e-11
    assert audit['variational_pol_satisfied'] is True
    assert audit['variational_ct_satisfied'] is True

    e_ha = res['energies_ha']
    e_kcal = res['energies_kcalmol']
    assert e_ha['delta_e_pol_ha'] <= 1e-10
    assert e_ha['delta_e_ct_ha'] <= 1e-10
    # H-bonded water dimer: attractive interaction, attractive ES & dispersion, repulsive Pauli, stabilizing POL & CT.
    assert e_kcal['delta_e_int_kcalmol'] < -2.0
    assert e_kcal['delta_e_es_frz_kcalmol'] < 0.0
    assert e_kcal['delta_e_pauli_kcalmol'] > 0.0
    assert e_kcal['delta_e_disp_frz_kcalmol'] < 0.0
    assert e_kcal['delta_e_pol_kcalmol'] < 0.0
    assert e_kcal['delta_e_ct_kcalmol'] < 0.0

    # Method-specific missing fields never encoded as 0.
    assert e_ha['delta_g_solv_frz_ha'] is None
    assert res['missing']['delta_g_solv_frz'] == 'gas_phase_no_solvation'
    if method == 'GFN2-xTB':
        assert e_ha['delta_e_xb_ha'] is None
        assert res['missing']['delta_e_xb'] == 'not_applicable_to_gfn2'
    else:
        assert e_ha['delta_e_xb_ha'] is not None

    # Directional CT & COVP: H-bond acceptor water (frag 1, lone pair donor O3) -> H-bond donor water (frag 0, sigma* O0-H1).
    ct_mat = res['directional_ct']['delta_e_ct2_matrix_kcalmol']
    assert ct_mat[1][0] < ct_mat[0][1] < 0.0
    covp_sum = res['directional_ct']['covp_summary']
    assert covp_sum['energy_conservation_error_ha'] < 1e-13
    assert covp_sum['charge_conservation_error_e'] < 1e-13
    dom = covp_sum['dominant_channel']
    assert dom is not None
    assert dom['donor_fragment'] == 1 and dom['acceptor_fragment'] == 0
    assert dom['dominant_donor_atom'] == 3  # acceptor water oxygen lone pair
    assert abs(sum(item['weight'] for item in dom['donor_atom_weights']) - 1.0) < 1e-5
    assert abs(sum(item['weight'] for item in dom['acceptor_atom_weights']) - 1.0) < 1e-5
    # Net charge transfer sum across fragments is identically zero.
    assert abs(sum(res['charge_analysis']['delta_q_ct_lowdin_by_fragment_e'])) < 1e-10
    assert abs(sum(res['charge_analysis']['delta_q_ct_mulliken_by_fragment_e'])) < 1e-10


@pytest.mark.integration
@pytest.mark.skipif(not _has_almo_lib(), reason='verified libxtb ALMO-EDA extension unavailable')
def test_nh3_bh3_strong_directional_charge_transfer():
    mol = _nh3_bh3_complex()
    res = eled.CalcALMOEDA(mol, [[0, 1, 2, 3], [4, 5, 6, 7]])
    assert res['convergence']['almo_converged'] is True
    assert res['audit']['conservation_error_ha'] < 1e-12
    assert res['energies_kcalmol']['delta_e_ct_kcalmol'] < -10.0
    assert res['energies_kcalmol']['delta_e_pol_kcalmol'] < -1.0

    # NH3 (frag 0) -> BH3 (frag 1) dative donation dominates overwhelmingly over back-donation.
    ct2 = res['directional_ct']['delta_e_ct2_matrix_kcalmol']
    assert ct2[0][1] < 5.0 * ct2[1][0]
    covp_sum = res['directional_ct']['covp_summary']
    assert covp_sum['energy_conservation_error_ha'] < 1e-13
    assert covp_sum['charge_conservation_error_e'] < 1e-13
    dom = covp_sum['dominant_channel']
    assert dom['donor_fragment'] == 0 and dom['acceptor_fragment'] == 1
    assert dom['dominant_donor_atom'] == 0     # Nitrogen lone pair
    assert dom['dominant_acceptor_atom'] == 4  # Boron empty p_z orbital
    pair_01 = next(
        p for p in res['directional_ct']['pairwise']
        if p['donor_fragment'] == 0 and p['acceptor_fragment'] == 1
    )
    assert dom['delta_e_ha'] / pair_01['delta_e_ct2_ha'] > 0.85
    dq_low = res['charge_analysis']['delta_q_ct_lowdin_by_fragment_e']
    assert dq_low[0] > 0.05   # NH3 loses electron density -> more positive
    assert dq_low[1] < -0.05  # BH3 gains electron density -> more negative


@pytest.mark.integration
@pytest.mark.skipif(not _has_almo_lib(), reason='verified libxtb ALMO-EDA extension unavailable')
def test_halogen_bond_gfn1_almo_eda():
    mol = _ch3br_water()
    res = eled.CalcALMOEDA(
        mol,
        [[0, 1, 2, 3, 4], [5, 6, 7]],
        options=eled.XTBOptions(method='GFN1-xTB', electronicTemperature=0.0),
    )
    assert res['convergence']['almo_converged'] is True
    assert res['audit']['conservation_error_ha'] < 1e-12
    assert res['audit']['frozen_conservation_error_ha'] < 1e-12
    assert res['energies_ha']['delta_e_xb_ha'] is not None
    assert res['energies_ha']['delta_e_xb_ha'] < 0.0
    assert res['energies_ha']['delta_e_pol_ha'] <= 1e-10
    assert res['energies_ha']['delta_e_ct_ha'] <= 1e-10


@pytest.mark.integration
@pytest.mark.skipif(not _has_almo_lib(), reason='verified libxtb ALMO-EDA extension unavailable')
def test_water_trimer_three_body_almo_eda():
    trimer = _water_trimer()
    res = eled.CalcALMOEDA(trimer, [[0, 1, 2], [3, 4, 5], [6, 7, 8]])
    assert res['num_fragments'] == 3
    assert len(res['directional_ct']['pairwise']) == 6
    assert res['convergence']['almo_converged'] is True
    assert res['audit']['conservation_error_ha'] < 1e-12
    assert res['energies_ha']['delta_e_pol_ha'] < 0.0
    assert res['energies_ha']['delta_e_ct_ha'] < 0.0


@pytest.mark.integration
@pytest.mark.skipif(not _has_almo_lib(), reason='verified libxtb ALMO-EDA extension unavailable')
def test_water_dimer_alpb_solvated_almo_eda():
    dimer = _water_dimer()
    res = eled.CalcALMOEDA(
        dimer,
        [[0, 1, 2], [3, 4, 5]],
        options=eled.XTBOptions(method='GFN2-xTB', solvent='water', electronicTemperature=0.0),
    )
    assert res['solvent'] == 'water'
    assert res['convergence']['almo_converged'] is True
    assert res['audit']['conservation_error_ha'] < 1e-12
    assert res['audit']['frozen_conservation_error_ha'] < 1e-12
    assert res['energies_ha']['delta_g_solv_frz_ha'] is not None
    assert res['energies_ha']['delta_e_pol_ha'] <= 1e-10
    assert res['energies_ha']['delta_e_ct_ha'] <= 1e-10


@pytest.mark.integration
@pytest.mark.skipif(not _has_almo_lib(), reason='verified libxtb ALMO-EDA extension unavailable')
def test_water_dimer_asymptotic_separation_and_invariance():
    # 1. Asymptotic separation R ~ 23 A: Pauli, dispersion, POL, and CT vanish cleanly.
    far = _water_dimer(shift_x=20.0)
    res_far = eled.CalcALMOEDA(far, [[0, 1, 2], [3, 4, 5]])
    assert res_far['audit']['conservation_error_ha'] < 1e-12
    assert abs(res_far['energies_ha']['delta_e_pauli_ha']) < 1e-6
    assert abs(res_far['energies_ha']['delta_e_disp_frz_ha']) < 1e-5
    assert abs(res_far['energies_ha']['delta_e_pol_ha']) < 1e-5
    assert abs(res_far['energies_ha']['delta_e_ct_ha']) < 1e-6
    assert abs(res_far['directional_ct']['delta_e_ct2_total_ha']) < 1e-6

    # 2. Rigid 3D rotation + translation invariance & fragment permutation invariance.
    dimer = _water_dimer()
    res_ref = eled.CalcALMOEDA(dimer, [[0, 1, 2], [3, 4, 5]])
    res_rot = eled.CalcALMOEDA(_rigid_transform(dimer, 37.5, (1.2, -2.5, 0.8)), [[0, 1, 2], [3, 4, 5]])
    res_perm = eled.CalcALMOEDA(dimer, [[3, 4, 5], [0, 1, 2]])

    for key in (
        'delta_e_int_ha', 'delta_e_frz_ha', 'delta_e_es_frz_ha',
        'delta_e_pauli_ha', 'delta_e_disp_frz_ha', 'delta_e_pol_ha', 'delta_e_ct_ha',
    ):
        assert abs(res_rot['energies_ha'][key] - res_ref['energies_ha'][key]) < 1e-7, f'rotation drift in {key}'
        assert abs(res_perm['energies_ha'][key] - res_ref['energies_ha'][key]) < 1e-9, f'permutation drift in {key}'

    # Transposed directional CT under fragment swap + rigid-motion invariance of dominant COVP.
    m_ref = res_ref['directional_ct']['delta_e_ct2_matrix_ha']
    m_perm = res_perm['directional_ct']['delta_e_ct2_matrix_ha']
    assert abs(m_perm[0][1] - m_ref[1][0]) < 1e-7
    assert abs(m_perm[1][0] - m_ref[0][1]) < 1e-7
    dom_ref = res_ref['directional_ct']['covp_summary']['dominant_channel']
    dom_rot = res_rot['directional_ct']['covp_summary']['dominant_channel']
    assert abs(dom_rot['delta_e_ha'] - dom_ref['delta_e_ha']) < 1e-7
    assert abs(dom_rot['delta_q_e'] - dom_ref['delta_q_e']) < 1e-7
