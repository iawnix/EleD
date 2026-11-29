"""Unit and integration tests for exact Tight-Binding IQA energy partitioning."""
from __future__ import annotations

import math

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

import eled
from eled import (
    CalcAtomicEnergyPartition,
    CalcEnergyDecomposition,
    CalcFragmentEnergyPartition,
    DescriptorUnavailableError,
    XTBCalculator,
    XTBOptions,
    XTBResults,
)
from eled.runtime import _find_xtb_library, _native_energy_partition_build


def _embed(smiles: str, seed: int = 42) -> Chem.Mol:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(mol, randomSeed=seed) == 0
    return mol


def _water_dimer() -> Chem.Mol:
    mol = Chem.AddHs(Chem.MolFromSmiles('O.O'))
    coords = [
        (0.000, 0.000, 0.000),  # O0 (donor)
        (2.900, 0.000, 0.000),  # O1 (acceptor)
        (0.960, 0.000, 0.000),  # H2 (bridging)
        (-0.240, 0.930, 0.000), # H3
        (3.220, 0.760, 0.450),  # H4
        (3.220, -0.760, 0.450), # H5
    ]
    conf = Chem.Conformer(mol.GetNumAtoms())
    conf.Set3D(True)
    for i, xyz in enumerate(coords):
        conf.SetAtomPosition(i, xyz)
    mol.AddConformer(conf, assignId=True)
    return mol


def _rotate_translate(mol: Chem.Mol, shift=(1.7, -2.3, 0.9)) -> Chem.Mol:
    angle = 0.73
    c, s = math.cos(angle), math.sin(angle)
    rz = np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])
    rx = np.array([[1.0, 0.0, 0.0], [0.0, math.cos(0.41), -math.sin(0.41)], [0.0, math.sin(0.41), math.cos(0.41)]])
    rot = rz @ rx
    out = Chem.Mol(mol)
    conf = out.GetConformer()
    for i in range(out.GetNumAtoms()):
        pos = conf.GetAtomPosition(i)
        p = np.array([pos.x, pos.y, pos.z], dtype=float)
        q = rot @ p + np.array(shift, dtype=float)
        conf.SetAtomPosition(i, tuple(float(v) for v in q))
    return out


def _synthetic_result(*, solvated: bool = True, method: str = 'GFN2-xTB') -> XTBResults:
    # 3-atom synthetic exact symmetric matrices
    h0 = ((-2.0, -0.3, -0.05), (-0.3, -1.5, -0.25), (-0.05, -0.25, -1.2))
    rep = ((0.0, 0.12, 0.01), (0.12, 0.0, 0.09), (0.01, 0.09, 0.0))
    es = ((0.04, -0.02, -0.01), (-0.02, 0.03, -0.015), (-0.01, -0.015, 0.02))
    aes = ((0.0, -0.005, 0.001), (-0.005, 0.0, -0.003), (0.001, -0.003, 0.0))
    disp2 = ((0.0, -0.004, -0.001), (-0.004, 0.0, -0.003), (-0.001, -0.003, 0.0))
    axc = (0.002, 0.001, 0.0015)
    disp3 = (0.0002, 0.0003, 0.0001)
    gborn = ((-0.01, 0.002, 0.001), (0.002, -0.008, 0.0015), (0.001, 0.0015, -0.006))
    gsasa = (0.003, 0.002, 0.0025)
    ghb = (-0.001, 0.0, -0.0005)
    e_fermi = -1.5e-5
    g_shift = 0.004 if solvated else None

    flags = 1 | 2 | 4 | 8 | 16 | 128 | 256 | 2048
    if solvated:
        flags |= 64 | 512 | 1024 | 4096

    mats = [h0, rep, es, aes, disp2] + ([gborn] if solvated else [])
    vecs = [axc, disp3] + ([gsasa, ghb] if solvated else [])
    total = sum(sum(row) for m in mats for row in m) + sum(sum(v) for v in vecs) + e_fermi + (g_shift or 0.0)

    return XTBResults(
        method=method,
        totalEnergyHartree=total,
        atomicCharges=(0.1, -0.05, -0.05),
        solvent='water' if solvated else None,
        solvationModel='alpb' if solvated else None,
        energyPartitionFlags=flags,
        energyPartitionH0Hartree=h0,
        energyPartitionRepHartree=rep,
        energyPartitionEsHartree=es,
        energyPartitionAesHartree=aes,
        energyPartitionDisp2BHartree=disp2,
        energyPartitionGBornHartree=gborn if solvated else (),
        energyPartitionAxcAtomHartree=axc,
        energyPartitionDisp3BAtomHartree=disp3,
        energyPartitionGSasaAtomHartree=gsasa if solvated else (),
        energyPartitionGHbAtomHartree=ghb if solvated else (),
        fermiEntropyEnergyHartree=e_fermi,
        energyPartitionGShiftHartree=g_shift,
    )


def test_energy_partition_synthetic_exact_conservation_and_guards():
    res = _synthetic_result(solvated=True)
    # Opt-in check: missing energy partition raises DescriptorUnavailableError
    plain = XTBResults(method='GFN2-xTB', totalEnergyHartree=-1.0, atomicCharges=(0.0,))
    with pytest.raises(DescriptorUnavailableError):
        CalcAtomicEnergyPartition(plain)
    with pytest.raises(DescriptorUnavailableError):
        CalcFragmentEnergyPartition(plain, [[0]])

    # Atomic partition exact conservation & method-inapplicable None (never 0)
    ap = CalcAtomicEnergyPartition(res)
    assert ap['n_atoms'] == 3
    assert ap['missing']['e_xb'] == 'not_applicable_to_gfn2'
    assert all(a['e_xb_share_ha'] is None for a in ap['atoms'])
    assert ap['conservation']['conservation_error_ha'] == pytest.approx(0.0, abs=1e-14)
    assert ap['global_terms']['e_fermi_entropy_ha'] == pytest.approx(-1.5e-5)
    assert ap['global_terms']['g_shift_ha'] == pytest.approx(0.004)

    # Full fragment partition conservation
    fp = CalcFragmentEnergyPartition(res, {'A': [0, 1], 'B': [2]})
    assert fp['is_full_partition'] is True
    assert fp['spectator_atom_indices'] == []
    assert fp['conservation']['conservation_error_ha'] == pytest.approx(0.0, abs=1e-14)
    assert len(fp['fragment_pairs']) == 1
    pair = fp['fragment_pairs'][0]
    assert pair['e_h0_inter_ha'] == pytest.approx(2.0 * (-0.05 + -0.25), abs=1e-14)
    assert pair['e_xb_inter_ha'] is None
    assert pair['missing']['e_xb'] == 'not_applicable_to_gfn2'

    # Partial (non-full) fragment partition with spectator atoms: conservation withheld
    fp_sub = CalcFragmentEnergyPartition(res, {'A': [0], 'B': [2]})
    assert fp_sub['is_full_partition'] is False
    assert fp_sub['spectator_atom_indices'] == [1]
    assert fp_sub['conservation']['conservation_error_ha'] is None
    assert fp_sub['missing']['conservation'] == 'non_full_partition_spectator_atoms_present'

    # Gas phase: solvation terms are None with gas_phase_no_solvation
    gas_res = _synthetic_result(solvated=False)
    ap_gas = CalcAtomicEnergyPartition(gas_res)
    assert ap_gas['global_terms']['g_shift_ha'] is None
    for k in ('g_born', 'g_sasa', 'g_hb', 'g_shift'):
        assert ap_gas['missing'][k] == 'gas_phase_no_solvation'
    assert ap_gas['conservation']['conservation_error_ha'] == pytest.approx(0.0, abs=1e-14)

    # Input validation guards
    with pytest.raises(ValueError, match='disjoint'):
        CalcFragmentEnergyPartition(res, [[0, 1], [1, 2]])
    with pytest.raises(ValueError, match='duplicate'):
        CalcFragmentEnergyPartition(res, [[0, 0], [1, 2]])
    with pytest.raises(ValueError, match='out of range'):
        CalcFragmentEnergyPartition(res, [[0, 5]])
    with pytest.raises(ValueError, match='nonempty'):
        CalcFragmentEnergyPartition(res, [[], [0, 1, 2]])


@pytest.fixture(scope='module')
def epart_library():
    try:
        lib = _find_xtb_library()
    except Exception:
        pytest.skip('native libxtb unavailable')
    if not _native_energy_partition_build(lib):
        pytest.skip('libxtb lacks verified energy_partition_api v1')
    return lib


@pytest.mark.integration
@pytest.mark.parametrize('method', ['GFN0-xTB', 'GFN1-xTB', 'GFN2-xTB'])
@pytest.mark.parametrize('solvent', [None, 'water'])
def test_energy_partition_exact_conservation_all_methods_and_solvation(epart_library, method, solvent):
    mol = _embed('CCO', seed=7)
    res = XTBCalculator(
        method=method,
        solvent=solvent,
        xtbLibrary=epart_library,
        keepEnergyPartition=True,
    ).Calculate(mol)
    assert res.energyPartitionRetained

    ap = CalcAtomicEnergyPartition(res, mol=mol)
    assert ap['conservation']['conservation_error_ha'] < 1e-10
    assert len(ap['atoms']) == mol.GetNumAtoms()
    assert len(ap['bonds']) == mol.GetNumBonds()

    # Cross-check component totals against CalcEnergyDecomposition
    ed = CalcEnergyDecomposition(res)
    assert ap['totals']['e_rep_ha'] == pytest.approx(ed['e_rep_ha'], abs=1e-10)
    if method == 'GFN2-xTB':
        assert ap['totals']['e_es_ha'] == pytest.approx(ed['e_es_ha'], abs=1e-10)
        assert ap['totals']['e_aes_ha'] == pytest.approx(ed['e_aes_ha'], abs=1e-10)
        assert ap['totals']['e_axc_ha'] == pytest.approx(ed['e_axc_ha'], abs=1e-10)
        assert (ap['totals']['e_disp_2b_ha'] + ap['totals']['e_disp_3b_ha']) == pytest.approx(ed['e_disp_ha'], abs=1e-10)
        assert ap['totals']['e_xb_ha'] is None
        assert ap['missing']['e_xb'] == 'not_applicable_to_gfn2'
    elif method == 'GFN1-xTB':
        assert ap['totals']['e_es_ha'] == pytest.approx(ed['e_es_ha'], abs=1e-10)
        assert ap['totals']['e_disp_2b_ha'] == pytest.approx(ed['e_disp_ha'], abs=1e-10)
        assert ap['totals']['e_xb_ha'] == pytest.approx(ed['e_xb_ha'], abs=1e-10)
        assert ap['totals']['e_aes_ha'] is None
    else:
        assert ap['totals']['e_disp_2b_ha'] == pytest.approx(ed['e_disp_ha'], abs=1e-10)
        assert ap['totals']['e_xb_ha'] == pytest.approx(ed['e_xb_ha'], abs=1e-10)
        if solvent is None:
            assert ap['totals']['e_es_ha'] == pytest.approx(ed['e_es_ha'], abs=1e-10)

    if solvent is not None:
        solv_sum = (
            ap['totals']['g_born_ha']
            + ap['totals']['g_sasa_ha']
            + ap['totals']['g_hb_ha']
            + ap['global_terms']['g_shift_ha']
        )
        if method == 'GFN0-xTB':
            # GFN0 folds solvation into e_es_ha; our partition separates pure EEQ e_es from g_solv.
            assert (ap['totals']['e_es_ha'] + solv_sum) == pytest.approx(ed['e_es_ha'], abs=1e-10)
            assert ap['totals']['g_born_ha'] < 0.0
        else:
            assert solv_sum == pytest.approx(ed['g_solv_ha'], abs=1e-10)
    else:
        assert ap['totals']['g_born_ha'] is None
        assert ap['global_terms']['g_shift_ha'] is None

    # Intramolecular covalent functional groups (CH3 / CH2 / OH): no bond cleavage, exact conservation!
    # In CCO with AddHs: 0=C(methyl), 1=C(methylene), 2=O, 3-5=H on C0, 6-7=H on C1, 8=H on O2
    ch3 = [0] + [nb.GetIdx() for nb in mol.GetAtomWithIdx(0).GetNeighbors() if nb.GetAtomicNum() == 1]
    ch2 = [1] + [nb.GetIdx() for nb in mol.GetAtomWithIdx(1).GetNeighbors() if nb.GetAtomicNum() == 1]
    oh = [2] + [nb.GetIdx() for nb in mol.GetAtomWithIdx(2).GetNeighbors() if nb.GetAtomicNum() == 1]
    fp = CalcFragmentEnergyPartition(res, {'CH3': ch3, 'CH2': ch2, 'OH': oh}, mol=mol)
    assert fp['is_full_partition'] is True
    assert fp['conservation']['conservation_error_ha'] < 1e-10
    pair_map = {(p['fragment_i'], p['fragment_j']): p for p in fp['fragment_pairs']}
    assert pair_map[('CH3', 'CH2')]['n_covalent_bonds_crossing'] == 1
    assert pair_map[('CH2', 'OH')]['n_covalent_bonds_crossing'] == 1
    assert pair_map[('CH3', 'OH')]['n_covalent_bonds_crossing'] == 0
    # Covalent C-C and C-O bonds must have strong negative H0 hopping stabilization
    assert pair_map[('CH3', 'CH2')]['e_h0_inter_ha'] < -0.1
    assert pair_map[('CH2', 'OH')]['e_h0_inter_ha'] < -0.1


@pytest.mark.integration
def test_energy_partition_rigid_motion_permutation_openshell_and_compiled_parity(epart_library):
    # 1. Strict gas-phase rigid-motion invariance + atom permutation equivariance on ethanol
    mol = _embed('CCO', seed=11)
    mol_rot = _rotate_translate(mol)
    res1 = XTBCalculator(method='GFN2-xTB', xtbLibrary=epart_library, keepEnergyPartition=True).Calculate(mol)
    res2 = XTBCalculator(method='GFN2-xTB', xtbLibrary=epart_library, keepEnergyPartition=True).Calculate(mol_rot)
    ap1 = CalcAtomicEnergyPartition(res1, mol=mol)
    ap2 = CalcAtomicEnergyPartition(res2, mol=mol_rot)
    for a1, a2 in zip(ap1['atoms'], ap2['atoms']):
        for key in ('e_h0_intra_ha', 'e_es_intra_ha', 'e_axc_ha', 'e_disp_2b_share_ha', 'e_disp_3b_ha', 'e_total_share_ha'):
            assert a1[key] == pytest.approx(a2[key], abs=1e-7)
    for b1, b2 in zip(ap1['bonds'], ap2['bonds']):
        assert b1['e_inter_total_ha'] == pytest.approx(b2['e_inter_total_ha'], abs=1e-7)

    # ALPB solvation: exact 3D translation invariance (<1e-9 Ha); finite Lebedev grid rotation tolerance
    mol_shift = Chem.Mol(mol)
    conf_s = mol_shift.GetConformer()
    for i in range(mol_shift.GetNumAtoms()):
        p = conf_s.GetAtomPosition(i)
        conf_s.SetAtomPosition(i, (p.x + 2.3, p.y - 1.7, p.z + 0.9))
    res_s1 = XTBCalculator(method='GFN2-xTB', solvent='water', xtbLibrary=epart_library, keepEnergyPartition=True).Calculate(mol)
    res_s_shift = XTBCalculator(method='GFN2-xTB', solvent='water', xtbLibrary=epart_library, keepEnergyPartition=True).Calculate(mol_shift)
    res_s2 = XTBCalculator(method='GFN2-xTB', solvent='water', xtbLibrary=epart_library, keepEnergyPartition=True).Calculate(mol_rot)
    ap_s1 = CalcAtomicEnergyPartition(res_s1, mol=mol)
    ap_s_shift = CalcAtomicEnergyPartition(res_s_shift, mol=mol_shift)
    ap_s2 = CalcAtomicEnergyPartition(res_s2, mol=mol_rot)
    for a1, a_sh, a2 in zip(ap_s1['atoms'], ap_s_shift['atoms'], ap_s2['atoms']):
        assert a1['e_total_share_ha'] == pytest.approx(a_sh['e_total_share_ha'], abs=1e-9)
        assert a1['e_total_share_ha'] == pytest.approx(a2['e_total_share_ha'], abs=5e-4)

    # Atom permutation equivariance
    perm = list(reversed(range(mol.GetNumAtoms())))
    mol_perm = Chem.RenumberAtoms(mol, perm)
    res_p = XTBCalculator(method='GFN2-xTB', xtbLibrary=epart_library, keepEnergyPartition=True).Calculate(mol_perm)
    ap_p = CalcAtomicEnergyPartition(res_p)
    for new_i, old_i in enumerate(perm):
        assert ap_p['atoms'][new_i]['e_total_share_ha'] == pytest.approx(ap1['atoms'][old_i]['e_total_share_ha'], abs=1e-7)

    # 2. Open-shell radical conservation
    oh_rad = _embed('[OH]', seed=3)
    res_rad = XTBCalculator(
        method='GFN2-xTB', numUnpairedElectrons=1, xtbLibrary=epart_library, keepEnergyPartition=True
    ).Calculate(oh_rad)
    ap_rad = CalcAtomicEnergyPartition(res_rad, mol=oh_rad)
    assert ap_rad['conservation']['conservation_error_ha'] < 1e-10

    # 3. Intermolecular water dimer: native vs compiled parity
    rdXTBTools = pytest.importorskip('eled.rdXTBTools')
    dimer = _water_dimer()
    nat_res = XTBCalculator(
        method='GFN2-xTB', solvent='water', xtbLibrary=epart_library, keepEnergyPartition=True
    ).Calculate(dimer)
    ok, cmp_res = rdXTBTools.RunMol(
        dimer, method='GFN2-xTB', solvent='water', xtbLibrary=epart_library, keepEnergyPartition=True
    )
    assert ok and cmp_res.energyPartitionRetained
    assert cmp_res.almoExportVerified is True
    fp_nat = CalcFragmentEnergyPartition(nat_res, {'donor': [0, 2, 3], 'acceptor': [1, 4, 5]}, mol=dimer)
    fp_cmp = CalcFragmentEnergyPartition(cmp_res, {'donor': [0, 2, 3], 'acceptor': [1, 4, 5]}, mol=dimer)
    assert fp_nat['conservation']['conservation_error_ha'] < 1e-10
    assert fp_cmp['conservation']['conservation_error_ha'] < 1e-10
    p_nat = fp_nat['fragment_pairs'][0]
    p_cmp = fp_cmp['fragment_pairs'][0]
    assert p_nat['n_covalent_bonds_crossing'] == 0
    for key in ('e_h0_inter_ha', 'e_rep_inter_ha', 'e_es_inter_ha', 'e_aes_inter_ha', 'e_disp_2b_inter_ha', 'g_born_inter_ha', 'e_inter_total_ha'):
        assert p_nat[key] == pytest.approx(p_cmp[key], abs=1e-10)
    # Water dimer has attractive dispersion and stabilizing H0/ES inter-fragment terms
    assert p_nat['e_disp_2b_inter_ha'] < 0.0
    assert p_nat['e_h0_inter_ha'] < 0.0

    # 4. Opt-in CalcDescriptorReport(includeEnergyPartition=True) & doctor capability flags
    from eled import CalcDescriptorReport, DescriptorCatalog, DescriptorStatus
    from eled.diagnostics import CheckBackend

    rep_default = CalcDescriptorReport(dimer, nat_res, includeOrbitals=False)
    assert rep_default['energy_partition'] is None
    assert rep_default['missing']['energy_partition'] == 'not_requested'

    rep_ep = CalcDescriptorReport(
        dimer,
        nat_res,
        fragments={'donor': [0, 2, 3], 'acceptor': [1, 4, 5]},
        includeOrbitals=False,
        includeEnergyPartition=True,
    )
    assert rep_ep['energy_partition']['atomic']['conservation']['conservation_error_ha'] < 1e-10
    assert rep_ep['energy_partition']['fragments']['conservation']['conservation_error_ha'] < 1e-10

    no_ep_res = XTBCalculator(method='GFN2-xTB', xtbLibrary=epart_library).Calculate(dimer)
    rep_missing = CalcDescriptorReport(dimer, no_ep_res, includeOrbitals=False, includeEnergyPartition=True)
    assert rep_missing['energy_partition'] is None
    assert rep_missing['missing']['energy_partition'] == 'energy_partition_not_retained'

    doc_nat = CheckBackend('native', 'GFN2-xTB', library=epart_library)
    doc_cmp = CheckBackend('compiled', 'GFN2-xTB', library=epart_library)
    assert doc_nat['engine']['energy_partition_verified'] is True
    assert doc_nat['engine']['almo_eda_verified'] is True
    assert doc_cmp['engine']['energy_partition_verified'] is True
    assert doc_cmp['engine']['almo_eda_verified'] is True

    cat = DescriptorCatalog()
    status = DescriptorStatus()
    assert 'delta_e_pol_ha' in cat['fragment'] and 'delta_e_ct_ha' in cat['fragment']
    assert 'delta_e_pol_ha' in status['recommended'] and 'e_intra_total_ha' in status['recommended']
