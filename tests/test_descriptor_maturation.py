"""Maturation tests: catalog roles/representations, hardened LMO/NCI, strict invariances, and chemical trends."""
from __future__ import annotations

import math
import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Geometry import Point3D

from eled import (
    CalcAtomicOrbitalEnergies,
    CalcBondDensityTopology,
    CalcBondOverlapDescriptors,
    CalcFrontierBondDescriptors,
    CalcLinearResponseMatrix,
    CalcLocalizedOrbitals,
    CalcMCIDescriptors,
    CalcMultipoleDescriptors,
    CalcNCIDescriptors,
    CalcOrbitalWeightedFukui,
    CalcPiDescriptors,
    CalcSolvationDescriptors,
    DescriptorCatalog,
    DescriptorStatus,
    FilterDescriptors,
    XTBCalculator,
    XTBOptions,
)
from eled.runtime import _find_xtb_library, _native_realspace_build


def _has_realspace_v2() -> bool:
    try:
        lib = _find_xtb_library()
    except Exception:
        return False
    return bool(_native_realspace_build(lib))


def _embed(smiles: str, seed: int = 17) -> Chem.Mol:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    assert AllChem.EmbedMolecule(mol, params) == 0
    AllChem.MMFFOptimizeMolecule(mol)
    return mol


def _rotate_translate(mol: Chem.Mol, angle_deg: float = 41.3, shift=(1.7, -2.4, 0.9)) -> Chem.Mol:
    out = Chem.Mol(mol)
    conf = out.GetConformer(0)
    th = math.radians(angle_deg)
    R = np.array([
        [math.cos(th), -math.sin(th), 0.0],
        [math.sin(th), math.cos(th), 0.0],
        [0.0, 0.0, 1.0],
    ]) @ np.array([
        [1.0, 0.0, 0.0],
        [0.0, math.cos(0.63), -math.sin(0.63)],
        [0.0, math.sin(0.63), math.cos(0.63)],
    ])
    t = np.asarray(shift, dtype=float)
    for i in range(out.GetNumAtoms()):
        p = conf.GetAtomPosition(i)
        v = R @ np.array([p.x, p.y, p.z]) + t
        conf.SetAtomPosition(i, Point3D(float(v[0]), float(v[1]), float(v[2])))
    return out


def _water_dimer() -> Chem.Mol:
    atoms = [
        (8, 0.0000, 0.0000, 0.0000),
        (1, 0.9600, 0.0000, 0.0000),
        (1, -0.2400, 0.9270, 0.0000),
        (8, 2.9000, 0.0000, 0.0000),
        (1, 3.4000, 0.4500, 0.6800),
        (1, 3.4000, 0.4500, -0.6800),
    ]
    rw = Chem.RWMol()
    for z, _, _, _ in atoms:
        a = Chem.Atom(z)
        a.SetNoImplicit(True)
        a.SetNumExplicitHs(0)
        rw.AddAtom(a)
    for a, b in [(0, 1), (0, 2), (3, 4), (3, 5)]:
        rw.AddBond(a, b, Chem.BondType.SINGLE)
    mol = rw.GetMol()
    mol.UpdatePropertyCache(strict=False)
    conf = Chem.Conformer(len(atoms))
    conf.Set3D(True)
    for i, (_, x, y, z) in enumerate(atoms):
        conf.SetAtomPosition(i, Point3D(x, y, z))
    mol.AddConformer(conf, assignId=True)
    return mol


# ---------------------------------------------------------------------------
# Pure catalog contract unit tests (no libxtb required)
# ---------------------------------------------------------------------------

def test_catalog_roles_representations_and_filter_contract():
    cat = DescriptorCatalog()
    status = DescriptorStatus()

    assert status['exploratory'] == []
    catalog_names = {name for fields in cat.values() for name in fields}
    status_names = {name for names in status.values() for name in names}
    assert catalog_names == status_names, (
        f'without status: {sorted(catalog_names - status_names)}; '
        f'status without catalog entry: {sorted(status_names - catalog_names)}'
    )
    assert all(
        'angstrom' not in meta['unit'] for fields in cat.values() for meta in fields.values()
    ), 'catalog units spell Angstrom with a capital A'
    valid_roles = {'descriptor', 'audit'}
    valid_reps = {'scalar_invariant', 'equivariant_tensor', 'pairwise_matrix', 'variable_orbital'}
    for sec, fields in cat.items():
        for name, meta in fields.items():
            assert meta['role'] in valid_roles, f'{sec}.{name} invalid role'
            assert meta['representation'] in valid_reps, f'{sec}.{name} invalid representation'

    audits = FilterDescriptors(role='audit')
    audit_names = {name for sec in audits.values() for name in sec}
    assert audit_names == set(status['diagnostic'])
    assert audit_names.isdisjoint(set(status['recommended']))

    scalar_pool = FilterDescriptors(role='descriptor', representation='scalar_invariant')
    scalar_names = {name for sec in scalar_pool.values() for name in sec}
    assert 'xtb_*_idx' not in scalar_names
    assert 'localization_functional' not in scalar_names
    assert 'dip_ebohr' not in scalar_names
    assert 'quad_ebohr2' not in scalar_names
    assert {'dip_norm_debye', 'quad_frobenius_ebohr2', 'coop_e', 'ecohp_ev',
            'f_w_plus', 'mean_lmo_centers', 'lmo_electron_sum_e',
            'solute_polarization_energy_ha', 'delta_e_pol_ha', 'delta_e_ct_ha'} <= scalar_names

    equiv_pool = FilterDescriptors(role='descriptor', representation='equivariant_tensor')
    equiv_names = {name for sec in equiv_pool.values() for name in sec}
    assert equiv_names == {'xtb_dip_*_ebohr', 'dip_ebohr', 'quad_ebohr2', 'mol_quadrupole_ebohr2', 'e_vec_au'}

    with pytest.raises(ValueError):
        FilterDescriptors(role='invalid')
    with pytest.raises(ValueError):
        FilterDescriptors(representation='invalid')
    with pytest.raises(ValueError):
        FilterDescriptors(section='nonexistent')


# ---------------------------------------------------------------------------
# Real-engine maturation, strict invariance & chemical-trend tests
# ---------------------------------------------------------------------------

@pytest.mark.integration
@pytest.mark.skipif(not _has_realspace_v2(), reason='verified libxtb realspace v2 unavailable')
def test_hardened_lmo_atom_descriptors_and_invariance():
    calc = XTBCalculator(method='GFN2-xTB', keepOverlap=True)

    # 1. Water: O has 2 lone pairs, 2 localized O-H bonds, and total localized valence electrons == 8.
    water = _embed('O', seed=5)
    r_w = calc.Calculate(water)
    lmo_w = CalcLocalizedOrbitals(water, r_w, scheme='lowdin')
    assert lmo_w['converged'] is True
    o_row = lmo_w['atoms'][0]
    assert o_row['n_lone_pairs'] == 2
    assert o_row['n_localized_bonds'] == 2
    assert o_row['max_lone_pair_energy_ev'] is not None
    assert o_row['mean_lone_pair_energy_ev'] is not None
    assert o_row['mean_bond_energy_ev'] is not None
    assert o_row['mean_lmo_centers'] is not None and 1.0 < o_row['mean_lmo_centers'] < 2.0
    assert abs(sum(a['lmo_electron_sum_e'] for a in lmo_w['atoms']) - 8.0) < 1e-8

    # 2. Ethanol: strict 3D rigid-motion invariance & atom-permutation equivariance of all new atom fields.
    etoh = _embed('CCO', seed=11)
    etoh_rot = _rotate_translate(etoh)
    perm = list(reversed(range(etoh.GetNumAtoms())))
    etoh_perm = Chem.RenumberAtoms(etoh, perm)

    l1 = CalcLocalizedOrbitals(etoh, calc.Calculate(etoh))
    l2 = CalcLocalizedOrbitals(etoh_rot, calc.Calculate(etoh_rot))
    lp = CalcLocalizedOrbitals(etoh_perm, calc.Calculate(etoh_perm))
    for a1, a2 in zip(l1['atoms'], l2['atoms']):
        assert a1['n_lone_pairs'] == a2['n_lone_pairs']
        assert a1['n_localized_bonds'] == a2['n_localized_bonds']
        assert a1['n_delocalized_orbitals'] == a2['n_delocalized_orbitals']
        assert a1['mean_lmo_centers'] == pytest.approx(a2['mean_lmo_centers'], abs=1e-5)
        assert a1['lmo_electron_sum_e'] == pytest.approx(a2['lmo_electron_sum_e'], abs=1e-6)
        if a1['mean_lone_pair_energy_ev'] is not None:
            assert a1['mean_lone_pair_energy_ev'] == pytest.approx(a2['mean_lone_pair_energy_ev'], abs=1e-4)
        if a1['mean_bond_energy_ev'] is not None:
            assert a1['mean_bond_energy_ev'] == pytest.approx(a2['mean_bond_energy_ev'], abs=1e-4)
    for new_i, old_i in enumerate(perm):
        assert lp['atoms'][new_i]['n_lone_pairs'] == l1['atoms'][old_i]['n_lone_pairs']
        assert lp['atoms'][new_i]['lmo_electron_sum_e'] == pytest.approx(
            l1['atoms'][old_i]['lmo_electron_sum_e'], abs=1e-5
        )
        assert lp['atoms'][new_i]['mean_lmo_centers'] == pytest.approx(
            l1['atoms'][old_i]['mean_lmo_centers'], abs=1e-4
        )


@pytest.mark.integration
@pytest.mark.skipif(not _has_realspace_v2(), reason='verified libxtb realspace v2 unavailable')
def test_nci_principal_axes_strict_3d_rotation_and_translation_invariance():
    dimer = _water_dimer()
    dimer_rot = _rotate_translate(dimer, angle_deg=53.7, shift=(-3.2, 4.1, -1.5))
    opts = XTBOptions(method='GFN2-xTB')
    nci1 = CalcNCIDescriptors(
        dimer,
        gridSpacingAngstrom=0.12,
        paddingAngstrom=0.8,
        fragmentA=[0, 1, 2],
        fragmentB=[3, 4, 5],
        alignPrincipalAxes=True,
        options=opts,
    )
    nci2 = CalcNCIDescriptors(
        dimer_rot,
        gridSpacingAngstrom=0.12,
        paddingAngstrom=0.8,
        fragmentA=[0, 1, 2],
        fragmentB=[3, 4, 5],
        alignPrincipalAxes=True,
        options=opts,
    )
    assert nci1['analysis_settings']['align_principal_axes'] is True
    assert nci1['n_nci_points'] > 0
    assert nci2['n_nci_points'] == nci1['n_nci_points']
    assert nci2['total_nci']['volume_a3'] == pytest.approx(nci1['total_nci']['volume_a3'], abs=1e-9)
    assert nci2['total_nci']['rho_integral_e'] == pytest.approx(nci1['total_nci']['rho_integral_e'], abs=1e-6)
    assert nci2['total_nci']['sign_lambda2_rho_min_au'] == pytest.approx(
        nci1['total_nci']['sign_lambda2_rho_min_au'], abs=1e-6
    )
    assert nci2['attractive']['volume_a3'] == pytest.approx(nci1['attractive']['volume_a3'], abs=1e-9)


@pytest.mark.integration
@pytest.mark.skipif(not _has_realspace_v2(), reason='verified libxtb realspace v2 unavailable')
def test_promoted_descriptors_strict_invariance_and_bond_order_monotonicity():
    calc = XTBCalculator(method='GFN2-xTB', keepOverlap=True)

    # 1. Chemical bond-order monotonicity across C-C < aromatic C-C < C=C < C#C.
    series = [
        ('ethane', _embed('CC', seed=7)),
        ('benzene', _embed('c1ccccc1', seed=7)),
        ('ethene', _embed('C=C', seed=7)),
        ('ethyne', _embed('C#C', seed=7)),
    ]
    wbo_vals, coop_vals, ecohp_vals, rho_vals = [], [], [], []
    for _, m in series:
        res = calc.Calculate(m)
        bo = CalcBondOverlapDescriptors(m, res)['bonds'][0]
        top = CalcBondDensityTopology(m, options=XTBOptions(method='GFN2-xTB'))['bonds'][0]
        wbo_vals.append(res.GetWibergBondOrders()[0][1])
        coop_vals.append(bo['coop_e'])
        ecohp_vals.append(bo['ecohp_ev'])
        rho_vals.append(top['rho_au'])
    assert wbo_vals[0] < wbo_vals[1] < wbo_vals[2] < wbo_vals[3]
    assert coop_vals[0] < coop_vals[1] < coop_vals[2] < coop_vals[3]
    assert ecohp_vals[0] > ecohp_vals[1] > ecohp_vals[2] > ecohp_vals[3]
    assert rho_vals[0] < rho_vals[1] < rho_vals[2] < rho_vals[3]

    # 2. Strict 3D rigid-motion invariance across all promoted descriptor families on pyridine.
    pyr = _embed('c1ccncc1', seed=9)
    pyr_rot = _rotate_translate(pyr)
    pyr_pure_rot = _rotate_translate(pyr, shift=(0.0, 0.0, 0.0))
    r1 = calc.Calculate(pyr)
    r2 = calc.Calculate(pyr_rot)
    r_pure_rot = calc.Calculate(pyr_pure_rot)

    # Bond overlap & polarity + frontier bond overlap
    bo1, bo2 = CalcBondOverlapDescriptors(pyr, r1)['bonds'], CalcBondOverlapDescriptors(pyr_rot, r2)['bonds']
    fb1, fb2 = CalcFrontierBondDescriptors(pyr, r1)['bonds'], CalcFrontierBondDescriptors(pyr_rot, r2)['bonds']
    for b1, b2 in zip(bo1, bo2):
        for k in ('coop_e', 'ecohp_ev', 'delta_q_e', 'delta_cm5_q_e', 'q_prod_e2'):
            assert b1[k] == pytest.approx(b2[k], abs=1e-6)
    for b1, b2 in zip(fb1, fb2):
        assert b1['mul_ovlp_e'] == pytest.approx(b2['mul_ovlp_e'], abs=1e-6)

    # Orbital-weighted Fukui + atomic orbital energies/PDOS + linear response chi + CAMM scalar invariants
    owf1, owf2 = CalcOrbitalWeightedFukui(r1)['atoms'], CalcOrbitalWeightedFukui(r2)['atoms']
    aoe1, aoe2 = CalcAtomicOrbitalEnergies(r1)['atoms'], CalcAtomicOrbitalEnergies(r2)['atoms']
    chi1, chi2 = CalcLinearResponseMatrix(r1)['atoms'], CalcLinearResponseMatrix(r2)['atoms']
    mp1, mp2 = CalcMultipoleDescriptors(r1, mol=pyr), CalcMultipoleDescriptors(r2, mol=pyr_rot)
    mp_rot = CalcMultipoleDescriptors(r_pure_rot, mol=pyr_pure_rot)
    pi1, pi2 = CalcPiDescriptors(pyr, r1), CalcPiDescriptors(pyr_rot, r2)
    ring = list(pyr.GetRingInfo().AtomRings()[0])
    mci1 = CalcMCIDescriptors(pyr, r1, {'ring': ring})['ring']['mci']
    mci2 = CalcMCIDescriptors(pyr_rot, r2, {'ring': ring})['ring']['mci']
    assert mci1 == pytest.approx(mci2, abs=1e-6)
    # Molecular quadrupole of polar pyridine is strictly rotation-invariant (origin-dependent on translation).
    assert mp1['mol_quadrupole_frobenius_ebohr2'] == pytest.approx(mp_rot['mol_quadrupole_frobenius_ebohr2'], abs=1e-5)
    assert mp1['mol_quadrupole_anisotropy_ebohr2'] == pytest.approx(mp_rot['mol_quadrupole_anisotropy_ebohr2'], abs=1e-5)
    for i in range(pyr.GetNumAtoms()):
        for k in ('f_w_plus', 'f_w_minus', 'dual_w'):
            assert owf1[i][k] == pytest.approx(owf2[i][k], abs=1e-6)
        for k in ('occ_e_mean_ev', 'vir_e_mean_ev', 'pdos_homo_win_e', 'pdos_lumo_win'):
            assert aoe1[i][k] == pytest.approx(aoe2[i][k], abs=1e-5)
        for k in ('chi_diag_e_per_ev', 'nonlocal_coupling_e_per_ev'):
            assert chi1[i][k] == pytest.approx(chi2[i][k], abs=1e-5)
        for k in ('dip_norm_debye', 'quad_frobenius_ebohr2', 'quad_anisotropy_ebohr2'):
            assert mp1['atoms'][i][k] == pytest.approx(mp2['atoms'][i][k], abs=1e-5)
        if pi1['atoms'][i]['pi_n_e'] is not None:
            assert pi1['atoms'][i]['pi_n_e'] == pytest.approx(pi2['atoms'][i]['pi_n_e'], abs=1e-6)

    # 3. Solvation direct + solute polarization energy physical check on ethanol in water.
    etoh = _embed('CCO', seed=11)
    solv = CalcSolvationDescriptors(etoh, solvent='water', options=XTBOptions(method='GFN2-xTB'))
    assert solv['g_solv_direct_ha'] < 0.0
    assert solv['solute_polarization_energy_ha'] >= -1e-8
    assert solv['delta_g_solv_ha'] == pytest.approx(
        solv['g_solv_direct_ha'] + solv['solute_polarization_energy_ha'], abs=1e-10
    )
