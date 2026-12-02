"""Exact single-point Tight-Binding IQA atomic, bond, and fragment energy partitioning.

Every function in this module is a pure analysis of an existing single-point
result (native ``XTBResults`` or compiled ``rdXTBTools.XTBResults``) computed
with ``keepEnergyPartition=True`` through the ``libxtb`` energy-partitioning
ABI v1.

Mathematical convention (zero electrostatic double counting):

- Each 1-body/2-body Hamiltonian term :math:`X` (``e_h0``, ``e_rep``, ``e_es``,
  ``e_aes``, ``e_disp_2b``, ``e_xb``, ``g_born``) is represented by a symmetric
  :math:`N \\times N` matrix :math:`M^{(X)}_{AB}` in Hartree satisfying
  :math:`\\sum_{A,B} M^{(X)}_{AB} = E_X`.
- Zero-order electronic energy uses the bare extended-Huckel Hamiltonian
  :math:`M^{(H_0)}_{AB} = \\sum_{\\mu \\in A, \\nu \\in B} P_{\\mu\\nu} H^{(0)}_{\\mu\\nu}`,
  so adding ``e_h0 + e_es + e_aes + ...`` never double-counts SCC electrostatics.
- Strictly 1-body or permutation-symmetric 3-body/environment atomic terms
  (``e_axc_atom``, ``e_disp_3b_atom``, ``g_sasa_atom``, ``g_hb_atom``) are kept
  as length-:math:`N` atomic vectors satisfying :math:`\\sum_A v^{(X)}_A = E_X`.
- Non-partitionable global molecular scalars (``e_fermi_entropy_ha`` and
  ``g_shift_ha``) are reported separately and never arbitrarily split over atoms.
- For any full partition of atoms into disjoint fragments
  :math:`\\{F_1, \\dots, F_K\\}` (including covalently bonded intramolecular
  functional groups, with no bond cutting required):

  .. math::

     E_{\\text{intra}}(I) = \\sum_{A,B \\in F_I} M_{AB} + \\sum_{A \\in F_I} v_A,
     \\qquad
     E_{\\text{inter}}(I, J) = 2 \\sum_{A \\in F_I, B \\in F_J} M_{AB},

  satisfying exact total-energy conservation:

  .. math::

     \\sum_I E_{\\text{intra}}(I) + \\sum_{I < J} E_{\\text{inter}}(I, J)
     + E_{\\text{global}} \\equiv E_{\\text{total}}.
"""
from __future__ import annotations

from collections.abc import Mapping, Sequence
import json
from numbers import Integral
from typing import Any

import numpy as np

from .constants import HARTREE_TO_KCAL_MOL
from .electronic_descriptors import _as_result
from .errors import DescriptorUnavailableError

ENERGY_PARTITION_PROTOCOL = 'eled-tb-iqa-v1'

__all__ = [
    'ENERGY_PARTITION_PROTOCOL',
    'CalcAtomicEnergyPartition',
    'CalcFragmentEnergyPartition',
]

_PAIR_SPECS = (
    (0, 'e_h0', 'GetH0EnergyMatrix'),
    (1, 'e_rep', 'GetRepulsionEnergyMatrix'),
    (2, 'e_es', 'GetElectrostaticEnergyMatrix'),
    (3, 'e_aes', 'GetAnisotropicElectrostaticEnergyMatrix'),
    (4, 'e_disp_2b', 'GetDispersion2BEnergyMatrix'),
    (5, 'e_xb', 'GetHalogenBondEnergyMatrix'),
    (6, 'g_born', 'GetBornSolvationEnergyMatrix'),
)

_ATOM_SPECS = (
    (7, 'e_axc', 'GetAnisotropicXCEnergies'),
    (8, 'e_disp_3b', 'GetDispersion3BEnergies'),
    (9, 'g_sasa', 'GetSASASolvationEnergies'),
    (10, 'g_hb', 'GetHBSolvationEnergies'),
)


def _json_safe(payload: dict[str, Any]) -> dict[str, Any]:
    return json.loads(json.dumps(payload, allow_nan=False))


def _missing_reason(term: str, method: str, solvated: bool) -> str:
    if term in ('e_aes', 'e_axc', 'e_disp_3b'):
        return 'not_applicable_to_gfn0' if method == 'GFN0-xTB' else 'not_applicable_to_gfn1'
    if term == 'e_xb':
        return 'not_applicable_to_gfn2'
    if term in ('g_born', 'g_sasa', 'g_hb', 'g_shift'):
        return 'gas_phase_no_solvation' if not solvated else 'unavailable_in_result'
    return 'unavailable_in_result'


def _extract_components(result: Any) -> tuple[Any, dict[str, np.ndarray | None], dict[str, np.ndarray | None], dict[str, float | None], dict[str, str]]:
    res = _as_result(result)
    if not res.energyPartitionRetained:
        raise DescriptorUnavailableError(
            'Energy partition data was not retained; run XTBCalculator with keepEnergyPartition=True'
        )
    flags = int(res.energyPartitionFlags)
    natoms = int(res.numAtoms)
    solvated = res.solvent is not None
    missing: dict[str, str] = {}

    pairs: dict[str, np.ndarray | None] = {}
    for bit, name, getter in _PAIR_SPECS:
        if flags & (1 << bit):
            mat = np.asarray(getattr(res, getter)(), dtype=float)
            if mat.shape != (natoms, natoms):
                raise ValueError(f'{name} energy matrix has shape {mat.shape}, expected ({natoms}, {natoms})')
            pairs[name] = mat
        else:
            pairs[name] = None
            missing[name] = _missing_reason(name, res.method, solvated)

    atoms: dict[str, np.ndarray | None] = {}
    for bit, name, getter in _ATOM_SPECS:
        if flags & (1 << bit):
            vec = np.asarray(getattr(res, getter)(), dtype=float)
            if vec.shape != (natoms,):
                raise ValueError(f'{name} atomic energy vector has shape {vec.shape}, expected ({natoms},)')
            atoms[name] = vec
        else:
            atoms[name] = None
            missing[name] = _missing_reason(name, res.method, solvated)

    e_fermi = float(res.fermiEntropyEnergyHartree) if (flags & (1 << 11)) and res.fermiEntropyEnergyHartree is not None else None
    if e_fermi is None:
        missing['e_fermi_entropy'] = 'unavailable_in_result'
    g_shift = float(res.energyPartitionGShiftHartree) if (flags & (1 << 12)) and res.energyPartitionGShiftHartree is not None else None
    if g_shift is None:
        missing['g_shift'] = _missing_reason('g_shift', res.method, solvated)

    globals_dict = {
        'e_fermi_entropy_ha': e_fermi,
        'g_shift_ha': g_shift,
    }
    return res, pairs, atoms, globals_dict, missing


def _validate_mol(mol: Any, natoms: int) -> None:
    if mol is None:
        return
    if not (hasattr(mol, 'GetNumAtoms') and hasattr(mol, 'GetBonds')):
        raise TypeError('mol must be an RDKit Mol or None')
    if int(mol.GetNumAtoms()) != natoms:
        raise ValueError(f'mol atom count ({mol.GetNumAtoms()}) does not match result ({natoms})')


def _sum_optional(values: Sequence[float | None]) -> float:
    return float(sum(v for v in values if v is not None))


def CalcAtomicEnergyPartition(result: Any, *, mol: Any = None) -> dict[str, Any]:
    """Compute exact atomic and (optional) RDKit-bond Tight-Binding IQA energy partitioning.

    Requires ``result`` computed with ``keepEnergyPartition=True``.
    Method-inapplicable terms (e.g. ``e_aes``/``e_axc``/``e_disp_3b`` for
    GFN0/1, ``e_xb`` for GFN2, or solvation terms in gas phase) remain ``None``
    with explicit reasons in ``missing`` and are never encoded as zero.
    """
    res, pairs, atom_vecs, globals_dict, missing = _extract_components(result)
    natoms = int(res.numAtoms)
    _validate_mol(mol, natoms)

    total_pair = np.zeros((natoms, natoms), dtype=float)
    for mat in pairs.values():
        if mat is not None:
            total_pair += mat

    total_atom_1b = np.zeros(natoms, dtype=float)
    for vec in atom_vecs.values():
        if vec is not None:
            total_atom_1b += vec

    atom_rows: list[dict[str, Any]] = []
    for idx in range(natoms):
        e_h0_intra = float(pairs['e_h0'][idx, idx]) if pairs['e_h0'] is not None else None
        e_es_intra = float(pairs['e_es'][idx, idx]) if pairs['e_es'] is not None else None
        e_axc_val = float(atom_vecs['e_axc'][idx]) if atom_vecs['e_axc'] is not None else None
        g_born_intra = float(pairs['g_born'][idx, idx]) if pairs['g_born'] is not None else None
        g_sasa_val = float(atom_vecs['g_sasa'][idx]) if atom_vecs['g_sasa'] is not None else None
        g_hb_val = float(atom_vecs['g_hb'][idx]) if atom_vecs['g_hb'] is not None else None
        e_disp_3b_val = float(atom_vecs['e_disp_3b'][idx]) if atom_vecs['e_disp_3b'] is not None else None

        e_h0_share = float(np.sum(pairs['e_h0'][idx, :])) if pairs['e_h0'] is not None else None
        e_rep_share = float(np.sum(pairs['e_rep'][idx, :])) if pairs['e_rep'] is not None else None
        e_es_share = float(np.sum(pairs['e_es'][idx, :])) if pairs['e_es'] is not None else None
        e_aes_share = float(np.sum(pairs['e_aes'][idx, :])) if pairs['e_aes'] is not None else None
        e_disp_2b_share = float(np.sum(pairs['e_disp_2b'][idx, :])) if pairs['e_disp_2b'] is not None else None
        e_xb_share = float(np.sum(pairs['e_xb'][idx, :])) if pairs['e_xb'] is not None else None
        g_born_share = float(np.sum(pairs['g_born'][idx, :])) if pairs['g_born'] is not None else None

        e_intra_total = float(total_pair[idx, idx] + total_atom_1b[idx])
        e_total_share = float(np.sum(total_pair[idx, :]) + total_atom_1b[idx])

        atom_rows.append({
            'atom_index': idx,
            'e_h0_intra_ha': e_h0_intra,
            'e_es_intra_ha': e_es_intra,
            'e_axc_ha': e_axc_val,
            'g_born_intra_ha': g_born_intra,
            'g_sasa_ha': g_sasa_val,
            'g_hb_ha': g_hb_val,
            'e_intra_total_ha': e_intra_total,
            'e_h0_share_ha': e_h0_share,
            'e_rep_share_ha': e_rep_share,
            'e_es_share_ha': e_es_share,
            'e_aes_share_ha': e_aes_share,
            'e_disp_2b_share_ha': e_disp_2b_share,
            'e_disp_3b_ha': e_disp_3b_val,
            'e_xb_share_ha': e_xb_share,
            'g_born_share_ha': g_born_share,
            'e_total_share_ha': e_total_share,
            'e_total_share_kcal_mol': float(e_total_share * HARTREE_TO_KCAL_MOL),
            'missing': dict(missing),
        })

    bond_rows: list[dict[str, Any]] | None = None
    if mol is not None:
        bond_rows = []
        for bond in mol.GetBonds():
            a = int(bond.GetBeginAtomIdx())
            b = int(bond.GetEndAtomIdx())
            row: dict[str, Any] = {
                'bond_index': int(bond.GetIdx()),
                'begin_atom_index': a,
                'end_atom_index': b,
            }
            inter_tot = 0.0
            for _, name, _ in _PAIR_SPECS:
                mat = pairs[name]
                if mat is None:
                    row[f'{name}_inter_ha'] = None
                else:
                    val = float(mat[a, b] + mat[b, a])
                    row[f'{name}_inter_ha'] = val
                    inter_tot += val
            row['e_inter_total_ha'] = float(inter_tot)
            row['e_inter_total_kcal_mol'] = float(inter_tot * HARTREE_TO_KCAL_MOL)
            row['missing'] = {k: v for k, v in missing.items() if k in pairs}
            bond_rows.append(row)

    component_sums: dict[str, float | None] = {}
    for _, name, _ in _PAIR_SPECS:
        mat = pairs[name]
        component_sums[f'{name}_ha'] = float(np.sum(mat)) if mat is not None else None
    for _, name, _ in _ATOM_SPECS:
        vec = atom_vecs[name]
        component_sums[f'{name}_ha'] = float(np.sum(vec)) if vec is not None else None
    component_sums['e_fermi_entropy_ha'] = globals_dict['e_fermi_entropy_ha']
    component_sums['g_shift_ha'] = globals_dict['g_shift_ha']

    sum_global = _sum_optional([globals_dict['e_fermi_entropy_ha'], globals_dict['g_shift_ha']])
    reconstructed = float(np.sum(total_pair) + np.sum(total_atom_1b) + sum_global)
    engine_total = float(res.totalEnergyHartree) if res.totalEnergyHartree is not None else None
    err = abs(reconstructed - engine_total) if engine_total is not None else None

    payload = {
        'n_atoms': natoms,
        'atoms': atom_rows,
        'bonds': bond_rows,
        'global_terms': globals_dict,
        'totals': component_sums,
        'conservation': {
            'sum_atomic_shares_ha': float(sum(r['e_total_share_ha'] for r in atom_rows)),
            'sum_global_ha': sum_global,
            'reconstructed_total_ha': reconstructed,
            'engine_total_ha': engine_total,
            'conservation_error_ha': err,
        },
        'method': res.method,
        'backend': res.backend,
        'solvent': res.solvent,
        'solvation_model': res.solvationModel,
        'protocol': ENERGY_PARTITION_PROTOCOL,
        'partitioning_scheme': (
            'Exact tight-binding IQA partitioning: Hilbert-space Mulliken block trace '
            'Tr_{AB}(P H0) for zero-order electronic energy (no SCC electrostatic double '
            'counting), exact pairwise repulsion/electrostatic/multipole/2B-dispersion/XB/'
            'Born matrices, 1-body anisotropic XC and SASA/HB solvation, permutation-symmetric '
            '1/3-per-atom 3-body ATM dispersion, and unpartitioned global Fermi entropy and '
            'solvation standard-state shift.'
        ),
        'units': {
            'e_h0_intra_ha': 'Hartree',
            'e_es_intra_ha': 'Hartree',
            'e_axc_ha': 'Hartree',
            'g_born_intra_ha': 'Hartree',
            'g_sasa_ha': 'Hartree',
            'g_hb_ha': 'Hartree',
            'e_intra_total_ha': 'Hartree',
            'e_h0_share_ha': 'Hartree',
            'e_rep_share_ha': 'Hartree',
            'e_es_share_ha': 'Hartree',
            'e_aes_share_ha': 'Hartree',
            'e_disp_2b_share_ha': 'Hartree',
            'e_disp_3b_ha': 'Hartree',
            'e_xb_share_ha': 'Hartree',
            'g_born_share_ha': 'Hartree',
            'e_total_share_ha': 'Hartree',
            'e_total_share_kcal_mol': 'kcal/mol',
            'e_inter_total_ha': 'Hartree',
            'e_inter_total_kcal_mol': 'kcal/mol',
            'e_fermi_entropy_ha': 'Hartree',
            'g_shift_ha': 'Hartree',
            'conservation_error_ha': 'Hartree',
        },
        'invariance': (
            'strictly invariant under 3D rigid translations/rotations in gas phase (and under '
            '3D translations in implicit solvent; ALPB/GBSA Lebedev surface grids introduce '
            'small ~1e-5 Ha rotational discretization variation), MO phase/degenerate subspace '
            'rotations, and equivariant under atom permutation'
        ),
        'missing': missing,
    }
    return _json_safe(payload)


def _normalize_fragments(
    fragments: Mapping[str, Sequence[int]] | Sequence[Sequence[int]],
    natoms: int,
) -> list[tuple[str, list[int]]]:
    if hasattr(fragments, 'atoms') and isinstance(getattr(fragments, 'atoms'), Mapping):
        fragments = fragments.atoms
    items: list[tuple[str, Sequence[int]]]
    if isinstance(fragments, Mapping):
        if not fragments:
            raise ValueError('fragments must contain at least one fragment')
        items = [(str(k), v) for k, v in fragments.items()]
    elif isinstance(fragments, Sequence) and not isinstance(fragments, (str, bytes, bytearray)):
        if not fragments:
            raise ValueError('fragments must contain at least one fragment')
        items = [(f'fragment_{i}', v) for i, v in enumerate(fragments)]
    else:
        raise TypeError('fragments must be a mapping {name: atom_indices} or sequence of atom-index sequences')

    normalized: list[tuple[str, list[int]]] = []
    seen_all: set[int] = set()
    for name, raw in items:
        if isinstance(raw, (str, bytes, bytearray)) or not isinstance(raw, Sequence):
            raise TypeError(f'fragment {name!r} indices must be a sequence of integers')
        if not raw:
            raise ValueError(f'fragment {name!r} must be nonempty')
        seen_local: set[int] = set()
        clean: list[int] = []
        for idx in raw:
            if isinstance(idx, (bool, np.bool_)) or not isinstance(idx, Integral):
                raise TypeError(f'fragment {name!r} atom indices must be integers')
            val = int(idx)
            if val < 0 or val >= natoms:
                raise ValueError(f'fragment {name!r} atom index {val} out of range [0, {natoms})')
            if val in seen_local:
                raise ValueError(f'fragment {name!r} contains duplicate atom index {val}')
            if val in seen_all:
                raise ValueError(f'fragments must be disjoint; atom index {val} appears more than once')
            seen_local.add(val)
            seen_all.add(val)
            clean.append(val)
        normalized.append((name, clean))
    return normalized


def CalcFragmentEnergyPartition(
    result: Any,
    fragments: Mapping[str, Sequence[int]] | Sequence[Sequence[int]],
    *,
    mol: Any = None,
) -> dict[str, Any]:
    """Partition single-point xTB energy into intra-fragment and inter-fragment shared terms.

    Works identically for both noncovalent complexes and **covalently bonded
    intramolecular functional groups** without cutting any bonds or creating
    radical artifacts.

    Parameters
    ----------
    result
        Precomputed ``XTBResults`` or ``rdXTBTools.XTBResults`` obtained with
        ``keepEnergyPartition=True``.
    fragments
        Disjoint atom-index sets as either ``{name: [idx, ...]}`` or
        ``[[idx, ...], ...]``.
    mol
        Optional RDKit ``Mol`` (same atom order) to count covalent bonds
        crossing each fragment pair.
    """
    res, pairs, atom_vecs, globals_dict, missing = _extract_components(result)
    natoms = int(res.numAtoms)
    _validate_mol(mol, natoms)
    norm_frags = _normalize_fragments(fragments, natoms)

    total_pair = np.zeros((natoms, natoms), dtype=float)
    for mat in pairs.values():
        if mat is not None:
            total_pair += mat
    total_atom_1b = np.zeros(natoms, dtype=float)
    for vec in atom_vecs.values():
        if vec is not None:
            total_atom_1b += vec

    covered = {idx for _, idxs in norm_frags for idx in idxs}
    spectators = sorted(set(range(natoms)) - covered)
    is_full = len(spectators) == 0

    frag_rows: list[dict[str, Any]] = []
    for name, idxs in norm_frags:
        arr = np.array(idxs, dtype=int)
        rest_mask = np.ones(natoms, dtype=bool)
        rest_mask[arr] = False
        rest_arr = np.where(rest_mask)[0]

        row: dict[str, Any] = {
            'fragment_id': name,
            'atom_indices': idxs,
            'n_atoms': len(idxs),
        }
        for _, comp, _ in _PAIR_SPECS:
            mat = pairs[comp]
            row[f'{comp}_intra_ha'] = float(np.sum(mat[np.ix_(arr, arr)])) if mat is not None else None
        for _, comp, _ in _ATOM_SPECS:
            vec = atom_vecs[comp]
            key = f'{comp}_intra_ha' if comp == 'e_axc' else f'{comp}_ha'
            row[key] = float(np.sum(vec[arr])) if vec is not None else None

        e_intra = float(np.sum(total_pair[np.ix_(arr, arr)]) + np.sum(total_atom_1b[arr]))
        e_inter_rest = (
            float(2.0 * np.sum(total_pair[np.ix_(arr, rest_arr)]))
            if len(rest_arr) > 0
            else 0.0
        )
        e_share = float(e_intra + 0.5 * e_inter_rest)
        row['e_intra_total_ha'] = e_intra
        row['e_intra_total_kcal_mol'] = float(e_intra * HARTREE_TO_KCAL_MOL)
        row['e_inter_with_rest_ha'] = e_inter_rest
        row['e_inter_with_rest_kcal_mol'] = float(e_inter_rest * HARTREE_TO_KCAL_MOL)
        row['e_total_share_ha'] = e_share
        row['e_total_share_kcal_mol'] = float(e_share * HARTREE_TO_KCAL_MOL)
        row['missing'] = dict(missing)
        frag_rows.append(row)

    bond_pairs: set[tuple[int, int]] = set()
    if mol is not None:
        for bond in mol.GetBonds():
            a, b = int(bond.GetBeginAtomIdx()), int(bond.GetEndAtomIdx())
            bond_pairs.add((a, b))
            bond_pairs.add((b, a))

    pair_rows: list[dict[str, Any]] = []
    for i in range(len(norm_frags)):
        name_i, idxs_i = norm_frags[i]
        arr_i = np.array(idxs_i, dtype=int)
        set_i = set(idxs_i)
        for j in range(i + 1, len(norm_frags)):
            name_j, idxs_j = norm_frags[j]
            arr_j = np.array(idxs_j, dtype=int)
            set_j = set(idxs_j)
            n_crossing: int | None = None
            if mol is not None:
                n_crossing = sum(1 for a in set_i for b in set_j if (a, b) in bond_pairs)
            prow: dict[str, Any] = {
                'fragment_i': name_i,
                'fragment_j': name_j,
                'n_covalent_bonds_crossing': n_crossing,
            }
            inter_tot = 0.0
            for _, comp, _ in _PAIR_SPECS:
                mat = pairs[comp]
                if mat is None:
                    prow[f'{comp}_inter_ha'] = None
                else:
                    val = float(np.sum(mat[np.ix_(arr_i, arr_j)]) + np.sum(mat[np.ix_(arr_j, arr_i)]))
                    prow[f'{comp}_inter_ha'] = val
                    inter_tot += val
            prow['e_inter_total_ha'] = float(inter_tot)
            prow['e_inter_total_kcal_mol'] = float(inter_tot * HARTREE_TO_KCAL_MOL)
            prow['missing'] = {k: v for k, v in missing.items() if k in pairs}
            pair_rows.append(prow)

    sum_intra = float(sum(r['e_intra_total_ha'] for r in frag_rows))
    sum_inter = float(sum(r['e_inter_total_ha'] for r in pair_rows))
    sum_global = _sum_optional([globals_dict['e_fermi_entropy_ha'], globals_dict['g_shift_ha']])
    engine_total = float(res.totalEnergyHartree) if res.totalEnergyHartree is not None else None

    top_missing = dict(missing)
    if is_full:
        reconstructed: float | None = float(sum_intra + sum_inter + sum_global)
        err: float | None = abs(reconstructed - engine_total) if engine_total is not None else None
    else:
        reconstructed = None
        err = None
        top_missing['conservation'] = 'non_full_partition_spectator_atoms_present'

    payload = {
        'n_atoms': natoms,
        'n_fragments': len(frag_rows),
        'is_full_partition': is_full,
        'spectator_atom_indices': spectators,
        'fragments': frag_rows,
        'fragment_pairs': pair_rows,
        'global_terms': globals_dict,
        'conservation': {
            'is_full_partition': is_full,
            'sum_intra_ha': sum_intra,
            'sum_inter_ha': sum_inter,
            'sum_global_ha': sum_global,
            'reconstructed_total_ha': reconstructed,
            'engine_total_ha': engine_total,
            'conservation_error_ha': err,
        },
        'method': res.method,
        'backend': res.backend,
        'solvent': res.solvent,
        'solvation_model': res.solvationModel,
        'protocol': ENERGY_PARTITION_PROTOCOL,
        'partitioning_scheme': (
            'Single-point Tight-Binding IQA block partitioning (no covalent bond cleavage): '
            'intra-fragment energy sums diagonal blocks plus atomic 1-body/effective terms; '
            'inter-fragment shared interaction sums off-diagonal blocks 2 * sum_{A in I, B in J} M_{AB}. '
            'Note: GFN2 3-body ATM dispersion (e_disp_3b_ha) and ALPB/GBSA Born radii are '
            'environment-dependent many-body quantities aggregated per fragment atom.'
        ),
        'units': {
            'e_intra_total_ha': 'Hartree',
            'e_intra_total_kcal_mol': 'kcal/mol',
            'e_inter_total_ha': 'Hartree',
            'e_inter_total_kcal_mol': 'kcal/mol',
            'e_inter_with_rest_ha': 'Hartree',
            'e_inter_with_rest_kcal_mol': 'kcal/mol',
            'e_total_share_ha': 'Hartree',
            'e_total_share_kcal_mol': 'kcal/mol',
            'e_fermi_entropy_ha': 'Hartree',
            'g_shift_ha': 'Hartree',
            'conservation_error_ha': 'Hartree',
        },
        'invariance': (
            'strictly invariant under 3D rigid translations/rotations in gas phase (and under '
            '3D translations in implicit solvent; ALPB/GBSA Lebedev surface grids introduce '
            'small ~1e-5 Ha rotational discretization variation), MO phase/degenerate subspace '
            'rotations, and fragment/atom index permutations'
        ),
        'missing': top_missing,
    }
    return _json_safe(payload)
