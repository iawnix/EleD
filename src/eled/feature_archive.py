"""Unified feature presets and frozen, checksummed feature archives for downstream consumption.

Strictly respects EleD's project boundary: contains no datasets, splits, or ML
training code. Converts RDKit 3D molecules into fixed-schema molecular, atomic,
bond, complex, and 3D equivariant feature archives (``records.jsonl``,
``molecular_features.csv``, ``features.npz``, and SHA256-verified
``manifest.json``) while preserving original RDKit atom/bond ordering, explicit
missing-value masks (never zero-imputing undefined values), failure records,
coverage, and complete engine provenance.
"""
from __future__ import annotations

from collections.abc import Mapping, Sequence
import csv
from dataclasses import asdict, dataclass, replace
from datetime import datetime, timezone
import fnmatch
from functools import lru_cache
import hashlib
import importlib.metadata
import io
import json
from pathlib import Path
import time
from typing import Any

import numpy as np

from ._fileio import _atomic_write
from .almo_eda import CalcALMOEDA
from .batch import RunXTBBatch
from .calculator import XTBCalculator
from .descriptor_catalog import FilterDescriptors
from .fod import RunFOD
from .options import XTBOptions
from .reactivity import RunReactivity
from .realspace import CalcNCIDescriptors
from .reports import CalcDescriptorReport

FEATURE_ARCHIVE_PROTOCOL = 'eled-feature-archive-v1'
FEATURE_ARCHIVE_SCHEMA_VERSION = 2

__all__ = [
    'FEATURE_ARCHIVE_PROTOCOL',
    'FeaturePreset',
    'ListFeaturePresets',
    'GetFeaturePreset',
    'ExtractFeatureRecord',
    'BuildFeatureArchive',
    'LoadFeatureArchive',
]


@dataclass(frozen=True)
class FeaturePreset:
    """Declarative specification of a reusable EleD feature extraction preset."""

    name: str
    description: str
    keep_overlap: bool = True
    keep_energy_partition: bool = False
    include_extended: bool = True
    include_reactivity: bool = False
    include_fod: bool = False
    include_almo_eda: bool = False
    include_nci: bool = False
    requires_fragments: bool = False
    fod_temperature_k: float = 5000.0
    nci_grid_spacing_a: float = 0.15

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


_PRESETS: dict[str, FeaturePreset] = {
    'fast_singlepoint': FeaturePreset(
        name='fast_singlepoint',
        description=(
            'Single xTB SCF with retained overlap: molecular, atomic, bond, orbital-weighted '
            'Fukui, PDOS, LMO, linear-response, CAMM multipoles, EPN, and D4 polarizability.'
        ),
        keep_overlap=True,
        keep_energy_partition=False,
        include_extended=True,
    ),
    'electronic_full': FeaturePreset(
        name='electronic_full',
        description=(
            'Single xTB SCF with retained overlap and Tight-Binding IQA energy partitioning: '
            'everything in fast_singlepoint plus exact atomic/bond/fragment IQA energy shares.'
        ),
        keep_overlap=True,
        keep_energy_partition=True,
        include_extended=True,
    ),
    'reactivity_full': FeaturePreset(
        name='reactivity_full',
        description=(
            'electronic_full plus fixed-geometry Delta-SCF conceptual DFT reactivity '
            '(IP/EA/hardness/softness/Fukui/Gazquez) and Grimme FOD static correlation.'
        ),
        keep_overlap=True,
        keep_energy_partition=True,
        include_extended=True,
        include_reactivity=True,
        include_fod=True,
    ),
    'noncovalent_complex': FeaturePreset(
        name='noncovalent_complex',
        description=(
            'Noncovalent multi-fragment complex suite: electronic_full + variational ALMO-EDA2 '
            '(FRZ/ES/Pauli/Disp/XB/Solv/POL/CT + COVP) + principal-axes aligned NCI + IQA fragment shares.'
        ),
        keep_overlap=True,
        keep_energy_partition=True,
        include_extended=True,
        include_almo_eda=True,
        include_nci=True,
        requires_fragments=True,
    ),
}


def ListFeaturePresets() -> tuple[str, ...]:
    """Return the names of all built-in feature extraction presets."""
    return tuple(_PRESETS.keys())


def GetFeaturePreset(preset: str | FeaturePreset) -> FeaturePreset:
    """Resolve a preset name or validate a :class:`FeaturePreset` instance."""
    if isinstance(preset, FeaturePreset):
        return preset
    if not isinstance(preset, str) or preset not in _PRESETS:
        raise ValueError(f'unknown feature preset {preset!r}; expected one of {ListFeaturePresets()}')
    return _PRESETS[preset]


def _eled_version() -> str:
    try:
        return importlib.metadata.version('eled')
    except importlib.metadata.PackageNotFoundError:
        return 'source-checkout'


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def _finite_float_or_none(value: Any) -> float | None:
    if value is None:
        return None
    f = float(value)
    return f if np.isfinite(f) else None


def _normalize_fragments_for_almo(fragments: Any) -> list[list[int]]:
    if isinstance(fragments, Mapping):
        return [list(map(int, v)) for v in fragments.values()]
    return [list(map(int, v)) for v in fragments]


def _normalize_fragments_for_iqa(fragments: Any) -> dict[str, list[int]]:
    if isinstance(fragments, Mapping):
        return {str(k): list(map(int, v)) for k, v in fragments.items()}
    return {f'frag_{i}': list(map(int, v)) for i, v in enumerate(fragments)}


def _structure_fields(mol: Any, confId: int) -> dict[str, Any]:
    """Return atom/bond identity in RDKit order; coordinates are None without a finite conformer."""
    if mol is None or not hasattr(mol, 'GetNumAtoms'):
        return {
            'num_atoms': None,
            'num_bonds': None,
            'atomic_numbers': [],
            'bond_pairs': [],
            'coordinates_angstrom': None,
        }
    natoms = int(mol.GetNumAtoms())
    conf_ids = [conf.GetId() for conf in mol.GetConformers()]
    coords: list[list[float]] | None = None
    if conf_ids and (confId == -1 or confId in conf_ids):
        positions = np.asarray(mol.GetConformer(confId).GetPositions(), dtype=np.float64)
        if positions.shape == (natoms, 3) and bool(np.all(np.isfinite(positions))):
            coords = [[float(x), float(y), float(z)] for x, y, z in positions]
    return {
        'num_atoms': natoms,
        'num_bonds': int(mol.GetNumBonds()),
        'atomic_numbers': [int(a.GetAtomicNum()) for a in mol.GetAtoms()],
        'bond_pairs': [[int(b.GetBeginAtomIdx()), int(b.GetEndAtomIdx())] for b in mol.GetBonds()],
        'coordinates_angstrom': coords,
    }


def _column_value(column: Any, index: int, count: int, name: str) -> Any:
    if column is None:
        return None
    if len(column) != count:
        raise ValueError(f'feature column {name!r} has {len(column)} rows, expected {count}')
    return column[index]


def _atomic_write_text(path: Path, text: str) -> None:
    _atomic_write(path, lambda handle: handle.write(text))


def _atomic_write_npz(path: Path, payload: Mapping[str, Any]) -> None:
    _atomic_write(path, lambda handle: np.savez_compressed(handle, **payload), binary=True, suffix='.npz')


@lru_cache(maxsize=1)
def _excluded_molecular_patterns() -> tuple[str, ...]:
    """Derive non-invariant/audit molecular key patterns from DescriptorCatalog."""
    audit_mol = FilterDescriptors(section='molecular', role='audit').get('molecular', {})
    equiv_mol = FilterDescriptors(section='molecular', representation='equivariant_tensor').get('molecular', {})
    return tuple(
        sorted(
            set(audit_mol)
            | set(equiv_mol)
            | {
                'xtb_method',       # provenance metadata string (stored in provenance.method)
                'xtb_dip_ebohr',    # unit-duplicate of scalar_invariant xtb_dip_debye
                'homo_n_orb',       # degeneracy count (audit)
                'lumo_n_orb',       # degeneracy count (audit)
                '*_cx_a',           # Cartesian frontier orbital centroid (equivariant)
                '*_cy_a',
                '*_cz_a',
            }
        )
    )


def _is_scalar_invariant_molecular_key(key: str) -> bool:
    return not any(fnmatch.fnmatchcase(key, pat) for pat in _excluded_molecular_patterns())


def _extract_scalar_features_from_report(
    report: dict[str, Any],
    natoms: int,
    nbonds: int,
) -> tuple[
    dict[str, float | None],
    dict[str, str],
    dict[str, list[float | None]],
    dict[str, dict[str, str]],
    dict[str, list[float | None]],
    dict[str, dict[str, str]],
    dict[str, Any],
]:
    """Flatten report sections into fixed-role scalar-invariant mol/atom/bond dicts + 3D equivariant dict."""
    # Molecular scalars: filter via catalog audit/equivariant definitions.
    mol_vals: dict[str, float | None] = {}
    mol_missing: dict[str, str] = {}
    rep_missing = report.get('missing', {})
    for key, val in report['values'].items():
        if not _is_scalar_invariant_molecular_key(key):
            continue
        fval = _finite_float_or_none(val)
        mol_vals[key] = fval
        if fval is None:
            mol_missing[key] = str(rep_missing.get(key, 'unavailable'))

    # Extended molecular invariants from multipoles & energy decomposition.
    ed = report.get('energy_decomposition') or {}
    for key in ('e_aes_ha', 'e_axc_ha', 'e_xb_ha', 'g_solv_ha', 'g_born_ha', 'g_sasa_ha', 'g_hb_ha', 'g_shift_ha'):
        fval = _finite_float_or_none(ed.get(key))
        mol_vals[key] = fval
        if fval is None:
            mol_missing[key] = str((ed.get('missing') or {}).get(key, rep_missing.get('energy_decomposition', 'unavailable')))

    mp = report.get('multipoles') or {}
    for key in ('mol_quadrupole_frobenius_ebohr2', 'mol_quadrupole_anisotropy_ebohr2'):
        fval = _finite_float_or_none(mp.get(key))
        mol_vals[key] = fval
        if fval is None:
            mol_missing[key] = str((mp.get('missing') or {}).get(key, rep_missing.get('multipoles', 'unavailable')))

    # Atomic scalar-invariant columns (length natoms in RDKit atom order).
    atom_cols: dict[str, list[float | None]] = {}
    atom_missing: dict[str, dict[str, str]] = {}

    def _add_atom_col(col_name: str, rows: list[dict[str, Any]] | None, field: str, fallback_reason: str):
        if not rows or len(rows) != natoms:
            atom_cols[col_name] = [None] * natoms
            atom_missing[col_name] = {'all': fallback_reason}
            return
        vals: list[float | None] = []
        miss: dict[str, str] = {}
        for idx, row in enumerate(rows):
            v = _finite_float_or_none(row.get(field))
            vals.append(v)
            if v is None:
                miss[str(idx)] = str((row.get('missing') or {}).get(field, fallback_reason))
        atom_cols[col_name] = vals
        if miss:
            atom_missing[col_name] = miss

    base_atoms = report.get('atoms')
    for f in ('q_e', 'cm5_q_e', 'wbo_sum'):
        _add_atom_col(f, base_atoms, f, rep_missing.get('atoms', 'unavailable'))

    shells = (report.get('shell_populations') or {}).get('atoms')
    for f in ('mul_s_e', 'mul_p_e', 'mul_d_e', 'mul_qrec_e', 'mul_ps',
              'low_s_e', 'low_p_e', 'low_d_e', 'low_qrec_e', 'low_ps'):
        _add_atom_col(f, shells, f, rep_missing.get('shell_populations', 'basis_not_retained'))

    owf = (report.get('orbital_weighted_fukui') or {}).get('atoms')
    for f in ('f_w_plus', 'f_w_minus', 'f_w_radical', 'dual_w'):
        _add_atom_col(f, owf, f, rep_missing.get('orbital_weighted_fukui', 'unavailable'))

    aoe = (report.get('atomic_orbital_energies') or {}).get('atoms')
    for f in ('occ_n_e', 'vir_n', 'occ_e_mean_ev', 'vir_e_mean_ev',
              'occ_e_frontier_ev', 'vir_e_frontier_ev', 'pdos_homo_win_e', 'pdos_lumo_win'):
        _add_atom_col(f, aoe, f, rep_missing.get('atomic_orbital_energies', 'unavailable'))

    chi = (report.get('linear_response') or {}).get('atoms')
    for f in ('chi_diag_e_per_ev', 'neg_chi_diag_e_per_ev', 'nonlocal_coupling_e_per_ev'):
        _add_atom_col(f, chi, f, rep_missing.get('linear_response', 'unavailable'))

    lmo = (report.get('localized_orbitals') or {}).get('atoms')
    for f in ('n_lone_pairs', 'n_localized_bonds', 'n_delocalized_orbitals',
              'max_lone_pair_energy_ev', 'mean_lone_pair_energy_ev',
              'mean_bond_energy_ev', 'mean_lmo_centers', 'lmo_electron_sum_e'):
        _add_atom_col(f, lmo, f, rep_missing.get('localized_orbitals', 'unavailable'))

    mp_atoms = mp.get('atoms')
    for f in ('dip_norm_debye', 'quad_frobenius_ebohr2', 'quad_anisotropy_ebohr2'):
        _add_atom_col(f, mp_atoms, f, rep_missing.get('multipoles', 'unavailable'))

    epn_atoms = (report.get('nuclear_esp') or {}).get('atoms')
    _add_atom_col('epn_au', epn_atoms, 'epn_au', rep_missing.get('nuclear_esp', 'unavailable'))

    pol_atoms = (report.get('polarizability') or {}).get('atoms')
    for f in ('alpha_bohr3', 'c6_aa_ha_bohr6'):
        _add_atom_col(f, pol_atoms, f, rep_missing.get('polarizability', 'unavailable'))

    pi_atoms = (report.get('pi') or {}).get('atoms')
    for f in ('pi_n_e', 'pi_q_e'):
        _add_atom_col(f, pi_atoms, f, rep_missing.get('pi', 'unavailable'))

    ep_atomic = ((report.get('energy_partition') or {}).get('atomic') or {}).get('atoms')
    if report['analysis_settings'].get('includeEnergyPartition'):
        for f in ('e_h0_intra_ha', 'e_es_intra_ha', 'e_axc_ha', 'e_intra_total_ha',
                  'e_total_share_ha', 'e_disp_2b_share_ha', 'e_disp_3b_ha',
                  'g_born_share_ha', 'g_sasa_ha', 'g_hb_ha'):
            _add_atom_col(f, ep_atomic, f, rep_missing.get('energy_partition', 'energy_partition_not_retained'))

    # Bond scalar-invariant columns (length nbonds in RDKit bond order).
    bond_cols: dict[str, list[float | None]] = {}
    bond_missing: dict[str, dict[str, str]] = {}

    def _add_bond_col(col_name: str, rows: list[dict[str, Any]] | None, field: str, fallback_reason: str):
        if nbonds == 0:
            bond_cols[col_name] = []
            return
        if not rows or len(rows) != nbonds:
            bond_cols[col_name] = [None] * nbonds
            bond_missing[col_name] = {'all': fallback_reason}
            return
        vals: list[float | None] = []
        miss: dict[str, str] = {}
        for idx, row in enumerate(rows):
            v = _finite_float_or_none(row.get(field))
            vals.append(v)
            if v is None:
                miss[str(idx)] = str((row.get('missing') or {}).get(field, fallback_reason))
        bond_cols[col_name] = vals
        if miss:
            bond_missing[col_name] = miss

    base_bonds = report.get('bonds')
    _add_bond_col('wbo', base_bonds, 'wbo', rep_missing.get('bonds', 'unavailable'))

    bo_bonds = (report.get('bond_overlap') or {}).get('bonds')
    for f in ('coop_e', 'ecohp_ev', 'delta_q_e', 'signed_delta_q_e', 'q_prod_e2',
              'delta_cm5_q_e', 'signed_delta_cm5_q_e', 'cm5_q_prod_e2'):
        _add_bond_col(f, bo_bonds, f, rep_missing.get('bond_overlap', 'unavailable'))

    fb_rows = (report.get('frontier_bonds') or {}).get('bonds') or []
    homo_fb = [r for r in fb_rows if r.get('frontier_group') == 'homo']
    lumo_fb = [r for r in fb_rows if r.get('frontier_group') == 'lumo']
    _add_bond_col('homo_mul_ovlp_e', homo_fb if len(homo_fb) == nbonds else None, 'mul_ovlp_e', rep_missing.get('frontier_bonds', 'unavailable'))
    _add_bond_col('lumo_mul_ovlp_e', lumo_fb if len(lumo_fb) == nbonds else None, 'mul_ovlp_e', rep_missing.get('frontier_bonds', 'unavailable'))

    pi_bonds = (report.get('pi') or {}).get('bonds')
    _add_bond_col('pi_bo', pi_bonds, 'pi_bo', rep_missing.get('pi', 'unavailable'))

    ep_bonds = ((report.get('energy_partition') or {}).get('atomic') or {}).get('bonds')
    if report['analysis_settings'].get('includeEnergyPartition'):
        for f in ('e_h0_inter_ha', 'e_rep_inter_ha', 'e_es_inter_ha', 'e_aes_inter_ha',
                  'e_disp_2b_inter_ha', 'e_xb_inter_ha', 'g_born_inter_ha', 'e_inter_total_ha'):
            _add_bond_col(f, ep_bonds, f, rep_missing.get('energy_partition', 'energy_partition_not_retained'))

    # 3D E(3)-equivariant vector/tensor channels.
    vals_raw = report['values']
    mol_dip = [
        _finite_float_or_none(vals_raw.get(f'xtb_dip_{ax}_ebohr'))
        for ax in ('x', 'y', 'z')
    ]
    mol_quad = mp.get('mol_quadrupole_ebohr2')
    if isinstance(mol_quad, list) and len(mol_quad) == 6:
        mol_quad_out = [_finite_float_or_none(v) for v in mol_quad]
    else:
        mol_quad_out = [None] * 6
    if mp_atoms and len(mp_atoms) == natoms:
        atom_dip_out = [
            [_finite_float_or_none(v) for v in row['dip_ebohr']]
            if isinstance(row.get('dip_ebohr'), list) and len(row['dip_ebohr']) == 3
            else [None, None, None]
            for row in mp_atoms
        ]
        atom_quad_out = [
            [_finite_float_or_none(v) for v in row['quad_ebohr2']]
            if isinstance(row.get('quad_ebohr2'), list) and len(row['quad_ebohr2']) == 6
            else [None] * 6
            for row in mp_atoms
        ]
    else:
        atom_dip_out = [[None, None, None] for _ in range(natoms)]
        atom_quad_out = [[None] * 6 for _ in range(natoms)]

    equivariant = {
        'mol_dipole_ebohr': mol_dip,
        'mol_quadrupole_ebohr2': mol_quad_out,
        'atom_dipoles_ebohr': atom_dip_out,
        'atom_quadrupoles_ebohr2': atom_quad_out,
    }
    return mol_vals, mol_missing, atom_cols, atom_missing, bond_cols, bond_missing, equivariant


def _extract_feature_record_from_result(
    mol: Any,
    sp_res: Any,
    *,
    cfg: FeaturePreset,
    recordId: str | None,
    base_opts: XTBOptions,
    sp_opts: XTBOptions,
    fragments: Any,
    includeEquivariant: bool,
    includeRawReport: bool,
    started: float,
) -> dict[str, Any]:
    structure = _structure_fields(mol, sp_opts.confId)
    natoms = structure['num_atoms']
    nbonds = structure['num_bonds']
    atomic_numbers = structure['atomic_numbers']
    bond_pairs = structure['bond_pairs']
    coords = structure['coordinates_angstrom']

    iqa_frags = _normalize_fragments_for_iqa(fragments) if fragments is not None else None
    report = CalcDescriptorReport(
        mol,
        sp_res,
        recordId=recordId,
        fragments=iqa_frags,
        includeOrbitals=bool(cfg.keep_overlap),
        includeExtended=bool(cfg.include_extended),
        includeEnergyPartition=bool(cfg.keep_energy_partition),
    )

    mol_vals, mol_missing, atom_cols, atom_missing, bond_cols, bond_missing, equivariant = (
        _extract_scalar_features_from_report(report, natoms, nbonds)
    )

    # Optional reactivity (Delta-SCF conceptual DFT).
    if cfg.include_reactivity:
        react = RunReactivity(mol, options=sp_opts, populationScheme='lowdin')
        rv = react['values']
        for k in ('ip_v_ev', 'ea_v_ev', 'mu_ev', 'chi_ev', 'eta_ev', 's_1ev',
                  'omega_ev', 'omega_minus_ev', 'omega_plus_ev'):
            v = _finite_float_or_none(rv.get(k))
            mol_vals[k] = v
            if v is None:
                mol_missing[k] = str((react.get('missing') or {}).get(k, 'reactivity_unavailable'))
        ratoms = react.get('atoms') or []
        react_missing = react.get('missing') or {}
        _react_parent_missing = {
            's_loc_1ev': 's_1ev',
            'n_loc_1ev': 's_1ev',
            's2_loc_1ev2': 's_1ev',
            'omega_loc_ev': 'omega_ev',
            'omega_minus_loc_ev': 'omega_minus_ev',
            'omega_plus_loc_ev': 'omega_plus_ev',
            'delta_omega_loc_ev': 'omega_plus_ev',
        }
        for k in ('f_plus', 'f_minus', 'f_radical', 'dual', 's_loc_1ev', 'omega_loc_ev',
                  'n_loc_1ev', 'omega_minus_loc_ev', 'omega_plus_loc_ev', 'delta_omega_loc_ev', 's2_loc_1ev2'):
            vals = [_finite_float_or_none(row.get(k)) for row in ratoms] if len(ratoms) == natoms else [None] * natoms
            atom_cols[k] = vals
            parent_key = _react_parent_missing.get(k, k)
            fallback_reason = str(react_missing.get(k, react_missing.get(parent_key, 'reactivity_unavailable')))
            miss = {
                str(i): str((ratoms[i].get('missing') or {}).get(k, fallback_reason))
                if i < len(ratoms) else fallback_reason
                for i, v in enumerate(vals) if v is None
            }
            if miss:
                atom_missing[k] = miss

    # Optional Grimme FOD static correlation.
    if cfg.include_fod:
        fod = RunFOD(mol, electronicTemperature=cfg.fod_temperature_k, options=sp_opts)
        for k in ('n_fod_e', 'fod_fermi_alpha_ev', 'fod_fermi_beta_ev'):
            v = _finite_float_or_none(fod.get(k))
            mol_vals[k] = v
            if v is None:
                mol_missing[k] = str((fod.get('missing') or {}).get(k, 'fod_unavailable'))
        fatoms = fod.get('atoms') or []
        for k in ('fod_pop_e', 'fod_s_e', 'fod_p_e', 'fod_d_e'):
            vals = [_finite_float_or_none(row.get(k)) for row in fatoms] if len(fatoms) == natoms else [None] * natoms
            atom_cols[k] = vals
            miss = {
                str(i): str((fatoms[i].get('missing') or {}).get(k, 'fod_unavailable'))
                if i < len(fatoms) else 'fod_unavailable'
                for i, v in enumerate(vals) if v is None
            }
            if miss:
                atom_missing[k] = miss

    # Optional noncovalent complex suite (ALMO-EDA2 + COVP + principal-axes NCI + IQA fragments).
    complex_eda: dict[str, Any] | None = None
    if cfg.include_almo_eda or cfg.include_nci:
        frag_lists = _normalize_fragments_for_almo(fragments) if fragments is not None else []
        complex_eda = {}
        if cfg.include_almo_eda:
            if not frag_lists:
                raise ValueError(f'preset {cfg.name!r} requires explicit fragments for ALMO-EDA')
            almo_opts = replace(base_opts, electronicTemperature=0.0)
            almo = CalcALMOEDA(mol, frag_lists, options=almo_opts)
            complex_eda['almo'] = almo
            for k, v in almo['energies_ha'].items():
                if k.startswith('delta_'):
                    fv = _finite_float_or_none(v)
                    mol_vals[f'almo_{k}'] = fv
                    if fv is None:
                        mol_missing[f'almo_{k}'] = str(almo['missing'].get(k.removesuffix('_ha'), 'unavailable'))
            dom = almo['directional_ct']['covp_summary'].get('dominant_channel')
            ct2_tot = _finite_float_or_none(almo['directional_ct']['delta_e_ct2_total_ha'])
            dom_de = _finite_float_or_none(dom['delta_e_ha']) if dom else None
            dom_dq = _finite_float_or_none(dom['delta_q_e']) if dom else None
            mol_vals['almo_ct2_total_ha'] = ct2_tot
            mol_vals['almo_covp_dom_de_ha'] = dom_de
            mol_vals['almo_covp_dom_dq_e'] = dom_dq
            if ct2_tot is None:
                mol_missing['almo_ct2_total_ha'] = 'unavailable'
            if dom_de is None:
                mol_missing['almo_covp_dom_de_ha'] = 'no_covp_channel'
            if dom_dq is None:
                mol_missing['almo_covp_dom_dq_e'] = 'no_covp_channel'
        if cfg.include_nci:
            nci_kwargs: dict[str, Any] = dict(
                gridSpacingAngstrom=cfg.nci_grid_spacing_a,
                alignPrincipalAxes=True,
                options=base_opts,
            )
            if len(frag_lists) == 2:
                nci_kwargs['fragmentA'] = frag_lists[0]
                nci_kwargs['fragmentB'] = frag_lists[1]
            nci = CalcNCIDescriptors(mol, **nci_kwargs)
            complex_eda['nci'] = nci
            for reg in ('total_nci', 'attractive', 'vdw', 'repulsive'):
                sec = nci[reg]
                mol_vals[f'nci_{reg}_volume_a3'] = _finite_float_or_none(sec['volume_a3'])
                mol_vals[f'nci_{reg}_rho_integral_e'] = _finite_float_or_none(sec['rho_integral_e'])
                sl2_min = _finite_float_or_none(sec['sign_lambda2_rho_min_au'])
                mol_vals[f'nci_{reg}_sl2_min_au'] = sl2_min
                if sl2_min is None:
                    mol_missing[f'nci_{reg}_sl2_min_au'] = str((sec.get('missing') or {}).get('sign_lambda2_rho_min_au', 'no_nci_points'))
        if report.get('energy_partition') and report['energy_partition'].get('fragments'):
            complex_eda['iqa_fragments'] = report['energy_partition']['fragments']

    ep_audit = None
    if report.get('energy_partition') and report['energy_partition'].get('atomic'):
        ep_audit = float(report['energy_partition']['atomic']['conservation']['conservation_error_ha'])

    record: dict[str, Any] = {
        'protocol_id': FEATURE_ARCHIVE_PROTOCOL,
        'schema_version': FEATURE_ARCHIVE_SCHEMA_VERSION,
        'preset': cfg.name,
        'record_id': recordId,
        'status': 'ok' if report['quality']['status'] == 'ok' else 'partial',
        'error': None,
        'num_atoms': natoms,
        'num_bonds': nbonds,
        'atomic_numbers': atomic_numbers,
        'bond_pairs': bond_pairs,
        'coordinates_angstrom': coords,
        'molecular': mol_vals,
        'molecular_missing': mol_missing,
        'atoms': atom_cols,
        'atoms_missing': atom_missing,
        'bonds': bond_cols,
        'bonds_missing': bond_missing,
        'equivariant': equivariant if includeEquivariant else None,
        'complex_eda': complex_eda,
        'audit': {
            'quality_status': report['quality']['status'],
            'charge_sum_error_e': report['quality'].get('charge_sum_error_e'),
            'electron_sum_error_e': report['quality'].get('electron_sum_error_e'),
            'energy_partition_conservation_error_ha': ep_audit,
        },
        'provenance': {
            'eled_version': _eled_version(),
            'method': sp_res.method,
            'solvent': sp_res.solvent,
            'solvation_model': sp_res.solvationModel,
            'engine': report['provenance'].get('engine'),
            'elapsed_seconds': float(time.perf_counter() - started),
        },
    }
    if includeRawReport:
        record['raw_report'] = report
    return json.loads(json.dumps(record, allow_nan=False))


def ExtractFeatureRecord(
    mol: Any,
    *,
    preset: str | FeaturePreset = 'electronic_full',
    recordId: str | None = None,
    options: XTBOptions | None = None,
    fragments: Any = None,
    includeEquivariant: bool = True,
    includeRawReport: bool = False,
) -> dict[str, Any]:
    """Extract a unified, fixed-schema feature record for one RDKit 3D molecule."""
    from rdkit import Chem

    cfg = GetFeaturePreset(preset)
    if not isinstance(mol, Chem.Mol):
        raise TypeError('mol must be an RDKit Mol')
    if not isinstance(includeEquivariant, bool):
        raise ValueError('includeEquivariant must be bool')
    if not isinstance(includeRawReport, bool):
        raise ValueError('includeRawReport must be bool')
    if cfg.requires_fragments and fragments is None:
        raise ValueError(f'preset {cfg.name!r} requires explicit fragments')

    base_opts = options or XTBOptions()
    sp_opts = replace(
        base_opts,
        keepOverlap=bool(cfg.keep_overlap),
        keepEnergyPartition=bool(cfg.keep_energy_partition),
    )
    started = time.perf_counter()
    sp_res = XTBCalculator(**sp_opts.ToDict()).Calculate(mol)
    return _extract_feature_record_from_result(
        mol,
        sp_res,
        cfg=cfg,
        recordId=recordId,
        base_opts=base_opts,
        sp_opts=sp_opts,
        fragments=fragments,
        includeEquivariant=includeEquivariant,
        includeRawReport=includeRawReport,
        started=started,
    )


def BuildFeatureArchive(
    molecules: Sequence[Any],
    outputDir: str | Path,
    *,
    preset: str | FeaturePreset = 'electronic_full',
    recordIds: Sequence[str] | None = None,
    options: XTBOptions | None = None,
    fragmentsList: Sequence[Any] | None = None,
    includeEquivariant: bool = True,
    metadata: Mapping[str, Any] | None = None,
    overwrite: bool = False,
    cache: Any = None,
    maxWorkers: int = 1,
    timeout: float | None = None,
    isolate: bool = False,
) -> dict[str, Any]:
    """Extract features for a batch of RDKit molecules and write a checksummed frozen archive.

    Primary single-point calculations run through :func:`RunXTBBatch`, inheriting
    EleD's cache, worker-pool, timeout, and subprocess-isolation support.
    Writes ``records.jsonl``, ``molecular_features.csv``, ``features.npz`` (using
    ``np.nan`` + explicit boolean ``*_valid_mask`` — never zero-imputing missing
    values), and ``manifest.json`` atomically with protocol and file SHA256 hashes.
    """
    cfg = GetFeaturePreset(preset)
    if not isinstance(includeEquivariant, bool):
        raise ValueError('includeEquivariant must be bool')
    mols = list(molecules)
    if not mols:
        raise ValueError('molecules must be non-empty')
    ids = list(recordIds) if recordIds is not None else [str(i) for i in range(len(mols))]
    if len(ids) != len(mols) or any(not isinstance(v, str) or not v for v in ids):
        raise ValueError('recordIds must match molecules and contain non-empty strings')
    if len(set(ids)) != len(ids):
        raise ValueError('recordIds must be unique')
    if fragmentsList is not None:
        frags_seq = list(fragmentsList)
        if len(frags_seq) != len(mols):
            raise ValueError('fragmentsList length must match molecules')
    else:
        if cfg.requires_fragments:
            raise ValueError(f'preset {cfg.name!r} requires fragmentsList')
        frags_seq = [None] * len(mols)

    out_dir = Path(outputDir)
    if out_dir.exists() and not overwrite:
        raise FileExistsError(
            f'archive directory {out_dir} already exists; choose a unique run/archive path or pass overwrite=True'
        )
    out_dir.mkdir(parents=True, exist_ok=True)

    base_opts = options or XTBOptions()
    effective_opts = replace(
        base_opts,
        keepOverlap=bool(cfg.keep_overlap),
        keepEnergyPartition=bool(cfg.keep_energy_partition),
    )
    sp_results = RunXTBBatch(
        mols,
        options=effective_opts,
        cache=cache,
        returnExceptions=True,
        maxWorkers=maxWorkers,
        timeout=timeout,
        isolate=isolate,
    )

    records: list[dict[str, Any]] = []
    failures: list[dict[str, Any]] = []

    for mol, sp_res, rid, frags in zip(mols, sp_results, ids, frags_seq):
        started = time.perf_counter()
        try:
            if isinstance(sp_res, Exception):
                raise sp_res
            if cfg.requires_fragments and frags is None:
                raise ValueError(f'preset {cfg.name!r} requires explicit fragments')
            rec = _extract_feature_record_from_result(
                mol,
                sp_res,
                cfg=cfg,
                recordId=rid,
                base_opts=base_opts,
                sp_opts=effective_opts,
                fragments=frags,
                includeEquivariant=includeEquivariant,
                includeRawReport=False,
                started=started,
            )
            records.append(rec)
        except Exception as exc:
            err = {'type': type(exc).__name__, 'message': str(exc)}
            failures.append({'record_id': rid, **err})
            records.append({
                'protocol_id': FEATURE_ARCHIVE_PROTOCOL,
                'schema_version': FEATURE_ARCHIVE_SCHEMA_VERSION,
                'preset': cfg.name,
                'record_id': rid,
                'status': 'error',
                'error': err,
                # Failed records keep the input identity and RDKit atom/bond mapping.
                **_structure_fields(mol, effective_opts.confId),
                'molecular': {},
                'molecular_missing': {},
                'atoms': {},
                'atoms_missing': {},
                'bonds': {},
                'bonds_missing': {},
                'equivariant': None,
                'complex_eda': None,
                'audit': {'quality_status': 'error'},
                'provenance': {'eled_version': _eled_version()},
            })

    # Establish deterministic column schemas across all succeeded records.
    mol_col_names = sorted({k for r in records if r['status'] != 'error' for k in r['molecular']})
    atom_col_names = sorted({k for r in records if r['status'] != 'error' for k in r['atoms']})
    bond_col_names = sorted({k for r in records if r['status'] != 'error' for k in r['bonds']})

    n_mols = len(records)
    mol_X = np.full((n_mols, len(mol_col_names)), np.nan, dtype=np.float64)
    mol_valid = np.zeros((n_mols, len(mol_col_names)), dtype=bool)
    ok_mask = np.zeros(n_mols, dtype=bool)

    atom_slices = np.zeros((n_mols, 2), dtype=np.int64)
    bond_slices = np.zeros((n_mols, 2), dtype=np.int64)
    atom_z_list: list[int] = []
    atom_coords_list: list[list[float]] = []
    atom_rows: list[list[float]] = []
    atom_valid_rows: list[list[bool]] = []
    bond_idx_list: list[list[int]] = []
    bond_rows: list[list[float]] = []
    bond_valid_rows: list[list[bool]] = []

    mol_dip_arr = np.full((n_mols, 3), np.nan, dtype=np.float64)
    mol_quad_arr = np.full((n_mols, 6), np.nan, dtype=np.float64)
    atom_dip_list: list[list[float]] = []
    atom_quad_list: list[list[float]] = []

    for m_i, r in enumerate(records):
        a_start = len(atom_z_list)
        b_start = len(bond_idx_list)
        if r['status'] != 'error':
            ok_mask[m_i] = True
            for c_i, name in enumerate(mol_col_names):
                val = r['molecular'].get(name)
                if val is not None:
                    mol_X[m_i, c_i] = float(val)
                    mol_valid[m_i, c_i] = True

            na = int(r['num_atoms'])
            atom_z_list.extend(int(z) for z in r['atomic_numbers'])
            atom_coords_list.extend(r['coordinates_angstrom'])
            for a_i in range(na):
                row_vals = []
                row_valids = []
                for name in atom_col_names:
                    v = _column_value(r['atoms'].get(name), a_i, na, name)
                    if v is not None:
                        row_vals.append(float(v))
                        row_valids.append(True)
                    else:
                        row_vals.append(np.nan)
                        row_valids.append(False)
                atom_rows.append(row_vals)
                atom_valid_rows.append(row_valids)

            nb = int(r['num_bonds'])
            bond_idx_list.extend(r['bond_pairs'])
            for b_i in range(nb):
                row_vals = []
                row_valids = []
                for name in bond_col_names:
                    v = _column_value(r['bonds'].get(name), b_i, nb, name)
                    if v is not None:
                        row_vals.append(float(v))
                        row_valids.append(True)
                    else:
                        row_vals.append(np.nan)
                        row_valids.append(False)
                bond_rows.append(row_vals)
                bond_valid_rows.append(row_valids)

            if includeEquivariant and r.get('equivariant') is not None:
                eq = r['equivariant']
                mol_dip_arr[m_i] = [np.nan if v is None else float(v) for v in eq['mol_dipole_ebohr']]
                mol_quad_arr[m_i] = [np.nan if v is None else float(v) for v in eq['mol_quadrupole_ebohr2']]
                for row in eq['atom_dipoles_ebohr']:
                    atom_dip_list.append([np.nan if v is None else float(v) for v in row])
                for row in eq['atom_quadrupoles_ebohr2']:
                    atom_quad_list.append([np.nan if v is None else float(v) for v in row])
        atom_slices[m_i] = [a_start, len(atom_z_list)]
        bond_slices[m_i] = [b_start, len(bond_idx_list)]

    # 1. Atomically write records.jsonl
    jsonl_path = out_dir / 'records.jsonl'
    _atomic_write_text(
        jsonl_path,
        ''.join(json.dumps(r, allow_nan=False) + '\n' for r in records),
    )

    # 2. Atomically write molecular_features.csv (empty cell for None, never 0!)
    csv_path = out_dir / 'molecular_features.csv'
    csv_buf = io.StringIO(newline='')
    writer = csv.writer(csv_buf)
    writer.writerow(['record_id', 'status', 'num_atoms', 'num_bonds', *mol_col_names])
    for r in records:
        writer.writerow([
            r['record_id'],
            r['status'],
            '' if r['num_atoms'] is None else r['num_atoms'],
            '' if r['num_bonds'] is None else r['num_bonds'],
            *('' if r['molecular'].get(c) is None else repr(r['molecular'][c]) for c in mol_col_names),
        ])
    _atomic_write_text(csv_path, csv_buf.getvalue())

    # 3. Atomically write features.npz
    npz_path = out_dir / 'features.npz'
    n_atoms_tot = len(atom_z_list)
    n_bonds_tot = len(bond_idx_list)
    npz_payload: dict[str, Any] = {
        'record_ids': np.asarray(ids, dtype=str),
        'ok_mask': ok_mask,
        'mol_feature_names': np.asarray(mol_col_names, dtype=str),
        'mol_X': mol_X,
        'mol_valid_mask': mol_valid,
        'atom_feature_names': np.asarray(atom_col_names, dtype=str),
        'atom_slices': atom_slices,
        'atom_Z': np.asarray(atom_z_list, dtype=np.int32),
        'atom_coords_a': (
            np.asarray(atom_coords_list, dtype=np.float64)
            if n_atoms_tot
            else np.zeros((0, 3), dtype=np.float64)
        ),
        'atom_X': (
            np.asarray(atom_rows, dtype=np.float64)
            if n_atoms_tot
            else np.zeros((0, len(atom_col_names)), dtype=np.float64)
        ),
        'atom_valid_mask': (
            np.asarray(atom_valid_rows, dtype=bool)
            if n_atoms_tot
            else np.zeros((0, len(atom_col_names)), dtype=bool)
        ),
        'bond_feature_names': np.asarray(bond_col_names, dtype=str),
        'bond_slices': bond_slices,
        'bond_index': (
            np.asarray(bond_idx_list, dtype=np.int32)
            if n_bonds_tot
            else np.zeros((0, 2), dtype=np.int32)
        ),
        'bond_X': (
            np.asarray(bond_rows, dtype=np.float64)
            if n_bonds_tot
            else np.zeros((0, len(bond_col_names)), dtype=np.float64)
        ),
        'bond_valid_mask': (
            np.asarray(bond_valid_rows, dtype=bool)
            if n_bonds_tot
            else np.zeros((0, len(bond_col_names)), dtype=bool)
        ),
    }
    if includeEquivariant:
        npz_payload['mol_dipole_ebohr'] = mol_dip_arr
        npz_payload['mol_quadrupole_ebohr2'] = mol_quad_arr
        npz_payload['atom_dipoles_ebohr'] = (
            np.asarray(atom_dip_list, dtype=np.float64)
            if atom_dip_list
            else np.zeros((0, 3), dtype=np.float64)
        )
        npz_payload['atom_quadrupoles_ebohr2'] = (
            np.asarray(atom_quad_list, dtype=np.float64)
            if atom_quad_list
            else np.zeros((0, 6), dtype=np.float64)
        )
    _atomic_write_npz(npz_path, npz_payload)

    # 4. Atomically write manifest.json with deterministic protocol SHA256 and file SHA256s.
    protocol_descriptor = {
        'protocol_id': FEATURE_ARCHIVE_PROTOCOL,
        'schema_version': FEATURE_ARCHIVE_SCHEMA_VERSION,
        'preset': cfg.to_dict(),
        'options': effective_opts.ToDict(),
        'include_equivariant': bool(includeEquivariant),
        'columns': {
            'molecular': mol_col_names,
            'atoms': atom_col_names,
            'bonds': bond_col_names,
        },
    }
    protocol_sha256 = _sha256_bytes(
        json.dumps(protocol_descriptor, sort_keys=True, separators=(',', ':')).encode('utf-8')
    )
    first_ok = next((r for r in records if r['status'] != 'error'), None)
    n_succeeded = int(np.count_nonzero(ok_mask))
    manifest: dict[str, Any] = {
        'archive_schema_version': FEATURE_ARCHIVE_SCHEMA_VERSION,
        'protocol_id': FEATURE_ARCHIVE_PROTOCOL,
        'protocol_sha256': protocol_sha256,
        'eled_version': _eled_version(),
        'created_at_utc': datetime.now(timezone.utc).isoformat(),
        'preset': cfg.to_dict(),
        'options': effective_opts.ToDict(),
        'include_equivariant': bool(includeEquivariant),
        'num_molecules': n_mols,
        'num_succeeded': n_succeeded,
        'num_failed': len(failures),
        'coverage_fraction': float(n_succeeded / n_mols),
        'failures': failures,
        'columns': {
            'molecular': mol_col_names,
            'atoms': atom_col_names,
            'bonds': bond_col_names,
        },
        'engine': first_ok['provenance'].get('engine') if first_ok else None,
        'files_sha256': {
            'records.jsonl': _sha256_file(jsonl_path),
            'molecular_features.csv': _sha256_file(csv_path),
            'features.npz': _sha256_file(npz_path),
        },
        'user_metadata': dict(metadata) if metadata is not None else {},
    }
    manifest_path = out_dir / 'manifest.json'
    _atomic_write_text(manifest_path, json.dumps(manifest, indent=2, allow_nan=False) + '\n')
    return manifest


def LoadFeatureArchive(
    archiveDir: str | Path,
    *,
    verifyChecksums: bool = True,
    loadRecords: bool = True,
) -> dict[str, Any]:
    """Load a frozen EleD feature archive and verify its SHA256 integrity."""
    root = Path(archiveDir)
    manifest_path = root / 'manifest.json'
    if not manifest_path.is_file():
        raise FileNotFoundError(f'missing archive manifest: {manifest_path}')
    manifest = json.loads(manifest_path.read_text(encoding='utf-8'))
    if manifest.get('archive_schema_version') != FEATURE_ARCHIVE_SCHEMA_VERSION:
        raise ValueError(f"unsupported archive_schema_version {manifest.get('archive_schema_version')!r}")

    if verifyChecksums:
        expected = manifest.get('files_sha256') or {}
        for filename, expected_sha in expected.items():
            target = root / filename
            if not target.is_file():
                raise ValueError(f'missing archived file: {target}')
            actual_sha = _sha256_file(target)
            if actual_sha != expected_sha:
                raise ValueError(
                    f'SHA256 mismatch for {filename}: expected {expected_sha}, got {actual_sha}'
                )

    with np.load(root / 'features.npz', allow_pickle=False) as npz:
        arrays = {k: npz[k] for k in npz.files}

    records: list[dict[str, Any]] | None = None
    if loadRecords:
        records = [
            json.loads(line)
            for line in (root / 'records.jsonl').read_text(encoding='utf-8').splitlines()
            if line.strip()
        ]
    return {
        'manifest': manifest,
        'arrays': arrays,
        'records': records,
    }
