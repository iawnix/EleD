"""Unit and real-engine integration tests for EleD feature presets and frozen archives."""
from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Geometry import Point3D

import eled
from eled.runtime import _find_xtb_library, _native_almo_eda_build, _native_energy_partition_build


def _has_xtb() -> bool:
    try:
        _find_xtb_library()
        return True
    except Exception:
        return False


def _has_extended_xtb() -> bool:
    try:
        lib = _find_xtb_library()
    except Exception:
        return False
    return bool(_native_energy_partition_build(lib) and _native_almo_eda_build(lib))


def _embed_3d(smiles: str, seed: int = 42) -> Chem.Mol:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    assert AllChem.EmbedMolecule(mol, params) == 0
    return mol


def _water_dimer() -> Chem.Mol:
    atoms = [
        (8, 0.0000, 0.0000, 0.0000),
        (1, 0.9600, 0.0000, 0.0000),
        (1, -0.2400, 0.9270, 0.0000),
        (8, 2.9000, 0.0000, 0.0000),
        (1, 3.4000, 0.4500, 0.6800),
        (1, 3.4000, 0.4500, -0.6800),
    ]
    bonds = [(0, 1), (0, 2), (3, 4), (3, 5)]
    rw = Chem.RWMol()
    for z, _, _, _ in atoms:
        atom = Chem.Atom(int(z))
        atom.SetNoImplicit(True)
        atom.SetNumExplicitHs(0)
        rw.AddAtom(atom)
    for a, b in bonds:
        rw.AddBond(a, b, Chem.BondType.SINGLE)
    mol = rw.GetMol()
    mol.UpdatePropertyCache(strict=False)
    conf = Chem.Conformer(len(atoms))
    conf.Set3D(True)
    conf.SetId(0)
    for i, (_, x, y, z) in enumerate(atoms):
        conf.SetAtomPosition(i, Point3D(float(x), float(y), float(z)))
    mol.AddConformer(conf, assignId=False)
    return mol


def test_list_and_get_presets():
    names = eled.ListFeaturePresets()
    assert names == ('fast_singlepoint', 'electronic_full', 'reactivity_full', 'noncovalent_complex')
    for name in names:
        preset = eled.GetFeaturePreset(name)
        assert isinstance(preset, eled.FeaturePreset)
        assert preset.name == name
        assert eled.GetFeaturePreset(preset) is preset
        d = preset.to_dict()
        assert d['name'] == name
        assert d['keep_overlap'] is True

    assert eled.GetFeaturePreset('fast_singlepoint').keep_energy_partition is False
    assert eled.GetFeaturePreset('electronic_full').keep_energy_partition is True
    assert eled.GetFeaturePreset('reactivity_full').include_reactivity is True
    assert eled.GetFeaturePreset('reactivity_full').include_fod is True
    assert eled.GetFeaturePreset('noncovalent_complex').requires_fragments is True
    assert eled.GetFeaturePreset('noncovalent_complex').include_almo_eda is True
    assert eled.GetFeaturePreset('noncovalent_complex').include_nci is True

    with pytest.raises(ValueError, match='unknown feature preset'):
        eled.GetFeaturePreset('does_not_exist')


def test_extract_validation_errors():
    with pytest.raises(TypeError, match='RDKit Mol'):
        eled.ExtractFeatureRecord('CCO')

    mol = Chem.MolFromSmiles('O')
    with pytest.raises(ValueError, match='requires explicit fragments'):
        eled.ExtractFeatureRecord(mol, preset='noncovalent_complex')

    with pytest.raises(ValueError, match='includeEquivariant'):
        eled.ExtractFeatureRecord(mol, includeEquivariant='yes')  # type: ignore[arg-type]

    with pytest.raises(ValueError, match='includeRawReport'):
        eled.ExtractFeatureRecord(mol, includeRawReport=1)  # type: ignore[arg-type]


def test_build_and_load_validation_errors(tmp_path: Path):
    mol = Chem.MolFromSmiles('O')
    with pytest.raises(ValueError, match='non-empty'):
        eled.BuildFeatureArchive([], tmp_path / 'empty')

    with pytest.raises(ValueError, match='recordIds'):
        eled.BuildFeatureArchive([mol, mol], tmp_path / 'bad_ids', recordIds=['only_one'])

    with pytest.raises(ValueError, match='unique'):
        eled.BuildFeatureArchive([mol, mol], tmp_path / 'dup_ids', recordIds=['a', 'a'])

    with pytest.raises(ValueError, match='fragmentsList'):
        eled.BuildFeatureArchive([mol, mol], tmp_path / 'bad_frags', fragmentsList=[[[0]]])

    with pytest.raises(ValueError, match='requires fragmentsList'):
        eled.BuildFeatureArchive([mol], tmp_path / 'missing_frags', preset='noncovalent_complex')

    existing = tmp_path / 'already_there'
    existing.mkdir()
    with pytest.raises(FileExistsError, match='already exists'):
        eled.BuildFeatureArchive([mol], existing)

    with pytest.raises(FileNotFoundError, match='missing archive manifest'):
        eled.LoadFeatureArchive(tmp_path / 'no_such_dir')

    bad_schema_dir = tmp_path / 'bad_schema'
    bad_schema_dir.mkdir()
    (bad_schema_dir / 'manifest.json').write_text(
        json.dumps({'archive_schema_version': 999}), encoding='utf-8'
    )
    with pytest.raises(ValueError, match='unsupported archive_schema_version'):
        eled.LoadFeatureArchive(bad_schema_dir)


def test_build_archive_failed_records_none_and_nonfinite_coords(tmp_path: Path, monkeypatch):
    bad_nan = _embed_3d('O', seed=3)
    bad_nan.GetConformer().SetAtomPosition(0, Point3D(float('nan'), 0.0, 0.0))
    bad_2d = Chem.AddHs(Chem.MolFromSmiles('CC'))

    monkeypatch.setattr(
        'eled.feature_archive.RunXTBBatch',
        lambda mols, **kwargs: [
            TypeError('expected RDKit Mol'),
            ValueError('non-finite coordinates'),
            ValueError('missing conformer'),
        ],
    )

    out_dir = tmp_path / 'failed_edge_cases'
    manifest = eled.BuildFeatureArchive(
        [None, bad_nan, bad_2d],
        out_dir,
        preset='fast_singlepoint',
        recordIds=['none_mol', 'nan_mol', 'no_conf'],
    )
    assert manifest['num_molecules'] == 3
    assert manifest['num_succeeded'] == 0
    assert manifest['num_failed'] == 3

    loaded = eled.LoadFeatureArchive(out_dir, verifyChecksums=True, loadRecords=True)
    rec_none, rec_nan, rec_no_conf = loaded['records']
    assert rec_none['status'] == 'error'
    assert rec_none['num_atoms'] is None
    assert rec_none['num_bonds'] is None
    assert rec_none['atomic_numbers'] == []
    assert rec_none['bond_pairs'] == []
    assert rec_none['coordinates_angstrom'] is None

    for rec, mol in ((rec_nan, bad_nan), (rec_no_conf, bad_2d)):
        assert rec['status'] == 'error'
        assert rec['num_atoms'] == mol.GetNumAtoms()
        assert rec['num_bonds'] == mol.GetNumBonds()
        assert rec['atomic_numbers'] == [a.GetAtomicNum() for a in mol.GetAtoms()]
        assert rec['bond_pairs'] == [[b.GetBeginAtomIdx(), b.GetEndAtomIdx()] for b in mol.GetBonds()]
        assert rec['coordinates_angstrom'] is None

    with (out_dir / 'molecular_features.csv').open('r', encoding='utf-8') as fh:
        rows = list(csv.reader(fh))
    assert rows[1][:4] == ['none_mol', 'error', '', '']
    assert rows[2][:4] == ['nan_mol', 'error', str(bad_nan.GetNumAtoms()), str(bad_nan.GetNumBonds())]


def test_build_archive_raises_on_column_length_mismatch(tmp_path: Path, monkeypatch):
    mol = _embed_3d('O', seed=5)
    monkeypatch.setattr('eled.feature_archive.RunXTBBatch', lambda mols, **kwargs: [object()])

    def fake_extract_bad_atom(*args, **kwargs):
        return {
            'protocol_id': eled.FEATURE_ARCHIVE_PROTOCOL,
            'schema_version': 2,
            'preset': 'fast_singlepoint',
            'record_id': 'h2o',
            'status': 'ok',
            'num_atoms': mol.GetNumAtoms(),
            'num_bonds': mol.GetNumBonds(),
            'atomic_numbers': [a.GetAtomicNum() for a in mol.GetAtoms()],
            'bond_pairs': [[b.GetBeginAtomIdx(), b.GetEndAtomIdx()] for b in mol.GetBonds()],
            'coordinates_angstrom': [[0.0, 0.0, 0.0]] * mol.GetNumAtoms(),
            'molecular': {'xtb_energy_ha': -5.0},
            'molecular_missing': {},
            'atoms': {'q_e': [0.0]},  # wrong length: 1 != 3
            'atoms_missing': {},
            'bonds': {},
            'bonds_missing': {},
            'equivariant': None,
            'complex_eda': None,
            'audit': {'quality_status': 'ok'},
            'provenance': {'eled_version': '0.18.0'},
        }

    monkeypatch.setattr('eled.feature_archive._extract_feature_record_from_result', fake_extract_bad_atom)
    with pytest.raises(ValueError, match="feature column 'q_e' has 1 rows, expected 3"):
        eled.BuildFeatureArchive([mol], tmp_path / 'bad_atom_col', preset='fast_singlepoint', includeEquivariant=False)

    def fake_extract_bad_bond(*args, **kwargs):
        rec = fake_extract_bad_atom(*args, **kwargs)
        rec['atoms'] = {'q_e': [0.0, 0.0, 0.0]}
        rec['bonds'] = {'wbo': [1.0]}  # wrong length: 1 != 2
        return rec

    monkeypatch.setattr('eled.feature_archive._extract_feature_record_from_result', fake_extract_bad_bond)
    with pytest.raises(ValueError, match="feature column 'wbo' has 1 rows, expected 2"):
        eled.BuildFeatureArchive([mol], tmp_path / 'bad_bond_col', preset='fast_singlepoint', includeEquivariant=False)


def test_extract_frontier_bonds_custom_nci_and_reactivity_missing(monkeypatch):
    from eled.feature_archive import _extract_feature_record_from_result, _extract_scalar_features_from_report

    mol = _embed_3d('O', seed=7)
    nbonds = mol.GetNumBonds()
    fake_report = {
        'values': {'xtb_energy_ha': -5.0},
        'missing': {},
        'analysis_settings': {'includeEnergyPartition': False},
        'atoms': [{'atom_index': i, 'q_e': 0.0} for i in range(mol.GetNumAtoms())],
        'bonds': [{'bond_index': b, 'wbo': 0.9} for b in range(nbonds)],
        'frontier_bonds': {
            'bonds': [
                {'frontier_group': 'homo', 'bond_index': b, 'mul_ovlp_e': 0.1 * (b + 1)}
                for b in range(nbonds)
            ] + [
                {'frontier_group': 'lumo', 'bond_index': b, 'mul_ovlp_e': -0.2 * (b + 1)}
                for b in range(nbonds)
            ]
        },
        'quality': {'status': 'ok'},
        'provenance': {},
    }
    _, _, _, _, bond_cols, bond_missing, _ = _extract_scalar_features_from_report(
        fake_report, mol.GetNumAtoms(), nbonds
    )
    assert bond_cols['homo_mul_ovlp_e'] == pytest.approx([0.1, 0.2])
    assert bond_cols['lumo_mul_ovlp_e'] == pytest.approx([-0.2, -0.4])
    assert 'homo_mul_ovlp_e' not in bond_missing
    assert 'lumo_mul_ovlp_e' not in bond_missing

    # Custom whole-molecule NCI preset without fragments + reactivity missing-reason propagation.
    nci_seen = {}

    def fake_nci(target, **kwargs):
        nci_seen.update(kwargs)
        sec = {'volume_a3': 1.0, 'rho_integral_e': 0.01, 'sign_lambda2_rho_min_au': -0.02, 'missing': {}}
        return {'total_nci': sec, 'attractive': sec, 'vdw': sec, 'repulsive': sec}

    def fake_react(*args, **kwargs):
        return {
            'values': {'ip_v_ev': 10.0, 'ea_v_ev': 10.0, 'eta_ev': 0.0, 's_1ev': None},
            'missing': {'s_1ev': 'nonpositive_or_tiny_hardness'},
            'atoms': [
                {'atom_index': i, 'f_plus': 0.3, 'f_minus': 0.3, 'f_radical': 0.3, 'dual': 0.0, 's_loc_1ev': None}
                for i in range(mol.GetNumAtoms())
            ],
        }

    monkeypatch.setattr('eled.feature_archive.CalcDescriptorReport', lambda *a, **k: fake_report)
    monkeypatch.setattr('eled.feature_archive.CalcNCIDescriptors', fake_nci)
    monkeypatch.setattr('eled.feature_archive.RunReactivity', fake_react)

    custom = eled.FeaturePreset(
        name='custom_nci_react',
        description='whole-molecule NCI + reactivity',
        include_reactivity=True,
        include_nci=True,
        requires_fragments=False,
    )
    sp_res = eled.XTBResults(method='GFN2-xTB', totalEnergyHartree=-5.0)
    opts = eled.XTBOptions()
    rec = _extract_feature_record_from_result(
        mol, sp_res, cfg=custom, recordId='h2o_custom', base_opts=opts, sp_opts=opts,
        fragments=None, includeEquivariant=False, includeRawReport=False, started=0.0,
    )
    assert 'fragmentA' not in nci_seen and 'fragmentB' not in nci_seen
    assert rec['molecular']['nci_total_nci_volume_a3'] == pytest.approx(1.0)
    assert rec['atoms_missing']['s_loc_1ev'] == {'0': 'nonpositive_or_tiny_hardness', '1': 'nonpositive_or_tiny_hardness', '2': 'nonpositive_or_tiny_hardness'}


@pytest.mark.integration
@pytest.mark.skipif(not _has_extended_xtb(), reason='extended libxtb not available')
def test_extract_fast_singlepoint_and_electronic_full():
    mol = _embed_3d('CCO', seed=11)
    natoms = mol.GetNumAtoms()
    nbonds = mol.GetNumBonds()

    rec_fast = eled.ExtractFeatureRecord(mol, preset='fast_singlepoint', recordId='etoh_fast')
    assert rec_fast['protocol_id'] == eled.FEATURE_ARCHIVE_PROTOCOL
    assert rec_fast['preset'] == 'fast_singlepoint'
    assert rec_fast['record_id'] == 'etoh_fast'
    assert rec_fast['status'] == 'ok'
    assert rec_fast['num_atoms'] == natoms
    assert rec_fast['num_bonds'] == nbonds
    assert rec_fast['atomic_numbers'] == [a.GetAtomicNum() for a in mol.GetAtoms()]
    assert rec_fast['bond_pairs'] == [[b.GetBeginAtomIdx(), b.GetEndAtomIdx()] for b in mol.GetBonds()]
    assert 'xtb_energy_ha' in rec_fast['molecular']
    assert 'xtb_dip_debye' in rec_fast['molecular']
    # Audit/index counts and Cartesian dipole components must not leak into invariant molecular scalars.
    assert 'xtb_n_atoms' not in rec_fast['molecular']
    assert 'xtb_homo_idx' not in rec_fast['molecular']
    assert 'xtb_dip_x_ebohr' not in rec_fast['molecular']
    assert 'e_total_share_ha' not in rec_fast['atoms']
    assert len(rec_fast['bonds']['homo_mul_ovlp_e']) == nbonds
    assert len(rec_fast['bonds']['lumo_mul_ovlp_e']) == nbonds
    assert all(v is not None and np.isfinite(v) for v in rec_fast['bonds']['homo_mul_ovlp_e'])
    assert all(v is not None and np.isfinite(v) for v in rec_fast['bonds']['lumo_mul_ovlp_e'])
    assert rec_fast['audit']['energy_partition_conservation_error_ha'] is None

    eq = rec_fast['equivariant']
    assert eq is not None
    assert len(eq['mol_dipole_ebohr']) == 3
    assert len(eq['mol_quadrupole_ebohr2']) == 6
    assert len(eq['atom_dipoles_ebohr']) == natoms
    assert len(eq['atom_quadrupoles_ebohr2']) == natoms

    rec_full = eled.ExtractFeatureRecord(mol, preset='electronic_full', recordId='etoh_full')
    assert rec_full['status'] == 'ok'
    assert 'e_total_share_ha' in rec_full['atoms']
    assert len(rec_full['atoms']['e_total_share_ha']) == natoms
    assert 'e_inter_total_ha' in rec_full['bonds']
    assert len(rec_full['bonds']['e_inter_total_ha']) == nbonds
    assert rec_full['audit']['energy_partition_conservation_error_ha'] is not None
    assert rec_full['audit']['energy_partition_conservation_error_ha'] < 1e-10
    assert sum(rec_full['atoms']['e_total_share_ha']) == pytest.approx(
        rec_full['molecular']['xtb_energy_ha'], abs=1e-9
    )


@pytest.mark.integration
@pytest.mark.skipif(not _has_extended_xtb(), reason='extended libxtb not available')
def test_extract_reactivity_full():
    mol = _embed_3d('O', seed=7)
    rec = eled.ExtractFeatureRecord(mol, preset='reactivity_full', recordId='h2o_react')
    assert rec['status'] == 'ok'
    for k in ('ip_v_ev', 'ea_v_ev', 'eta_ev', 'omega_ev', 'n_fod_e'):
        assert rec['molecular'][k] is not None
        assert np.isfinite(rec['molecular'][k])
    for k in ('f_plus', 'f_minus', 'f_radical', 'dual', 'fod_pop_e'):
        assert len(rec['atoms'][k]) == mol.GetNumAtoms()
        assert all(v is not None and np.isfinite(v) for v in rec['atoms'][k])


@pytest.mark.integration
@pytest.mark.skipif(not _has_extended_xtb(), reason='extended libxtb not available')
def test_extract_noncovalent_complex():
    dimer = _water_dimer()
    frags = [[0, 1, 2], [3, 4, 5]]
    rec = eled.ExtractFeatureRecord(
        dimer,
        preset='noncovalent_complex',
        recordId='water_dimer',
        fragments=frags,
    )
    assert rec['status'] == 'ok'
    assert rec['molecular']['almo_delta_e_int_ha'] < 0.0
    assert rec['molecular']['almo_delta_e_pol_ha'] <= 1e-9
    assert rec['molecular']['almo_delta_e_ct_ha'] <= 1e-9
    assert rec['molecular']['almo_covp_dom_de_ha'] < 0.0
    assert rec['molecular']['almo_covp_dom_dq_e'] > 0.0
    assert rec['molecular']['nci_total_nci_volume_a3'] > 0.0
    assert rec['complex_eda'] is not None
    assert 'almo' in rec['complex_eda']
    assert 'nci' in rec['complex_eda']
    assert 'iqa_fragments' in rec['complex_eda']


@pytest.mark.integration
@pytest.mark.skipif(not _has_extended_xtb(), reason='extended libxtb not available')
def test_build_and_load_archive_roundtrip_with_failure_and_tamper(tmp_path: Path):
    h2o = _embed_3d('O', seed=1)
    etoh = _embed_3d('CCO', seed=2)
    bad_2d = Chem.AddHs(Chem.MolFromSmiles('CC'))  # intentionally has 0 conformers

    out_dir = tmp_path / 'archive_run_001'
    manifest = eled.BuildFeatureArchive(
        [h2o, etoh, bad_2d],
        out_dir,
        preset='electronic_full',
        recordIds=['h2o', 'etoh', 'bad_2d'],
        metadata={'dataset': 'smoke', 'split': 'dev'},
    )
    assert manifest['protocol_id'] == eled.FEATURE_ARCHIVE_PROTOCOL
    assert manifest['num_molecules'] == 3
    assert manifest['num_succeeded'] == 2
    assert manifest['num_failed'] == 1
    assert manifest['coverage_fraction'] == pytest.approx(2.0 / 3.0)
    assert len(manifest['failures']) == 1
    assert manifest['failures'][0]['record_id'] == 'bad_2d'
    assert manifest['user_metadata'] == {'dataset': 'smoke', 'split': 'dev'}
    assert set(manifest['files_sha256'].keys()) == {
        'records.jsonl',
        'molecular_features.csv',
        'features.npz',
    }

    loaded = eled.LoadFeatureArchive(out_dir, verifyChecksums=True, loadRecords=True)
    assert loaded['manifest']['protocol_sha256'] == manifest['protocol_sha256']
    assert len(loaded['records']) == 3
    assert [r['status'] for r in loaded['records']] == ['ok', 'ok', 'error']
    failed = loaded['records'][2]
    assert failed['num_atoms'] == bad_2d.GetNumAtoms() > 0
    assert failed['atomic_numbers'] == [a.GetAtomicNum() for a in bad_2d.GetAtoms()]
    assert failed['bond_pairs'] == [[b.GetBeginAtomIdx(), b.GetEndAtomIdx()] for b in bad_2d.GetBonds()]

    arr = loaded['arrays']
    assert arr['record_ids'].tolist() == ['h2o', 'etoh', 'bad_2d']
    assert arr['ok_mask'].tolist() == [True, True, False]

    # Atom & bond slices preserve exact RDKit ordering; failed molecule gets empty slice.
    n_h2o = h2o.GetNumAtoms()
    n_etoh = etoh.GetNumAtoms()
    assert arr['atom_slices'].tolist() == [[0, n_h2o], [n_h2o, n_h2o + n_etoh], [n_h2o + n_etoh, n_h2o + n_etoh]]
    assert arr['atom_Z'][:n_h2o].tolist() == [a.GetAtomicNum() for a in h2o.GetAtoms()]
    assert arr['atom_Z'][n_h2o : n_h2o + n_etoh].tolist() == [a.GetAtomicNum() for a in etoh.GetAtoms()]

    b_h2o = h2o.GetNumBonds()
    b_etoh = etoh.GetNumBonds()
    assert arr['bond_slices'].tolist() == [[0, b_h2o], [b_h2o, b_h2o + b_etoh], [b_h2o + b_etoh, b_h2o + b_etoh]]
    assert arr['bond_index'][:b_h2o].tolist() == [[b.GetBeginAtomIdx(), b.GetEndAtomIdx()] for b in h2o.GetBonds()]
    assert arr['bond_index'][b_h2o:].tolist() == [[b.GetBeginAtomIdx(), b.GetEndAtomIdx()] for b in etoh.GetBonds()]

    # Missing values are strictly NaN + valid_mask==False (never zero-imputed).
    for x_key, m_key in (('mol_X', 'mol_valid_mask'), ('atom_X', 'atom_valid_mask'), ('bond_X', 'bond_valid_mask')):
        X = arr[x_key]
        M = arr[m_key]
        assert np.all(np.isfinite(X[M]))
        assert np.all(np.isnan(X[~M]))
    assert np.all(~arr['mol_valid_mask'][2])
    assert np.all(np.isnan(arr['mol_X'][2]))

    # Equivariant arrays stay aligned with molecules and atom_slices.
    assert arr['mol_dipole_ebohr'].shape == (3, 3)
    assert np.all(np.isnan(arr['mol_dipole_ebohr'][2]))
    assert arr['atom_dipoles_ebohr'].shape == (n_h2o + n_etoh, 3)
    assert arr['atom_quadrupoles_ebohr2'].shape == (n_h2o + n_etoh, 6)

    # CSV encodes missing/failed cells as empty string, never '0' or '0.0'.
    with (out_dir / 'molecular_features.csv').open('r', encoding='utf-8') as fh:
        rows = list(csv.reader(fh))
    assert len(rows) == 4  # header + 3 molecules
    assert rows[3][0] == 'bad_2d'
    assert rows[3][1] == 'error'
    assert all(cell == '' for cell in rows[3][4:])

    # protocol_sha256 is deterministic with respect to options overridden by preset.
    out_dir_2 = tmp_path / 'archive_run_002'
    manifest_2 = eled.BuildFeatureArchive(
        [h2o],
        out_dir_2,
        preset='electronic_full',
        options=eled.XTBOptions(keepOverlap=False, keepEnergyPartition=False),
    )
    assert manifest_2['protocol_sha256'] == manifest['protocol_sha256']

    # Tampering with an archived file must fail SHA256 verification.
    jsonl_path = out_dir / 'records.jsonl'
    jsonl_path.write_text(jsonl_path.read_text(encoding='utf-8') + ' ', encoding='utf-8')
    with pytest.raises(ValueError, match='SHA256 mismatch'):
        eled.LoadFeatureArchive(out_dir, verifyChecksums=True)
    # Skipping checksum verification still allows inspection when explicitly requested.
    inspected = eled.LoadFeatureArchive(out_dir, verifyChecksums=False, loadRecords=False)
    assert inspected['records'] is None

    # BuildFeatureArchive reuses RunXTBBatch cache across archive runs.
    cache = eled.XTBCache()
    eled.BuildFeatureArchive([h2o], tmp_path / 'cache_run_1', preset='fast_singlepoint', cache=cache)
    assert len(cache) == 1
    eled.BuildFeatureArchive([h2o], tmp_path / 'cache_run_2', preset='fast_singlepoint', cache=cache)
    assert len(cache) == 1


@pytest.mark.integration
@pytest.mark.skipif(not _has_extended_xtb(), reason='extended libxtb not available')
def test_doctor_engine_schema_unified_between_native_and_compiled():
    from eled.diagnostics import CheckBackend

    doc_nat = CheckBackend('native', 'GFN2-xTB')
    doc_cmp = CheckBackend('compiled', 'GFN2-xTB')
    for doc in (doc_nat, doc_cmp):
        eng = doc['engine']
        assert 'path' in eng and eng['path']
        assert 'library' not in eng
        assert eng['energy_partition_verified'] is True
        assert eng['almo_eda_verified'] is True
        assert eng['realspace_api_version'] == 2
        assert eng['realspace_export_verified'] is True
    assert Path(doc_nat['engine']['path']).resolve() == Path(doc_cmp['engine']['path']).resolve()
