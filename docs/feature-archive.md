# Unified Feature Presets & Frozen Feature Archives

[中文](zh-CN/feature-archive.md) · [Documentation index](README.md) · [Descriptor catalog](descriptor-catalog.md)

EleD provides a unified, fixed-schema feature extraction and frozen archive layer (`eled.feature_archive`) designed for reproducible downstream consumption (tabular modeling, 2D/3D GNNs, equivariant networks, and external benchmark studies) while strictly keeping datasets, splits, and ML training code outside EleD.

## Built-in presets

Inspect available presets with `ListFeaturePresets()` and `GetFeaturePreset(name)`:

| Preset | Engine work | Included feature layers |
| --- | --- | --- |
| `fast_singlepoint` | 1 SCF (`keepOverlap=True`) | Scalar-invariant molecular, atomic, and bond descriptors: base xTB/CM5/WBO, shell populations, orbital-weighted Fukui, atomic orbital energies/PDOS, linear-response $\chi_{AB}$ summary, Pipek–Mezey LMOs, CAMM atomic & molecular multipoles, exact nuclear ESP (EPN), D4 polarizability/C6, $\pi$ descriptors, COOP/ECOHP, frontier-bond overlaps, plus optional E(3)-equivariant dipole/quadrupole channels. |
| `electronic_full` | 1 SCF (`keepOverlap=True`, `keepEnergyPartition=True`) | Everything in `fast_singlepoint` plus exact single-point Tight-Binding IQA atomic (`e_total_share_ha`, `e_intra_total_ha`, `e_h0_intra_ha`, `e_es_intra_ha`, `e_axc_ha`, ...) and bond (`e_inter_total_ha`, `e_h0_inter_ha`, `e_rep_inter_ha`, ...) energy shares. |
| `reactivity_full` | `electronic_full` + ΔSCF + FOD | Everything in `electronic_full` plus fixed-geometry ΔSCF conceptual DFT reactivity (`ip_v_ev`, `ea_v_ev`, `mu_ev`, `eta_ev`, `omega_ev`, local Fukui & Gázquez indices) and Grimme FOD static correlation (`n_fod_e`, `fod_pop_e`, shell FOD). |
| `noncovalent_complex` | `electronic_full` + ALMO-EDA2 + NCI | Requires `fragments`. Everything in `electronic_full` plus variational ALMO-xTB EDA (`almo_delta_e_int_ha`, `almo_delta_e_frz_ha`, `almo_delta_e_pol_ha`, `almo_delta_e_ct_ha`, COVP dominant channel), principal-axes aligned NCI/RDG region integrals, and IQA fragment shares. |

You can also customize any preset via `dataclasses.replace(GetFeaturePreset("electronic_full"), ...)` and pass the `FeaturePreset` instance directly.

## Extracting a single record

```python
from rdkit import Chem
from rdkit.Chem import AllChem
from eled import ExtractFeatureRecord

mol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
AllChem.EmbedMolecule(mol, randomSeed=42)
AllChem.MMFFOptimizeMolecule(mol)

rec = ExtractFeatureRecord(mol, preset="electronic_full", recordId="ethanol")
print(rec["status"], rec["num_atoms"], rec["num_bonds"])
print(rec["molecular"]["xtb_energy_ha"])
print(rec["atoms"]["e_total_share_ha"])
print(rec["audit"]["energy_partition_conservation_error_ha"])
```

Key design invariants of `ExtractFeatureRecord`:

- **RDKit ordering preserved**: `atomic_numbers`, `coordinates_angstrom`, and every column in `atoms` match RDKit atom indices `0..N-1`; `bond_pairs` and every column in `bonds` match RDKit bond indices `0..B-1`.
- **Role separation**: Process/audit fields (`quality_status`, `charge_sum_error_e`, `electron_sum_error_e`, `energy_partition_conservation_error_ha`) are isolated in `rec["audit"]` rather than mixed into `rec["molecular"]`.
- **Equivariance separation**: Cartesian dipole vectors (`3`) and traceless quadrupole tensors (`6` Voigt components) are placed in `rec["equivariant"]` (disable with `includeEquivariant=False`), while `rec["molecular"]`, `rec["atoms"]`, and `rec["bonds"]` contain strictly rotation/translation-invariant scalars.
- **No zero-imputation**: Undefined values are stored as `None` in JSON alongside explicit machine-readable reasons in `molecular_missing`, `atoms_missing`, and `bonds_missing`.

## Building and loading a frozen feature archive

```python
from eled import BuildFeatureArchive, LoadFeatureArchive

manifest = BuildFeatureArchive(
    molecules=[water, ethanol],
    outputDir="archives/run_001",
    preset="electronic_full",
    recordIds=["water", "ethanol"],
    metadata={"source": "example", "conformer_protocol": "ETKDGv3+MMFF"},
)

archive = LoadFeatureArchive("archives/run_001", verifyChecksums=True)
arr = archive["arrays"]
# mol_X[i, j] is finite iff mol_valid_mask[i, j] is True, and np.nan otherwise.
```

### Archive directory layout

Every archive directory contains four deterministic, checksummed files:

| File | Contents | Missing-value encoding |
| --- | --- | --- |
| `manifest.json` | `archive_schema_version`, `protocol_id` (`eled-feature-archive-v1`), `protocol_sha256`, `eled_version`, `preset`, effective `options`, `columns`, `num_molecules`, `num_succeeded`, `num_failed`, `coverage_fraction`, `failures`, `engine`, `files_sha256`, and `user_metadata`. | Explicit `failures` list |
| `records.jsonl` | One full JSON record per input molecule (including `status="error"` rows with exception type/message; failed rows keep `num_atoms`, `num_bonds`, `atomic_numbers` and `bond_pairs` in RDKit order, and `coordinates_angstrom` is `null` when the requested conformer is absent or non-finite). Archive schema version 2. | `null` + `*_missing` reasons |
| `molecular_features.csv` | Flat tabular molecular feature matrix (`record_id`, `status`, `num_atoms`, `num_bonds`, followed by sorted `mol_feature_names`). | Empty string `""` (never `0`) |
| `features.npz` | Compressed NumPy arrays: `record_ids`, `ok_mask`, `mol_feature_names`, `mol_X`, `mol_valid_mask`, `atom_feature_names`, `atom_slices`, `atom_Z`, `atom_coords_a`, `atom_X`, `atom_valid_mask`, `bond_feature_names`, `bond_slices`, `bond_index`, `bond_X`, `bond_valid_mask`, plus equivariant `mol_dipole_ebohr`, `mol_quadrupole_ebohr2`, `atom_dipoles_ebohr`, `atom_quadrupoles_ebohr2` when `includeEquivariant=True`. | `np.nan` paired with `*_valid_mask == False` |

### Safety and reproducibility guarantees

- **Immutability by default**: `BuildFeatureArchive` raises `FileExistsError` if `outputDir` already exists unless `overwrite=True` is explicitly passed.
- **Atomic writes & shared batch execution**: Primary single-point calculations run through `RunXTBBatch` (supporting `cache`, `maxWorkers`, `timeout`, and `isolate=True`), and all archive files are written via temporary files + `os.replace`.
- **Checksum verification**: `LoadFeatureArchive(..., verifyChecksums=True)` recomputes SHA256 hashes for `records.jsonl`, `molecular_features.csv`, and `features.npz` against `manifest.json["files_sha256"]` and raises `ValueError` on any mismatch.
- **Deterministic protocol hash**: `manifest["protocol_sha256"]` hashes the protocol ID, schema version, preset, effective `XTBOptions`, equivariant flag, and sorted column lists so downstream research repositories can verify exact feature-protocol compatibility.
