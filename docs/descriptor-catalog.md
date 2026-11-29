# Descriptor catalog

The complete machine-readable catalog is returned by `eled.DescriptorCatalog()`;
this page summarizes the public descriptor layers and naming rules.

Public descriptor functions and class methods follow RDKit's `PascalCase`
(`Calc...`, `Run...`, `Calculate`, `Get*`), and Python parameters and result
attributes use `camelCase` (`confId`, `keepOverlap`, `totalEnergyHartree`).
Serialized report/CSV feature column names use compact unit-suffixed lowercase
`snake_case`, for example `xtb_gap_ev`, `xtb_energy_ha`, `xtb_dip_ebohr` and
`s_1ev`. There is one public spelling for each field. `DescriptorCatalog()` expands grouped
definitions into exact fields such as `mul_s_e`, `low_d_e` and `low_qrec_e`.

The naming rules keep feature columns short while retaining their meaning:

- `ha`, `ev`, `e`, `ebohr`, `debye` and `a` identify Hartree, eV, electron,
  e·Bohr, Debye and Ångström values;
- `q`, `wbo`, `mul`, `low`, `eta`, `s` and `omega` identify charge,
  Wiberg, Mulliken, Löwdin, hardness, softness and electrophilicity;
- `idx`, `n`, `sd`, `ipr`, `pr` and `ent` mean index, count, standard deviation,
  inverse participation ratio, participation ratio and entropy;
- `xtb_` marks molecular fields directly reported by xTB. Atom and bond rows
  use their shorter local names (`q_e`, `cm5_q_e`, `wbo`, `mul_p_e`, `low_ps`).
  `q_e` is the engine charge set, with its exact model recorded in
  `charge_model`; `cm5_q_e` is the geometry-corrected CM5 field.

| Layer | Main API | What it means | Engine calls during extraction |
| --- | --- | --- | --- |
| Molecular | `CalcXTBDescriptors`, `CalcMolXTBDescriptors`, `RegisterRDKitProperties` | Energy, frontier energies, dipole, charge and Wiberg summaries | 0 for `CalcXTBDescriptors`; 1 single point for single-step wrappers |
| Atom/bond topology | `CalcXTBAtomDescriptors`, `CalcXTBBondDescriptors` | Engine charges, incident Wiberg sums and RDKit-bond Wiberg orders | 0 |
| Orbital density | `CalcOrbitalPopulations`, `CalcShellPopulations`, `CalcDensityMatrix` | Populations derived from the same `C`, `S`, AO and shell maps | 0; requires `keepOverlap=True` |
| Frontier/bond | `CalcFrontierDescriptors`, `CalcFrontierBondDescriptors`, `CalcBondOverlapDescriptors` | Degeneracy-invariant HOMO/LUMO localization, frontier overlap, COOP/ECOHP and bond polarity | 0; requires `keepOverlap=True` |
| Orbital & LMO analysis | `CalcOrbitalWeightedFukui`, `CalcAtomicOrbitalEnergies`, `CalcLocalizedOrbitals`, `CalcLinearResponseMatrix`, `CalcFODFromResult` / `RunFOD` | Single-point orbital-weighted Fukui, condensed ALIE/PDOS, Pipek–Mezey LMOs, linear response matrix $\chi_{AB}$ and Grimme FOD static correlation | 0 for result analyzers (`keepOverlap=True`); 1 single point for `RunFOD` |
| ESP, real-space & EPN | `GenerateESPSurfaceGrid`, `CalcESPSurfaceDescriptors`, `CalcRealSpaceProperties`, `CalcRealSpaceSurfaceDescriptors`, `CalcDensityIsosurface`, `CalcDirectedSurfaceDescriptors`, `CalcRealSpaceTopology`, `CalcBondDensityTopology`, `CalcNCIDescriptors`, `CalcNuclearESP`, `CalcBondElectricField` | Politzer–Murray vdW-shell & exact `0.001 a.u.` isosurface ESP/ALIE/LEA/volume/area, directed σ/π-hole & HBD/HBA extrema, valence ELF/LOL/bond ellipticity/NCI, exact nuclear ESP (EPN), and bond-midpoint electric fields | 0 for pure analyzers; 1 single point for `CalcDensityIsosurface`, `CalcDirectedSurfaceDescriptors`, `CalcRealSpaceTopology`, `CalcBondDensityTopology`, `CalcNCIDescriptors`, and `CalcBondElectricField` |
| Fragment EDA & DIPRO | `CalcXTBFragmentDescriptors`, `CalcFragmentInteraction`, `CalcElectronicCoupling`, `CalcElectronicCouplingFromResults` | Fragment charges/WBOs, fixed-geometry EDA, charge transfer, inter-fragment COOP/ECOHP/$\chi_{AB}$, and DIPRO electronic couplings ($J_{\text{hole}}$, $J_{\text{electron}}$, cross-CT) | 0 for `CalcXTBFragmentDescriptors` / `CalcElectronicCouplingFromResults`; 3 single points for `CalcFragmentInteraction` / `CalcElectronicCoupling` |
| Extended properties | `CalcEnergyDecomposition`, `CalcMultipoleDescriptors`, `CalcPolarizabilityDescriptors` | Energy decomposition, Fermi levels, CAMM multipoles and D4 polarizability/C6/C8 | 0; properties ABI v1 |
| Solvation, thermochemistry & local modes | `CalcSolvationDescriptors`, `CalcVibrationalThermochemistry`, `CalcLocalBondForceConstants` / `CalcLocalBondForceConstantsFromHessian` | Matched ALPB/GBSA solvation shifts, finite-difference RRHO/qRRHO thermochemistry, and Cremer–Kraka local bond force/compliance constants | 2 single points (`CalcSolvationDescriptors`); `1 + 6N` gradient single points (0 SCF when reusing Hessian) |
| Reactivity | `CalcReactivityDescriptors`, `RunReactivity` | Vertical ΔSCF IP/EA, Gázquez $\omega^\pm$, Fukui, local hyper-softness $S^2\Delta f$ and conceptual-DFT indices | 0 for `CalcReactivityDescriptors`; 3 single points for `RunReactivity` |

Every value has four pieces of meaning:

1. **Unit**: energy is Hartree or eV, charge/population is electrons, dipole
   is e·Bohr or Debye, bond order and ratios are dimensionless, and atom/MO
   indices are integer indices.
2. **Indexing**: atom and bond rows use the original RDKit order. Reordering a
   molecule requires remapping the result and its provenance.
3. **Invariance**: scalar energies and populations do not change under rigid
   translation/rotation; density descriptors also survive AO permutation and
   orbital phase changes when `S`, `C`, maps and p-component directions are transformed together.
4. **Missing semantics**: `None` means unavailable or undefined under the
   stated protocol. It never means zero. The surrounding report stores a
   reason such as `basis_not_retained`, `spin_density_unavailable_for_open_shell`,
   or `local_plane_nonplanar`.

The stable feature groups are:

- **Core features** (the default starting point for a model): xTB total energy,
  HOMO/LUMO/gap, dipole norm, atomic partial charge, and RDKit-bond Wiberg
  order. These are available from one ordinary single-point calculation.
- **Density features**: Mulliken
  and Löwdin s/p/d populations and p/s ratios. They require the extended
  libxtb result with `keepOverlap=True`, but add no engine call.
- **Reactivity features**: vertical IP/EA, global hardness/softness and
  atom-level Fukui/local indices. They require three matched GFN1/2 charge
  states at the same geometry, so they are a separate analysis rather than
  part of the ordinary single-point feature vector.
- **Conformer & quality tools**: `RunConformerAnalysis` summarizes
  conformer `mean`/`std`/`min`/`max`/`range` (plus optional electronic-energy
  Boltzmann weighting), and `AssessDescriptorQuality` checks charge/electron
  conservation, fractional occupations and SCC diagnostics. These are workflow
  QC tools rather than a separate descriptor section.

Each entry in `DescriptorCatalog()` carries explicit machine-readable metadata:

- `role`: `'descriptor'` for physical/chemical descriptors vs. `'audit'` for
  calculation bookkeeping, orbital indices, counts, and solver-convergence
  diagnostics (`xtb_n_*`, `xtb_*_idx`, `tr_ps_e`, `n_e`, `n_err_e`,
  `shell_err_e`, `orbital_fod_e`, `localization_functional`,
  `initial_functional`, and per-orbital LMO details).
- `representation`:
  - `'scalar_invariant'` — rotation-invariant scalar descriptors ready for
    tabular ML / QSPR;
  - `'equivariant_tensor'` — 3D frame-dependent vectors/tensors for
    E(3)-equivariant GNNs (`xtb_dip_*_ebohr`, `dip_ebohr`, `quad_ebohr2`,
    `mol_quadrupole_ebohr2`, `e_vec_au`);
  - `'pairwise_matrix'` — atom-pair or AO matrices (`density_matrix`,
    `chi_e_per_ev`, `chi_e_per_ha`);
  - `'variable_orbital'` — variable-length orbital/mode lists.

Use `FilterDescriptors(section=..., role='descriptor', representation='scalar_invariant')`
to retrieve a clean, audit-free feature pool for tabular models, or
`representation='equivariant_tensor'` for 3D equivariant architectures.

`DescriptorStatus()` exposes the validation tiers:

- `recommended`: all verified production descriptors across all 14 catalog
  sections (`molecular`, `atom`, `fragment`, `bond`, `density`, `reactivity`,
  `fod`, `realspace`, `local_geometry`, `esp_surface`, `localized_orbitals`,
  `properties`, `solvation`, and `thermochemistry`), including Tight-Binding IQA
  energy partitioning, variational ALMO-xTB / COVP, hardened atom-level
  Pipek–Mezey LMO descriptors, and principal-axes-aligned NCI.
- `diagnostic`: non-descriptor audit, bookkeeping, and per-orbital inspection
  fields (matching `FilterDescriptors(role='audit')`).
- `exploratory`: reserved for newly proposed unverified hypotheses (currently empty).

Frontier centroid separation remains a method-defined ground-state proxy and
should not be described as an excited-state observable. GFN0 shell populations
are density populations; GFN0 EEQ charges are a separate model quantity and
must not be used as a shell-population charge reconstruction.

For the full formulas, see [density descriptors](density-descriptors.md).
