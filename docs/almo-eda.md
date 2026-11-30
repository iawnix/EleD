# Variational ALMO-xTB Energy Decomposition Analysis

EleD provides strictly block-localized molecular orbital energy decomposition
analysis (**ALMO-EDA2**) for noncovalent molecular complexes (2 or more
fragments) at the **GFN1-xTB** and **GFN2-xTB** levels (gas phase and
ALPB/GBSA continuum solvation), backed by the exact `libxtb` density/Fock
evaluation ABI v1 (`xtb_rdkit_evalDensityFock`):

- `CalcALMOEDA(mol, fragments, *, fragmentCharges=None, fragmentUnpaired=None, allowCovalentCut=False, options=None, maxAlmoIterations=100, energyToleranceHa=1e-9, gradientTolerance=1e-6)`

## Mathematical Formulation

Given a complex partitioned into $K \ge 2$ disjoint fragments $\{F_1, \dots, F_K\}$
at fixed geometry with matched isolated-monomer single points $E_I^{(0)}$, the
total interaction energy $\Delta E_{\text{INT}} = E_{\text{SCF}} - \sum_{I=1}^K E_I^{(0)}$
decomposes with exact energy conservation:

$$\Delta E_{\text{INT}} \equiv \Delta E_{\text{FRZ}} + \Delta E_{\text{POL}} + \Delta E_{\text{CT}}$$

### 1. Frozen Interaction ($\Delta E_{\text{FRZ}}$)

Starting from the unrelaxed monomer occupied orbitals
$\mathbf{T}_{\text{FRZ}} = \bigoplus_{I=1}^K \mathbf{C}_{\text{occ},I}^{(0)}$:

- **Promolecule density** $\mathbf{P}_0 = \bigoplus_I \mathbf{P}_I^{(0)}$ (strictly
  block-diagonal in the AO basis): every atom's Mulliken charge and CAMM dipole /
  quadrupole equals its isolated-monomer value to machine precision, yielding
  clean classical frozen electrostatics, dispersion, and continuum solvation:
  - `delta_e_es_frz_ha`: $(E_{\text{es}} + E_{\text{aes}} + E_{\text{axc}})[\mathbf{P}_0] - \sum_I (E_{\text{es}} + E_{\text{aes}} + E_{\text{axc}})_I$
  - `delta_e_disp_frz_ha`: $(E_{\text{disp,2b}}[\mathbf{P}_0] + E_{\text{disp,3b}}) - \sum_I E_{\text{disp},I}$ (GFN2) or $E_{\text{disp}}(AB) - \sum_I E_{\text{disp},I}$ (GFN1)
  - `delta_e_xb_ha`: GFN1 halogen-bond interaction (`None` in GFN2)
  - `delta_g_solv_frz_ha`: $G_{\text{solv}}[\mathbf{P}_0] - \sum_I G_{\text{solv},I}$ (`None` in gas phase)
- **Antisymmetrized frozen density** $\mathbf{P}_{\text{FRZ}} = \sum_{\sigma} \mathbf{T}_{\sigma,\text{FRZ}} (\mathbf{T}_{\sigma,\text{FRZ}}^T \mathbf{S} \mathbf{T}_{\sigma,\text{FRZ}})^{-1} \mathbf{T}_{\sigma,\text{FRZ}}^T$:
  - `delta_e_frz_ha` $= E[\mathbf{P}_{\text{FRZ}}] - \sum_I E_I^{(0)}$
  - `delta_e_pauli_ha` $= \Delta E_{\text{FRZ}} - \Delta E_{\text{ES,frz}} - \Delta E_{\text{DISP,frz}} - \Delta E_{\text{XB}} - \Delta G_{\text{SOLV,frz}}$,
    further resolved into nuclear core repulsion (`delta_e_rep_ha`), valence
    orthogonalization Pauli repulsion (`delta_e_pauli_ortho_ha` $= E_{\text{el}}[\mathbf{P}_{\text{FRZ}}] - E_{\text{el}}[\mathbf{P}_0]$),
    and the coordination-number-dependent on-site $H_0$ shift (`delta_e_h0_promol_ha`).

### 2. Variational Polarization ($\Delta E_{\text{POL}} \le 0$)

Each fragment's occupied orbitals are variationally relaxed **strictly within
its own AO subspace** ($\mathbf{T} = \bigoplus_{I=1}^K \mathbf{T}_I$, zero
inter-fragment orbital delocalization) by solving Stoll's locally-projected
SCF equations with Pulay DIIS acceleration and an exact projected-gradient
backtracking safeguard:

$$\Delta E_{\text{POL}} = E[\mathbf{P}_{\text{ALMO}}] - E[\mathbf{P}_{\text{FRZ}}] \le 0$$

`convergence.almo_converged` is `True` only when both the energy change and the
projected gradient meet their tolerances. Otherwise the lowest-energy ALMO state is
returned with `almo_stop_reason` (`max_iterations` or `line_search_no_descent`) and a
warning; `almo_final_delta_e_ha` is `None` when no iteration completed.

### 3. Variational Charge Transfer ($\Delta E_{\text{CT}} \le 0$) & Directional Breakdown

Removing the block-locality constraint yields the exact variational charge-transfer
energy:

$$\Delta E_{\text{CT}} = E_{\text{SCF}} - E[\mathbf{P}_{\text{ALMO}}] \le 0$$

At the converged ALMO Fock matrix $\mathbf{F}_{\text{ALMO}}$, `directional_ct`
also provides the 2nd-order perturbative donor–acceptor matrix ($I \to J$) in
the occupied ALMOs of $I$ and the occupied-orthogonal projected virtuals of $J$:

$$\Delta E_{\text{CT}}^{(2)}(I \to J) = -\sum_{\sigma} \sum_{i \in \text{occ}(I)} \sum_{a \in \text{vir}(J)} \frac{|F_{ia}^{(I \to J)}|^2}{\varepsilon_a - \varepsilon_i} \le 0, \qquad \Delta q_{\text{CT}}^{(2)}(I \to J) = \sum_{\sigma} \sum_{i,a} \left(\frac{F_{ia}^{(I \to J)}}{\varepsilon_a - \varepsilon_i}\right)^2 \ge 0$$

together with **Complementary Occupied–Virtual Pairs (COVP)** obtained by exact SVD
of the 2nd-order transition amplitude matrix $X_{ia}^{(I \to J)} = -F_{ia}^{(I \to J)} / (\varepsilon_a - \varepsilon_i) = \sum_k \sigma_k u_{ik} v_{ak}$:

$$\Delta q_k^{\text{COVP}} = w_\sigma \sigma_k^2 \ge 0, \qquad \Delta E_k^{\text{COVP}} = w_\sigma \sigma_k (\mathbf{u}_k^T \mathbf{F}_{IJ} \mathbf{v}_k) = -w_\sigma \sigma_k^2 (\varepsilon_k^{\text{acc}} - \varepsilon_k^{\text{don}}) \le 0$$

Each ordered pair's `covp_channels` sum **identically** to $\Delta E_{\text{CT}}^{(2)}(I \to J)$ and $\Delta q_{\text{CT}}^{(2)}(I \to J)$ (audited in `directional_ct["covp_summary"]`), and include donor/acceptor orbital energies and strictly non-negative Löwdin atom weights (`donor_atom_weights`, `acceptor_atom_weights`, `dominant_donor_atom`, `dominant_acceptor_atom`).

Mulliken and Löwdin fragment charge shifts are reported across all four states
(`promolecule` $\to$ `frozen` $\to$ `almo` $\to$ `scf`).

## Physics Scope and Caveats

- **Supported methods**: `GFN1-xTB` and `GFN2-xTB` (gas phase and ALPB/GBSA).
  `GFN0-xTB` is rejected because it uses fixed non-variational EEQ charges rather
  than an SCC Fock functional.
- **Electronic temperature**: By default (`options=None`), `CalcALMOEDA` uses
  `electronicTemperature=0.0` K so electronic Fermi entropy vanishes identically
  and both $\Delta E_{\text{POL}} \le 0$ and $\Delta E_{\text{CT}} \le 0$ hold
  strictly. If `options` sets a finite temperature that produces non-zero Fermi
  smearing, `fermi_entropy_ha` is recorded explicitly and a warning is emitted.
- **Noncovalent complexes vs. covalent fragments**: `CalcALMOEDA` rejects RDKit
  covalent bonds crossing fragment boundaries by default (`allowCovalentCut=False`).
  For intramolecular covalently bonded functional groups, use
  [`CalcFragmentEnergyPartition`](energy-partition.md) instead.

## Example

```python
import eled

res = eled.CalcALMOEDA(
    dimer_mol,
    [[0, 1, 2], [3, 4, 5]],
    options=eled.XTBOptions(method="GFN2-xTB", electronicTemperature=0.0),
)
e = res["energies_kcalmol"]
print(
    f"INT={e['delta_e_int_kcalmol']:.2f} "
    f"(FRZ={e['delta_e_frz_kcalmol']:.2f}, "
    f"POL={e['delta_e_pol_kcalmol']:.2f}, "
    f"CT={e['delta_e_ct_kcalmol']:.2f}) kcal/mol"
)
assert res["audit"]["conservation_error_ha"] < 1e-10
assert res["energies_ha"]["delta_e_pol_ha"] <= 1e-10
assert res["energies_ha"]["delta_e_ct_ha"] <= 1e-10
```
