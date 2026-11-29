# Exact Tight-Binding IQA Energy Partitioning

EleD provides exact, single-point atomic, bond, and fragment energy partitioning
backed by the extended `libxtb` energy-partitioning ABI v1 (`keepEnergyPartition=True`):

- `CalcAtomicEnergyPartition(result, *, mol=None)`
- `CalcFragmentEnergyPartition(result, fragments, *, mol=None)`

Unlike supermolecular bond-cleavage EDA (`CalcFragmentInteraction`), this
decomposition runs on a **single calculation** with **no covalent bonds cut** and
no artificial radical/capping artifacts, making it suitable for both intramolecular
functional groups and intermolecular complexes.

## Mathematical Definition and Exact Conservation

For a nonperiodic molecule with $N$ atoms, every 1-body/2-body Hamiltonian term
$X$ is exported as a symmetric $N \times N$ matrix $M^{(X)}_{AB}$ (Hartree)
satisfying $\sum_{A,B} M^{(X)}_{AB} = E_X$:

| Term | Field | Scope | Definition |
|---|---|---|---|
| Zero-order electronic | `e_h0` | GFN0/1/2 | $\sum_{\mu \in A, \nu \in B} P_{\mu\nu} H^{(0)}_{\mu\nu}$ (zero SCC electrostatic double counting) |
| Short-range repulsion | `e_rep` | GFN0/1/2 | Pairwise nuclear repulsion $\frac{1}{2} dE_{\text{rep}}(A,B)$ |
| Isotropic electrostatics | `e_es` | GFN0/1/2 | GFN1/2: $\frac{1}{2}\sum_{\alpha \in A, \beta \in B} q_\alpha J_{\alpha\beta} q_\beta + \delta_{AB} E^{(3)}_A$; GFN0: pure Coulomb EEQ (solvation separated) |
| Anisotropic multipole ES | `e_aes` | GFN2 only | Pairwise charge–dipole, charge–quadrupole, and dipole–dipole interactions |
| 2-body dispersion | `e_disp_2b` | GFN0/1/2 | GFN2 scD4 ($\frac{1}{2}\zeta_A^T W_{AB}\zeta_B$), GFN1 D3, GFN0 D4 |
| Halogen bond / SRB | `e_xb` | GFN0/1 only | GFN1 directional B–X···A assigned to pair `(X, A)`; GFN0 SRB pair |
| Born solvation | `g_born` | Solvated | $\frac{1}{2} q^{\text{solv}}_A B_{AB} q^{\text{solv}}_B - \delta_{AB} G_{\text{hb}}(A)$ |

Strictly 1-body or environment-dependent atomic terms are exported as length-$N$
vectors $v^{(X)}_A$ ($\sum_A v^{(X)}_A = E_X$):

- `e_axc` (GFN2 only): onsite anisotropic exchange–correlation (`epol`, strictly 1-body).
- `e_disp_3b` (GFN2 only): 3-body Axilrod–Teller–Muto (ATM) dispersion partitioned symmetrically ($\frac{1}{3}$ per atom in each triple).
- `g_sasa` (solvated): atomic ALPB/GBSA non-polar surface energy $\gamma_A \cdot \text{SASA}_A$.
- `g_hb` (solvated): atomic ALPB/GBSA hydrogen-bond solvation $w^{\text{hb}}_A (q^{\text{solv}}_A)^2$.

Non-partitionable global molecular scalars are kept separate and never split across atoms:

- `e_fermi_entropy_ha`: electronic Fermi–Dirac smearing entropy energy $-T_{\text{el}} S_{\text{el}} = g_a + g_b$.
- `g_shift_ha` (solvated): solvation standard-state reference shift.

For any full disjoint partition of atoms into fragments $\{F_1, \dots, F_K\}$:

$$E_{\text{intra}}(I) = \sum_{A,B \in F_I} M_{AB} + \sum_{A \in F_I} v_A, \qquad E_{\text{inter}}(I, J) = 2 \sum_{A \in F_I, B \in F_J} M_{AB}$$

$$\sum_{I=1}^K E_{\text{intra}}(I) + \sum_{1 \le I < J \le K} E_{\text{inter}}(I, J) + E_{\text{global}} \equiv E_{\text{total}}$$

## Physics Scope and Caveats

- **Zero electrostatic double counting**: `e_h0` uses the bare extended-Hückel Hamiltonian $H^{(0)}$, not the SCC Fock eigenvalues $\sum_i f_i \varepsilon_i$, so `e_h0 + e_es + e_aes + ...` reproduces `totalEnergyHartree` to machine precision ($\sim 10^{-14}$ Ha).
- **Hilbert-space basis dependence**: `e_h0` is a Mulliken-type AO-block trace $\text{Tr}_{AB}(P H^{(0)})$, which is strictly invariant under 3D rigid rotations/translations, MO phase, and degenerate rotations, and equivariant under atom permutations.
- **Many-body environment dependence**: GFN2 3-body ATM dispersion (`e_disp_3b`) and ALPB/GBSA Born radii depend on the whole molecular geometry; their per-fragment sums represent effective atomic shares in the molecular environment.
- **Comparison with `CalcFragmentInteraction` and `CalcALMOEDA`**: `CalcFragmentInteraction` computes supermolecular energy differences $X(AB) - X(A) - X(B)$ across three calculations; [`CalcALMOEDA`](almo-eda.md) adds variational block-localized Frozen/Polarization/Charge-Transfer EDA for noncovalent complexes; `CalcFragmentEnergyPartition` partitions a single calculation's total energy into exact intra-fragment and inter-fragment shared blocks (works seamlessly across covalent bonds).

## Example

```python
import eled

calc = eled.XTBCalculator(method="GFN2-xTB", solvent="water", keepEnergyPartition=True)
res = calc.Calculate(mol)

atom_ep = eled.CalcAtomicEnergyPartition(res, mol=mol)
frag_ep = eled.CalcFragmentEnergyPartition(
    res,
    {"methyl": [0, 3, 4, 5], "methylene": [1, 6, 7], "hydroxyl": [2, 8]},
    mol=mol,
)
assert frag_ep["conservation"]["conservation_error_ha"] < 1e-10
```
