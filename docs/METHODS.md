# Computational Methods and Simulation Protocols

This repository documents two independent `250 ns` all-atom explicit-solvent molecular dynamics (MD) simulations and end-state `gmx_MMPBSA` free energy calculations investigating how proticin (bacteriocin `AM942760.1_29`, `488 AA`) from *Proteus mirabilis* HI4320 engages *Klebsiella pneumoniae* through a two-stage Group A colicin import mechanism:

1. **System 1 (`ompk36_proticin`):** Outer-membrane capture by the *K. pneumoniae* `OmpK36` porin homotrimer (`PDB ID: 6RD3`) embedded in an explicit `POPE:POPG` phospholipid bilayer.
2. **System 2 (`tola_proticin`):** Periplasmic translocation handoff to full-length `TolA` (`441 AA`) in `0.15 M NaCl` aqueous solution.

---

## 1. System 1: Membrane-Embedded OmpK36–Proticin Complex

### 1.1 Preliminary Monomer Build vs. Production Homotrimer Build

An initial CHARMM-GUI Membrane Builder build (`Job ID: 8651987950`, documented in `OmpK36_Membrane_Build_Parameters.docx`) modeled only a single `PROA` monomer (`81,436` total atoms; `90.79 × 90.79 × 104.68 Å³` box; `112` top-leaflet and `116` bottom-leaflet `POPE:POPG` lipids at `3:1`; `15,846` TIP3P water molecules). Open Item #1 of that parameter report flagged that functional `OmpK36` is an obligate homotrimer, so the production trajectory (`charmm-gui-8704565966`) rebuilt the full homotrimeric complex.

### 1.2 Structure Preparation, Alignment, and Bilayer Assembly

The starting structure was the top-ranked HADDOCK v2.4 docked complex pairing the *K. pneumoniae* `OmpK36` homotrimer (chains `A–C`, `342` resolved residues per protomer; `PDB ID: 6RD3`) with full-length proticin (chain `D`, `488` residues; AlphaFold 3 model; `1,517` total protein residues). Before CHARMM-GUI submission (`PDB Reader & Manipulator` + `Membrane Builder`), chain-ID collisions across the trimer were resolved (`PROA`, `PROB`, `PROC`, `PROD`), missing `TER` records were restored, and two physical three-residue loop gaps present in two of three protomers were preserved with zero disulfide bonds.

Because automatic PCA-based principal-axis alignment projected lateral trimer diameters (`74.8 Å` and `68.8 Å`) rather than membrane thickness (`55.9 Å`), transmembrane orientation was defined by aligning the `Arg285–Asp48` vector of chain `A` along the Z-axis, confirmed by a shorter post-alignment Z-extent (`84 Å`) relative to lateral X/Y spans (`102 Å` and `129 Å`). The oriented complex was inserted into a symmetric `POPE:POPG` bilayer with `22.5 Å` aqueous padding along Z, solvated in `87,270` TIP3P water molecules, and neutralized with `511` `K+` and `239` `Cl-` ions (`0.15 M KCl`), giving **`405,222` total atoms** in a `180.17 × 180.17 × 130.57 Å³` tetragonal box (`step5_input.gro`). Note on lipid composition: `charmm-gui-8704565966/gromacs/topol.top` specifies `714 POPE` and `238 POPG` (`3:1` molar ratio, matching the preliminary parameter report), whereas the `MDS report Ompk-pro.docx` narrative referred to a `90:10` outer-membrane phospholipid proxy; both represent simplified anionic symmetric PE:PG proxies lacking outer-leaflet lipopolysaccharide (LPS). Complex geometry was visually checked in UCSF ChimeraX before energy minimization.

### 1.3 Force Field, Six-Stage Equilibration, and Production Parameters

All membrane simulations used GROMACS (`2026.3`) with the `CHARMM36m` force field, `TIP3P` water, Verlet neighbor searching (`nstlist = 20`, `rlist = 1.2 nm`), Force-switch van der Waals interactions (`1.0–1.2 nm`), `PME` electrostatics (`1.2 nm` cutoff), and `LINCS` hydrogen-bond constraints (`constraints = h-bonds`).

- **Minimization (`step6.0_minimization.mdp`):** Steepest descent up to `5,000` steps (`emtol = 1,000 kJ mol⁻¹ nm⁻¹`).
- **Six-Stage Restraint Release (`step6.1`–`step6.6`, total `1.875 ns`):** `v-rescale` temperature coupling across three groups (`SOLU`, `MEMB`, `SOLV`; `ref_t = 303.15 K`, `τ_t = 1.0 ps`) combined with semiisotropic `C-rescale` barostat (`ref_p = 1.0 bar`, `τ_p = 5.0 ps`, compressibility `4.5 × 10⁻⁵ bar⁻¹` starting at stage `6.3`):
  1. `step6.1` (`125 ps`, `dt = 1 fs`, NVT): `BB = 4,000`, `SC = 2,000`, `LIPID = 1,000`, `DIH = 1,000` kJ mol⁻¹ nm⁻² (or nm⁻² rad⁻²).
  2. `step6.2` (`125 ps`, `dt = 1 fs`, NVT): `BB = 2,000`, `SC = 1,000`, `LIPID = 400`, `DIH = 400`.
  3. `step6.3` (`125 ps`, `dt = 1 fs`, NPT): `BB = 1,000`, `SC = 500`, `LIPID = 400`, `DIH = 200`.
  4. `step6.4` (`500 ps`, `dt = 2 fs`, NPT): `BB = 500`, `SC = 200`, `LIPID = 200`, `DIH = 200`.
  5. `step6.5` (`500 ps`, `dt = 2 fs`, NPT): `BB = 200`, `SC = 50`, `LIPID = 40`, `DIH = 100`.
  6. `step6.6` (`500 ps`, `dt = 2 fs`, NPT): `BB = 50`, `SC = 0`, `LIPID = 0`, `DIH = 0`.
- **Production (`step7_production.mdp` via `run_md_250ns.sh`):** Unrestrained NPT production integrated with a `2 fs` timestep for `125,000,000` steps (`250 ns`), coordinates saved every `20 ps` (`12,500` frames). Mean thermodynamic observables held steady at `T = 303.2 ± 0.6 K`, `P = 1.1 ± 58.7 bar`, and potential energy drift `-7.83 kJ mol⁻¹ ns⁻¹`.

### 1.4 Trajectory Analysis and MM-PBSA (OmpK36)

Backbone RMSD (`gmx rms`), per-residue flexibility (`gmx rmsf`), radius of gyration (`gmx gyrate`), SASA (`gmx sasa`), intermolecular/intramolecular H-bonds (`gmx hbond`), and energy profiles (`gmx energy`) were extracted via `ompk36_proticin/scripts/run_analysis_250ns.sh`. End-state MM-PBSA (`ompk36_proticin/mdp/mmpbsa.in`) evaluated `101` evenly spaced snapshots across the final `100 ns` (`150–250 ns`), separating the trimer receptor (`PROA–PROC`, residues `1–1,029`) from proticin (`PROD`, residues `1,030–1,517`) at `0.150 M` ionic strength.

---

## 2. System 2: Soluble Full-Length TolA–Proticin Complex

### 2.1 System Setup and Solvation

The starting coordinates comprised HADDOCK-docked full-length *K. pneumoniae* `TolA` (`Chain A`, `441` AA, AlphaFold seed `209296308`) and full-length proticin (`Chain B`, `488` AA, AlphaFold seed `1228653768`), totaling `929` amino acids (`tola_proticin/scripts/run_md_clean.sh`). Missing hydrogens were rebuilt under `CHARMM27` (`-ignh`, `gmx pdb2gmx`), centered in a rhombic dodecahedron periodic box with a `1.5 nm` minimum solute-to-wall buffer to prevent self-interaction across periodic images during Domain 2 coiled-coil bending, solvated in `598,602` TIP3P water molecules, and neutralized with `0.15 M NaCl` (**`1,813,266` total atoms**).

### 2.2 Force Field, Three-Phase Equilibration, and Production Parameters

All soluble parameters used `CHARMM27`, `Verlet` cutoffs, `1.0 nm` van der Waals and `PME` electrostatic cutoffs (`pme_order = 4`, `fourierspacing = 0.16 nm`), `LINCS` 4th-order hydrogen-bond constraints (`2 fs` timestep), and three pre-production stages:

1. **Energy Minimization (`EM.mdp`):** Steepest descent up to `50,000` steps (`emstep = 0.01 nm`) until `F_max < 1,000 kJ mol⁻¹ nm⁻¹`.
2. **NVT Equilibration (`NVT.mdp`):** `100 ps` (`50,000` steps) with heavy-atom position restraints (`-DPOSRES`), Maxwell-Boltzmann initial velocities at `300 K`, and two-group `V-rescale` temperature coupling (`Protein` and `Non-Protein`, `τ_t = 0.1 ps`).
3. **NPT Equilibration (`NPT.mdp`):** `100 ps` (`50,000` steps) with position restraints at `300 K` and `1.0 bar` using isotropic `Parrinello–Rahman` pressure coupling (`τ_p = 2.0 ps`, compressibility `4.5 × 10⁻⁵ bar⁻¹`).

Production NPT MD (`MD.mdp`) ran for `250.0 ns` (`125,000,000` steps; compressed `.xtc` saved every `10 ps`) on NVIDIA H100 PCIe GPUs (NMRbox), with continuation managed cleanly by `tola_proticin/scripts/resume_md_vm.sh`. Pre-production and equilibrium thermodynamic logs confirmed `T = 300.02 ± 0.42 K`, `P = 1.05 ± 18.4 bar`, potential energy `E_pot = −2.52 × 10⁷ kJ/mol`, and `0.00000` LINCS violations.

### 2.3 Domain-Resolved Post-Processing, PCA/FEL, and MM-PBSA (TolA)

After periodic boundary removal (`noPBC`), `tola_proticin/scripts/post_process_250ns.sh` computed synchronized metrics across `22,908` frames (`20.925–249.995 ns`):

- **Custom Index Subsets (`d3_bact.ndx`):** Separated `TolA_Full` (`1–441`), `TolA_D3_core` (`355–441`, `87` AA), `Bacteriocin` (`1–488`), and `Complex_D3_Bact` to prevent coiled-coil Domain 2 excursions from masking binding-pocket stability.
- **PCA & 2D Free Energy Landscape:** Covariance matrix construction (`gmx covar`), 2D projection (`gmx anaeig`) onto `PC1` and `PC2` (`68.4%` cumulative variance), and Boltzmann inversion `ΔG(PC1, PC2) = −k_B T ln[P(PC1, PC2) / P_max]` at `300 K` via `plot_250ns_trajectories.py`.
- **Hydrogen Bonds:** Intermolecular donor–acceptor pairs (`≤ 3.5 Å`, `≥ 150°` linear angle / `≤ 30°` donor-H-acceptor deviation) compared strictly on identical timestamps between `Whole TolA ↔ Proticin` and `TolA D3 Core ↔ Proticin` (`plot_hbond_whole_vs_d3.py`).
- **End-State MM-PBSA (`mmpbsa_250ns.in`):** `500` frames across `200.0–250.0 ns` (`startframe = 10000`, `endframe = 12500`, `interval = 5`, `T = 300.0 K`, solute dielectric `ε_in = 2.0`, solvent dielectric `ε_out = 80.0`, ionic strength `0.150 M NaCl`, `fillratio = 4.0`, `radiopt = 0`, `idecomp = 1`) run identically for both `Whole TolA : Proticin` and isolated `TolA Domain 3 Core : Proticin`, alongside `0 ns` (`complex.pdb`) vs. `250 ns` (`complex_250ns.pdb`) heavy-atom salt-bridge verification.
