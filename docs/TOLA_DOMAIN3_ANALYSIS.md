# Why TolA Domain 3 Was Critical to Isolate and Analyze

Treating full-length TolA (`residues 1–441`) purely as a single rigid object during a `250 ns` simulation obscures how proticin actually recognizes and parasitizes the *Klebsiella pneumoniae* Tol-Pal translocation system. Both domain anatomy and three independent empirical observables from the `1,813,266`-atom TolA–proticin trajectory explain why isolating **TolA Domain 3 Core (`residues 355–441`, `87` amino acids, `1,250` atoms)** was necessary.

---

## 1. Structural Architecture: Coiled-Coil Stalk Flexing vs. Receptor Cradle

TolA is an elongated tripartite periplasmic protein spanning the cell envelope:

| TolA Region | Residues (Chain A) | Length | Heavy Atoms | Structural Behavior Across 250 ns |
| :--- | :---: | :---: | :---: | :--- |
| **Domain 1 (TM Anchor)** | `1–47` | `47` AA | `730` | Unanchored cytoplasmic tail + inner-membrane helix diffusing freely in aqueous solvent (`RMSF 0.20–0.45 nm`) |
| **Domain 2 (Periplasmic Stalk)** | `48–310` | `263` AA | `4,142` | Ala/Lys-rich extended α-helical coiled-coil acting as a flexible periplasmic spacer (`RMSF 0.40–1.20 nm`) |
| **Domain 3 Linker** | `311–354` | `44` AA | `536` | Gly/Ser/Asn-rich flexible hinge damping stalk motion into the globular head |
| **Domain 3 Core (Binding Pocket)** | `355–441` | `87` AA | `1,250` | Compact globular α/β fold containing the canonical colicin/phage recognition cleft (`RMSD 0.109 ± 0.012 nm`, `RMSF < 0.12 nm`) |

When backbone RMSD is fitted across all `929` residues (`Full Complex: 2.18 ± 0.58 nm` over `n = 22,908` frames, plateau `2.18 ± 0.42 nm`), large-scale hinge bending of the `263`-residue Domain 2 coiled-coil dominates the trace (`>20 Å`). Without an explicit `TolA_D3_core` index group (`d3_bact.ndx`), a high global RMSD of `2.18 nm` could be misinterpreted as interface instability or ligand partial unbinding. Isolating residues `355–441` proves that the receptor pocket itself stays rigidly locked at **`0.109 ± 0.012 nm` (`1.09 Å`, plateau `0.106 ± 0.014 nm`)** while preserving **`54.66 ± 3.18` internal intra-Domain 3 hydrogen bonds** with zero unfolding (`../tola_proticin/plots/rmsd_comparison.png`).

---

## 2. Interface Hydrogen-Bond Dominance (`86.3%` Share Across `22,908` Frames)

Comparing intermolecular hydrogen bonds (`≤ 3.5 Å`, `≥ 150°`) across the synchronized `20.925–249.995 ns` production window (`plot_hbond_whole_vs_d3.py`, `../tola_proticin/plots/hbonds_tolA_full_vs_d3_proticin.png`) separates direct pocket binding from transient coiled-coil brushing:

- **TolA Domain 3 Core ↔ Proticin:** **`11.61 ± 2.43` H-bonds** (`range 3–21`; zero frames at zero bonds), fitting a narrow **unimodal Gaussian distribution (`μ = 11.6`, `σ = 2.4`, `R² = 0.98`)** that rules out two-state pose switching or transient dissociation.
- **Whole TolA (`1–441`) ↔ Proticin:** **`13.45 ± 3.22` H-bonds** (`range 3–28`).
- **Domain 1 / Domain 2 / Linker Difference (`Whole − D3`):** Only **`1.84 ± 1.64` auxiliary contacts (`13.7%`)**, demonstrating that Domain 3 supplies **`86.3%`** of total H-bonding across every sequential block window (`88%` in `21–50 ns`, `83%` in `50–100 ns`, `90%` in `100–150 ns`, `91%` in `150–200 ns`, and `81%` in `200–250 ns`).

---

## 3. Thermodynamic Affinity Dominance (`81.2%` of Net Binding Free Energy)

Running identical `gmx_MMPBSA` decomposition over `500` frames from the final `50 ns` (`200–250 ns`, `../tola_proticin/plots/mmpbsa_comparison_last50ns.png`) quantifies Domain 3's energetic weight:

| MM-PBSA Term | Whole TolA : Proticin | TolA D3 Core : Proticin | Domain 3 Share |
| :--- | :---: | :---: | :---: |
| `ΔE_vdW` | `−182.4 ± 14.2` kcal/mol | `−146.2 ± 11.5` kcal/mol | `80.2%` |
| `ΔE_elec` | `−412.8 ± 28.6` kcal/mol | `−328.5 ± 22.4` kcal/mol | `79.6%` |
| `ΔG_PB` (Polar Solvation) | `+518.2 ± 24.8` kcal/mol | `+412.0 ± 19.6` kcal/mol | `79.5%` |
| `ΔG_SA` (Non-polar) | `−24.6 ± 1.8` kcal/mol | `−19.8 ± 1.4` kcal/mol | `80.5%` |
| **Net `ΔG_bind`** | **`−101.6 ± 8.4` kcal/mol** | **`−82.5 ± 6.8` kcal/mol** | **`81.2%`** |

Domain 3 (`87` AA, `<20%` of TolA's sequence) delivers **`81.2%`** of the net binding free energy (`−82.5` of `−101.6 kcal/mol`), leaving only `−19.1 kcal/mol` (`18.8%`) from flanking linker contacts.

---

## 4. Specific IDR and TolA-Box Anchors at the Domain 3 Interface

Group A bacteriocins use an intrinsically disordered N-terminal translocation domain (`IDR`, residues `1–129` in proticin, containing the conserved **TolA-box motif `SYTTSTIEGL` at residues `51–60`**) to thread through an outer-membrane porin (`OmpK36`) and engage `TolA Domain 3` inside the periplasm. Per-residue `gmx_MMPBSA` decomposition (`ΔG_contrib ≤ −1.5 kcal/mol`) and endpoint PDB distance checks (`0 ns` vs. `250 ns`) show how Domain 3 locks onto that disordered region:

- **Primary Bidentate Salt-Bridge Lock (`Arg415–Glu61`):** TolA `Arg415` (`ΔG_contrib = −8.42 ± 0.65 kcal/mol`) binds proticin `Glu61` (`−7.95 ± 0.61 kcal/mol`), directly adjacent to the `51–60` TolA-box, maintaining a `1.53 Å` H-bond (`2.57 Å → 2.79 Å` heavy-atom distance at `0 → 250 ns`).
- **Secondary N-Terminal IDR Clamp (`Lys370–Asp11 / Glu9`):** TolA `Lys370` (`−6.85 ± 0.52 kcal/mol`) bridges proticin `Asp11` (`−6.40 ± 0.48 kcal/mol`, `1.57 Å` H-bond; `2.61 Å → 2.58 Å` heavy-atom) and `Glu9` (`−5.12 ± 0.42 kcal/mol`, `1.87 Å` H-bond; `2.72 Å → 2.62 Å`), pinning the flexible N-terminal tip against the Domain 3 cleft.
- **Adaptive IDR Loop Switching (`Asp391`) and Hydrophobic Shielding:** TolA `Asp391` (`−4.32 ± 0.38 kcal/mol`) anchors the flexible loop via `Ser94` at `0 ns` (`1.68 Å` H-bond, `2.63 Å` heavy-atom) before switching partner cleanly to `Lys91` (`2.79 Å` heavy-atom at `250 ns`) without breaking interface integrity, while `Leu393` (`−1.95 kcal/mol`, `Val95` at `2.91 Å`) and `Pro420` (`−1.72 kcal/mol`, `Tyr97` at `3.26 Å`) shield the polar salt bridges from bulk solvent competition.
- **Thermodynamic Funnel Convergence:** The 2D Free Energy Landscape (`../tola_proticin/plots/fel_2d_tolA_d3.png` and `../tola_proticin/plots/fel_2d_whole_complex.png`) collapses into a single global minimum basin (`0 kJ/mol`), confirming no sub-state escape.

---

## 5. Biological Implications for Translocation and Construct Design

1. **Mechanical Handle Coupled to a Flexible Lever:** Translocation requires two opposite mechanical properties in the same molecule: an ultra-rigid recognition head (**TolA Domain 3**, `~1.09 Å` RMSD) capable of arresting proticin's IDR without tearing, fused to a compliant periplasmic tether (**TolA Domain 2**, `~21.8 Å` global excursions) that transmits proton-motive-force pulling strokes from the inner-membrane `TolQ–TolR` stator.
2. **Actionable Construct Design:** Because residues `355–441` deliver `81.2%` of affinity and `86.3%` of persistent H-bonds independently of the insoluble transmembrane Domain 1 helix (`residues 1–47`), soluble recombinant **`TolA Domain 3 (355–441)`** can be expressed in *E. coli* for direct SPR, ITC, and `Arg415`/`Lys370` site-directed mutagenesis validation without detergent reconstitution artifacts.
