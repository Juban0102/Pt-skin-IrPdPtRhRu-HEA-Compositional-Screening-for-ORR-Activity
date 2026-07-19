# Pt-skin IrPdPtRhRu HEA Compositional Screening for ORR Activity

[![DOI](https://img.shields.io/badge/DOI-10.1088%2F1742--6596%2F3268%2F1%2F012025-blue)](https://doi.org/10.1088/1742-6596/3268/1/012025)

**Executive Summary:** This repository implements the computational framework of Aliman *et al.* (2026) for screening Pt-skin oxygen reduction reaction (ORR) electrocatalysts supported on an IrPdPtRhRu high-entropy alloy (HEA) subsurface. The study uses density functional theory (DFT) data and a linear-regression machine learning (ML) model to predict *O and *OH binding energies, which serve as ORR activity descriptors. A high-throughput surrogate surface (96×96×5 sites) is then explored to compute ORR activity scores via microkinetic models. The results identify Pt- and Rh-rich subsurface compositions (5–35% range) as optimal, with minimal Pd and moderate Ru. This README provides context (ORR, HEAs, Pt-skin concept), installation and usage instructions, data and methods summaries, and guidance on reproducing key figures. It also covers contribution guidelines, citation, licensing, testing/CI suggestions, and future work. 

## Motivation and Scientific Context

- **Oxygen Reduction Reaction (ORR):** ORR is the cathode reaction in fuel cells and is often rate-limiting due to sluggish kinetics. Catalysts (typically Pt-based) are needed to accelerate ORR. Binding energies of oxygenated intermediates (*O, *OH) are known descriptors of ORR activity (cf. *volcano plots* in electrocatalysis).

- **High-Entropy Alloys (HEAs):** HEA catalysts contain five or more principal elements in near-equimolar proportions. They offer a **vast composition space** for optimization. HEAs have *highly tunable compositions*, complex electronic structures, and abundant active sites, which can enhance catalytic performance. However, their complexity poses challenges for theory and screening. The IrPdPtRhRu HEA (five noble metals) is known to form an fcc solid solution and is a promising support for ORR.

- **Pt-skin Concept:** A “Pt-skin” model places a pure Pt layer (or two) on top of an alloy substrate. This isolates Pt surface chemistry while allowing the subsurface alloy composition to tune electronic (ligand) and strain effects separately. Pt-skin surfaces often show enhanced ORR activity due to optimal binding energies. In this work, the top layer is Pt, and the subsurface layers are random solid-solution IrPdPtRhRu.

- **ML-Assisted Screening:** The study combines *ab initio* DFT data with a simple zone-based multiple linear regression model. This ML model, trained on DFT binding energies (*O, *OH) for 80 slab configurations (3×3×5 Pt-skin slabs, *O/*OH on-top and hollow sites), is used to rapidly predict adsorption on a large surrogate surface (>9000 sites). This accelerates exploration of ~1600 alloy compositions (each Pt, Ir, Pd, Rh, Ru from 5–35%) under ORR conditions. 

*Sources:* The ORR context and HEA advantages are discussed in reviews. The Pt-skin strategy and ML screening approach are introduced in Aliman *et al.*.

## Publication and Repository

This code implements the workflow of **Aliman *et al.* (2026)**, *“Computational Screening of Pt-Skin ORR Electrocatalyst Supported by Random Solid-Solution PtPdRhIrRu Alloy”*. The paper (J. Phys.: Conf. Ser. **3268**, 012025, DOI:10.1088/1742-6596/3268/1/012025) is open-access under CC BY 4.0. The repository contains scripts to reproduce the main analyses and figures of that work. Throughout this README, we reference relevant parts of the paper, e.g., the abstract and methods, and link to the published article. 

## Installation

- **Platform:** The code is platform-independent Python, but tested on Linux (Ubuntu 20.04/22.04). (Quantum Espresso was run on a Linux cluster.) Windows users may need to adjust paths or use WSL.

- **Requirements:**  
  - **Python 3.8+** (we recommend 3.9 or higher).  
  - **Key Python libraries:** `numpy`, `scipy`, `pandas`, `scikit-learn`, `matplotlib`, and optionally `ase` or `pymatgen` for handling atomic structures. Install via `pip install -r requirements.txt` or using Conda (`conda env create -f environment.yml`).  
  - **Quantum Espresso (QE):** Required **only if** one wants to *re-run DFT* calculations. (This repo provides precomputed DFT results.) Use QE v6.x or newer with RPBE pseudopotentials and D3 corrections.  
  - **OS Assumptions:** Linux/macOS recommended. Windows users should ensure Linux-compatible tools (e.g., via WSL) for QE and Python.

- **Setup Example:**  
  ```bash
  # Create environment
  conda create -n HEA-ORR python=3.9
  conda activate HEA-ORR
  pip install numpy scipy pandas scikit-learn matplotlib ase
  ```

*(If dependencies differ from standard packaging, list them here. For example, `scikit-learn>=1.0`).*

## Usage

The repository provides scripts (in `scripts/` or `src/`) and notebooks for each major step. Here are example usage patterns:

1. **Training the ML Model:**  
   The script `train_model.py` (or `scripts/train_model.py`) reads the DFT adsorption energies and fits the zone-based linear regression.  
   ```bash
   python train_model.py --data data/dft_adsorption.csv --output model_weights.npy
   ```  
   This produces model parameters (`model_weights.npy`) as in eqn. (1) of the paper.

2. **Generating a Surrogate Surface:**  
   The script `build_surrogate.py` constructs the 96×96×5 Pt-skin slab (randomly assigned subsurface atoms) as described.  
   ```bash
   python build_surrogate.py --size 96 --layers 5 --composition Pt35,Ir20,Rh35,Pd5,Ru5
   ```  
   *(Example: specifying at% of subsurface elements)*.  

3. **Predicting Adsorption Energies:**  
   Use the trained model to predict *O and *OH energies on all sites of the surrogate:  
   ```bash
   python predict_adsorption.py --model model_weights.npy --surrogate surrogate_structure.xyz
   ```  
   Outputs CSV files with predicted ∆E_O and ∆E_OH for each site.

4. **Computing ORR Activity:**  
   The script `compute_activity.py` uses the predicted energies, optimal descriptors (∆E_opt = 0.1 eV for *OH, 0.2 eV for *O) and the kinetic model (Eqs. 2–3 in the paper) to calculate site-wise activity and total current density.  
   ```bash
   python compute_activity.py --adsorption predicted_energies.csv --temperature 298.15 --potential 0.82
   ```  
   This produces ORR activity scores per site and net activity after blocking factors.

5. **Screening Compositions:**  
   To reproduce Fig.3 (activity heatmaps), one can loop over compositions:  
   ```bash
   python screen_compositions.py --elements Pt,Ir,Pd,Rh,Ru --min 5 --max 35 --step 5
   ```  
   This generates heatmap data (ORR activity vs Pt fraction and one other metal fraction).  

6. **Plotting Results:**  
   Notebooks or scripts (e.g. `plot_results.py`) generate figures similar to Figs.1–3 of the paper: parity plots, binding distributions, and activity heatmaps. For example:  
   ```bash
   python plot_results.py --input results/activity_data.csv --figure output/heatmap.png
   ```  
   Check available notebooks (`notebooks/`) for step-by-step examples.  

Each script should have a `--help` flag for details. Adjust input file paths as needed.

## Repository Structure

The project is organized as follows:

| Path                      | Description                                                      |
|---------------------------|------------------------------------------------------------------|
| `data/`                   | **DFT data and surface structures**. Contains adsorption energies and atomic configurations used for training (e.g. `dft_adsorption.csv`). Large raw DFT outputs are not included (see Data section). |
| `scripts/` (or `src/`)    | **Analysis scripts**. Python code for model training (`train_model.py`), predictions (`predict_adsorption.py`), ORR calculation (`compute_activity.py`), screening loop (`screen_compositions.py`), and plotting (`plot_results.py`). |
| `notebooks/`              | Jupyter notebooks with illustrative workflows and analysis for reproducing figures. |
| `results/`                | Generated output figures and data (e.g. activity heatmaps, binding energy plots) by running the scripts. |
| `requirements.txt`        | Python dependencies. (`numpy`, `scipy`, `pandas`, `scikit-learn`, `matplotlib`, `ase`, etc.) |
| `environment.yml`         | (Optional) Conda environment file with pinned versions.          |
| `README.md`               | This README (project overview and instructions).                |
| `LICENSE`                 | *(Not provided by default.)* See License section below.          |

For example, `data/dft_adsorption.csv` might have columns `[configuration, site_index, E_O, E_OH]` from QE calculations. The `scripts/` folder should contain well-documented code; key script names are indicated above. 

## Data Description

- **DFT Calculations:** The training dataset was generated by *ab initio* DFT (Quantum Espresso) for 80 distinct Pt-skin slab configurations. Each slab is 3×3×5 (111) layers, Pt-skin surface on random Ir/Pd/Pt/Rh/Ru subsurface. *O (top sites) and *OH (hollow sites) adsorption energies were computed (using RPBE+D3) and stored. If replicating DFT: use pure Pt lattice constant, fix bottom 2 layers, relax *O/*OH on top layer. We do *not* provide the raw QE files (too large); instead, use the processed CSV in `data/`.

- **Training Data:** The file `data/dft_adsorption.csv` (or similar) contains the 80 entries × 3 sites each × 2 adsorbates = 480 data points (213 *OH and 157 *O as reported – the difference is from sampling details). Each entry has the alloy subsurface composition (atomic counts per zone), site descriptor fingerprints, and DFT ∆E (*O/*OH). This is used to train the linear model.

- **Surrogate & Predictions:** The surrogate 96×96×5 surface is constructed algorithmically; its predicted energies (and final activity data) are output to files in `results/` or `data/`. These can be large (∼9000 sites), so they may be saved in compressed CSV or NumPy formats.

- **External Data:** No external large datasets are needed beyond the above. If implementing full DFT, pseudopotentials (e.g. from PSLibrary) and *PW input decks* would be required. (Refer to QE documentation for specifics.)

## Methods Summary

The computational workflow (Fig. below) involves the following steps:

```mermaid
flowchart LR
    DFT[DFT Calculations] --> ML[Train ML Model]
    ML --> SUR[Construct Surrogate Surface]
    SUR --> ADS[Predict Adsorption Energies]
    ADS --> ORR[Compute ORR Activity]
    ORR --> SCREEN[Screen Compositions]
```

- **DFT (Quantum Espresso):**  
  - Code: QE (v6.x) with PAW/RPBE functional + Grimme D3 dispersion.  
  - Model: fcc(111) 3×3×5 slab; Pt(111) lattice constant fixed.  
  - Pt-skin slab: Top 1–2 layers pure Pt, subsurface layers have random Ir/Pd/Pt/Rh/Ru.  
  - Relaxation: Bottom 2 layers fixed; all else relaxed.  
  - Adsorbates: *O on top sites, *OH on fcc hollow sites.  
  - Data: 80 random subsurface configurations, 3 sites each, for both *O and *OH.

- **Machine Learning Model:**  
  - Approach: *Zone-based multiple linear regression*. The slab is divided into atomic “zones” (e.g., first-shell neighbors, etc.), and each zone’s composition contributes additively to ∆E.  
  - Training: Fit linear coefficients to map zone fingerprints (atomic counts) to ∆E. This yields model parameters (Eqn.1 in paper).  
  - Performance: Cross-validation MAE ~0.03–0.05 eV for both *OH and *O (well within the 0.1 eV design threshold).

- **Strain Correction:** The lattice was fixed to Pt so ligand effects dominate. A *linear* strain correction (≈–0.03 eV/% for *OH, –0.06 eV/% for *O) is applied to approximate relaxations, following literature. 

- **Surrogate Surface Generation:**  
  - Construct a large periodic Pt(111) slab (96×96 surface cells, 5 layers) with specified atomic fractions of Ir/Pd/Pt/Rh/Ru in the second layer (random solid solution).  
  - This surface has >9000 distinct binding sites.

- **Prediction & Screening:**  
  - Use the ML model to predict ∆E_O and ∆E_OH at each site of the surrogate, applying strain corrections.  
  - Compute ORR activity score *j* at each site using the Sabatier-type descriptor model (optimal ∆E) and the Koutecký–Levich relation (Eqs.2–3).  
  - Account for adsorbate blocking between *O/*OH.  
  - Aggregate activity across all sites to get a total current density for each alloy composition.  
  - Repeat for all compositions (5–35% each element, sum≈100%).

- **Analysis:**  
  - Identify trends: The code can classify sites by dominant subsurface element to analyze local effects (as in Fig.2 of paper).  
  - Plot collapsed heatmaps of activity vs. composition (as in Fig.3) with and without strain effects.

Each of these steps corresponds to scripts or notebook cells in the repo. The workflow figure above is a high-level summary; see comments in `scripts/` for details.

## Results Summary

Key findings (to be reproduced with this code) include:

- **ML Model Performance:** The linear regression achieves very low errors: *OH MAE ≈0.03 eV, *O MAE ≈0.05 eV, which validates the additive zone approach. Parity plots (Fig.1 in paper) should match published performance.

- **Adsorption Trends:** Non-Pt subsurface elements generally *weaken* binding relative to Pt(111) (ligand effect). The predicted ∆E distributions cluster around the equimolar region used for training.

- **Active Compositions:** Compositional screening (5–35%) finds that **Pt- and Rh-rich subsurfaces** yield the highest ORR activities, with low Pd and moderate Ru fractions. This agrees with prior noble-metal HEA studies.

- **Descriptor Consistency:** The *O/*OH binding trends obey d-band theory (weaker adsorption on late metals), giving physical confidence.

- **Figures:** The repo should reproduce the main figures from the paper:  
  - *Fig.1:* Model parity and feature space (requires the training set and predictions).  
  - *Fig.2:* Violin plots of ∆E distributions by subsurface element.  
  - *Fig.3:* Collapsed heatmaps of ORR activity vs composition, with/without strain.

These results demonstrate the framework’s ability to screen HEA electrocatalysts and identify promising alloy compositions. Detailed numerical values (e.g. coefficients) are in the code output.

## Reproducing Results & Figures

To reproduce the main results:

1. **Model Training:** Run `train_model.py` to fit the regression on DFT data. Verify output MAEs are similar to [paper] values.

2. **Surrogate Prediction:** Run the surrogate construction and prediction scripts for each composition of interest. Store the predicted ∆E values.

3. **Activity Calculation:** Use `compute_activity.py` on predicted data to get total current *j* for each composition.

4. **Figure Generation:** Use `plot_results.py` or notebooks to generate plots. For example, to get the *activity heatmap* (resembling Fig.3 of the paper):  
   ```bash
   python screen_compositions.py --elements Pt,Ir,Pd,Rh,Ru --min 5 --max 35 --step 5 --output results/activity_heatmap.csv
   python plot_results.py --type heatmap --input results/activity_heatmap.csv --figure figs/heatmap.png
   ```  

(These commands are illustrative; actual script names/flags should match the code provided.)

**Figure: Computational Workflow**  
The following Mermaid diagram summarizes the workflow:

```mermaid
flowchart LR
    DFT[DFT Calculations\n(Quantum Espresso)] --> ML[Zone-based ML Model\n(Linear Regression)]
    ML --> SUR[Build 96×96×5 Pt-skin\nSurrogate Surface]
    SUR --> ADS[Predict *O/*OH Adsorption Energies]
    ADS --> ORR[Compute ORR Activity\n(Kinetic Model)]
    ORR --> SCREEN[Screen Compositions\n(~1600 alloys)]
```

Each arrow corresponds to one or more scripts in the repository, as detailed above.

## Contribution Guidelines

Contributions are welcome! Although this is research code, you can contribute by:

- **Reporting issues or suggestions:** Use GitHub Issues for questions, bug reports, or feature requests (e.g. improvements to the ML model or new analysis).
- **Code contributions:** Fork and submit pull requests. Please follow a consistent style (PEP8) and include tests if adding functionality.
- **Data:** If you generate additional DFT data (e.g. more adsorbates or facets), include it in a new data folder with clear documentation.
- **Documentation:** Corrections or clarifications to this README or added examples in notebooks are appreciated.

Please include a clear description of your changes and ensure code runs (see Testing/CI below). 

### Citation

If you use this code or data, cite the original paper and, if applicable, the repository. Suggested citations:

- **Journal Article:**  
  Aliman *et al.*, *J. Phys.: Conf. Ser.* **3268**, 012025 (2026). DOI: 10.1088/1742-6596/3268/1/012025.  
- **Repository:**  
  *Pt-skin IrPdPtRhRu HEA ORR Screening*, GitHub repository (2026). DOI/URL pending.

For example, in BibTeX:
```bibtex
@article{Aliman2026PtSkin,
  title = {Computational Screening of Pt-Skin Oxygen Reduction Reaction Electrocatalyst Supported by Random Solid-Solution {PtPdPtRhRu} Alloy},
  author = {J. M. Aliman and J. L. P. Ebaya and K. J. Bongabong and D. C. Domato and G. Chan and L. C. C. Ambolode II},
  journal = {J. Phys.: Conf. Ser.},
  year = {2026},
  volume = {3268},
  pages = {012025},
  doi = {10.1088/1742-6596/3268/1/012025}
}
```

*(If a DOI for this repo is issued (e.g. via Zenodo), include it here.)*

### License

*No license file is included by default.* This means the code is “All rights reserved” until a license is chosen. We **recommend** adding a permissive license for broader use, such as MIT or Apache 2.0. For now:

```
**License:** None (All rights reserved). Consider adding MIT or Apache 2.0.
```

## Testing and Continuous Integration

Currently, there are no automated tests. For robustness, consider:

- **Unit Tests:** Use `pytest` to test critical functions (e.g. adsorption predictor, activity calculator). Include tests in a `tests/` directory.
- **CI Pipeline:** Configure GitHub Actions (or Travis CI) to run tests on each commit. Badges can be added at top of README:
  - Build status (GitHub Actions).
  - Code coverage (Coveralls or Codecov).
  - Python version badge.
  - License badge (once a license is chosen).

For example, a GitHub Actions workflow (`.github/workflows/python-app.yml`) could:
  - Install dependencies (`requirements.txt`).
  - Run `pytest`.
  - Lint code with `flake8`.

## Troubleshooting & FAQ

- **Q:** *“I’m missing some data files.”*  
  **A:** Ensure `data/dft_adsorption.csv` (or equivalent) is present. If not, you may need to run the DFT generation step (not automated here) or request the author. The scripts assume the processed CSV is available.

- **Q:** *“The ML model errors are high (MAE >0.1 eV).”*  
  **A:** Confirm you are using the correct training set and zone definitions. The reported errors are ~0.03–0.05 eV. Also check that your `train_model.py` implementation includes the third-layer descriptors (important for Pt-skin).

- **Q:** *“Plotting scripts fail due to library issues.”*  
  **A:** Ensure all Python dependencies are installed. The plotting uses Matplotlib (version ≥3.0). Install any missing packages via pip or conda.

- **Q:** *“How to adjust element fractions?”*  
  **A:** In `screen_compositions.py`, the default loop is 5–35% in 5% steps (as in the paper). Modify `--min`, `--max`, or steps as needed. All fractions should be integer multiples of the step.

- **Q:** *“I get discrepancies with the paper’s figures.”*  
  **A:** Small differences may arise from random initial seeds or rounding. Ensure you apply the strain correction as stated and use the same U=0.82 V, T=298 K.

## Future Work and Extensions

Possible directions to extend this project:

- **Include strain explicitly:** The current workflow applies a *linear strain correction*. A full *strained slab* dataset could be computed to refine this effect.

- **Other adsorbates:** Extend to *OOH, *H, etc., for more comprehensive ORR modeling.

- **Advanced ML:** Replace linear regression with more powerful ML (e.g. neural nets or Gaussian processes) to capture nonlinearity or interactions.

- **Larger composition space:** Expand beyond 5–35% range, or include other noble metals (e.g. Ag, Au).

- **Different facets:** Analyze Pt-skin on (100) or (110) facets of HEAs.

- **Experimental validation:** Use findings to guide synthesis of Pt-coated HEA nanoparticles and test ORR activity in the lab.

- **Integration with databases:** Link to computational materials databases (e.g. The Materials Project) for automated DFT structure generation.

- **Automated CI updates:** Set up GitHub Actions to re-run key analyses (or plots) on every push, ensuring the results are always up-to-date.

These ideas could be issues or feature requests in the repository.

---

**References:** This README is based on Aliman *et al.* and contextual sources. For implementation details and validation, see the cited paper and references within.