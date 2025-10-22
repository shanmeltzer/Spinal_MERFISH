# Spatial transcriptomics uncovers the organization of mouse spinal cord and neuronal subtypes regulating neuropathic pain

## 📖 Introduction
The spinal cord integrates diverse somatosensory inputs and coordinates motor outputs through anatomically and functionally segregated circuits. To decode the cellular and circuit organization of such diverse somatosensory and motor functions, we employed spatially resolved single-cell transcriptomic profile of the adult mouse spinal cord. Our results revealed the distinct laminar distributions of spinal cord neurons and non-neuronal cells and distinct regional and sex-specific enrichment of cell subtypes, alluding to the subregion and sex-specificity of several spinal cord functions. We uncovered unique cell-cell communication through ligand-receptor interactions, including neuropeptide and neurotransmitters. Finally, we identified distinct neuronal cell types underlying neuropathic pain, a major healthcare challenge with insufficient molecular understanding. Collectively, this comprehensive molecular and cellular map will facilitate the decoding of the molecular, cellular, and circuit mechanisms underlying somatosensory and motor functions in the spinal cord in health and disease.


<p align="center">
  <img src="figures/background.png" width="700" alt="Spinal MERFISH Overview">
  <br>
  <em>Figure 1. Overview of the Spinal_MERFISH analysis pipeline and spatial mapping workflow.</em>
</p>

---

## 👩‍🔬 Authors
Qimeng Wang 1, 5, Yunfei Hu 2, 5, Yuling Zhu 3, Gautham Chelliah 1, Melissa Sobanko 1, Jing Peng 4, Brianna Sanchez 4, Maizie Zhou 2, 3, David D. Ginty 4, Shan Meltzer 1, 6
 
1. Department of Pharmacology, Vanderbilt University, Nashville, TN 37240, USA
2. Department of Computer Science, Vanderbilt University, Nashville, TN 37235, USA
3. Department of Biomedical Engineering, Vanderbilt University, Nashville, TN 37235, USA
4. Department of Neurobiology, Howard Hughes Medical Institute, Harvard Medical School, MA 02115, USA
5. These authors contributed equally
6. Lead contact

---

## 🧾 Citation
If you use this repository or methods in your research, please cite:  

> **Qimeng Wang et al.**, *Spatial transcriptomics uncovers the organization of mouse spinal cord and neuronal subtypes regulating neuropathic pain*, (2025).  
> [DOI link or bioRxiv preprint if available]

**BibTeX:**
```bibtex
@article{yourkey2025,
  title   = {Spatial transcriptomics uncovers the organization of mouse spinal cord and neuronal subtypes regulating neuropathic pain},
  author  = {Your Name and ...},
  journal = {Journal/Preprint Server},
  year    = {2025},
  doi     = {10.xxxx/xxxxx}
}
```

<!-- ---

## 🧩 Repository Structure
```
Spinal_MERFISH/
│
├── curation.ipynb               # Leiden cluster index → cell-type substitution
├── first_round_clustering.ipynb # First-round Leiden clustering (14 clusters)
├── figures/                     # All analysis figures and plots
├── data/                        # Processed data (cell metadata, expression matrices)
├── scripts/                     # Utilities for QC, visualization, and analysis
└── README.md                    # You are here
``` -->

<!-- ---

## 🔁 Figure Reproducibility Links
| Figure | Description | Notebook / Script |
|--------|--------------|------------------|
| **Fig. 1** | MERFISH workflow overview | `figures/intro_figure.png` |
| **Fig. 2** | 1st round Leiden clustering (14 clusters) | `first_round_clustering.ipynb` |
| **Fig. 3** | Cluster → cell-type substitution | `curation.ipynb` |
| **Fig. 4** | Spatial domain annotation | `scripts/spatial_annotation.ipynb` |
| **Fig. 5** | Gene expression heatmap | `scripts/gene_expression_heatmap.ipynb` |

--- -->

## 🧰 Requirements
- Python ≥ 3.9  
- Scanpy ≥ 1.9  
- NumPy, Pandas, Matplotlib, Seaborn  
- leidenalg  
- (Optional) JupyterLab for interactive analysis  

To install dependencies:
```bash
pip install -r requirements.txt
```

<!-- ---

## 🚀 Quick Start
```bash
# Clone this repository
git clone https://github.com/yourusername/Spinal_MERFISH.git
cd Spinal_MERFISH

# Launch the first-round clustering notebook
jupyter notebook first_round_clustering.ipynb
``` -->

---

## 📬 Contact
For questions, please reach out to Correspondence: **shan.meltzer@vanderbilt.edu** and **david_ginty@hms.harvard.edu** or open an issue on GitHub.
