# Spatial transcriptomics uncovers the organization of mouse spinal cord and neuronal subtypes regulating neuropathic pain

## 📖 Introduction
The spinal cord integrates diverse somatosensory inputs and coordinates motor outputs through anatomically and functionally segregated circuits. To decode the cellular and circuit organization of such diverse somatosensory and motor functions, we employed spatially resolved single-cell transcriptomic profile of the adult mouse spinal cord. Our results revealed the distinct laminar distributions of spinal cord neurons and non-neuronal cells and distinct regional and sex-specific enrichment of cell subtypes, alluding to the subregion and sex-specificity of several spinal cord functions. We uncovered unique cell-cell communication through ligand-receptor interactions, including neuropeptide and neurotransmitters. Finally, we identified distinct neuronal cell types underlying neuropathic pain, a major healthcare challenge with insufficient molecular understanding. Collectively, this comprehensive molecular and cellular map will facilitate the decoding of the molecular, cellular, and circuit mechanisms underlying somatosensory and motor functions in the spinal cord in health and disease.


<p align="center">
  <img src="figures/background.png" width="700" alt="Spinal MERFISH Overview">
  <br>
  <em>Figure 1. Overview of the Spinal_MERFISH analysis pipeline and spatial mapping workflow.</em>
</p>

---




## 🔁 Figure Reproducibility Links

| Figure | Description | Notebook / Script |
|--------|--------------|------------------|
| **Fig. 1** | Clustering | `Figures/MainFigure1.ipynb` |
| **Fig. 2** | Spatial Distribution | `Figures/MainFigure2_HeatMap.ipynb` |
| **Fig. 3** | Sex Comparison | - |
| **Fig. 4** | Cell-cell Proximity | `Figures/MainFigure4.ipynb` |
| **Fig. 5** | Cell-cell Communication | `Figures/MainFigure5.ipynb` |
| **Fig. 6** | SNI Comparison | - |
| **Suppl. Fig. 1** | Additional QC and cluster validation | `Figures/Supplementary1.ipynb` |
| **Suppl. Fig. 2** | Extended co-embedding and confusion-matrix analyses | `Figures/Supplementary2.ipynb` |
| **Suppl. Fig. 2** | Supporting code for Supplementary 2 co-embedding | `Figures/coembedding_script_forS2.ipynb` |
| **Suppl. Fig. 2** | Generation of confusion-matrix plots | `Figures/Supp2_generate_confusinomat.ipynb` |
| **Suppl. Fig. 3** | Composition | `Figures/Supplementary3.ipynb` |
| **Suppl. Fig. 4** | Correlation | `Figures/Supplementary4.ipynb` |
| **Suppl. Fig. 5** | Additional Cell-cell Communication | `Figures/Supplementary5.ipynb` |
| **Suppl. Fig. 6** | Non-neuron Cell-cell Communication | `Figures/Supplementary6.ipynb` |


## 🧰 Requirements
- Python ≥ 3.9  
- Scanpy ≥ 1.9  
- NumPy, Pandas, Matplotlib, Seaborn  
- leidenalg  
- JupyterLab for interactive analysis  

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

---

## 📬 Contact
For questions, please reach out to Correspondence: **shan.meltzer@vanderbilt.edu** and **david_ginty@hms.harvard.edu** or open an issue on GitHub.
