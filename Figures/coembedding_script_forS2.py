#!/usr/bin/env python
# coding: utf-8

# In[1]:


import os
import shutil
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

import anndata
import scanpy as sc
sc.settings.n_jobs = 56
sc.settings.set_figure_params(dpi=180, dpi_save=300, frameon=False, figsize=(6, 6), fontsize=12, facecolor='white')

import ALLCools
from ALLCools.integration.seurat_class import SeuratIntegration


# In[2]:


# Load the datasets
adata_seq = sc.read_h5ad('/maiziezhou_lab/yunfei/Projects/merfish_mouse_spinalcord/scRef/GSM3017261_150000_CNS_nuclei_p11_all.h5ad')
# adata_seq.X = adata_seq.X.toarray()

adata_merfish = sc.read_h5ad('/maiziezhou_lab2/yunfei/Projects/Spinal_MERFISH/final_version/MERFISH_spinal_cord_resolved0408.h5ad')
# adata_merfish = adata_concat.copy()


# In[3]:


common_genes = set(adata_seq.var.index).intersection(set(adata_merfish.var.index))


# In[4]:


adata_seq = adata_seq[:, list(common_genes)]
adata_merfish = adata_merfish[:, list(common_genes)]


# In[5]:


import numpy as np
import scipy.sparse

# Function to check NaN and Inf in AnnData.X
def check_nan_inf(adata, name):
    if scipy.sparse.issparse(adata.X):
        X = adata.X.toarray()  # Convert sparse matrix to dense array
    else:
        X = adata.X

    print(f"{name} NaN count:", np.isnan(X).sum())
    print(f"{name} Inf count:", np.isinf(X).sum())

# Check for NaN or Inf in adata_seq
check_nan_inf(adata_seq, "adata_seq")

# Check for NaN or Inf in adata_merfish
check_nan_inf(adata_merfish, "adata_merfish")


# In[6]:


sc.pp.normalize_total(adata_seq, target_sum=1000)
sc.pp.log1p(adata_seq)
sc.pp.scale(adata_seq)

sc.pp.normalize_total(adata_merfish, target_sum=1000)
sc.pp.log1p(adata_merfish)
sc.pp.scale(adata_merfish)


# In[7]:


# Merge categories: 'Unassigned' and 'Unresolved' into 'Unassigned/Unresolved'
adata_seq.obs['spinal_cluster_assignment'] = adata_seq.obs['spinal_cluster_assignment'].replace({
    '2 Unassigned': 'Unassigned/Unresolved',
    '3 Unassigned': 'Unassigned/Unresolved',
    '32 Unresolved': 'Unassigned/Unresolved',
    '33 Unresolved': 'Unassigned/Unresolved',
    'NA': 'Unassigned/Unresolved'
})

# Filter out rows where 'spinal_cluster_assignment' is 'Unassigned/Unresolved'
adata_seq = adata_seq[adata_seq.obs['spinal_cluster_assignment'] != 'Unassigned/Unresolved']


# In[8]:


# df = pd.read_csv('/maiziezhou_lab2/yunfei/Projects/Spinal_MERFISH/SingleR_label_transfer/MERFISH_snRNAP11Spine_transferred_label.csv', index_col=0)

# # MERFISH = sc.read_h5ad('/maiziezhou_lab2/yunfei/Projects/Spinal_MERFISH/temp/MERFISH_spinal_cord_resolved.h5ad')

# adata_merfish.obs['celltype_SingleR_GSM3017621'] = df['pruned.labels'].tolist()


# In[9]:


# Define the merging rules

# Astrocyte, Endothelial, Ependymal, Excitatory, Inhibitory, Microglia, Motoneuron, VLMC, Oligo lineage


merge_dict = {
    'Astrocyte': ['4 Astroctye - Unassigned', '5 Astrocyte - Gfap', '6 Astrocyte - Slc7a10', '7 Astro - Svep1'],
    'Oligo lineage': ['11 Oligo Mature', '12 Oligodendroctye Myelinating', '14 Committed Oligodendroctye Precursor Cells', '13 OPC'],
    # 'Oligodendrocytes': ['11 Oligo Mature', '12 Oligodendroctye Myelinating'],
    # 'Oligodendrocyte Precursor Cells': ['14 Committed Oligodendroctye Precursor Cells'],
    # 'Oligodendrocyte Progenitor Cells': ['13 OPC'],
    'Ependymal': ['1 Epyndemal'],
    'Endothelial': ['8 Endothelial'],
    'VLMC': ['9 VLMC'],
    'Microglia': ['10 Microglia'],
    'Excitatory': ['43 Excitatory 14', '41 Excitatory 12', '37 Excitatory 8', '28 Excitatory 1', 
                           '44 Excitatory 15', '38 Excitatory 9', '42 Excitatory 13', '29 Excitatory 2', 
                           '31 Excitatory 4', '39 Excitatory 10', '35 Excitatory 6', '34 Excitatory 5', 
                           '36 Excitatory 7', '30 Excitatory 3'],
    'Inhibitory': ['21 Inhibitory 4', '19 Inhibitory 2', '24 Inhibitory 7', '23 Inhibitory 6', 
                           '22 Inhibitory 5', '26 Inhibitory 9', '20 Inhibitory 3', '18 Inhibitory 1', 
                           '25 Inhibitory 8', '27 Inhibitory 10'],
    'Motorneuron': ['17 Gamma motor neurons', '16 Alpha motor neurons'],
    'not interested': ['15 Cerebrospinal Fluid-Contacting Neurons (CSF-cNs)']
}

# Define the merging rules explicitly
merge_dict_merfish = {
    'Astrocyte': ['astrocyte-1', 'astrocyte-2'],
    'Oligo lineage': ['oligodendrocyte-1', 'oligodendrocyte-2', 'oligodendrocyte precursor cell', 'oligodendrocyte progenitor-1', 'oligodendrocyte progenitor-2'],
    # 'Oligodendrocytes': ['oligodendrocyte-1', 'oligodendrocyte-2'],
    # 'Oligodendrocyte Precursor Cells': ['oligodendrocyte precursor cell'],
    # 'Oligodendrocyte Progenitor Cells': ['oligodendrocyte progenitor-1', 'oligodendrocyte progenitor-2'],
    'Ependymal': ['ependymal'],
    'Endothelial': ['endothelial', 'pericyte'],
    'VLMC': ['meninges-1', 'meninges-2', 'meninges-3'],
    'Microglia': ['microglia'],
    'Motorneuron': ['alpha motoneuron', 'gamma motoneuron'], # v1
    # 'Excitatory': ['Excitatory neurons'],
    # 'Inhibitory': ['Inhibitory neurons'],
    # 'Motor neurons': ['alpha motoneuron', 'gamma motoneuron', ], # v2
    'not interested': ['Schwann cell','peripheral glia','visceral motoneuron','cholinergic interneuron', 'beta motoneuron']
}


# In[ ]:


# Reverse mapping for lookup
flat_mapping_merfish = {subtype: main_type for main_type, subtypes in merge_dict_merfish.items() for subtype in subtypes}

def map_merfish(cell_type):
    """Function to map MERFISH cell types based on predefined rules."""
    if '-ex' in cell_type:
        return 'Excitatory'
    elif '-in' in cell_type:
        return 'Inhibitory'
    return flat_mapping_merfish.get(cell_type, cell_type)  # Default: keep original if not in mapping


# adata_ = MERFISH

# Apply mapping
adata_merfish.obs['Merged MERFISH annotation'] = adata_merfish.obs['MERFISH cell type annotation'].apply(map_merfish)

flat_mapping = {subtype: main_type for main_type, subtypes in merge_dict.items() for subtype in subtypes}

# adata_merfish.obs['Merged Transferred Labels'] = adata_merfish.obs['celltype_SingleR_GSM3017621'].replace(flat_mapping)
adata_seq.obs['Merged spinal_cluster_assignment'] = adata_seq.obs['spinal_cluster_assignment'].replace(flat_mapping)


adata_merfish = adata_merfish[adata_merfish.obs['Merged MERFISH annotation'] != 'not interested']
adata_seq = adata_seq[adata_seq.obs['Merged spinal_cluster_assignment'] != 'not interested']


# In[11]:


adata_seq.obs['Merged spinal_cluster_assignment'].unique()


# In[12]:


adata_merfish.obs['Merged MERFISH annotation'].unique()


# # coembedding

# In[13]:


# Merge the datasets
adata_merge = adata_seq.concatenate(adata_merfish,
                                    batch_categories=['seq', 'merfish'],
                                    batch_key='modality',
                                    index_unique=None)


# In[14]:


import scanpy.external as sce

# %%time
# Get the significant PCs
n_pcs = 20
sc.tl.pca(adata_merge, svd_solver='arpack', n_comps=n_pcs)

sce.pp.harmony_integrate(adata_merge, 'modality')


# In[15]:


adata_list = [adata_merge[adata_merge.obs['modality'] == 'seq'],
              adata_merge[adata_merge.obs['modality'] == 'merfish']
             ]


# In[16]:


get_ipython().run_cell_magic('time', '', "# Find the integration anchors\nintegrator = SeuratIntegration()\nintegrator.find_anchor(adata_list,\n                       k_local=None,\n                       key_local='X_pca_harmony', #  X_pca_harmony X_pca\n                       k_anchor=5,\n                       key_anchor='X',\n                       dim_red='cca',\n                       max_cc_cells=9633,  #  9633\n                       k_score=30,\n                       k_filter=None, #why?\n                       scale1=False,\n                       scale2=False,\n                       n_components=n_pcs,\n                       n_features=200,\n                       alignments=[[[0], [1]]])\n")


# In[17]:


get_ipython().run_cell_magic('time', '', "\n# Correct the PCs using the integration anchors\ncorrected = integrator.integrate(key_correct='X_pca_harmony', #  X_pca_harmony X_pca\n                                 row_normalize=True,\n                                 n_components=n_pcs,\n                                 k_weight=100,\n                                 sd=1,\n                                 alignments=[[[0], [1]]])\n\nadata_merge.obsm['X_pca_integrate'] = np.concatenate(corrected)\n")


# In[18]:


# Calculate KNN using the integrated PCs
sc.pp.neighbors(adata_merge, use_rep='X_pca_integrate')

# Compute UMAP for the merged dataset
sc.tl.umap(adata_merge, min_dist=0.5)


# In[33]:


get_ipython().run_cell_magic('time', '', '\nimport os\nimport matplotlib.pyplot as plt\nimport scanpy as sc\n\nplt.rcParams[\'pdf.fonttype\'] = 42\nplt.rcParams[\'ps.fonttype\'] = 42\n\n# Compute UMAP for the merged dataset\n# sc.tl.umap(adata_merge, min_dist=0.5)\n\n# Define a custom color palette for modalities\ncustom_palette = {"seq": "orange", "merfish": "blue"}\n\n# Plotting subfigures\nfig, axes = plt.subplots(1, 3, figsize=(18, 6), dpi=300)\n\n# 1. Plot for all modalities with seq cells on top of merfish\nadata_merfish_only = adata_merge[adata_merge.obs[\'modality\'] == \'merfish\']\n\n# Set a random seed for reproducibility (optional)\nnp.random.seed(42)\n\n# Randomly select 9,658 cell indices\nsubset_indices = np.random.choice(adata_merfish_only.n_obs, 9658, replace=False)\n\n# Subset the AnnData object\nadata_merfish_subset = adata_merfish_only[subset_indices].copy()\n\nadata_seq_only = adata_merge[adata_merge.obs[\'modality\'] == \'seq\']\n\nsc.pl.umap(\n    adata_merfish_subset,\n    color=\'modality\',\n    palette=custom_palette,  # Use custom colors\n    size=8,  # Smaller size for merfish\n    show=False,\n    ax=axes[0],\n    title="All Modalities",\n)\n\nsc.pl.umap(\n    adata_seq_only,\n    color=\'modality\',\n    palette=custom_palette,  # Use custom colors\n    size=8,  # Larger size for seq\n    show=False,\n    ax=axes[0],\n    title="All Modalities",\n)\n\n# 2. Filter the dataset for seq modality and plot\nsc.pl.umap(\n    adata_seq_only,\n    color=\'modality\',\n    palette=custom_palette,  # Use custom colors\n    show=False,\n    ax=axes[1],\n    title="scRNA-seq",\n)\n\n# 3. Filter the dataset for merfish modality and plot\nsc.pl.umap(\n    adata_merfish_subset,\n    color=\'modality\',\n    palette=custom_palette,  # Use custom colors\n    show=False,\n    ax=axes[2],\n    title="Merfish Modality Only",\n)\n\n\n# Adjust layout and save the figure\nplt.tight_layout()\noutput_path = os.path.join(\'/maiziezhou_lab2/yunfei/Projects/Spinal_MERFISH/Figures\', \'Suppl2b.pdf\')\nos.makedirs(os.path.dirname(output_path), exist_ok=True)\nplt.savefig(output_path)\nplt.show()\n')


# In[20]:


adata_seq_only = adata_merge[adata_merge.obs['modality'] == 'seq']


# In[21]:


adata_merfish_only = adata_merge[adata_merge.obs['modality'] == 'merfish']


# In[22]:


adata_merfish_only.obs['Merged MERFISH annotation'].unique()


# In[38]:


hex_colors = tab10_palette.as_hex()


# In[ ]:


print(hex_colors)

# #ffb70e


# In[42]:


import scanpy as sc
import seaborn as sns
import matplotlib.pyplot as plt
import os

# Define the ordered list of cell types
cell_types = [
    'Astrocyte', 'Oligo lineage', 'Ependymal', 'Endothelial',
    'VLMC', 'Microglia', 'Excitatory',
    'Inhibitory', 'Motorneuron'
]

# Generate colors from tab10 colormap in the same order
# tab10_palette = sns.color_palette("tab10", n_colors=len(cell_types))

tab10_palette = ['#1f77b4', '#ffb70e', '#2ca02c', '#d62728', '#9467bd', '#8c564b', '#e377c2', '#7f7f7f', '#bcbd22']
color_dict = dict(zip(cell_types, tab10_palette))

# Ensure the column values are categorical and ordered
adata_seq_only.obs['Merged spinal_cluster_assignment'] = (
    adata_seq_only.obs['Merged spinal_cluster_assignment']
    .astype(pd.CategoricalDtype(categories=cell_types, ordered=True))
)

# Plot with custom palette
sc.pl.umap(
    adata_seq_only,
    color='Merged spinal_cluster_assignment',
    show=False,
    title="Cell Types (snRNA-seq)",
    palette=color_dict,
    size=10
)

# Adjust figure layout and save
fig = plt.gcf()
fig.set_size_inches(5, 4)
plt.tight_layout()
output_path = os.path.join('/maiziezhou_lab2/yunfei/Projects/Spinal_MERFISH/Figures', 'Suppl2c-1.pdf')
os.makedirs(os.path.dirname(output_path), exist_ok=True)
plt.savefig(output_path)
plt.show()


# In[43]:


import seaborn as sns

# Define the ordered list of cell types
cell_types = [
    'Astrocyte', 'Oligo lineage', 'Ependymal', 'Endothelial',
    'VLMC', 'Microglia', 'Excitatory',
    'Inhibitory', 'Motorneuron'
]

# Generate colors from tab10 colormap in the same order
# tab10_palette = sns.color_palette("tab10", n_colors=len(cell_types))
tab10_palette = ['#1f77b4', '#ffb70e', '#2ca02c', '#d62728', '#9467bd', '#8c564b', '#e377c2', '#7f7f7f', '#bcbd22']
color_dict = dict(zip(cell_types, tab10_palette))

# Ensure the column values are categorical and ordered
adata_merfish_only.obs['Merged MERFISH annotation'] = (
    adata_merfish_only.obs['Merged MERFISH annotation']
    .astype(pd.CategoricalDtype(categories=cell_types, ordered=True))
)

# Randomly select 9,658 cell indices
subset_indices = np.random.choice(adata_merfish_only.n_obs, 9658, replace=False)

# Subset the AnnData object
adata_merfish_subset = adata_merfish_only[subset_indices].copy()

# Apply the custom palette
sc.pl.umap(
    adata_merfish_subset,
    color='Merged MERFISH annotation',
    show=False,
    title="Cell Types (MERFISH)",
    palette=color_dict,
    size=10
)

# Adjust the overall layout and display
fig = plt.gcf()  # Get the current figure
fig.set_size_inches(5, 4)  # Set the figure size explicitly
plt.tight_layout()
output_path = os.path.join('/maiziezhou_lab2/yunfei/Projects/Spinal_MERFISH/Figures', 'Suppl2c-2.pdf')
os.makedirs(os.path.dirname(output_path), exist_ok=True)
plt.savefig(output_path)
plt.show()


# In[25]:


# ####### Not used



# import seaborn as sns

# # # Define the ordered list of cell types
# # cell_types = [
# #     'Astrocytes', 'Oligo lineage', 'Ependymal cells', 'Endothelial cells',
# #     'Vascular leptomeningeal cells', 'Microglia', 'Excitatory neurons',
# #     'Inhibitory neurons', 'Motor neurons'
# # ]

# # # Generate colors from tab10 colormap in the same order
# # tab10_palette = sns.color_palette("tab10", n_colors=len(cell_types))
# # color_dict = dict(zip(cell_types, tab10_palette))

# # # Ensure the column values are categorical and ordered
# # adata_merfish_only.obs['Merged Transferred Labels'] = (
# #     adata_merfish_only.obs['Merged Transferred Labels']
# #     .astype(pd.CategoricalDtype(categories=cell_types, ordered=True))
# # )

# # Apply the custom palette
# sc.pl.umap(
#     adata_merfish_subset,
#     color='Merged Transferred Labels',
#     show=False,
#     title="Cell Types (MERFISH Modality Transferred)",
#     palette=color_dict,
# )

# # Adjust the overall layout and display
# fig = plt.gcf()  # Get the current figure
# fig.set_size_inches(6, 4)  # Set the figure size explicitly
# plt.tight_layout()
# output_path = os.path.join(workspace_path, 'umap_combined.png')
# os.makedirs(os.path.dirname(output_path), exist_ok=True)
# # plt.savefig(output_path)
# plt.show()

