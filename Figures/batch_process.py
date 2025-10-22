#!/usr/bin/env python
# coding: utf-8

# In[1]:


import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import sys
import argparse


# In[ ]:


from analyze_spinal_cord_merfish import plot_boundary_fit, compute_depths, plot_cells_by_depth, plot_highlighted_types, plot_cell_type_depth_distributions, plot_layer_proportions, plot_expression_vs_depth, differential_expression_by_depth, neighborhood_composition_by_depth, save_depths, fit_northern_boundary, anchor_based_rotation, plot_cells_by_depth_threshold


# In[3]:


def parse_args():
    """
    Parses command line arguments using argparse.

    Sets up argument groups for better organization in the help message:
    - Input/Output: File paths and output naming.
    - Data Columns: Specifying column names in the input H5AD.
    - Boundary Fitting: Parameters controlling how the northern boundary is found and fitted.
    - Boundary Point Filtering: Options for removing outlier boundary points before fitting.
    - Analysis and Plotting: Flags and parameters to control which analyses are run and plotted.

    Returns:
        argparse.Namespace: An object containing the parsed command line arguments accessible
                            as attributes (e.g., args.h5ad_file, args.fit_method).
    """
    parser = argparse.ArgumentParser(
        description="Analyze MERFISH spatial data to calculate cell depth from the northern boundary."
    )

    # Input/Output group
    # io_group = parser.add_argument_group("Input/Output")
    # io_group.add_argument("h5ad_file", help="Path to the input h5ad file.")
    # io_group.add_argument("-o", "--output_prefix", default="MERFISH", help="Prefix for output files.")

    # Data columns group
    col_group = parser.add_argument_group("Data Columns")
    col_group.add_argument("-x", "--x_col", default="center_x", help="Column name for X coordinates.")
    col_group.add_argument("-y", "--y_col", default="center_y", help="Column name for Y coordinates.")
    col_group.add_argument("-ct", "--celltype_col", default="MERFISH cell type annotation", help="Column name for cell type annotations.")

    # Boundary fitting group
    fit_group = parser.add_argument_group("Boundary Fitting")
    fit_group.add_argument("-m", "--meninges_label", default="meninges-1", help="Label for cells used by 'meninges' boundary method.")
    fit_group.add_argument("-b", "--bins", type=int, default=100, help="Number of X-bins for finding northernmost points ('meninges' method).")
    fit_group.add_argument("--method_fit", choices=['polynomial', 'spline', 'ransac'], default='ransac', help="Method for fitting the curve to the identified boundary points.")
    fit_group.add_argument("--poly_degree", type=int, default=2, help="Degree for polynomial or RANSAC fit.")
    fit_group.add_argument("--ransac_threshold", type=float, default=None, help="Maximum residual for RANSAC inlier selection (estimated automatically if None).")
    fit_group.add_argument("--boundary_method", choices=['meninges', 'geometric', 'density'], default='meninges',
                           help="Method to identify the primary boundary points: "
                                "'meninges': Use northernmost cells of type --meninges_label across --bins. "
                                "'geometric': Use vertices from the convex hull of all points, select dorsal edge based on min Y, rotate slice, select points near min rotated Y based on --dorsal_y_tolerance. "
                                "'density': Use vertices from the convex hull of high-density regions (via KDE with --kde_grid_bins, --kde_threshold_percentile), select dorsal edge based on min Y, rotate slice, select points near min rotated Y based on --dorsal_y_tolerance.")
    fit_group.add_argument("--kde_grid_bins", type=int, default=100, help="Grid size (NxN) for KDE evaluation ('density' method).")
    fit_group.add_argument("--kde_threshold_percentile", type=float, default=75.0, help="Density percentile threshold ('density' method). E.g., 75 selects top 25%% density grid points.")
    fit_group.add_argument("--dorsal_y_tolerance", type=float, default=1000.0, help="Y-coord tolerance (microns) below min rotated Y to select dorsal hull vertices ('geometric'/'density' methods).")

    # Filtering group
    filter_group = parser.add_argument_group("Boundary Point Filtering")
    filter_group.add_argument("--method_filter", choices=['none', 'iqr'], default='none', help="Method to filter boundary points before fitting (default: none).")
    filter_group.add_argument("--iqr_factor", type=float, default=0.01, help="Factor for IQR outlier detection (default: 0.01). Used if --method_filter='iqr'.")

    # Analysis/Plotting group
    plot_group = parser.add_argument_group("Analysis and Plotting")
    plot_group.add_argument("--highlight", nargs='+', help="List of cell types to highlight in a separate plot.")
    plot_group.add_argument("--plot_depth_distributions", action='store_true', help="Generate a violin plot of depth distributions for each cell type.")
    plot_group.add_argument("--plot_layer_proportions", action='store_true', help="Generate a stacked bar plot of cell type proportions across depth bins.")
    plot_group.add_argument("--num_depth_bins", type=int, default=10, help="Number of bins to divide the depth into for layering analysis (default: 10).")
    plot_group.add_argument("--plot_expression_vs_depth", action='store_true', help="Plot gene expression vs. depth for specified genes.")
    plot_group.add_argument("--genes", nargs='+', help="List of gene names to plot expression vs. depth.")
    plot_group.add_argument("--expression_celltype", default=None, help="Restrict expression vs. depth plot to this cell type (optional).")
    plot_group.add_argument("--differential_expression", action='store_true', help="Perform differential expression between depth zones for a cell type.")
    plot_group.add_argument("--de_genes", nargs='+', help="Genes to test for differential expression (default: all genes).")
    plot_group.add_argument("--de_celltype", default=None, help="Cell type to restrict DE analysis to (required).")
    plot_group.add_argument("--de_num_zones", type=int, default=2, help="Number of depth zones for DE analysis (default: 2).")
    plot_group.add_argument("--de_plot_top_n", type=int, default=5, help="Number of top DE genes to plot (default: 5).")
    plot_group.add_argument("--neighborhood_analysis", action='store_true', help="Perform neighborhood composition analysis stratified by depth.")
    plot_group.add_argument("--neigh_radius", type=float, default=30.0, help="Neighborhood radius in microns (default: 30).")
    plot_group.add_argument("--neigh_num_bins", type=int, default=5, help="Number of depth bins for neighborhood analysis (default: 5).")

    args, unknown = parser.parse_known_args()

    # Basic validation
    if args.bins <= 0:
        parser.error("Number of bins must be positive.")
    if args.method_fit in ['polynomial', 'ransac'] and args.poly_degree < 1:
        parser.error("Polynomial degree must be at least 1 for polynomial/RANSAC fit.")
    if args.iqr_factor <= 0:
        parser.error("IQR factor must be positive.")
    if args.num_depth_bins <= 0:
        parser.error("Number of depth bins must be positive.")
    if args.boundary_method == 'density':
        if not (0 < args.kde_threshold_percentile < 100):
             parser.error("--kde_threshold_percentile must be between 0 and 100.")
        if args.kde_grid_bins < 10:
             parser.error("--kde_grid_bins must be at least 10.")
    if args.dorsal_y_tolerance < 0:
        parser.error("--dorsal_y_tolerance cannot be negative.")

    return args


# In[4]:


args = parse_args()


# In[5]:


ad = sc.read_h5ad('/maiziezhou_lab2/yunfei/Projects/Spinal_MERFISH/final_version/MERFISH_spinal_cord_resolved_0505.h5ad')


# In[26]:


neurons_to_plot = ['MV-in-Sema5b',
 'MV-ex-Syt2',
 'DH-ex-Grp',
 'DH-ex-Maf/Cpne4',
 'DH-ex-Maf/Cck',
 'DH-in-Cdh3',
 'DH-in-Klhl14',
 'MV-in-Gabra1',
 'DM-ex-Zfhx3',
 'MV-in-Gm26673',
 'DH-in-Rorb',
 'M-ex-Vsx2',
 'MV-in-Esrrb',
 'DH-in-Npy2r',
 'M-in-Tfap2b',
 'MV-ex-Shox2',
 'DH-in-Pdyn/Gal',
 'MV-in-Chrna2',
 'M-ex-Vsx2/Shox2',
 'DH-ex-Gpr83',
 'DH-in-Pdyn',
 'DH-ex-Reln/Nmur2',
 'DH-ex-Reln/Npff',
 'DH-in-Npy',
 'DH-ex-Sox5',
 'DH-ex-Nmu/Tac2',
 'DH-ex-Reln',
 'DH-ex-Prkcg/Nts',
 'DH-ex-Prkcg/Rxfp1',
 'DH-ex-Sox5/Tac1',
 'DH-ex-Cpne4',
 'DH-in-Kcnip2',
 'DH-ex-Tac2',
 'DH-ex-Prkcg/Cck',
 'DH-ex-Maf/Slc17a8',
 'DH-ex-Rreb1',
 'M-ex-Neurod2',
 'VH-in-Chat']


# In[6]:


# 15
inhib_to_plot = ['MV-in-Sema5b',
 'DH-in-Cdh3',
 'DH-in-Klhl14',
 'MV-in-Gabra1',
 'MV-in-Gm26673',
 'DH-in-Rorb',
 'MV-in-Esrrb',
 'DH-in-Npy2r',
 'M-in-Tfap2b',
 'DH-in-Pdyn/Gal',
 'MV-in-Chrna2',
 'DH-in-Pdyn',
 'DH-in-Npy',
 'DH-in-Kcnip2',
 'VH-in-Chat']

# 23
excit_to_plot = [
 'MV-ex-Syt2',
 'DH-ex-Grp',
 'DH-ex-Maf/Cpne4',
 'DH-ex-Maf/Cck',
 'DM-ex-Zfhx3',
 'M-ex-Vsx2',
 'MV-ex-Shox2',
 'M-ex-Vsx2/Shox2',
 'DH-ex-Gpr83',
 'DH-ex-Reln/Nmur2',
 'DH-ex-Reln/Npff',
 'DH-ex-Sox5',
 'DH-ex-Nmu/Tac2',
 'DH-ex-Reln',
 'DH-ex-Prkcg/Nts',
 'DH-ex-Prkcg/Rxfp1',
 'DH-ex-Sox5/Tac1',
 'DH-ex-Cpne4',
 'DH-ex-Tac2',
 'DH-ex-Prkcg/Cck',
 'DH-ex-Maf/Slc17a8',
 'DH-ex-Rreb1',
 'M-ex-Neurod2',]


# In[7]:


print(args)


# In[8]:


df_test = pd.read_csv('/maiziezhou_lab2/yunfei/Projects/Spinal_MERFISH/benbrown/test/F2_subset_fit_surface_coordinate.csv')


# In[9]:


mouse_ids = list(df_test['Custom cell groups'].unique())


# In[10]:


len(mouse_ids)


# In[11]:


ad.obs['Section ID']


# In[ ]:


import os
from tqdm import tqdm

args.method_fit = 'spline'
out_path = '/maiziezhou_lab2/yunfei/Projects/Spinal_MERFISH/benbrown/results' + '_' + args.method_fit
args.boundary_method = 'manual_select'

args.method_filter = 'none'
args.plot_depth_distributions = True

for id_ in tqdm(mouse_ids, desc="Processing mouse IDs"):
    path = os.path.join(out_path, str(id_))
    os.makedirs(path, exist_ok=True)

    args.output_prefix = out_path + '/' + str(id_) + '/' + str(id_)
    adata = ad[ad.obs['Section ID'] == id_].copy()
    df_anchor = df_test[df_test['Custom cell groups'] == id_].copy()

    # Prepare DataFrame
    print("Preparing DataFrame...")
    required_cols = [args.x_col, args.y_col, args.celltype_col]
    if not all(col in adata.obs.columns for col in required_cols):
        raise ValueError(f"adata.obs missing one or more required columns: {required_cols}. Available: {list(adata.obs.columns)}")

    print(required_cols)
    print(adata)
    # Copy only necessary columns to avoid memory issues with large adata.obs
    df = adata.obs[required_cols].copy()
    print(f"Data loaded. DataFrame shape: {df.shape}. Columns: {list(df.columns)}")
    print(f"Using coordinates: x='{args.x_col}', y='{args.y_col}'")
    print(f"Using cell type column: '{args.celltype_col}'")

    # Initialize variables needed later
    hull_obj = None # Can be overall hull or dense hull depending on method
    original_dorsal_edge = None
    rotated_dorsal_edge = None # Used as predefined_points for fit_northern_boundary
    rotation_angle = 0.0
    centroid = None
    x_coord_col_to_use = args.x_col # Default column names
    y_coord_col_to_use = args.y_col
    predefined_points_for_fit = None # Points passed to fit_northern_boundary

    print(args.boundary_method)

    if args.boundary_method == 'manual_select':
        df, df_anchor = anchor_based_rotation(df, df_anchor, anchor_col='anchor')

    # Fit boundary - now uses the list of points from geometric/density
    # The predefined_boundary_points arg now receives multiple points
    boundary_func, orig_boundary_points, final_inlier_points, fit_description, min_fit_x, max_fit_x = fit_northern_boundary(
        df=df,
        celltype_column=args.celltype_col,
        x_col=x_coord_col_to_use,
        y_col=y_coord_col_to_use,
        bins=args.bins,
        meninges_label=args.meninges_label,
        filter_method=args.method_filter,
        iqr_factor=args.iqr_factor,
        fit_method=args.method_fit, # Use the requested fit method
        poly_degree=args.poly_degree, # Use the requested degree
        ransac_threshold=args.ransac_threshold,
        boundary_method=args.boundary_method,
        predefined_boundary_points=predefined_points_for_fit, # Pass the list of points
        boundary_cells=df_anchor
    )

    plot_boundary_fit(df, boundary_func, orig_boundary_points, final_inlier_points,
                        fit_description, x_coord_col_to_use, y_coord_col_to_use, args.output_prefix)

    # Compute depths (using potentially rotated coords)
    # print("df shape:", df.shape)
    # print("df head:\n", df.head())

    # print("boundary_func:", boundary_func)
    # print("x_coord_col_to_use:", x_coord_col_to_use)
    # print("y_coord_col_to_use:", y_coord_col_to_use)
    # print("min_fit_x:", min_fit_x)
    # print("max_fit_x:", max_fit_x)
    df = compute_depths(df, boundary_func, x_coord_col_to_use, y_coord_col_to_use, min_fit_x, max_fit_x)

    # Visualize full map colored by depth (using potentially rotated coords)
    plot_cells_by_depth(df, x_coord_col_to_use, y_coord_col_to_use, args.output_prefix)
    plot_cells_by_depth_threshold(df, x_coord_col_to_use, y_coord_col_to_use, args.output_prefix)

    # Optional: Highlight selected cell types (using potentially rotated coords)
    if args.highlight:
        print(f"Highlighting cell types: {', '.join(args.highlight)}")
        plot_highlighted_types(df, args.highlight, args.celltype_col,
                                x_coord_col_to_use, y_coord_col_to_use, args.output_prefix)
    else:
        print("No cell types specified for highlighting (--highlight). Skipping highlight plot.")

    # Optional: Plot depth distributions per cell type
    if args.plot_depth_distributions:
        plot_cell_type_depth_distributions(df, args.celltype_col, 'depth_from_north', args.output_prefix, celltypes_to_plot=celltypes_to_plot)

    # Optional: Plot layer proportions
    if args.plot_layer_proportions:
        plot_layer_proportions(df, args.celltype_col, 'depth_from_north', args.num_depth_bins, args.output_prefix)

    # Optional: Plot gene expression vs. depth
    if args.plot_expression_vs_depth:
        if not args.genes:
            print("No genes specified for expression vs. depth plot. Use --genes GENE1 GENE2 ...")
        else:
            plot_expression_vs_depth(
                adata, df, args.genes, 'depth_from_north',
                x_coord_col_to_use, y_coord_col_to_use, args.celltype_col,
                args.output_prefix, restrict_celltype=args.expression_celltype
            )

    # Optional: Differential expression by depth
    if args.differential_expression:
        differential_expression_by_depth(
            adata, df, args.celltype_col, 'depth_from_north',
            args.de_genes, args.de_celltype, args.de_num_zones,
            args.output_prefix, plot_top_n=args.de_plot_top_n
        )

    # Optional: Neighborhood analysis by depth
    if args.neighborhood_analysis:
        neighborhood_composition_by_depth(
            df, x_coord_col_to_use, y_coord_col_to_use, args.celltype_col, 'depth_from_north',
            args.neigh_radius, args.neigh_num_bins, args.output_prefix
        )


    # Save depths (save ORIGINAL and ROTATED coords if available)
    cols_to_save = [args.x_col, args.y_col]

    if args.boundary_method in ['geometric', 'density']: # Check if rotation was attempted
        if x_coord_col_to_use in df.columns and y_coord_col_to_use in df.columns:
            cols_to_save.extend([x_coord_col_to_use, y_coord_col_to_use])
        else:
                print(f"Warning: Rotated coordinate columns ('{x_coord_col_to_use}', '{y_coord_col_to_use}') not found in DataFrame for saving.")
    cols_to_save.extend(['depth_from_north', args.celltype_col])
    cols_to_save = list(pd.unique(cols_to_save))
    save_depths(df, cols_to_save, args.output_prefix)


    print("\nAnalysis complete.")


# In[12]:


import os
from tqdm import tqdm

args.method_fit = 'spline'
out_path = '/maiziezhou_lab2/yunfei/Projects/Spinal_MERFISH/benbrown/results' + '_' + args.method_fit
args.boundary_method = 'manual_select'

args.method_filter = 'none'
args.plot_depth_distributions = True


all_dfs = []
for id_ in tqdm(mouse_ids, desc="Processing mouse IDs"):
    path = os.path.join(out_path, str(id_))
    os.makedirs(path, exist_ok=True)

    args.output_prefix = out_path + '/' + str(id_) + '/' + str(id_)
    adata = ad[ad.obs['Section ID'] == id_].copy()
    adata.obs['obs_index'] = adata.obs.index

    df_anchor = df_test[df_test['Custom cell groups'] == id_].copy()

    # Prepare DataFrame
    print("Preparing DataFrame...")
    required_cols = ['obs_index', args.x_col, args.y_col, args.celltype_col]
    if not all(col in adata.obs.columns for col in required_cols):
        raise ValueError(f"adata.obs missing one or more required columns: {required_cols}. Available: {list(adata.obs.columns)}")

    print(required_cols)
    print(adata)
    # Copy only necessary columns to avoid memory issues with large adata.obs
    df = adata.obs[required_cols].copy()
    print(f"Data loaded. DataFrame shape: {df.shape}. Columns: {list(df.columns)}")
    print(f"Using coordinates: x='{args.x_col}', y='{args.y_col}'")
    print(f"Using cell type column: '{args.celltype_col}'")

    # Initialize variables needed later
    hull_obj = None # Can be overall hull or dense hull depending on method
    original_dorsal_edge = None
    rotated_dorsal_edge = None # Used as predefined_points for fit_northern_boundary
    rotation_angle = 0.0
    centroid = None
    x_coord_col_to_use = args.x_col # Default column names
    y_coord_col_to_use = args.y_col
    predefined_points_for_fit = None # Points passed to fit_northern_boundary

    print(args.boundary_method)

    if args.boundary_method == 'manual_select':
        df, df_anchor = anchor_based_rotation(df, df_anchor, anchor_col='anchor')

    # Fit boundary - now uses the list of points from geometric/density
    # The predefined_boundary_points arg now receives multiple points
    boundary_func, orig_boundary_points, final_inlier_points, fit_description, min_fit_x, max_fit_x = fit_northern_boundary(
        df=df,
        celltype_column=args.celltype_col,
        x_col=x_coord_col_to_use,
        y_col=y_coord_col_to_use,
        bins=args.bins,
        meninges_label=args.meninges_label,
        filter_method=args.method_filter,
        iqr_factor=args.iqr_factor,
        fit_method=args.method_fit, # Use the requested fit method
        poly_degree=args.poly_degree, # Use the requested degree
        ransac_threshold=args.ransac_threshold,
        boundary_method=args.boundary_method,
        predefined_boundary_points=predefined_points_for_fit, # Pass the list of points
        boundary_cells=df_anchor
    )

    plot_boundary_fit(df, boundary_func, orig_boundary_points, final_inlier_points,
                        fit_description, x_coord_col_to_use, y_coord_col_to_use, args.output_prefix)

    # Compute depths (using potentially rotated coords)
    # print("df shape:", df.shape)
    # print("df head:\n", df.head())

    # print("boundary_func:", boundary_func)
    # print("x_coord_col_to_use:", x_coord_col_to_use)
    # print("y_coord_col_to_use:", y_coord_col_to_use)
    # print("min_fit_x:", min_fit_x)
    # print("max_fit_x:", max_fit_x)
    df = compute_depths(df, boundary_func, x_coord_col_to_use, y_coord_col_to_use, min_fit_x, max_fit_x)
    df['depth_from_north_norm'] = (df['depth_from_north'] - df['depth_from_north'].min()) / (df['depth_from_north'].max() - df['depth_from_north'].min())
    all_dfs.append(df)
    # print(df)

    # Save depths (save ORIGINAL and ROTATED coords if available)
    cols_to_save = [args.x_col, args.y_col]

    cols_to_save.extend(['depth_from_north', args.celltype_col])
    cols_to_save = list(pd.unique(cols_to_save))
    save_depths(df, cols_to_save, args.output_prefix)


    print("\nAnalysis complete.")


# In[22]:


len(all_dfs)


# In[13]:


# Merge all DataFrames into one
merged_df = pd.concat(all_dfs)
# Optionally save to file
merged_df.to_csv("/maiziezhou_lab2/yunfei/Projects/Spinal_MERFISH/Figures/cell_depth.csv", index=False)


# In[ ]:


import seaborn as sns

def plot_cell_type_depth_violin(df, celltype_col, depth_col, output_prefix, celltypes_to_plot):
    """
    (Analysis 1) Generates a violin plot of depth distributions per cell type.

    Visualizes how different cell types are distributed along the calculated depth
    axis. For each cell type, a violin plot shows the density distribution of its
    `depth_col` values. Quartiles (median, 25th, 75th percentiles) are marked
    within each violin. Cell types are sorted vertically based on their median depth
    for easier comparison of layering.

    Args:
        df (pd.DataFrame): DataFrame containing cell types and calculated depths.
        celltype_col (str): Name of the cell type column.
        depth_col (str): Name of the depth column (e.g., 'depth_from_north').
        output_prefix (str): Prefix for the output plot filename.
        celltypes_to_plot (list, optional): Subset of cell types to include in the plot.
    """
    filename = f"{output_prefix}.depth_distributions.pdf"
    print(f"Plotting cell type depth distributions to {filename}...")
    # print(df)
    # Filter to selected cell types if provided
    # if celltypes_to_plot is not None:
    dft = df[df[celltype_col].isin(celltypes_to_plot)].copy()
    # Drop rows where depth_col is NaN
    dft = dft.dropna(subset=[depth_col])

    # Recompute celltypes with actual data present
    actual_celltypes = dft[celltype_col].unique()
    celltypes_to_plot_filtered = [ct for ct in celltypes_to_plot if ct in actual_celltypes]

    # Sort by median depth (only for available types)
    median_depths = dft.groupby(celltype_col, observed=False)[depth_col].median().sort_values()
    sorted_celltypes = [ct for ct in median_depths.index.tolist() if ct in celltypes_to_plot_filtered]

    # Determine figure size
    n_types = len(sorted_celltypes)
    fig_height = max(6, n_types * 0.4)
    plt.figure(figsize=(10, fig_height))

    # Plot
    sns.violinplot(
        y=celltype_col,
        x=depth_col,
        data=dft,
        order=sorted_celltypes,
        palette='BuPu',
        inner='quartile',
        density_norm='width', cut=0
        )

    # plt.title('Depth Distribution by Cell Type')
    plt.xlabel(f'{depth_col.replace("_", " ").capitalize()} (μm)')
    plt.ylabel('Cell Type')
    plt.grid(axis='x', linestyle='--', alpha=0.6)
    plt.tight_layout()
    plt.savefig(filename, dpi=300)
    plt.close()
    print("Depth distribution plot saved.")


# In[31]:


# Visualize full map colored by depth (using potentially rotated coords)
plot_cell_type_depth_violin(merged_df, args.celltype_col, 'depth_from_north_norm', '/maiziezhou_lab2/yunfei/Projects/Spinal_MERFISH/benbrown/test/all_norm', celltypes_to_plot=neurons_to_plot)

