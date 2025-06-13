#!/usr/bin/env python3

"""
analyze_spinal_cord_merfish.py

Description:
This script analyzes 2D spatial transcriptomics data (specifically MERFISH, but
adaptable) stored in an H5AD file. It calculates the depth of each cell relative
to a fitted boundary representing the 'northern' perimeter of the tissue slice.
This normalization helps compare spatial relationships across different slices
with varying coordinates and shapes.

The script first identifies the dorsal boundary using one of three methods:
- 'meninges': Uses the northernmost cells of a specified type (e.g., meninges)
  across X-axis bins. Requires the boundary cell type to be present. Note that
  this method does not rotate the tissue, so the boundary points are in the
  original coordinate system. This method is also sensitive to the input 
  slice orientation, so it is best to use this method on slices that are
  already mostly horizontal.
- 'geometric': Computes the convex hull of all cells, identifies the edge likely
  representing the dorsal surface based on minimum average Y, and rotates the
  tissue so this edge is horizontal (aligned to the positive X-axis). Selects
  multiple points along this edge using a tolerance. Similar to the 'meninges'
  method, this method does not rotate the tissue, so the boundary points are
  in the original coordinate system. This method is also sensitive to the input
  slice orientation, so it is best to use this method on slices that are
  already mostly horizontal.
- 'density': Computes a 2D kernel density estimate (KDE) of cell locations,
  finds the convex hull of the highest density regions, identifies the likely
  dorsal edge from this dense hull, and rotates the tissue so this edge is
  horizontal (aligned to the negative X-axis). Selects multiple points along
  this edge using a tolerance. This is the most general method, but it does
  not quite match the level of precision of the meninges method.

After rotation (if applicable), it fits a curve (polynomial, spline, or RANSAC)
to the identified boundary points. It then calculates the depth of each cell
relative to this fitted boundary.

The script includes options for:
- Defining the cell type used for the 'meninges' boundary method.
- Choosing the method for fitting the boundary curve.
- Optionally filtering outlier points before fitting (e.g., using IQR).
- Calculating cell depths relative to the fitted boundary.
- Generating plots to visualize the identified boundary, the fit, and cell depths.
- Saving the calculated depths along with original/rotated coordinates and types.

Analysis Modules Included:
1.  Depth Distribution Analysis: Visualize how different cell types are distributed
    along the calculated depth axis using violin plots.
2.  Layered Structure Analysis: Examine changes in cell type proportions across
    discrete depth bins using stacked bar plots.
3.  Gene Expression vs. Depth: Investigate correlations between the expression
    of specific genes and cell depth, optionally within a selected cell type.
4.  Differential Expression by Depth Zones: Identify genes that are differentially
    expressed between superficial and deep zones for a specified cell type.
5.  Neighborhood Analysis by Depth: Analyze the average cell type composition
    of local neighborhoods, stratified by depth bins.

Author: Benjamin P. Brown, MD, PhD
Date: 2025-04-26

Modified: Yunfei Hu
Date: 2025-04-29
"""

import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import sys
import argparse
import scipy.interpolate
from sklearn.preprocessing import PolynomialFeatures
from sklearn.linear_model import RANSACRegressor, LinearRegression
import seaborn as sns
from scipy.stats import mannwhitneyu, gaussian_kde
from scipy.spatial import cKDTree, ConvexHull
plt.rcParams["pdf.fonttype"] = 42

def filter_boundary_points_iqr(x_points, y_points, iqr_factor):
    """
    Filters potential boundary points using the Interquartile Range (IQR) method.

    This function identifies and removes boundary points that are likely outliers,
    specifically those positioned much deeper (higher Y value, assuming inverted axis)
    than the majority of boundary points. It calculates the first (Q1) and third (Q3)
    quartiles of the Y-coordinates. The Interquartile Range (IQR = Q3 - Q1) is computed.
    Points with a Y-coordinate greater than Q3 + (iqr_factor * IQR) are considered
    outliers and removed.

    Args:
        x_points (np.ndarray): X-coordinates of the potential boundary points.
        y_points (np.ndarray): Y-coordinates of the potential boundary points.
        iqr_factor (float): The multiplier for the IQR used to define the outlier
                            threshold. A smaller value leads to more aggressive filtering.

    Returns:
        tuple[np.ndarray, np.ndarray]: A tuple containing the filtered X and Y coordinates,
                                       excluding the identified outliers.
    """
    if len(y_points) < 4: # Need enough points for quartiles
        print("Warning: Too few points to apply IQR filter reliably. Skipping.")
        return x_points, y_points

    # Calculate quartiles
    q1, q3 = np.percentile(y_points, [25, 75])
    iqr_val = q3 - q1

    # Define upper bound (remove points significantly below the main cluster)
    # Y increases downwards, so larger Y is lower/deeper.
    upper_bound = q3 + iqr_factor * iqr_val

    # Create mask to identify points to remove
    mask = y_points <= upper_bound
    num_removed = len(y_points) - np.sum(mask)

    # Print diagnostics if any points were removed
    if num_removed > 0:
        print(f"IQR Filter: Removed {num_removed} outlier point(s) with Y > {upper_bound:.2f} (Q3={q3:.2f}, IQR={iqr_val:.2f})")
    else:
        print("IQR Filter: No outliers detected.")

    return x_points[mask], y_points[mask]

# yunfei 5.13
def anchor_based_rotation(df, df_anchor, x_col='center_x', y_col='center_y', anchor_col='anchor'):
    # Use labeled anchors
    left_anchor = df_anchor[df_anchor[anchor_col] == 0].iloc[0]
    right_anchor = df_anchor[df_anchor[anchor_col] == 1].iloc[0]

    # Get coordinates
    x1, y1 = left_anchor[x_col], left_anchor[y_col]
    x2, y2 = right_anchor[x_col], right_anchor[y_col]

    # Compute angle to rotate so the line (left -> right anchor) is horizontal
    angle = -np.arctan2(y2 - y1, x2 - x1)  # negative to rotate clockwise

    # Create rotation matrix
    cos_theta, sin_theta = np.cos(angle), np.sin(angle)
    R = np.array([[cos_theta, -sin_theta],
                  [sin_theta,  cos_theta]])

    # Center for rotation: we use the midpoint of the two anchor points
    cx, cy = (x1 + x2) / 2, (y1 + y2) / 2

    def rotate_df(input_df):
        coords = input_df[[x_col, y_col]].values
        # Translate to origin
        coords -= np.array([cx, cy])
        # Apply rotation
        rotated = coords @ R.T
        # Translate back
        rotated += np.array([cx, cy])
        rotated_df = input_df.copy()
        rotated_df[[x_col, y_col]] = rotated
        return rotated_df

    # Rotate both dataframes
    df_rotated = rotate_df(df)
    df_anchor_rotated = rotate_df(df_anchor)

    # wont have effect
    min_y = df_anchor_rotated[y_col].min()
    delta_y = min_y - df_anchor_rotated[y_col].mean()
    df_rotated[y_col] += delta_y
    df_anchor_rotated[y_col] += delta_y

    return df_rotated, df_anchor_rotated


def fit_northern_boundary(df, celltype_column, x_col, y_col, bins, meninges_label,
                          filter_method, iqr_factor,
                          fit_method, poly_degree, ransac_threshold,
                          boundary_method='meninges',
                          predefined_boundary_points=None,
                          boundary_cells=None):
    """
    Identifies initial boundary points using the chosen method and fits a curve.

    - If `boundary_method` == 'meninges': Finds boundary points by selecting the northernmost
      cell within each X-axis bin for cells matching `meninges_label`.
    - If `boundary_method` is 'geometric' or 'density': Uses the `predefined_boundary_points`
      array (expected to be multiple points along the identified dorsal edge, usually derived
      from a rotated convex hull or dense hull).
    - If `boundary_method` is 'density': Uses the `predefined_boundary_points` array derived
      from the convex hull of high-density regions, after rotation.

    After obtaining initial points, it optionally applies filtering (`filter_method`) and then
    fits a curve using the specified `fit_method`. Special handling exists for spline fitting
    with duplicate X-coordinates (averages Y) and fallback to linear interpolation if too few
    points are available for the chosen spline/polynomial degree.

    Args:
        df (pd.DataFrame): DataFrame with cell coordinates and types.
        celltype_column (str): Column name for cell type annotations.
        x_col (str): Column name for X-coordinates (potentially rotated).
        y_col (str): Column name for Y-coordinates (potentially rotated).
        bins (int): Number of bins along the X-axis for finding northernmost points
                    (only used for 'meninges' method).
        meninges_label (str): Cell type label for identifying potential boundary cells
                             (only used for 'meninges' method).
        filter_method (str): Method for filtering initial boundary points ('none', 'iqr').
                             Applied before fitting.
        iqr_factor (float): IQR factor if using 'iqr' filter.
        fit_method (str): Curve fitting method ('polynomial', 'spline', 'ransac').
        poly_degree (int): Polynomial degree if using 'polynomial' or 'ransac'.
        ransac_threshold (float or None): RANSAC residual threshold. If None, it's estimated.
        boundary_method (str): Method used to find initial points ('meninges', 'geometric', 'density').
        predefined_boundary_points (np.ndarray | None): (N, 2) array of potentially rotated
                                      boundary points provided by 'geometric' or 'density' methods.
                                      N >= 2 expected.

    Returns:
        tuple: Contains:
            - callable: The fitted boundary function (predicts Y for a given X).
            - tuple[np.ndarray, np.ndarray]: Original boundary points found/provided (X, Y).
            - tuple[np.ndarray, np.ndarray]: Final points used in the fit (inliers) (X, Y).
            - str: Description of the fit method and parameters used.
            - float: Minimum X value of the final fitted points range (used for clamping).
            - float: Maximum X value of the final fitted points range (used for clamping).
    """
    boundary_points_orig = None
    orig_upper_x, orig_upper_y = None, None

    if boundary_method == 'meninges':
        print(f"Finding northern boundary using '{meninges_label}' cells...")
        meninges_cells = df[df[celltype_column] == meninges_label]
        if meninges_cells.empty:
            raise ValueError(f"Boundary method is 'meninges' but no cells found with label '{meninges_label}'.")
        min_x_data, max_x_data = meninges_cells[x_col].min(), meninges_cells[x_col].max()
        bin_edges = np.linspace(min_x_data, max_x_data, bins + 1)
        _orig_x, _orig_y = [], []
        for i in range(len(bin_edges) - 1):
            bin_data = meninges_cells[(meninges_cells[x_col] >= bin_edges[i]) & (meninges_cells[x_col] < bin_edges[i+1])]
            if not bin_data.empty:
                northern_idx = bin_data[y_col].idxmin()
                _orig_x.append(bin_data.loc[northern_idx, x_col])
                _orig_y.append(bin_data.loc[northern_idx, y_col])
        if not _orig_x: raise ValueError("Meninges method: No boundary points found in any bin.")
        orig_upper_x, orig_upper_y = np.array(_orig_x), np.array(_orig_y)
        boundary_points_orig = (orig_upper_x, orig_upper_y)
    
    # 5.13 yunfei added
    elif boundary_method == 'manual_select':
        # assert boundary_cells != None

        print(f"Finding boundary using anchoring cells...")
        meninges_cells = boundary_cells
        if meninges_cells.empty:
            raise ValueError(f"Boundary method is 'manual_select' but no anchoring cells provided.")
        min_x_data, max_x_data = meninges_cells[x_col].min(), meninges_cells[x_col].max()
        bin_edges = np.linspace(min_x_data, max_x_data, bins + 1)
        _orig_x, _orig_y = [], []
        for i in range(len(bin_edges) - 1):
            bin_data = meninges_cells[(meninges_cells[x_col] >= bin_edges[i]) & (meninges_cells[x_col] < bin_edges[i+1])]
            if not bin_data.empty:
                northern_idx = bin_data[y_col].idxmin()
                _orig_x.append(bin_data.loc[northern_idx, x_col])
                _orig_y.append(bin_data.loc[northern_idx, y_col])
        if not _orig_x: raise ValueError("Meninges method: No boundary points found in any bin.")
        orig_upper_x, orig_upper_y = np.array(_orig_x), np.array(_orig_y)
        boundary_points_orig = (orig_upper_x, orig_upper_y)

    elif boundary_method in ['geometric', 'density']:
        print(f"Using predefined boundary points from '{boundary_method}' method...")
        if predefined_boundary_points is None:
             raise ValueError(f"Boundary method is '{boundary_method}' but no predefined points were provided.")
        if len(predefined_boundary_points) < 2:
             raise ValueError(f"{boundary_method.capitalize()} method requires at least 2 predefined boundary points, found {len(predefined_boundary_points)}.")

        orig_upper_x = predefined_boundary_points[:, 0]
        orig_upper_y = predefined_boundary_points[:, 1]
        boundary_points_orig = (orig_upper_x, orig_upper_y)

    else:
        raise ValueError(f"Unknown boundary_method: {boundary_method}")

    # Apply Pre-filtering (Optional)
    filtered_x, filtered_y = orig_upper_x, orig_upper_y
    if filter_method == 'iqr':
        print(f"Applying {filter_method.upper()} filter (factor={iqr_factor})...")
        filtered_x, filtered_y = filter_boundary_points_iqr(orig_upper_x, orig_upper_y, iqr_factor)
        if len(filtered_x) == 0:
             raise ValueError("IQR filter removed all boundary points. Check data or filter settings.")
    elif filter_method != 'none':
        print(f"Warning: Unknown filter_method '{filter_method}'. No filtering applied.")

    # Prepare points for fitting
    if len(filtered_x) == 0:
         raise ValueError("No boundary points left after filtering.")

    # Combine x and y for easier processing
    points = pd.DataFrame({'x': filtered_x, 'y': filtered_y})

    # Sort primarily by x, then optionally by y (doesn't strictly matter for averaging)
    points_sorted = points.sort_values(by='x').reset_index(drop=True)

    # Check if spline method requires handling duplicates
    if fit_method == 'spline':
        # Group by x and average y for duplicates. Keep unique x's as is.
        points_unique_x = points_sorted.groupby('x', as_index=False).agg({'y': 'mean'})
        # Ensure the result is sorted by x again (groupby might not preserve order perfectly)
        points_unique_x = points_unique_x.sort_values(by='x')

        if len(points_unique_x) < len(points_sorted):
             print(f"  Handling {len(points_sorted) - len(points_unique_x)} duplicate X-coordinate(s) by averaging Y values for spline fit.")

        fit_x_final = points_unique_x['x'].values
        fit_y_final = points_unique_x['y'].values
    else:
        # For polynomial/RANSAC, simple sorting is usually sufficient, duplicates are handled by the fit method.
        fit_x_final = points_sorted['x'].values
        fit_y_final = points_sorted['y'].values

    # Check if we still have enough points after handling duplicates
    if len(fit_x_final) < 2:
        raise ValueError(f"Need at least 2 unique X points for fitting, found {len(fit_x_final)} after handling duplicates.")

    # Reshape X for sklearn/scipy convention
    fit_x_reshaped = fit_x_final.reshape(-1, 1)

    # Fit the chosen curve using the prepared points (fit_x_final, fit_y_final)
    print(f"Fitting curve using method '{fit_method}' on {len(fit_x_final)} unique X points...")
    boundary_func = None
    fit_description = ""
    # Use the potentially modified points for defining inliers initially
    inlier_points = (fit_x_final, fit_y_final) # Default to unique points

    if fit_method == 'polynomial':
        min_points_needed = poly_degree + 1
        if len(fit_x_final) < min_points_needed: # Check against unique points
            raise ValueError(f"Need {min_points_needed} points for polynomial degree {poly_degree}, found {len(fit_x_final)} unique X points.")
        # Use final points for polyfit
        coefficients = np.polyfit(fit_x_final, fit_y_final, deg=poly_degree)
        boundary_func = np.poly1d(coefficients)
        fit_description = f"Polynomial (degree={poly_degree})"
        print(f"Fitted {fit_description}.")

    elif fit_method == 'spline':
        min_points_needed = 4
        # Check against unique points
        if len(fit_x_final) < min_points_needed:
             if len(fit_x_final) >= 2:
                 print(f"Warning: Only {len(fit_x_final)} unique X points available for spline fit (need >= 4). Using linear interpolation instead.")
                 # Use final (unique) points for interpolation
                 boundary_func = scipy.interpolate.interp1d(fit_x_final, fit_y_final, kind='linear', bounds_error=False, fill_value="extrapolate")
                 fit_description = "Linear Interpolation (fallback for spline)"
                 print(f"Fitted {fit_description}.")
             else:
                 # This should be caught earlier, but defensive check
                 raise ValueError(f"Need at least 2 unique X points for linear fallback, found {len(fit_x_final)}.")
        else:
             # Use final (unique and strictly increasing) points for spline
             boundary_func = scipy.interpolate.CubicSpline(fit_x_final, fit_y_final, bc_type='natural')
             fit_description = "Cubic Spline"
             print(f"Fitted {fit_description}.")

    elif fit_method == 'ransac':
        min_points_needed = poly_degree + 1
        if len(fit_x_final) < min_points_needed: # Check against unique points
             raise ValueError(f"Need {min_points_needed} points for RANSAC degree {poly_degree}, found {len(fit_x_final)} unique X points.")

        # RANSAC can handle non-unique X in input, but performs better with the sorted version
        # We use fit_x_reshaped (derived from fit_x_final) and fit_y_final here
        poly = PolynomialFeatures(degree=poly_degree)
        X_poly = poly.fit_transform(fit_x_reshaped) # Use reshaped unique X
        base_estimator = LinearRegression()
        ransac_min_samples = max(min_points_needed, 2)
        if ransac_threshold is None:
             # Estimate threshold based on unique Y values
             if len(fit_y_final) > 1:
                  ransac_threshold = np.median(np.abs(fit_y_final - np.median(fit_y_final)))
                  if ransac_threshold == 0: ransac_threshold = np.std(fit_y_final) * 0.5
                  ransac_threshold = max(ransac_threshold, 1.0)
                  print(f"  Automatically estimated RANSAC threshold: {ransac_threshold:.2f}")
             else:
                  ransac_threshold = 1.0; print("  Warning: Cannot estimate RANSAC threshold, using default 1.0.")

        ransac = RANSACRegressor(estimator=base_estimator, min_samples=ransac_min_samples,
                                 residual_threshold=ransac_threshold, max_trials=100, random_state=42)
        try:
            ransac.fit(X_poly, fit_y_final) # Fit using unique points
        except ValueError as e:
            raise ValueError(f"RANSAC fitting failed: {e}. Try adjusting --ransac_threshold or check boundary points.") from e

        def ransac_func(x_vals):
            x_vals_arr = np.array(x_vals).reshape(-1, 1)
            x_poly_pred = poly.transform(x_vals_arr)
            return ransac.predict(x_poly_pred)
        boundary_func = ransac_func

        # RANSAC inliers are relative to the input it received (fit_x_final, fit_y_final)
        inlier_mask = ransac.inlier_mask_
        inlier_points = (fit_x_final[inlier_mask], fit_y_final[inlier_mask]) # Store inliers correctly

        fit_description = f"RANSAC (degree={poly_degree}, {sum(inlier_mask)} inliers)"
        print(f"Fitted {fit_description}. RANSAC excluded {len(fit_x_final) - sum(inlier_mask)} addtl points from unique X set.")


    else:
        raise ValueError(f"Unknown fit_method: {fit_method}")

    # Determine the X-range from the final INLIER points
    inlier_x, _ = inlier_points
    min_fit_x = np.min(inlier_x) if len(inlier_x) > 0 else -np.inf
    max_fit_x = np.max(inlier_x) if len(inlier_x) > 0 else np.inf
    if min_fit_x == -np.inf or max_fit_x == np.inf:
        print("Warning: Could not determine valid fitting range from inliers.")

    # Return original boundary points, inlier points, etc.
    return boundary_func, boundary_points_orig, inlier_points, fit_description, min_fit_x, max_fit_x

def compute_depths(df, boundary_func, x_col, y_col, min_fit_x, max_fit_x):
    """
    Computes the vertical depth of each cell relative to the fitted boundary.

    Depth Calculation:
    For each cell, the depth is calculated as:
    `Depth = Actual_Cell_Y - Predicted_Boundary_Y_at_Cell_X`
    Assuming an inverted Y-axis (common in imaging, where Y increases downwards),
    a positive depth value means the cell is located 'south' or deeper relative
    to the fitted northern boundary at that X-coordinate.

    Extrapolation Handling (Clamping):
    The boundary function is fitted only over a specific range of X-coordinates
    defined by `min_fit_x` and `max_fit_x`. For cells whose X-coordinate falls
    outside this range, using the boundary function directly would involve
    extrapolation, which can be unreliable (especially for splines or high-degree
    polynomials). To avoid extreme depth values from unstable extrapolation, this
    function "clamps" the prediction:
    - For cells with X < `min_fit_x`, the boundary Y is predicted using `min_fit_x`.
    - For cells with X > `max_fit_x`, the boundary Y is predicted using `max_fit_x`.
    The depth is then calculated using this clamped boundary Y value.

    Args:
        df (pd.DataFrame): DataFrame with cell coordinates. A 'depth_from_north'
                           column will be added.
        boundary_func (callable): The fitted function predicting boundary Y from X.
        x_col (str): Name of the X-coordinate column.
        y_col (str): Name of the Y-coordinate column.
        min_fit_x (float): Minimum X value of the points used for the final fit.
        max_fit_x (float): Maximum X value of the points used for the final fit.

    Returns:
        pd.DataFrame: The input DataFrame with the 'depth_from_north' column added.
    """
    print("Computing cell depths...")

    # Calculate predicted Y values using the fitted function
    predicted_y = boundary_func(df[x_col].values) # Use .values for efficiency

    # Clamp extrapolation outside the fitted range
    if np.isfinite(min_fit_x) and np.isfinite(max_fit_x) and min_fit_x < max_fit_x:
        print(f"  Clamping boundary prediction outside fitted X-range [{min_fit_x:.2f}, {max_fit_x:.2f}]")
        y_at_min_x = boundary_func(min_fit_x)
        y_at_max_x = boundary_func(max_fit_x)

        # Identify cells outside the fitted range
        left_mask = df[x_col] < min_fit_x
        right_mask = df[x_col] > max_fit_x

        # Apply clamping: use the boundary Y value from the nearest edge
        predicted_y[left_mask] = y_at_min_x
        predicted_y[right_mask] = y_at_max_x
        print(f"  Applied clamping to {left_mask.sum()} (left) and {right_mask.sum()} (right) cells.")
    else:
        print("  Warning: Invalid fitting range provided, skipping clamping.")

    # Calculate depth: positive depth = deeper south from boundary (assuming inverted y-axis)
    df['depth_from_north'] = df[y_col] - predicted_y

    # Print diagnostics
    print(f"  Min/Max cell Y: {df[y_col].min():.2f}/{df[y_col].max():.2f}")
    print(f"  Min/Max clamped predicted boundary Y: {predicted_y.min():.2f}/{predicted_y.max():.2f}")
    print(f"  Min/Max calculated depth: {df['depth_from_north'].min():.2f}/{df['depth_from_north'].max():.2f}")

    print("Depth calculation complete.")
    return df

def plot_boundary_fit(df, boundary_func, orig_boundary_points, final_inlier_points, fit_description, x_col, y_col, output_prefix):
    """
    Generates and saves a plot visualizing the fitted northern boundary.

    This plot displays:
    - All cells in the dataset as a faint background scatter.
    - The initial set of northernmost points identified in each X-bin (including
      any points later filtered out or excluded by RANSAC), plotted distinctly.
    - The final set of points (inliers) that were actually used to fit the
      boundary curve, plotted more prominently.
    - The fitted boundary curve itself, plotted as a line only over the
      X-coordinate range defined by the final inlier points (`min_fit_x` to `max_fit_x`).
      This prevents visualizing potentially misleading extrapolated parts of the curve.

    Args:
        df (pd.DataFrame): DataFrame with all cell coordinates.
        boundary_func (callable): The fitted boundary function.
        orig_boundary_points (tuple[np.ndarray, np.ndarray]): Original (X, Y) points found.
        final_inlier_points (tuple[np.ndarray, np.ndarray]): (X, Y) points used in the final fit model.
        fit_description (str): Description of the fitting method (e.g., "Cubic Spline").
        x_col (str): Name of the X-coordinate column.
        y_col (str): Name of the Y-coordinate column.
        output_prefix (str): Prefix for the output plot filename
                              (e.g., "MERFISH.boundary_fit.jpg").
    """
    filename = f"{output_prefix}.boundary_fit.jpg"
    print(f"Plotting boundary fit ({fit_description}) to {filename}...")
    orig_x, orig_y = orig_boundary_points
    inlier_x, inlier_y = final_inlier_points # Points used by the final model

    plt.figure(figsize=(10, 8))
    
    # Plot all cells faintly in the background
    plt.scatter(df[x_col], df[y_col], s=1, alpha=0.1, color='grey', label='All Cells')

    # Plot original points vs final points to show filtering/RANSAC effect
    plot_orig_separately = (len(orig_x) != len(inlier_x) or
                            not np.allclose(orig_x, inlier_x) or
                            not np.allclose(orig_y, inlier_y))

    if plot_orig_separately:
         # Plot original points (including outliers) faintly
         plt.scatter(orig_x, orig_y, color='lightcoral', s=15, alpha=0.6, label='Original Boundary Pts (incl. filtered/outliers)')
         # Plot final points used for fit more prominently
         plt.scatter(inlier_x, inlier_y, color='red', s=10, label='Final Fit Points (Inliers)')
    elif len(inlier_x) > 0 :
         # If no filtering/RANSAC occurred or removed points, just plot the points used
         plt.scatter(inlier_x, inlier_y, color='red', s=10, label='Boundary Points Used')

    # Plot the fitted function line itself ONLY over the range of the inlier points
    if len(inlier_x) > 1: # Need at least 2 points to define a range for the line
        # Use inlier range for plotting the function line
        plot_x_range = np.linspace(inlier_x.min(), inlier_x.max(), 500)
        plt.plot(plot_x_range, boundary_func(plot_x_range), color='blue', lw=2, label=f'Fitted Boundary ({fit_description})')
    elif len(inlier_x) == 1: # Handle case of single inlier point
         # Plot just the single point marker for the "boundary"
         plt.scatter(inlier_x, inlier_y, color='blue', marker='x', s=50, label=f'Fitted Boundary (Single Point)')
    else: # No points left to plot a line
        print("Warning: No inlier points left after filtering/fitting to plot boundary function.")

    # Plot formatting
    plt.gca().invert_yaxis() # Depth increases southward
    plt.axis('equal')
    plt.xlabel(f'{x_col} (μm)')
    plt.ylabel(f'{y_col} (μm)')
    plt.title('Fitted Northern Boundary')
    plt.legend()
    plt.savefig(filename, dpi=300, bbox_inches='tight')
    plt.close()
    print("Boundary plot saved.")

def plot_cells_by_depth(df, x_col, y_col, output_prefix, depth_col='depth_from_north'):
    """
    Generates and saves a plot showing all cells colored by their calculated depth.

    This provides a spatial overview of the depth gradient across the tissue slice.
    Each cell is plotted at its (X, Y) coordinate, and its color represents its
    calculated value in the `depth_col`. A color bar indicates the mapping between
    color and depth value.

    Args:
        df (pd.DataFrame): DataFrame with cell coordinates and calculated depth.
        x_col (str): Name of the X-coordinate column.
        y_col (str): Name of the Y-coordinate column.
        output_prefix (str): Prefix for the output plot filename
                              (e.g., "MERFISH.depth_map.jpg").
        depth_col (str): Name of the column containing depth values.
    """
    filename = f"{output_prefix}.depth_map.jpg"
    print(f"Plotting cells by depth to {filename}...")
    plt.figure(figsize=(10, 8))
    sc = plt.scatter(df[x_col], df[y_col], c=df[depth_col], cmap='viridis', s=5, alpha=0.8)
    plt.colorbar(sc, label='Depth from Northern Perimeter (μm)')

    # Plot formatting
    plt.gca().invert_yaxis()
    plt.axis('equal')
    plt.xlabel(f'{x_col} (μm)')
    plt.ylabel(f'{y_col} (μm)')
    plt.title('Cell Map Colored by Depth from North')
    plt.savefig(filename, dpi=300, bbox_inches='tight')
    plt.close()
    print("Depth map plot saved.")


def plot_cells_by_depth_threshold(df, x_col, y_col, output_prefix, depth_col='depth_from_north', threshold=0.26):
    """
    Plots cells colored by whether their depth is above or below a threshold.

    Args:
        df (pd.DataFrame): DataFrame with cell coordinates and depth values.
        x_col (str): Name of the X-coordinate column.
        y_col (str): Name of the Y-coordinate column.
        output_prefix (str): Prefix for the output plot filename.
        depth_col (str): Name of the column containing depth values.
        threshold (float): Threshold for coloring cells.
    """
    filename = f"{output_prefix}.thresholded_depth_map.jpg"
    print(f"Plotting cells by depth threshold ({threshold}) to {filename}...")

    # Define colors based on threshold
    colors = df[depth_col] > threshold
    color_map = colors.map({True: 'red', False: 'blue'})

    plt.figure(figsize=(10, 8))
    plt.scatter(df[x_col], df[y_col], c=color_map, s=5, alpha=0.8)

    # Add legend manually
    from matplotlib.patches import Patch
    legend_elements = [
        Patch(facecolor='red', label=f'{depth_col} > {threshold}'),
        Patch(facecolor='blue', label=f'{depth_col} ≤ {threshold}')
    ]
    plt.legend(handles=legend_elements)

    # Plot formatting
    plt.gca().invert_yaxis()
    plt.axis('equal')
    plt.xlabel(f'{x_col} (μm)')
    plt.ylabel(f'{y_col} (μm)')
    plt.title(f'Cells Colored by Depth Threshold ({threshold})')
    plt.savefig(filename, dpi=300, bbox_inches='tight')
    plt.close()
    print("Thresholded depth map plot saved.")
    

def plot_highlighted_types(df, highlight_celltypes, celltype_col,
                           x_col, y_col, output_prefix, default_color='lightgrey'):
    """
    Generates and saves a plot highlighting specified cell types spatially.

    Plots all cells faintly in a default background color. Then, overlays cells
    belonging to the types listed in `highlight_celltypes`, each with a distinct
    color from a qualitative colormap ('tab20'). This helps visualize the spatial
    distribution of specific cell populations. A legend identifies the highlighted types.

    Args:
        df (pd.DataFrame): DataFrame with coordinates and cell types.
        highlight_celltypes (list[str]): List of cell type names to highlight.
        celltype_col (str): Name of the cell type column.
        x_col (str): Name of the X-coordinate column.
        y_col (str): Name of the Y-coordinate column.
        output_prefix (str): Prefix for the output plot filename
                              (e.g., "MERFISH.highlighted_types.jpg").
        default_color (str): Color for non-highlighted background cells.
    """
    if not highlight_celltypes:
        return # Nothing to plot

    filename = f"{output_prefix}.highlighted_types.jpg"
    print(f"Plotting highlighted cell types to {filename}...")
    plt.figure(figsize=(10, 8))
    
    # Plot all cells faintly
    plt.scatter(df[x_col], df[y_col], color=default_color, s=2, alpha=0.3, label='_Other Cells') # Underscore hides label

    # Get a colormap
    # num_types = len(highlight_celltypes)
    colors = plt.colormaps.get_cmap('tab20')

        # Overlay selected types
    for i, ct in enumerate(highlight_celltypes):
            subset = df[df[celltype_col] == ct]
    if not subset.empty:
            plt.scatter(subset[x_col], subset[y_col], label=ct, s=10, color=colors(i % 20))
    else:
            print(f"Warning: Cell type '{ct}' not found for highlighting.")

    # Plot formatting
    plt.gca().invert_yaxis()
    plt.axis('equal')
    plt.xlabel(f'{x_col} (μm)')
    plt.ylabel(f'{y_col} (μm)')
    plt.title('Cell Map with Selected Cell Types Highlighted')
    
    # Place legend outside plot area, increase marker size
    plt.legend(fontsize=8, markerscale=2, bbox_to_anchor=(1.05, 1), loc='upper left')
    plt.savefig(filename, dpi=300, bbox_inches='tight')
    plt.close()
    print("Highlighted types plot saved.")

def save_depths(df, columns_to_save, output_prefix):
    """
    Saves specified key cell information, including depths, to a CSV file.

    Args:
        df (pd.DataFrame): DataFrame containing coordinates, types, depths, etc.
        columns_to_save (list[str]): List of column names to include in the output CSV.
        output_prefix (str): Prefix for the output CSV filename.
    """
    filename = f"{output_prefix}.cell_depths.csv"

    # Ensure all requested columns exist
    missing_cols = [col for col in columns_to_save if col not in df.columns]
    if missing_cols:
        raise ValueError(f"DataFrame missing required columns for saving: {missing_cols}")

    print(f"Saving depth data ({len(df)} cells, columns: {columns_to_save}) to {filename}...")
    df[columns_to_save].to_csv(filename, index=True)
    print("Depth data saved.")


def plot_cell_type_depth_distributions(df, celltype_col, depth_col, output_prefix, celltypes_to_plot):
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
        density_norm='width'
    )

    plt.title('Depth Distribution by Cell Type')
    plt.xlabel(f'{depth_col.replace("_", " ").capitalize()} (μm)')
    plt.ylabel('Cell Type')
    plt.grid(axis='x', linestyle='--', alpha=0.6)
    plt.tight_layout()
    plt.savefig(filename, dpi=300)
    plt.close()
    print("Depth distribution plot saved.")


def plot_layer_proportions(df, celltype_col, depth_col, num_bins, output_prefix):
    """
    (Analysis 2) Generates a stacked bar plot of cell type proportions by depth bin.

    This analysis explores how the relative abundance of different cell types changes
    with depth. The entire depth range is divided into `num_bins` equal-width bins.
    For each bin, the proportion of cells belonging to each cell type is calculated.
    The results are visualized as a stacked bar chart, where each bar represents a
    depth bin, and the segments within the bar show the proportion of each cell type
    in that bin. A legend identifies the cell types.

    Args:
        df (pd.DataFrame): DataFrame containing cell types and calculated depths.
        celltype_col (str): Name of the cell type column.
        depth_col (str): Name of the depth column (e.g., 'depth_from_north').
        num_bins (int): The number of equal-width bins to divide the depth range into.
        output_prefix (str): Prefix for the output plot filename
                              (e.g., "MERFISH.layer_proportions.jpg").
    """
    filename = f"{output_prefix}.layer_proportions.jpg"
    print(f"Plotting layer proportions across {num_bins} depth bins to {filename}...")

    if df[depth_col].isnull().any():
        print(f"Warning: Found NaN values in depth column '{depth_col}'. Skipping layer plot.")
        return
    if df[depth_col].nunique() < 2:
         print(f"Warning: Not enough unique depth values in '{depth_col}' to create bins. Skipping layer plot.")
         return

    # Create depth bins using pd.cut
    try:
        df['depth_bin'] = pd.cut(df[depth_col], bins=num_bins, precision=0)
    except ValueError as e:
        print(f"Error creating depth bins: {e}. Check depth values and number of bins. Skipping layer plot.")
        return

    # Calculate cell counts per type per bin
    counts_df = df.groupby(['depth_bin', celltype_col], observed=False).size().unstack(fill_value=0)

    # Calculate proportions within each bin (row-wise normalization)
    proportions_df = counts_df.apply(lambda x: x / x.sum() if x.sum() > 0 else x, axis=1) # Avoid division by zero if bin is empty

    # Check if proportions_df is empty (e.g., if only one depth_bin was created)
    if proportions_df.empty:
         print(f"Warning: Could not calculate proportions (likely only one bin). Skipping layer plot.")
         # Clean up the temporary column before returning
         if 'depth_bin' in df.columns:
              df.drop(columns=['depth_bin'], inplace=True)
         return

    # Plotting
    fig, ax = plt.subplots(figsize=(12, 9)) # Slightly increased height for more space
    proportions_df.plot(kind='bar', stacked=True, width=0.9,
                        colormap='tab20', ax=ax) # Plot on the created axes

    ax.set_title('Cell Type Proportions by Depth Bin')
    ax.set_xlabel(f'Depth Bin ({depth_col.replace("_", " ").capitalize()}, μm)')
    ax.set_ylabel('Proportion of Cells in Bin')
    
    # Rotate x-axis labels for readability
    ax.tick_params(axis='x', rotation=45)

    # Place legend below the plot
    num_legend_cols = max(1, len(proportions_df.columns) // 10)
    legend = ax.legend(title=celltype_col,
                       loc='upper center',
                       bbox_to_anchor=(0.5, -0.35), # Increased negative offset
                       ncol=num_legend_cols,
                       fontsize='x-small')

    ax.grid(axis='y', linestyle='--', alpha=0.6)

    plt.tight_layout()
    plt.savefig(filename, dpi=300, bbox_extra_artists=(legend,), bbox_inches='tight') # Ensure legend is included
    plt.close(fig)

    # Clean up the temporary column
    if 'depth_bin' in df.columns:
        df.drop(columns=['depth_bin'], inplace=True)
    print("Layer proportion plot saved.")

def plot_expression_vs_depth(adata, df, genes, depth_col, x_col, y_col, celltype_col, output_prefix, restrict_celltype=None):
    """
    (Analysis 3) Plots gene expression vs. depth for specified genes.

    Investigates potential correlations between gene expression levels and the
    calculated cell depth. For each gene specified in the `genes` list:
    1.  Extracts the expression values for that gene from the `adata` object.
    2.  Merges expression data with the `df` containing depth information.
    3.  Optionally filters the data to include only cells of `restrict_celltype`.
    4.  Creates a scatter plot with depth on the X-axis and gene expression on the Y-axis.
    5.  Calculates the Pearson correlation coefficient between depth and expression
        for the plotted data points and annotates it on the plot.
    6.  Saves the plot as a JPG file and saves a CSV containing the merged depth
        and expression data for the analyzed cells.

    Args:
        adata (AnnData): The loaded AnnData object containing expression data.
        df (pd.DataFrame): DataFrame with cell metadata including coordinates,
                           cell type, and calculated depth.
        genes (list[str]): List of gene names (must exist in `adata.var_names`) to plot.
        depth_col (str): Name of the depth column in `df`.
        x_col, y_col, celltype_col: Column names used from `df`.
        output_prefix (str): Prefix for output files (e.g., "MERFISH"). Plots will be
                             named like "MERFISH.expression_vs_depth.GENE.jpg".
        restrict_celltype (str or None): If provided, the analysis and plot are
                                         restricted to cells of this specific type.
                                         If None, all cells are included.
    """
    # Check genes exist
    missing = [g for g in genes if g not in adata.var_names]
    if missing:
        print(f"Warning: The following genes were not found in adata.var_names and will be skipped: {missing}")
    genes = [g for g in genes if g in adata.var_names]
    if not genes:
        print("No valid genes to plot. Skipping expression vs. depth analysis.")
        return

    # Extract expression for all cells
    expr_df = pd.DataFrame(adata[:, genes].X.toarray() if hasattr(adata[:, genes].X, "toarray") else adata[:, genes].X,
                           columns=genes, index=adata.obs_names)
    # Merge with df (which may be a subset)
    merged = df.join(expr_df, how='left')

    # Optionally restrict to a cell type
    if restrict_celltype:
        merged = merged[merged[celltype_col] == restrict_celltype]
        print(f"Restricting analysis to cell type: {restrict_celltype} (n={len(merged)})")

    # Save merged data
    merged.to_csv(f"{output_prefix}.expression_vs_depth.csv")

    for gene in genes:
        plt.figure(figsize=(8, 6))
        plt.scatter(merged[depth_col], merged[gene], s=5, alpha=0.5)
        plt.xlabel(f"Depth from North (μm)")
        plt.ylabel(f"{gene} Expression")
        title = f"{gene} Expression vs. Depth"
        if restrict_celltype:
            title += f" ({restrict_celltype})"
        plt.title(title)
        # Compute and display correlation
        if merged[depth_col].notnull().any() and merged[gene].notnull().any():
            corr = np.corrcoef(merged[depth_col], merged[gene])[0, 1]
            plt.annotate(f"Pearson r = {corr:.2f}", xy=(0.05, 0.95), xycoords='axes fraction', ha='left', va='top')
        plt.tight_layout()
        plt.savefig(f"{output_prefix}.expression_vs_depth.{gene}.jpg", dpi=300)
        plt.close()
        print(f"Saved plot for {gene}.")

def differential_expression_by_depth(adata, df, celltype_col, depth_col, genes, restrict_celltype, num_zones, output_prefix, plot_top_n=5):
    """
    (Analysis 4) Performs differential expression between depth zones for a cell type.

    Identifies genes whose expression levels differ significantly between the most
    superficial and deepest regions for a specific cell type.
    1.  Filters the data to include only cells of the required `restrict_celltype`.
    2.  Divides these cells into `num_zones` equal-sized groups (quantiles) based
        on their `depth_col` values (e.g., 2 zones = top 50% depth vs bottom 50%).
    3.  Extracts expression data for the specified `genes` (or all genes if `genes` is None)
        from the `adata` object for these cells.
    4.  For each gene, performs a Mann-Whitney U test (non-parametric test) comparing
        the expression levels between the first (most superficial) zone and the
        last (deepest) zone.
    5.  Saves a CSV file containing the test statistic, p-value, and mean expression
        in each zone for every tested gene, sorted by p-value.
    6.  Generates boxplots visualizing the expression distribution across all zones
        for the top `plot_top_n` most significantly differentially expressed genes.

    Args:
        adata (AnnData): The loaded AnnData object.
        df (pd.DataFrame): DataFrame with cell metadata and depth.
        celltype_col (str): Name of the cell type column.
        depth_col (str): Name of the depth column.
        genes (list[str] or None): List of gene names to test. If None or empty,
                                   all genes in `adata.var_names` are tested.
        restrict_celltype (str): The specific cell type for which to perform DE analysis.
                                 This argument is required.
        num_zones (int): Number of quantile-based depth zones to create (default: 2).
                         The test compares the first and last zone.
        output_prefix (str): Prefix for output files (e.g., "MERFISH"). The results
                             CSV will be "MERFISH.de_by_depth.csv", plots will be
                             "MERFISH.de_by_depth.GENE.jpg".
        plot_top_n (int): Number of top significant genes to generate boxplots for.
    """
    if restrict_celltype is None:
        print("You must specify --de_celltype for differential expression analysis.")
        return

    # Filter to the specified cell type
    df_sub = df[df[celltype_col] == restrict_celltype].copy()
    if df_sub.empty:
        print(f"No cells found for cell type '{restrict_celltype}'.")
        return

    # Bin by depth
    df_sub['depth_zone'] = pd.qcut(df_sub[depth_col], q=num_zones, labels=[f"Zone_{i+1}" for i in range(num_zones)])
    print(f"Cells per depth zone: {df_sub['depth_zone'].value_counts().to_dict()}")

    # Genes to test
    if genes is None or len(genes) == 0:
        genes = list(adata.var_names)
    else:
        genes = [g for g in genes if g in adata.var_names]
        if not genes:
            print("No valid genes to test for DE.")
            return

    # Extract expression
    expr = pd.DataFrame(
        adata[df_sub.index, genes].X.toarray() if hasattr(adata.X, "toarray") else adata[df_sub.index, genes].X,
        index=df_sub.index, columns=genes
    )
    df_sub = df_sub.join(expr)

    # For each gene, test between first and last zone
    results = []
    zone_labels = df_sub['depth_zone'].cat.categories
    for gene in genes:
        group1 = df_sub[df_sub['depth_zone'] == zone_labels[0]][gene]
        group2 = df_sub[df_sub['depth_zone'] == zone_labels[-1]][gene]
        stat, pval = mannwhitneyu(group1, group2, alternative='two-sided')
        results.append({'gene': gene, 'zone1': zone_labels[0], 'zone2': zone_labels[-1], 'stat': stat, 'pval': pval,
                        'mean_zone1': group1.mean(), 'mean_zone2': group2.mean()})

    res_df = pd.DataFrame(results).sort_values('pval')
    res_df.to_csv(f"{output_prefix}.de_by_depth.csv", index=False)
    print(f"Differential expression results saved to {output_prefix}.de_by_depth.csv")

    # Plot top N genes
    for gene in res_df.head(plot_top_n)['gene']:
        plt.figure(figsize=(7, 5))
        sns.boxplot(x='depth_zone', y=gene, data=df_sub, order=zone_labels)
        plt.title(f"{gene} expression by depth zone ({restrict_celltype})")
        plt.tight_layout()
        plt.savefig(f"{output_prefix}.de_by_depth.{gene}.jpg", dpi=300)
        plt.close()
        print(f"Saved DE plot for {gene}.")

def neighborhood_composition_by_depth(df, x_col, y_col, celltype_col, depth_col, radius, num_bins, output_prefix):
    """
    (Analysis 5) Computes and visualizes average neighborhood composition by depth bin.
    Basically, how frequently each cell type is found as a neighbor to any other cell 
    in the dataset, stratified by depth.

        Analyzes the local cellular environment around cells and how it changes with depth.
    1.  Divides cells into `num_bins` equal-sized groups (quantiles) based on their
        `depth_col` value.
    2.  For each cell in the dataset, identifies all neighboring cells within the
        specified `radius` (using a KD-tree for efficiency).
    3.  Counts the occurrences of each unique cell type within that cell's neighborhood.
    4.  Calculates the average count (or proportion) of each cell type found in the
        neighborhoods of cells belonging to each specific depth bin.
    5.  Saves a CSV file containing the average neighborhood counts for each cell type
        across the different depth bins.
    6.  Generates a heatmap visualizing this average neighborhood composition, showing
        cell types on the Y-axis, depth bins on the X-axis, and the average count
        (or proportion) as the color intensity.

    Args:
        df (pd.DataFrame): DataFrame with cell metadata (coordinates, type, depth).
        x_col, y_col, celltype_col, depth_col: Relevant column names in `df`.
        radius (float): The radius (in the same units as coordinates, e.g., microns)
                        to define the local neighborhood around each cell.
        num_bins (int): The number of quantile-based depth bins to stratify the analysis.
        output_prefix (str): Prefix for output files (e.g., "MERFISH"). The CSV will
                             be "MERFISH.neigh_composition_by_depth.csv", the heatmap
                             "MERFISH.neigh_composition_by_depth.heatmap.jpg".
    """
    # Bin by depth
    df['depth_bin'] = pd.qcut(df[depth_col], q=num_bins, labels=[f"Bin_{i+1}" for i in range(num_bins)])
    coords = df[[x_col, y_col]].values
    tree = cKDTree(coords)
    cell_types = df[celltype_col].astype(str).values
    unique_types = np.unique(cell_types)
    neigh_counts = []

    print("Computing neighborhood composition for each cell...")
    for idx, (x, y) in enumerate(coords):
        # Find neighbors (including self)
        indices = tree.query_ball_point([x, y], r=radius)
        neighbor_types = cell_types[indices]
        counts = {ct: np.sum(neighbor_types == ct) for ct in unique_types}
        counts['cell_index'] = df.index[idx]
        neigh_counts.append(counts)
    neigh_df = pd.DataFrame(neigh_counts).set_index('cell_index')
    df = df.join(neigh_df)

    # For each depth bin, compute mean neighborhood composition
    summary = df.groupby('depth_bin')[unique_types].mean()
    summary.to_csv(f"{output_prefix}.neigh_composition_by_depth.csv")
    print(f"Neighborhood composition by depth saved to {output_prefix}.neigh_composition_by_depth.csv")

    # Plot heatmap
    plt.figure(figsize=(10, max(4, len(unique_types) * 0.3)))
    sns.heatmap(summary.T, cmap='BuPu', annot=True, fmt=".2f")
    plt.title(f"Neighborhood composition by depth bin (radius={radius}μm)")
    plt.xlabel("Depth Bin")
    plt.ylabel("Cell Type")
    plt.tight_layout()
    plt.savefig(f"{output_prefix}.neigh_composition_by_depth.heatmap.jpg", dpi=300)
    plt.close()
    print("Neighborhood composition heatmap saved.")

def find_rotate_dorsal_boundary_density(df, x_col, y_col, grid_bins=100, threshold_percentile=75.0, dorsal_y_tolerance=50.0):
    """
    Finds the dorsal boundary using high-density regions, selects multiple dorsal points, and rotates coordinates.

    This method assumes the dorsal boundary corresponds to an edge of the highest density
    region(s) of cells, aiming to be robust when specific boundary markers (like meninges)
    are absent or sparse.

    Steps:
    1.  Computes a 2D Kernel Density Estimate (KDE) over all cell coordinates.
    2.  Evaluates the KDE on a regular grid (`grid_bins` x `grid_bins`).
    3.  Determines a density threshold based on a percentile (`threshold_percentile`)
        of the non-zero density values on the grid.
    4.  Identifies grid points exceeding this threshold.
    5.  Computes the convex hull (`dense_hull`) of these high-density grid points.
    6.  Identifies the edge of this `dense_hull` with the minimum average Y-coordinate
        as the likely initial dorsal edge segment.
    7.  Calculates the angle required to rotate this segment to be horizontal, specifically
        aligned with the negative X-axis (angle = pi or 180 degrees). This orientation
        is chosen empirically to place the dorsal side upwards in the final plot after
        y-axis inversion.
    8.  Rotates all vertices of the `dense_hull` using this angle around the centroid
        of the original full point cloud.
    9.  Selects the vertices from the rotated `dense_hull` whose Y-coordinates are close
        to the minimum rotated Y-coordinate (within `dorsal_y_tolerance`). These become
        the `selected_rotated_dorsal_coords`.
    10. Rotates all original cell coordinates (`df`) using the same angle and centroid.
    11. Returns the DataFrame with added rotated coordinates, the `dense_hull` object,
        the original and rotated coordinates of the selected dorsal points, the rotation
        angle, centroid, and intermediate density analysis results.

    Args:
        df (pd.DataFrame): DataFrame with cell coordinates. Modified in place.
        x_col (str): Column name for original X-coordinates.
        y_col (str): Column name for original Y-coordinates.
        grid_bins (int): Number of bins per axis for KDE grid evaluation.
        threshold_percentile (float): Density percentile threshold (0-100). Higher values
                                      select denser regions.
        dorsal_y_tolerance (float): Y-coordinate tolerance (in microns) below the minimum
                                    rotated Y of the dense hull vertices to select the
                                    final set of dorsal points for fitting.

    Returns:
        tuple: Contains:
            - pd.DataFrame: Input DataFrame with added `_rotated` coordinate columns.
            - scipy.spatial.ConvexHull | None: Hull object of the dense grid points. None if too few points.
            - np.ndarray | None: (N, 2) Original grid coordinates corresponding to the selected dorsal points.
            - np.ndarray | None: (N, 2) Rotated coordinates of the selected dorsal points.
            - float: The rotation angle in degrees applied.
            - np.ndarray: The (x, y) centroid used for rotation.
            - np.ndarray: Flattened grid coordinates used for density calculation.
            - np.ndarray: Density values evaluated on the flattened grid.
            - float: The actual density threshold value used.
    """
    print(f"Finding dorsal boundary using density approach (KDE grid={grid_bins}x{grid_bins}, threshold={threshold_percentile}%)...")
    coords = df[[x_col, y_col]].values
    if len(coords) < 3: raise ValueError("Need >= 3 points.")

    # Steps 1-4: KDE, Grid, Threshold, Dense Hull
    try: kde = gaussian_kde(coords.T)
    except np.linalg.LinAlgError: raise ValueError("Could not compute KDE.")
    xmin, xmax = coords[:, 0].min(), coords[:, 0].max()
    ymin, ymax = coords[:, 1].min(), coords[:, 1].max()
    x_grid, y_grid = np.linspace(xmin, xmax, grid_bins), np.linspace(ymin, ymax, grid_bins)
    xx, yy = np.meshgrid(x_grid, y_grid)
    grid_coords_flat = np.vstack([xx.ravel(), yy.ravel()]) # Renamed for clarity
    density_values = kde(grid_coords_flat)
    density_map = density_values.reshape(xx.shape)
    threshold_value = np.percentile(density_values[density_values > 0], threshold_percentile)
    if not np.isfinite(threshold_value):
        threshold_value = density_values.mean(); print(f"  Warning: Using mean density threshold: {threshold_value:.4f}")
    else: print(f"  Calculated density threshold value: {threshold_value:.4f}")
    dense_mask = density_map >= threshold_value
    dense_grid_coords = np.vstack([xx[dense_mask], yy[dense_mask]]).T

    if len(dense_grid_coords) < 3:
        # Handle insufficient dense points (return 0 rotation) - Modified to return expected types
        print(f"  Warning: Found only {len(dense_grid_coords)} grid points above density threshold. Cannot compute hull. Rotation angle will be 0.")
        dense_hull = None; rotation_angle_deg = 0.0
        original_dorsal_points = None; rotated_dorsal_points = None
        centroid = coords.mean(axis=0)
        rotated_x_col, rotated_y_col = f'{x_col}_rotated', f'{y_col}_rotated'
        df[rotated_x_col], df[rotated_y_col] = df[x_col], df[y_col] # Add non-rotated columns
        print(f"  Added non-rotated coordinates to columns '{rotated_x_col}' and '{rotated_y_col}'.")
        return df, dense_hull, original_dorsal_points, rotated_dorsal_points, rotation_angle_deg, centroid, grid_coords_flat.T, density_values, threshold_value

    print(f"  Found {len(dense_grid_coords)} grid points above threshold.")
    try: dense_hull = ConvexHull(dense_grid_coords)
    except Exception as e: raise ValueError(f"Dense hull computation failed: {e}") from e

    # Step 5: Identify initial edge from Dense Hull for rotation
    min_avg_y = np.inf
    initial_dorsal_edge_dense_coords = None
    for simplex in dense_hull.simplices:
        pt1 = dense_grid_coords[simplex[0]]
        pt2 = dense_grid_coords[simplex[1]]
        avg_y = (pt1[1] + pt2[1]) / 2
        if avg_y < min_avg_y:
            min_avg_y = avg_y
            initial_dorsal_edge_dense_coords = np.array([pt1, pt2])

    if initial_dorsal_edge_dense_coords is None:
        raise ValueError("Could not identify an initial edge from the dense hull.")

    # Step 6: Calculate Rotation Angle
    p1, p2 = initial_dorsal_edge_dense_coords[0], initial_dorsal_edge_dense_coords[1]
    dx = p2[0] - p1[0]; dy = p2[1] - p1[1]
    angle_rad = np.arctan2(dy, dx)
    rotation_angle_rad = np.pi - angle_rad # Rotate to 180 degrees
    rotation_angle_deg = np.degrees(rotation_angle_rad)
    if rotation_angle_deg > 180: rotation_angle_deg -= 360
    print(f"Calculated rotation angle based on dense hull edge: {rotation_angle_deg:.2f} degrees.")

    # Step 7: Rotate ALL dense hull vertices
    centroid = coords.mean(axis=0) # Use centroid of ALL original points for consistent rotation
    cos_a = np.cos(rotation_angle_rad); sin_a = np.sin(rotation_angle_rad)
    rotation_matrix = np.array([[cos_a, -sin_a], [sin_a,  cos_a]])

    # Get coordinates of the vertices forming the dense hull
    original_dense_hull_vertices_coords = dense_grid_coords[dense_hull.vertices]
    dense_hull_vertices_centered = original_dense_hull_vertices_coords - centroid
    rotated_dense_hull_vertices_coords = dense_hull_vertices_centered @ rotation_matrix.T + centroid

    # Step 8: Select dorsal points based on rotated Y tolerance
    min_rotated_y = rotated_dense_hull_vertices_coords[:, 1].min()
    dorsal_mask = rotated_dense_hull_vertices_coords[:, 1] <= (min_rotated_y + dorsal_y_tolerance)

    selected_rotated_dorsal_coords = rotated_dense_hull_vertices_coords[dorsal_mask]
    selected_original_dorsal_coords = original_dense_hull_vertices_coords[dorsal_mask] # Corresponding original grid points

    num_dorsal_points = len(selected_rotated_dorsal_coords)
    if num_dorsal_points < 2:
        # This case might happen if dense hull is very thin horizontally after rotation
        print(f"Warning: Found fewer than 2 dorsal points ({num_dorsal_points}) on dense hull with tolerance {dorsal_y_tolerance}. Rotation angle will be 0.")
        # Reset rotation and return non-rotated data
        rotation_angle_deg = 0.0
        selected_original_dorsal_coords = None; selected_rotated_dorsal_coords = None
        rotated_x_col, rotated_y_col = f'{x_col}_rotated', f'{y_col}_rotated'
        df[rotated_x_col], df[rotated_y_col] = df[x_col], df[y_col]
        print(f"  Added non-rotated coordinates to columns '{rotated_x_col}' and '{rotated_y_col}'.")
        # Still return dense_hull for plotting
        return df, dense_hull, selected_original_dorsal_coords, selected_rotated_dorsal_coords, rotation_angle_deg, centroid, grid_coords_flat.T, density_values, threshold_value

    print(f"Selected {num_dorsal_points} dorsal dense hull points based on Y tolerance {dorsal_y_tolerance}.")

    # Step 9: Rotate ALL original coordinates
    print(f"Rotating all original points around centroid: {centroid.round(2)}")
    coords_centered = coords - centroid
    coords_rotated = coords_centered @ rotation_matrix.T + centroid

    rotated_x_col = f'{x_col}_rotated'
    rotated_y_col = f'{y_col}_rotated'
    df[rotated_x_col] = coords_rotated[:, 0]
    df[rotated_y_col] = coords_rotated[:, 1]
    print(f"Added rotated coordinates to columns '{rotated_x_col}' and '{rotated_y_col}'")

    # Return the selected dorsal points (original grid points and their rotated versions)
    return df, dense_hull, selected_original_dorsal_coords, selected_rotated_dorsal_coords, rotation_angle_deg, centroid, grid_coords_flat.T, density_values, threshold_value

def plot_density_map(grid_coords, density_values, threshold_value, dense_hull,
                     original_dorsal_edge_coords, output_prefix, grid_bins):
    """Generates plot showing KDE map, threshold, and dense hull analysis."""
    filename = f"{output_prefix}.density_analysis.jpg"
    print(f"Plotting density analysis map to {filename}...")

    plt.figure(figsize=(10, 8))

    # Reshape density for plotting
    density_map = density_values.reshape(grid_bins, grid_bins)
    x_grid = grid_coords[:, 0].reshape(grid_bins, grid_bins)
    y_grid = grid_coords[:, 1].reshape(grid_bins, grid_bins)

    # Plot density map
    plt.contourf(x_grid, y_grid, density_map, cmap='viridis', levels=50)
    plt.colorbar(label='Kernel Density Estimate')

    # Plot density threshold contour
    plt.contour(x_grid, y_grid, density_map, levels=[threshold_value], colors='red', linewidths=1.5)

    # Plot dense hull if available
    if dense_hull is not None:
        dense_grid_coords = dense_hull.points # Get the points used for the hull
        plotted_hull_edge = False
        for simplex in dense_hull.simplices:
            label = 'Dense Hull Edge' if not plotted_hull_edge else "_nolegend_"
            plt.plot(dense_grid_coords[simplex, 0], dense_grid_coords[simplex, 1],
                     'c-', lw=1, alpha=0.8, label=label)
            plotted_hull_edge = True

    # Plot identified original dorsal edge (from dense hull) if available
    if original_dorsal_edge_coords is not None:
        plt.plot(original_dorsal_edge_coords[:, 0], original_dorsal_edge_coords[:, 1],
                 'm-', lw=3, marker='o', markersize=5,
                 label=f'Identified Dense Dorsal Edge (Original Coords)')

    plt.gca().invert_yaxis()
    plt.axis('equal')
    plt.xlabel('Original X (μm)')
    plt.ylabel('Original Y (μm)')
    plt.title(f'Density Analysis (Threshold={threshold_value:.2e})')
    plt.legend()
    plt.savefig(filename, dpi=300, bbox_inches='tight')
    plt.close()
    print("Density analysis map saved.")

def find_rotate_dorsal_boundary_geometric(df, x_col, y_col, dorsal_y_tolerance):
    """
    Finds the dorsal boundary using the convex hull of all points, selects multiple points, and rotates coordinates.

    This method uses the overall shape defined by the outermost cells.

    Steps:
    1.  Computes the convex hull of all cell coordinates.
    2.  Identifies the edge of this overall hull with the minimum average Y-coordinate
        as the likely initial dorsal edge segment.
    3.  Calculates the angle required to rotate this segment to be horizontal, specifically
        aligned with the positive X-axis (angle = 0 degrees). This orientation is chosen
        empirically (differs from density method) to attempt placing the dorsal side upwards
        in the final plot after y-axis inversion.
    4.  Rotates all vertices of the overall convex hull using this angle around the centroid
        of the original full point cloud.
    5.  Selects the vertices from the rotated overall hull whose Y-coordinates are close
        to the minimum rotated Y-coordinate (within `dorsal_y_tolerance`). These become
        the `selected_rotated_dorsal_coords`.
    6.  Rotates all original cell coordinates (`df`) using the same angle and centroid.
    7.  Returns the DataFrame with added rotated coordinates, the overall hull object,
        the original and rotated coordinates of the selected dorsal points, the rotation
        angle, and the centroid.

    Args:
        df (pd.DataFrame): DataFrame with cell coordinates. Modified in place.
        x_col (str): Column name for original X-coordinates.
        y_col (str): Column name for original Y-coordinates.
        dorsal_y_tolerance (float): Y-coordinate tolerance (in microns) below the minimum
                                    rotated Y of the overall hull vertices to select the
                                    final set of dorsal points for fitting.

    Returns:
        tuple: Contains:
            - pd.DataFrame: Input DataFrame with added `_rotated` coordinate columns.
            - scipy.spatial.ConvexHull: The computed convex hull object of all points.
            - np.ndarray: (N, 2) array of original coordinates of selected dorsal vertices.
            - np.ndarray: (N, 2) array of rotated coordinates of selected dorsal vertices.
            - float: The rotation angle in degrees applied.
            - np.ndarray: The (x, y) centroid used for rotation.
    """
    print("Finding dorsal boundary using geometric convex hull approach...")
    coords = df[[x_col, y_col]].values
    if len(coords) < 3:
        raise ValueError("Need at least 3 points to compute convex hull.")

    # Compute convex hull of ALL points
    try:
        hull = ConvexHull(coords)
    except Exception as e:
        raise ValueError(f"Convex hull computation failed: {e}") from e

    # Step 1: Find initial edge to determine rotation
    min_avg_y = np.inf
    initial_dorsal_edge_orig_coords = None
    for simplex in hull.simplices:
        pt1 = coords[simplex[0]]
        pt2 = coords[simplex[1]]
        avg_y = (pt1[1] + pt2[1]) / 2
        if avg_y < min_avg_y:
            min_avg_y = avg_y
            initial_dorsal_edge_orig_coords = np.array([pt1, pt2])

    if initial_dorsal_edge_orig_coords is None:
        raise ValueError("Could not identify an initial edge from the convex hull.")

    # Step 2: Calculate rotation angle
    p1, p2 = initial_dorsal_edge_orig_coords[0], initial_dorsal_edge_orig_coords[1]
    dx = p2[0] - p1[0]; dy = p2[1] - p1[1]
    angle_rad = np.arctan2(dy, dx)
    # Rotate to align with POSITIVE X-axis (0) instead of negative (pi)
    rotation_angle_rad = -angle_rad # Changed from np.pi - angle_rad
    rotation_angle_deg = np.degrees(rotation_angle_rad)
    # Ensure angle is within [-180, 180] for consistency
    if rotation_angle_deg > 180: rotation_angle_deg -= 360
    if rotation_angle_deg <= -180: rotation_angle_deg += 360
    print(f"Calculated rotation angle based on initial edge: {rotation_angle_deg:.2f} degrees (aligning to +X).")

    # Step 3: Rotate ALL hull vertices
    centroid = coords.mean(axis=0)
    cos_a = np.cos(rotation_angle_rad); sin_a = np.sin(rotation_angle_rad)
    rotation_matrix = np.array([[cos_a, -sin_a], [sin_a,  cos_a]])

    original_hull_vertices_coords = coords[hull.vertices] # Coords of points forming the hull
    hull_vertices_centered = original_hull_vertices_coords - centroid
    rotated_hull_vertices_coords = hull_vertices_centered @ rotation_matrix.T + centroid

    # Step 4: Select dorsal points based on rotated Y tolerance
    min_rotated_y = rotated_hull_vertices_coords[:, 1].min()
    dorsal_mask = rotated_hull_vertices_coords[:, 1] <= (min_rotated_y + dorsal_y_tolerance)

    selected_rotated_dorsal_coords = rotated_hull_vertices_coords[dorsal_mask]
    # Get the corresponding original coordinates for plotting/reference
    selected_original_dorsal_coords = original_hull_vertices_coords[dorsal_mask]

    num_dorsal_points = len(selected_rotated_dorsal_coords)
    if num_dorsal_points < 2:
        raise ValueError(f"Found fewer than 2 dorsal points ({num_dorsal_points}) with tolerance {dorsal_y_tolerance}. Try increasing tolerance or check data.")
    print(f"Selected {num_dorsal_points} dorsal hull points based on Y tolerance {dorsal_y_tolerance}.")

    # Step 5: Rotate ALL original coordinates
    print(f"Rotating all original points around centroid: {centroid.round(2)}")
    coords_centered = coords - centroid
    coords_rotated = coords_centered @ rotation_matrix.T + centroid

    rotated_x_col = f'{x_col}_rotated'
    rotated_y_col = f'{y_col}_rotated'
    df[rotated_x_col] = coords_rotated[:, 0]
    df[rotated_y_col] = coords_rotated[:, 1]
    print(f"Added rotated coordinates to columns '{rotated_x_col}' and '{rotated_y_col}'")

    # Return the selected dorsal points (original and rotated)
    return df, hull, selected_original_dorsal_coords, selected_rotated_dorsal_coords, rotation_angle_deg, centroid

def plot_convex_hull(df, x_col, y_col, rotated_x_col, rotated_y_col, hull,
                     original_dorsal_edge_coords, rotated_dorsal_edge_coords,
                     rotation_angle_deg, centroid, output_prefix):
    """
    Generates a plot showing the convex hull and identified dorsal edge.

    Displays:
    - All cells in ROTATED coordinates (faint background).
    - The convex hull outline (in ROTATED coordinates).
    - The selected dorsal edge points (in ROTATED coordinates, highlighted).

    Args:
        df (pd.DataFrame): DataFrame with original and rotated coordinates.
        x_col, y_col (str): Original coordinate column names.
        rotated_x_col, rotated_y_col (str): Rotated coordinate column names.
        hull (scipy.spatial.ConvexHull): The convex hull object (computed on original coords).
        original_dorsal_edge_coords (np.ndarray): (N, 2) Original coords of selected dorsal points.
        rotated_dorsal_edge_coords (np.ndarray): (N, 2) Rotated coords of selected dorsal points.
        rotation_angle_deg (float): Rotation angle applied.
        centroid (np.ndarray): Rotation centroid.
        output_prefix (str): Prefix for the output filename.
    """
    filename = f"{output_prefix}.convex_hull_analysis.jpg"
    print(f"Plotting convex hull analysis to {filename}...")

    plt.figure(figsize=(10, 8))

    # Plot all cells in ROTATED coordinates
    plt.scatter(df[rotated_x_col], df[rotated_y_col], s=1, alpha=0.1, color='grey', label='All Cells (Rotated)')

    # Plot the convex hull outline (in ROTATED coordinates)
    # Need to rotate the hull vertices just like we did in the find_rotate function
    coords = df[[x_col, y_col]].values
    original_hull_vertices_coords = coords[hull.vertices]
    cos_a = np.cos(np.radians(rotation_angle_deg)); sin_a = np.sin(np.radians(rotation_angle_deg))
    # Note: Need the inverse rotation matrix to get back to original alignment if needed,
    # but here we use the same rotation as applied to the points
    # rotation_matrix = np.array([[cos_a, -sin_a], [sin_a,  cos_a]]) # Original Rotation
    # If we rotate by `a`, the matrix is [[cos a, -sin a], [sin a, cos a]]
    rotation_matrix = np.array([[cos_a, sin_a], [-sin_a, cos_a]]) # CHECK THIS - SHOULD BE SAME AS IN FIND FUNCTION

    # Recalculate rotation for plotting the hull outline
    hull_vertices_centered = original_hull_vertices_coords - centroid
    # Use the same angle calculation logic as find_rotate_dorsal_boundary_geometric
    angle_rad_plot = np.radians(rotation_angle_deg) # Use the angle already calculated
    cos_a_plot = np.cos(angle_rad_plot); sin_a_plot = np.sin(angle_rad_plot)
    rotation_matrix_plot = np.array([[cos_a_plot, -sin_a_plot], [sin_a_plot,  cos_a_plot]]) # Use the correct rotation matrix
    rotated_hull_vertices_plot = hull_vertices_centered @ rotation_matrix_plot.T + centroid

    plotted_hull_edge = False
    # hull.simplices provides indices into hull.vertices (which are indices into original coords)
    # We need indices relative to our rotated_hull_vertices_plot array
    # Simplices gives pairs of vertex indices. `hull.vertices` maps these to original point indices.
    # We need to plot using the rotated coordinates of the hull vertices.
    vertex_indices_map = {original_index: new_index for new_index, original_index in enumerate(hull.vertices)}

    for simplex in hull.simplices:
        # simplex contains indices into the original 'coords' array that are vertices
        # Map these indices to the indices within 'rotated_hull_vertices_plot'
        idx1_in_rotated = vertex_indices_map[simplex[0]]
        idx2_in_rotated = vertex_indices_map[simplex[1]]

        pt1_rot = rotated_hull_vertices_plot[idx1_in_rotated]
        pt2_rot = rotated_hull_vertices_plot[idx2_in_rotated]

        label = 'Convex Hull Edge (Rotated)' if not plotted_hull_edge else "_nolegend_"
        plt.plot([pt1_rot[0], pt2_rot[0]], [pt1_rot[1], pt2_rot[1]],
                 'c-', lw=1, alpha=0.8, label=label)
        plotted_hull_edge = True


    # Plot the selected dorsal edge points (in ROTATED coordinates)
    if rotated_dorsal_edge_coords is not None:
        plt.plot(rotated_dorsal_edge_coords[:, 0], rotated_dorsal_edge_coords[:, 1],
                 'm-', lw=3, marker='o', markersize=5,
                 label=f'Selected Dorsal Hull Edge (Rotated)')

    plt.gca().invert_yaxis()
    plt.axis('equal')
    plt.xlabel(f'{rotated_x_col} (μm)')
    plt.ylabel(f'{rotated_y_col} (μm)')
    plt.title(f'Convex Hull Analysis (Rotation: {rotation_angle_deg:.2f}°)')
    plt.legend()
    plt.savefig(filename, dpi=300, bbox_inches='tight')
    plt.close()
    print("Convex hull analysis plot saved.")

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
    io_group = parser.add_argument_group("Input/Output")
    io_group.add_argument("h5ad_file", help="Path to the input h5ad file.")
    io_group.add_argument("-o", "--output_prefix", default="MERFISH", help="Prefix for output files.")

    # Data columns group
    col_group = parser.add_argument_group("Data Columns")
    col_group.add_argument("-x", "--x_col", default="center_x", help="Column name for X coordinates.")
    col_group.add_argument("-y", "--y_col", default="center_y", help="Column name for Y coordinates.")
    col_group.add_argument("-ct", "--celltype_col", default="MERFISH cell type annotation", help="Column name for cell type annotations.")

    # Boundary fitting group
    fit_group = parser.add_argument_group("Boundary Fitting")
    fit_group.add_argument("-m", "--meninges_label", default="meninges-1", help="Label for cells used by 'meninges' boundary method.")
    fit_group.add_argument("-b", "--bins", type=int, default=100, help="Number of X-bins for finding northernmost points ('meninges' method).")
    fit_group.add_argument("--fit_method", choices=['polynomial', 'spline', 'ransac'], default='ransac', help="Method for fitting the curve to the identified boundary points.")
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
    filter_group.add_argument("--filter_method", choices=['none', 'iqr'], default='none', help="Method to filter boundary points before fitting (default: none).")
    filter_group.add_argument("--iqr_factor", type=float, default=0.01, help="Factor for IQR outlier detection (default: 0.01). Used if --filter_method='iqr'.")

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

    args = parser.parse_args()

    # Basic validation
    if args.bins <= 0:
        parser.error("Number of bins must be positive.")
    if args.fit_method in ['polynomial', 'ransac'] and args.poly_degree < 1:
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

def main():
    """
    Main execution function for the script.

    Orchestrates the entire analysis pipeline:
    1.  Parses command line arguments using `parse_args`.
    2.  Loads the specified H5AD file into an AnnData object.
    3.  Prepares a Pandas DataFrame containing necessary cell metadata (coordinates, type).
    4.  Identifies initial boundary points using the specified `boundary_method`.
        - For 'meninges': Finds northernmost cells of a specific type. No rotation applied.
        - For 'geometric' or 'density': Computes a hull (overall or dense), identifies a
          likely dorsal edge, calculates a rotation angle to make this edge horizontal,
          rotates all cell coordinates, and selects multiple points along the rotated
          dorsal edge based on Y-tolerance. Adds rotated coordinates to the DataFrame.
    5.  Fits the northern boundary curve using `fit_northern_boundary` based on the initial
        points (potentially rotated) and chosen fitting parameters (`fit_method`, etc.).
    6.  Plots the fitted boundary and the points used using `plot_boundary_fit`.
    7.  Computes the depth for each cell relative to the boundary using `compute_depths`
        (uses rotated coordinates if applicable).
    8.  Generates a spatial map colored by depth using `plot_cells_by_depth`.
    9.  Optionally runs requested analyses based on command-line flags (using potentially
        rotated coordinates where spatial position matters):
        - `plot_highlighted_types`
        - `plot_cell_type_depth_distributions` (Analysis 1 - uses depth)
        - `plot_layer_proportions` (Analysis 2 - uses depth)
        - `plot_expression_vs_depth` (Analysis 3 - uses depth)
        - `differential_expression_by_depth` (Analysis 4 - uses depth)
        - `neighborhood_composition_by_depth` (Analysis 5 - uses coordinates and depth)
    10. Saves the calculated depths and relevant metadata (including original and potentially
        rotated coordinates) to a CSV file using `save_depths`.
    11. Includes error handling for common issues like file not found or value errors
        during analysis steps.
    """
    args = parse_args()

    try:
        # Load Data
        print(f"Loading data from {args.h5ad_file}...")
        adata = sc.read_h5ad(args.h5ad_file)

        # Prepare DataFrame
        print("Preparing DataFrame...")
        required_cols = [args.x_col, args.y_col, args.celltype_col]
        if not all(col in adata.obs.columns for col in required_cols):
            raise ValueError(f"adata.obs missing one or more required columns: {required_cols}. Available: {list(adata.obs.columns)}")
        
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

        # Boundary finding and rotation
        if args.boundary_method == 'geometric':
            # Pass tolerance, capture selected points (original/rotated)
            df, hull_obj, original_dorsal_points, rotated_dorsal_points, rotation_angle, centroid = \
                find_rotate_dorsal_boundary_geometric(df, args.x_col, args.y_col, args.dorsal_y_tolerance)

            x_coord_col_to_use = f'{args.x_col}_rotated'
            y_coord_col_to_use = f'{args.y_col}_rotated'
            print(f"Using rotated coordinates: '{x_coord_col_to_use}', '{y_coord_col_to_use}'")

            if hull_obj: # Plot overall hull but highlight the selected dorsal points
                plot_convex_hull(df=df, x_col=args.x_col, y_col=args.y_col,
                                 rotated_x_col=x_coord_col_to_use, rotated_y_col=y_coord_col_to_use,
                                 hull=hull_obj,
                                 original_dorsal_edge_coords=original_dorsal_points, # Now multiple points
                                 rotated_dorsal_edge_coords=rotated_dorsal_points, # Now multiple points
                                 rotation_angle_deg=rotation_angle, centroid=centroid,
                                 output_prefix=args.output_prefix)
            predefined_points_for_fit = rotated_dorsal_points # Pass selected points

        elif args.boundary_method == 'density':
            # Pass tolerance, capture selected points (original/rotated)
            df, hull_obj, original_dorsal_points, rotated_dorsal_points, rotation_angle, centroid, \
            grid_coords, density_values, threshold_val = \
                find_rotate_dorsal_boundary_density(df, args.x_col, args.y_col,
                                                  grid_bins=args.kde_grid_bins,
                                                  threshold_percentile=args.kde_threshold_percentile,
                                                  dorsal_y_tolerance=args.dorsal_y_tolerance) # Pass tolerance

            x_coord_col_to_use = f'{args.x_col}_rotated'
            y_coord_col_to_use = f'{args.y_col}_rotated'
            print(f"Using rotated coordinates based on density: '{x_coord_col_to_use}', '{y_coord_col_to_use}'")

            plot_density_map(grid_coords=grid_coords, density_values=density_values,
                              threshold_value=threshold_val, dense_hull=hull_obj,
                              original_dorsal_edge_coords=original_dorsal_points, # Now multiple points
                              output_prefix=args.output_prefix,
                              grid_bins=args.kde_grid_bins)

            if rotated_dorsal_points is not None:
                 predefined_points_for_fit = rotated_dorsal_points # Pass selected points
            else:
                 print("Warning: Density method did not identify dorsal points; boundary fit may fail or be inaccurate.")
                 predefined_points_for_fit = None # Ensure it's None if points weren't found

        # Fit boundary - now uses the list of points from geometric/density
        # The predefined_boundary_points arg now receives multiple points
        boundary_func, orig_boundary_points, final_inlier_points, fit_description, min_fit_x, max_fit_x = fit_northern_boundary(
            df=df,
            celltype_column=args.celltype_col,
            x_col=x_coord_col_to_use,
            y_col=y_coord_col_to_use,
            bins=args.bins,
            meninges_label=args.meninges_label,
            filter_method=args.filter_method,
            iqr_factor=args.iqr_factor,
            fit_method=args.fit_method, # Use the requested fit method
            poly_degree=args.poly_degree, # Use the requested degree
            ransac_threshold=args.ransac_threshold,
            boundary_method=args.boundary_method,
            predefined_boundary_points=predefined_points_for_fit # Pass the list of points
        )

        # Plot boundary fit (using potentially rotated coords)
        plot_boundary_fit(df, boundary_func, orig_boundary_points, final_inlier_points,
                          fit_description, x_coord_col_to_use, y_coord_col_to_use, args.output_prefix)

        # Compute depths (using potentially rotated coords)
        df = compute_depths(df, boundary_func, x_coord_col_to_use, y_coord_col_to_use, min_fit_x, max_fit_x)

        # Visualize full map colored by depth (using potentially rotated coords)
        plot_cells_by_depth(df, x_coord_col_to_use, y_coord_col_to_use, args.output_prefix)

        # Optional: Highlight selected cell types (using potentially rotated coords)
        if args.highlight:
            print(f"Highlighting cell types: {', '.join(args.highlight)}")
            plot_highlighted_types(df, args.highlight, args.celltype_col,
                                   x_coord_col_to_use, y_coord_col_to_use, args.output_prefix)
        else:
            print("No cell types specified for highlighting (--highlight). Skipping highlight plot.")

        # Optional: Plot depth distributions per cell type
        if args.plot_depth_distributions:
            plot_cell_type_depth_distributions(df, args.celltype_col, 'depth_from_north', args.output_prefix)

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

    # Some common errors
    except FileNotFoundError:
        print(f"\nError: Input file not found at {args.h5ad_file}", file=sys.stderr)
        sys.exit(1)
    except ValueError as e: # Catch value errors from fitting etc.
        print(f"\nError during analysis: {e}", file=sys.stderr)
        sys.exit(1)
    except Exception as e: # Catch any other unexpected errors
        print(f"\nAn unexpected error occurred: {e}", file=sys.stderr)
        import traceback
        traceback.print_exc()
        sys.exit(1)

# Run the script
if __name__ == "__main__":
    main()

