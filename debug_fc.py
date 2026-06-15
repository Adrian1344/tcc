"""
Debug fold-change values to ensure they're reasonable
"""

import pandas as pd
import numpy as np

expr_file = 'data/GSE5281_test_balanced.csv'

# Load
expr = pd.read_csv(expr_file, index_col=0)

print(f"Expression matrix shape: {expr.shape}")
print(f"Data type of values: {expr.iloc[0, 0].__class__.__name__}")
print(f"\nFirst few rows:")
print(expr.iloc[:3, :3])

print(f"\nFirst few columns:")
print(expr.iloc[:3])

# Check for problematic probes with extreme fold-changes
metadata_file = 'data/GSE5281_test_balanced_metadata.csv'
metadata = pd.read_csv(metadata_file)

control_idx = [i for i, g in enumerate(metadata['Group']) if g == 'Control']
affected_idx = [i for i, g in enumerate(metadata['Group']) if g == 'Affected']

sample_names = list(expr.columns)
control_samples = [sample_names[i] for i in control_idx]
affected_samples = [sample_names[i] for i in affected_idx]

control_expr = expr[control_samples]
affected_expr = expr[affected_samples]

print(f"\n\nControl expression stats:")
print(f"  Min: {control_expr.values.min():.4f}")
print(f"  Max: {control_expr.values.max():.4f}")
print(f"  Mean: {control_expr.values.mean():.4f}")

print(f"\nAffected expression stats:")
print(f"  Min: {affected_expr.values.min():.4f}")
print(f"  Max: {affected_expr.values.max():.4f}")
print(f"  Mean: {affected_expr.values.mean():.4f}")

# Check specific probes with extreme FC
probe_id = '"221501_x_at"'
if probe_id in expr.index:
    control_vals = control_expr.loc[probe_id].values
    affected_vals = affected_expr.loc[probe_id].values
    
    print(f"\n\nProbe {probe_id}:")
    print(f"  Control values: {control_vals}")
    print(f"  Affected values: {affected_vals}")
    print(f"  Control mean: {control_vals.mean():.4f}")
    print(f"  Affected mean: {affected_vals.mean():.4f}")
    print(f"  FC (log2): {affected_vals.mean() - control_vals.mean():.4f}")
