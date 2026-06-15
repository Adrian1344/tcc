"""
Criar dataset GSE5281 reduzido (10k probes) para performance adequada
"""

import pandas as pd
import numpy as np

# Load full dataset
expr_file = 'data/GSE5281_test_balanced.csv'
metadata_file = 'data/GSE5281_test_balanced_metadata.csv'

expr = pd.read_csv(expr_file, index_col=0)
metadata = pd.read_csv(metadata_file)

print(f"[OK] Dataset original: {expr.shape} (probes x samples)")

# Select top 10k probes by variance (those with most biological signal)
variances = expr.var(axis=1)
top_10k_idx = variances.nlargest(10000).index

expr_reduced = expr.loc[top_10k_idx]

# Save reduced dataset
output_expr = 'data/GSE5281_test_balanced_10k.csv'
expr_reduced.to_csv(output_expr)

output_meta = 'data/GSE5281_test_balanced_10k_metadata.csv'
metadata.to_csv(output_meta, index=False)

print(f"[OK] Dataset reduzido: {expr_reduced.shape} (probes x samples)")
print(f"[OK] Salvos em:")
print(f"     - {output_expr}")
print(f"     - {output_meta}")

# Show variance stats
print(f"\n[OK] Variância dos top 10k probes:")
print(f"     Min: {expr_reduced.var(axis=1).min():.4f}")
print(f"     Max: {expr_reduced.var(axis=1).max():.4f}")
print(f"     Mean: {expr_reduced.var(axis=1).mean():.4f}")
