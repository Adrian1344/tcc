"""
Test full analysis pipeline with balanced GSE5281 data
"""

import pandas as pd
import numpy as np
from scipy.stats import ttest_ind
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

# Load test dataset
expr_file = 'data/GSE5281_test_balanced.csv'
metadata_file = 'data/GSE5281_test_balanced_metadata.csv'

print("\n=== TESTE DE PIPELINE COMPLETO ===\n")

# Load expression matrix
expr = pd.read_csv(expr_file, index_col=0)
print(f"[OK] Expression matrix loaded: {expr.shape}")

# Load metadata
metadata = pd.read_csv(metadata_file)
print(f"[OK] Metadata loaded: {metadata.shape}")

# Get group indices
control_idx = [i for i, g in enumerate(metadata['Group']) if g == 'Control']
affected_idx = [i for i, g in enumerate(metadata['Group']) if g == 'Affected']
print(f"[OK] Control samples: {len(control_idx)}")
print(f"[OK] Affected samples: {len(affected_idx)}")

# Get column names (sample names)
sample_names = list(expr.columns)
control_samples = [sample_names[i] for i in control_idx]
affected_samples = [sample_names[i] for i in affected_idx]

# Extract expression values
control_expr = expr[control_samples].values.T  # samples x genes
affected_expr = expr[affected_samples].values.T  # samples x genes

print(f"\nControl expression shape: {control_expr.shape}")
print(f"Affected expression shape: {affected_expr.shape}")

# Calculate statistics for each probe
fold_changes = []
p_values = []
probe_ids = []

for i, probe_id in enumerate(expr.index):
    control_vals = control_expr[:, i]
    affected_vals = affected_expr[:, i]
    
    # Skip if has NaN or zero
    if np.isnan(control_vals).any() or np.isnan(affected_vals).any():
        continue
    if np.all(control_vals == 0) or np.all(affected_vals == 0):
        continue
    
    # Calculate fold change
    mean_control = np.mean(control_vals)
    mean_affected = np.mean(affected_vals)
    
    # For linear data: calculate log2(FC)
    if mean_control > 0 and mean_affected > 0:
        fc_log2 = np.log2(mean_affected / mean_control)
    else:
        continue
    
    # Calculate p-value
    t_stat, p_val = ttest_ind(affected_vals, control_vals)
    
    fold_changes.append(fc_log2)
    p_values.append(p_val)
    probe_ids.append(probe_id)

# Convert to arrays
fold_changes = np.array(fold_changes)
p_values = np.array(p_values)
probe_ids = np.array(probe_ids)

print(f"\n[OK] Calculadas estatisticas para {len(probe_ids)} probes")
print(f"[OK] Fold-changes: min={fold_changes.min():.4f}, max={fold_changes.max():.4f}, mean={fold_changes.mean():.4f}")

# Apply FDR correction
rejected, corrected_pvals, _, _ = multipletests(p_values, method='fdr_bh', alpha=0.05)

print(f"[OK] Correcao FDR aplicada")
print(f"[OK] Probes significativos (adj_p<0.05): {np.sum(rejected)}")

# Apply filters
p_threshold = 0.05
fc_threshold = 1.0  # log2 scale

sig_mask = (rejected) & (np.abs(fold_changes) > fc_threshold)
sig_count = np.sum(sig_mask)

print(f"\n[OK] Filtros aplicados:")
print(f"    - adj_p < {p_threshold}: YES")
print(f"    - |log2FC| > {fc_threshold}: YES")
print(f"    - Probes encontrados: {sig_count}")

# Show top genes
if sig_count > 0:
    sig_idx = np.where(sig_mask)[0]
    sorted_idx = sig_idx[np.argsort(np.abs(fold_changes[sig_idx]))[::-1]][:10]
    
    print(f"\n[OK] Top 10 genes significativos:\n")
    print(f"{'Probe ID':<20}{'log2FC':>10}{'p-value':>12}{'adj_p-val':>12}")
    print("-" * 54)
    
    for idx in sorted_idx:
        print(f"{probe_ids[idx]:<20}{fold_changes[idx]:>10.4f}{p_values[idx]:>12.2e}{corrected_pvals[idx]:>12.2e}")
else:
    print(f"\n[AVISO] Nenhum gene significativo encontrado!")
    print(f"\nTop 10 genes por fold-change (sem considerar p-value):")
    print(f"\n{'Probe ID':<20}{'log2FC':>10}{'p-value':>12}")
    print("-" * 42)
    
    top_idx = np.argsort(np.abs(fold_changes))[::-1][:10]
    for idx in top_idx:
        print(f"{probe_ids[idx]:<20}{fold_changes[idx]:>10.4f}{p_values[idx]:>12.2e}")

# Summary statistics
print(f"\n\n=== RESUMO ===")
print(f"Total probes: {len(probe_ids)}")
print(f"Probes significativos: {sig_count}")
print(f"Percentual: {100*sig_count/len(probe_ids):.2f}%")
