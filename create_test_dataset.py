"""
Create a test dataset from GSE5281 with balanced groups
This will be used to verify the full pipeline works
"""

from geo_series_parser import load_geo_dataset, parse_series_matrix
import pandas as pd

file_path = 'data/GSE5281_series_matrix.txt.gz'

# Parse to get metadata
parsed = parse_series_matrix(file_path)

# Identify control and affected samples
control_idx = []
affected_idx = []

for i, sample_id in enumerate(parsed['sample_ids']):
    if sample_id in parsed['metadata']:
        title = parsed['metadata'][sample_id].get('Sample_title', '').lower()
        
        if 'control' in title:
            control_idx.append(i)
        elif 'affected' in title:
            affected_idx.append(i)

# Create balanced subset
n_per_group = 15
balance_control = control_idx[:n_per_group]
balance_affected = affected_idx[:n_per_group]
subset_indices = balance_control + balance_affected

print(f"[OK] Control amostras selecionadas: {n_per_group}")
print(f"[OK] Affected amostras selecionadas: {n_per_group}")

# Load subset
subset_expr = load_geo_dataset(file_path, sample_indices=subset_indices)

# Create sample labels
sample_ids_subset = [parsed['sample_ids'][i] for i in subset_indices]
sample_labels = ['Control'] * n_per_group + ['Affected'] * n_per_group

# Create metadata
metadata_rows = []
for i, sample_id in enumerate(sample_ids_subset):
    row = {
        'Sample_ID': sample_id,
        'Group': sample_labels[i]
    }
    if sample_id in parsed['metadata']:
        row.update(parsed['metadata'][sample_id])
    metadata_rows.append(row)

metadata_df = pd.DataFrame(metadata_rows)

# Save as CSV
output_file = 'data/GSE5281_test_balanced.csv'
subset_expr.to_csv(output_file)
print(f"[OK] Dataset salvo em: {output_file}")
print(f"[OK] Shape: {subset_expr.shape} (probes x samples)")

# Save metadata
metadata_file = 'data/GSE5281_test_balanced_metadata.csv'
metadata_df.to_csv(metadata_file, index=False)
print(f"[OK] Metadados salvos em: {metadata_file}")

# Print sample info
print(f"\n=== INFORMACAO DAS AMOSTRAS ===\n")
print(f"Primeiras 3 Control:")
for i in range(3):
    print(f"  {sample_ids_subset[i]}: {sample_labels[i]}")

print(f"\nUltimas 3 Affected:")
for i in range(-3, 0):
    print(f"  {sample_ids_subset[i]}: {sample_labels[i]}")

# Show expression range
print(f"\n=== ESTATISTICAS DE EXPRESSAO ===\n")
print(f"Min: {subset_expr.values.min():.2f}")
print(f"Max: {subset_expr.values.max():.2f}")
print(f"Mean: {subset_expr.values.mean():.2f}")
print(f"SD: {subset_expr.values.std():.2f}")
