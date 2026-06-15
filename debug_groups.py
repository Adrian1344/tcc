"""
Debug script para verificar comparacao entre grupos
"""

import pandas as pd
import numpy as np
from microarray_reader import MicroarrayReader
from rma_normalization import RMANormalization
from statistical_filtering import StatisticalFiltering

# 1. Carregar dados
print("=" * 70)
print("1. CARREGANDO DADOS")
print("=" * 70)

reader = MicroarrayReader()
raw_data = reader.read_csv("data/microarray_sample.txt", sep='\t')

print(f"\nShape: {raw_data.shape}")
print(f"\nAmostras (colunas):")
for i, col in enumerate(raw_data.columns):
    print(f"  Indice {i}: {col}")

# 2. Normalizar
print("\n" + "=" * 70)
print("2. NORMALIZANDO")
print("=" * 70)

rma = RMANormalization()
normalized_data = rma.normalize_rma(raw_data, steps=['background', 'quantile', 'log', 'median_polish'])

print(f"\nDados normalizados - Primeiras 3 linhas:")
print(normalized_data.head(3))

# 3. Comparacao MANUAL
print("\n" + "=" * 70)
print("3. COMPARACAO MANUAL (verificar grupos)")
print("=" * 70)

# Definir grupos manualmente baseado no nome
control_cols = [col for col in normalized_data.columns if 'Control' in col]
treatment_cols = [col for col in normalized_data.columns if 'MIH' in col or 'Alzheimer' in col]

print(f"\nGrupo Control automaticamente detectado:")
print(f"  Colunas: {control_cols}")
print(f"  Indices: {[i for i, col in enumerate(normalized_data.columns) if col in control_cols]}")

print(f"\nGrupo Tratamento automaticamente detectado:")
print(f"  Colunas: {treatment_cols}")
print(f"  Indices: {[i for i, col in enumerate(normalized_data.columns) if col in treatment_cols]}")

# Extrair dados dos grupos
control_data = normalized_data[control_cols]
treatment_data = normalized_data[treatment_cols]

print(f"\n{'='*70}")
print("VALORES POR AMOSTRA - Gene TP53 (exemplo)")
print(f"{'='*70}")

if 'TP53' in normalized_data.index:
    print(f"\nControl (media = {control_data.loc['TP53'].mean():.4f}):")
    for col in control_cols:
        print(f"  {col}: {control_data.loc['TP53', col]:.4f}")
    
    print(f"\nTratamento (media = {treatment_data.loc['TP53'].mean():.4f}):")
    for col in treatment_cols:
        print(f"  {col}: {treatment_data.loc['TP53', col]:.4f}")
    
    # Calculo manual do fold-change
    mean_ctrl = control_data.loc['TP53'].mean()
    mean_treat = treatment_data.loc['TP53'].mean()
    fc = mean_treat - mean_ctrl  # log2 scale
    
    print(f"\nFold-Change (log2): {fc:.4f}")
    print(f"Fold-Change (linear): {2**fc:.2f}x")

# 4. Fazer filtragem correta
print(f"\n{'='*70}")
print("FILTRAGEM COM GRUPOS CORRETOS")
print(f"{'='*70}")

control_idx = [i for i, col in enumerate(normalized_data.columns) if col in control_cols]
treatment_idx = [i for i, col in enumerate(normalized_data.columns) if col in treatment_cols]

print(f"\nControl indices: {control_idx}")
print(f"Treatment indices: {treatment_idx}")

filtering = StatisticalFiltering()
results, filtered = filtering.filter_genes(
    normalized_data,
    control_indices=control_idx,
    treatment_indices=treatment_idx,
    p_value_threshold=1.0,  # Aceita todos
    fold_change_threshold=1.01,  # Minimo (1% de mudança)
    use_fdr=False
)

print(f"\nVerificando fold-change manual para vários genes:")
for gene in ['TP53', 'BCL2', 'BAX', 'CASP3', 'CASP9']:
    if gene in normalized_data.index:
        mean_ctrl = control_data.loc[gene].mean()
        mean_treat = treatment_data.loc[gene].mean()
        fc_log2 = mean_treat - mean_ctrl
        print(f"{gene:10s}: C={mean_ctrl:.4f}, T={mean_treat:.4f}, FC_log2={fc_log2:.4f}")


if len(filtered) > 0:
    print(f"\nTop 10 genes:")
    print(filtered.nlargest(10, 'Fold_Change_abs')[['Mean_Control', 'Mean_Treatment', 'Fold_Change_log2', 'Pvalue_adjusted', 'Regulation']])
