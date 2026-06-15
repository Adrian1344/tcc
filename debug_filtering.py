"""
Debug script para testar filtragem de genes
"""

import pandas as pd
import numpy as np
from microarray_reader import MicroarrayReader
from rma_normalization import RMANormalization
from statistical_filtering import StatisticalFiltering

# 1. Carregar dados
print("="*70)
print("1. CARREGANDO DADOS")
print("="*70)

reader = MicroarrayReader()
raw_data = reader.read_csv("data/microarray_sample.txt", sep='\t')

print(f"Shape dos dados brutos: {raw_data.shape}")
print(f"\nPrimeiras linhas:")
print(raw_data.head())
print(f"\nÚltimas linhas:")
print(raw_data.tail())

# 2. Normalizar dados
print("\n" + "="*70)
print("2. NORMALIZANDO DADOS (RMA)")
print("="*70)

rma = RMANormalization()
normalized_data = rma.normalize_rma(raw_data, steps=['background', 'quantile', 'log', 'median_polish'])

print(f"Shape dos dados normalizados: {normalized_data.shape}")
print(f"\nPrimeiras linhas normalizadas:")
print(normalized_data.head())
print(f"\nEstatísticas dos dados normalizados:")
print(normalized_data.describe())

# 3. Tentar filtragem com diferentes thresholds
print("\n" + "="*70)
print("3. TESTANDO FILTRAGEM COM DIFERENTES THRESHOLDS")
print("="*70)

n_samples = normalized_data.shape[1]
control_idx = list(range(n_samples // 2))
treatment_idx = list(range(n_samples // 2, n_samples))

print(f"Índices controle: {control_idx}")
print(f"Índices tratamento: {treatment_idx}")

# Test 1: Threshold muito baixo
print("\n--- TEST 1: p_value=1.0, fc=1.0 (praticamente sem filtro) ---")
filtering = StatisticalFiltering()
results, filtered = filtering.filter_genes(
    normalized_data,
    control_indices=control_idx,
    treatment_indices=treatment_idx,
    p_value_threshold=1.0,
    fold_change_threshold=1.0,
    use_fdr=False
)
print(f"Genes encontrados: {len(filtered)}")
print(f"\nResultados amostra (primeiros 5):")
print(results.head())

# Test 2: Com valores mais altos
print("\n--- TEST 2: p_value=0.5, fc=1.2 ---")
filtering2 = StatisticalFiltering()
results2, filtered2 = filtering2.filter_genes(
    normalized_data,
    control_indices=control_idx,
    treatment_indices=treatment_idx,
    p_value_threshold=0.5,
    fold_change_threshold=1.2,
    use_fdr=False
)
print(f"Genes encontrados: {len(filtered2)}")

# Test 3: Com values finais do slider
print("\n--- TEST 3: p_value=0.1, fc=1.4 (slider defaults) ---")
filtering3 = StatisticalFiltering()
results3, filtered3 = filtering3.filter_genes(
    normalized_data,
    control_indices=control_idx,
    treatment_indices=treatment_idx,
    p_value_threshold=0.1,
    fold_change_threshold=1.4,  # 2^0.5 = 1.414
    use_fdr=True
)
print(f"Genes encontrados: {len(filtered3)}")

# Análise dos resultados
print("\n" + "="*70)
print("ANÁLISE DOS RESULTADOS")
print("="*70)

print(f"\nDistribuição de Fold_Change_abs em TEST 1 (sem filtro):")
print(f"  Min: {results['Fold_Change_abs'].min():.4f}")
print(f"  Max: {results['Fold_Change_abs'].max():.4f}")
print(f"  Media: {results['Fold_Change_abs'].mean():.4f}")
print(f"  Mediana: {results['Fold_Change_abs'].median():.4f}")

print(f"\nDistribuição de Pvalue_adjusted em TEST 1 (sem filtro):")
print(f"  Min: {results['Pvalue_adjusted'].min():.4e}")
print(f"  Max: {results['Pvalue_adjusted'].max():.4e}")
print(f"  Media: {results['Pvalue_adjusted'].mean():.4e}")
print(f"  Mediana: {results['Pvalue_adjusted'].median():.4e}")

print(f"\nGenes com FC > 1.0:")
fc_gt_1 = (results['Fold_Change_abs'] > 1.0).sum()
print(f"  {fc_gt_1}")

print(f"\nGenes com p < 0.1:")
p_lt_01 = (results['Pvalue_adjusted'] < 0.1).sum()
print(f"  {p_lt_01}")

print(f"\nGenes com FC > 1.0 E p < 0.1:")
both = ((results['Fold_Change_abs'] > 1.0) & (results['Pvalue_adjusted'] < 0.1)).sum()
print(f"  {both}")

# Top genes
print(f"\nTop 10 genes por Fold_Change_abs:")
print(results.nlargest(10, 'Fold_Change_abs')[['Mean_Control', 'Mean_Treatment', 'Fold_Change_log2', 'Pvalue_adjusted']])
