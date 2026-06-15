"""
REFERÊNCIA RÁPIDA: Filtro Biológico para DEGs
Exemplos práticos e receitas para uso imediato
"""

# ============================================================================
# EXEMPLO 1: USO MAIS SIMPLES POSSÍVEL
# ============================================================================

from biological_filter import BiologicalFilter
import pandas as pd

# Seus resultados de DEG (deve ter: Fold_Change_log2, Pvalue_adjusted, Regulation)
deg_results = pd.read_csv("seus_resultados_deg.csv", index_col=0)

# Aplicar filtro (uma linha!)
bio_filter = BiologicalFilter()
results = bio_filter.apply_biological_filter(deg_results)

# Acessar resultados
upregulated = results['upregulated']
downregulated = results['downregulated']


# ============================================================================
# EXEMPLO 2: COM THRESHOLDS CUSTOMIZADOS
# ============================================================================

# Para análise muito restritiva (apenas genes mais relevantes)
strict_results = bio_filter.apply_biological_filter(
    deg_results,
    score_threshold_up=0.25,
    score_threshold_down=0.25
)

# Para análise permissiva (exploração inicial)
permissive_results = bio_filter.apply_biological_filter(
    deg_results,
    score_threshold_up=0.05,
    score_threshold_down=0.05
)

# Para doenças neurodegenerativas (recomendado)
neuro_results = bio_filter.apply_biological_filter(
    deg_results,
    score_threshold_up=0.15,
    score_threshold_down=0.20
)


# ============================================================================
# EXEMPLO 3: VALIDAR BIOMARCADORES ESPECÍFICOS
# ============================================================================

# Verificar se seus genes de interesse estão nos resultados
genes_of_interest = ['TREM2', 'CLU', 'REST', 'NPTXR']

for gene in genes_of_interest:
    if gene in upregulated.index:
        score = upregulated.loc[gene, 'biological_score']
        fc = 2 ** upregulated.loc[gene, 'Fold_Change_log2']
        print(f"{gene}: UP | Score: {score:.2f} | FC: {fc:.2f}x")
    elif gene in downregulated.index:
        score = downregulated.loc[gene, 'biological_score']
        fc = 2 ** abs(downregulated.loc[gene, 'Fold_Change_log2'])
        print(f"{gene}: DOWN | Score: {score:.2f} | FC: {fc:.2f}x")
    else:
        print(f"{gene}: NOT FOUND - não foi significativamente alterado")


# ============================================================================
# EXEMPLO 4: COMBINAR COM FILTRAGEM ESTATÍSTICA
# ============================================================================

from statistical_filtering import StatisticalFiltering

# Seus dados brutos de microarray
data = pd.read_csv("seus_dados.csv", index_col=0)

# 1. Filtragem estatística
stat_filter = StatisticalFiltering()
results_all, deg_results = stat_filter.filter_genes(
    data,
    control_indices=[0, 1, 2],      # Controle
    treatment_indices=[3, 4, 5],    # Tratamento
    p_value_threshold=0.05,
    fold_change_threshold=2.0
)

# 2. Filtro biológico
bio_filter = BiologicalFilter()
bio_results = bio_filter.apply_biological_filter(deg_results)

# 3. Salvar
bio_filter.save_results(bio_results, output_dir="data")


# ============================================================================
# EXEMPLO 5: ANÁLISE DE PERFIL IMUNOLÓGICO
# ============================================================================

# Focar apenas em genes com resposta imune alterada
bio_results = bio_filter.apply_biological_filter(deg_results, score_threshold_up=0.15)
immune_genes = bio_results['upregulated']

# Top 10 genes mais inflamatórios
print("\nTop 10 Genes com Resposta Imune Alterada:")
print(immune_genes[['biological_score', 'Fold_Change_abs', 'Pvalue_adjusted']].head(10))

# Biomarcadores chave encontrados
key_markers = bio_results['upregulated_key_biomarkers']
print(f"\nBiomarcadores Imunológicos: {', '.join(key_markers.index)}")


# ============================================================================
# EXEMPLO 6: ANÁLISE DE SINALIZAÇÃO SINÁPTICA
# ============================================================================

# Focar em genes com alterações sinápticas
bio_results = bio_filter.apply_biological_filter(deg_results, score_threshold_down=0.20)
synaptic_genes = bio_results['downregulated']

# Genes mais afetados
print("\nGenes com Alterações Sinápticas:")
print(synaptic_genes[['biological_score', 'Fold_Change_abs', 'Pvalue_adjusted']].head(10))

# Verificar biomarcadores esperados
expected_markers = ['REST', 'NPTXR', 'SYN1', 'SNAP25']
found_markers = [m for m in expected_markers if m in bio_results['downregulated_key_biomarkers'].index]
print(f"\nBiomarcadores Sinápticos Encontrados: {', '.join(found_markers)}")


# ============================================================================
# EXEMPLO 7: EXPORTAR PARA ANÁLISE ADICIONAL
# ============================================================================

# Genes UP para análise de vias inflamatórias
upregulated.to_csv("genes_immune_response.csv")

# Genes DOWN para análise de sinalização sináptica
downregulated.to_csv("genes_synaptic_dysfunction.csv")

# Apenas biomarcadores para validação experimental
bio_results['upregulated_key_biomarkers'].to_csv("validation_candidates_up.csv")
bio_results['downregulated_key_biomarkers'].to_csv("validation_candidates_down.csv")


# ============================================================================
# EXEMPLO 8: CRIAR RANKINGS DE GENES
# ============================================================================

# Ranking por score biológico (mais relevante biologicamente)
top_by_score = upregulated.nlargest(10, 'biological_score')
print("\nTop 10 por Relevância Biológica:")
print(top_by_score[['biological_score', 'Fold_Change_log2']])

# Ranking por fold-change (mais alterado)
top_by_fc = upregulated.nlargest(10, 'Fold_Change_abs')
print("\nTop 10 por Magnitude de Alteração:")
print(top_by_fc[['Fold_Change_log2', 'biological_score']])

# Ranking por p-valor (mais significativo)
top_by_pval = upregulated.nsmallest(10, 'Pvalue_adjusted')
print("\nTop 10 por Significância Estatística:")
print(top_by_pval[['Pvalue_adjusted', 'biological_score']])


# ============================================================================
# EXEMPLO 9: COMPARAR DIFERENTES THRESHOLDS
# ============================================================================

import matplotlib.pyplot as plt

# Aplicar filtro com diferentes thresholds
thresholds = [0.05, 0.10, 0.15, 0.20, 0.25]
results_by_threshold = []

for threshold in thresholds:
    results = bio_filter.apply_biological_filter(
        deg_results,
        score_threshold_up=threshold,
        score_threshold_down=threshold
    )
    results_by_threshold.append({
        'threshold': threshold,
        'up_count': len(results['upregulated']),
        'down_count': len(results['downregulated'])
    })

# Visualizar
df_thresholds = pd.DataFrame(results_by_threshold)
fig, ax = plt.subplots()
ax.plot(df_thresholds['threshold'], df_thresholds['up_count'], 'o-', label='UP-regulados')
ax.plot(df_thresholds['threshold'], df_thresholds['down_count'], 's-', label='DOWN-regulados')
ax.set_xlabel('Score Threshold')
ax.set_ylabel('Número de Genes')
ax.set_title('Genes vs Threshold')
ax.legend()
plt.show()


# ============================================================================
# EXEMPLO 10: ANÁLISE DE METADATA DO RESULTADO
# ============================================================================

print("\n=== ANÁLISE DE METADADOS ===")
print(f"Total de genes UP: {len(upregulated)}")
print(f"  - Biomarcadores: {upregulated['is_key_biomarker'].sum()}")
print(f"  - Score médio: {upregulated['biological_score'].mean():.3f}")
print(f"  - Fold-change médio: {2**upregulated['Fold_Change_log2'].mean():.2f}x")

print(f"\nTotal de genes DOWN: {len(downregulated)}")
print(f"  - Biomarcadores: {downregulated['is_key_biomarker'].sum()}")
print(f"  - Score médio: {downregulated['biological_score'].mean():.3f}")
print(f"  - Fold-change médio: {2**abs(downregulated['Fold_Change_log2'].mean()):.2f}x")

# Genes com maior relevância biológica
print(f"\nGene com maior score UP: {upregulated['biological_score'].idxmax()}")
print(f"Gene com maior score DOWN: {downregulated['biological_score'].idxmax()}")


# ============================================================================
# EXEMPLO 11: INTEGRAÇÃO COM VISUALIZAÇÃO
# ============================================================================

import matplotlib.pyplot as plt
import seaborn as sns

# Scatter plot: Score vs Fold-change
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

# UP
ax1.scatter(upregulated['biological_score'], upregulated['Fold_Change_log2'],
           alpha=0.6, s=100)
ax1.set_xlabel('Biological Score')
ax1.set_ylabel('Log2 Fold-Change')
ax1.set_title('UP-regulados (Imune/Inflamação)')
ax1.grid(True, alpha=0.3)

# Anotar biomarcadores
for gene in upregulated[upregulated['is_key_biomarker']].index:
    row = upregulated.loc[gene]
    ax1.annotate(gene, (row['biological_score'], row['Fold_Change_log2']),
                fontsize=9, fontweight='bold')

# DOWN
ax2.scatter(downregulated['biological_score'], downregulated['Fold_Change_log2'],
           alpha=0.6, s=100, color='red')
ax2.set_xlabel('Biological Score')
ax2.set_ylabel('Log2 Fold-Change')
ax2.set_title('DOWN-regulados (Sináptico/Neuronal)')
ax2.grid(True, alpha=0.3)

# Anotar biomarcadores
for gene in downregulated[downregulated['is_key_biomarker']].index:
    row = downregulated.loc[gene]
    ax2.annotate(gene, (row['biological_score'], row['Fold_Change_log2']),
                fontsize=9, fontweight='bold')

plt.tight_layout()
plt.show()


# ============================================================================
# EXEMPLO 12: RECEITA RÁPIDA PARA STREAMLIT
# ============================================================================

# import streamlit as st

# st.subheader("Biological Filter")
# threshold = st.slider("Score threshold", 0.0, 1.0, 0.1)

# if st.button("Apply"):
#     bio_filter = BiologicalFilter()
#     results = bio_filter.apply_biological_filter(
#         deg_results,
#         score_threshold_up=threshold,
#         score_threshold_down=threshold
#     )
#     
#     col1, col2 = st.columns(2)
#     with col1:
#         st.metric("UP genes", len(results['upregulated']))
#     with col2:
#         st.metric("DOWN genes", len(results['downregulated']))
#     
#     st.dataframe(results['upregulated'].head(10))
#     st.dataframe(results['downregulated'].head(10))


# ============================================================================
# DEBUGGING: Se genes não forem encontrados
# ============================================================================

def debug_gene_score(gene_name):
    """Debug para verificar por que um gene não foi encontrado"""
    bio_filter = BiologicalFilter()
    
    # Score para up-regulado
    score_up = bio_filter.score_biological_relevance(gene_name, 'upregulated_immune')
    
    # Score para down-regulado
    score_down = bio_filter.score_biological_relevance(gene_name, 'downregulated_synaptic')
    
    print(f"Debug para gene: {gene_name}")
    print(f"  Score UP (Imune): {score_up:.3f}")
    print(f"  Score DOWN (Sináptico): {score_down:.3f}")
    print(f"  É biomarcador UP? {gene_name in bio_filter.biomarkers['upregulated_key']}")
    print(f"  É biomarcador DOWN? {gene_name in bio_filter.biomarkers['downregulated_key']}")

# Uso:
debug_gene_score('TREM2')
debug_gene_score('REST')


# ============================================================================
# FIM DAS RECEITAS RÁPIDAS
# ============================================================================

# Para mais informações, consulte:
# - BIOLOGICAL_FILTER_GUIDE.md (documentação completa)
# - INTEGRATION_GUIDE.md (integração no Streamlit)
# - example_biological_filtering.py (exemplo completo)
