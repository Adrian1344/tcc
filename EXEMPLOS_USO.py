"""
EXEMPLOS DE USO - Plataforma de Análise de Microarray
Demonstra como usar cada módulo e a interface Streamlit
"""

# ============================================================
# EXEMPLO 1: Usar a Interface Streamlit (RECOMENDADO)
# ============================================================

"""
Passo 1: Abra terminal e execute:
    cd c:\Users\Adrian\florum\tcc
    .\.venv\Scripts\streamlit run streamlit_app.py

Passo 2: No navegador, acesse http://localhost:8501

Passo 3: Use a interface gráfica para:
    - Carregar dados
    - Normalizar
    - Filtrar genes
    - Visualizar gráficos
    - Fazer download de resultados
"""

# ============================================================
# EXEMPLO 2: Pipeline Completo Automatizado
# ============================================================

from pipeline import MicroarrayPipeline

# Cria pipeline
pipeline = MicroarrayPipeline(verbose=True)

# Executa todos os passos
pipeline.step1_load_data("data/microarray_sample.txt")
pipeline.step2_normalize()
pipeline.step3_statistical_filtering(
    control_indices=[0, 1, 2],
    treatment_indices=[3, 4, 5],
    p_value_threshold=0.05,
    fold_change_threshold=2.0
)
pipeline.step4_dimensionality_reduction(n_components=2)

# Gera visualizações
pipeline.visualize_pca_scatter()
pipeline.visualize_heatmap(top_n=20)
pipeline.visualize_volcano_plot()

# Salva resultados
pipeline.save_pipeline_results("data/pipeline_results")


# ============================================================
# EXEMPLO 3: Uso Modular - Leitura de Dados
# ============================================================

from microarray_reader import MicroarrayReader

reader = MicroarrayReader()

# Lê arquivo local
data = reader.read_csv("data/microarray_sample.txt", sep='\t')
print(f"Dados carregados: {data.shape[0]} genes × {data.shape[1]} amostras")

# Lê arquivo Excel
data_excel = reader.read_excel("seu_arquivo.xlsx")

# Lê arquivo GEO comprimido
data_geo = reader.read_txt_gz("GSE5281_series_matrix.txt.gz")

# Obtém informações
info = reader.get_data_info()

# Salva em CSV
reader.save_data("output.csv", format='csv')


# ============================================================
# EXEMPLO 4: Uso Modular - Normalização RMA
# ============================================================

from rma_normalization import RMANormalization

rma = RMANormalization()

# Normaliza com todas as etapas
normalized = rma.normalize_rma(
    raw_data,
    steps=['background', 'quantile', 'log', 'median_polish']
)

# Normaliza apenas com log-transform
normalized_simple = rma.normalize_rma(
    raw_data,
    steps=['log']
)

# Compara antes e depois
rma.compare_before_after()

# Salva dados normalizados
rma.save_normalized("normalized_output.csv")


# ============================================================
# EXEMPLO 5: Uso Modular - Filtragem Estatística
# ============================================================

from statistical_filtering import StatisticalFiltering

filtering = StatisticalFiltering()

# Aplica filtragem com parâmetros customizados
results_all, results_filtered = filtering.filter_genes(
    normalized_data,
    control_indices=[0, 1, 2],      # Primeiras 3 amostras
    treatment_indices=[3, 4, 5],    # Últimas 3 amostras
    p_value_threshold=0.05,         # P-valor < 0.05
    fold_change_threshold=2.0,      # |FC| >= 2x
    use_fdr=True,                   # Corrigir para testes múltiplos
    test_method='ttest'             # ou 'mannwhitneyu'
)

# Acessa resultados
print(f"Genes significativos: {len(results_filtered)}")
print(results_filtered.head(10))

# Salva resultados
filtering.save_results(
    output_all="todos_os_genes.csv",
    output_filtered="genes_significativos.csv"
)


# ============================================================
# EXEMPLO 6: Customizações Avançadas
# ============================================================

# EXEMPLO A: Workflow customizado com passos parciais
from microarray_reader import MicroarrayReader
from rma_normalization import RMANormalization

reader = MicroarrayReader()
rma = RMANormalization()

# Carrega
raw_data = reader.read_csv("dados.txt", sep='\t')

# Normaliza apenas com quantile + log
normalized = rma.normalize_rma(
    raw_data,
    steps=['quantile', 'log']
)

# Depois aplica filtragem
from statistical_filtering import StatisticalFiltering
filtering = StatisticalFiltering()
results, filtered = filtering.filter_genes(normalized, ...)


# EXEMPLO B: Análise com múltiplos datasets
import os
import pandas as pd

all_results = []

for filename in os.listdir("data/"):
    if filename.endswith(".txt"):
        print(f"Processando {filename}...")
        
        # Carrega e normaliza
        data = reader.read_csv(f"data/{filename}", sep='\t')
        normalized = rma.normalize_rma(data)
        
        # Filtra
        results, filtered = filtering.filter_genes(normalized)
        
        # Armazena
        filtered['dataset'] = filename
        all_results.append(filtered)

# Combina resultados
combined = pd.concat(all_results)
combined.to_csv("combined_results.csv")


# ============================================================
# EXEMPLO 7: Visualizações Customizadas
# ============================================================

import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

# PCA Personalizado
scaler = StandardScaler()
data_scaled = scaler.fit_transform(normalized_data.T)
pca = PCA(n_components=3)  # 3D
coords = pca.fit_transform(data_scaled)

# Plotar
fig = plt.figure(figsize=(12, 8))
ax = fig.add_subplot(111, projection='3d')
ax.scatter(coords[:3, 0], coords[:3, 1], coords[:3, 2], c='blue', label='Controle')
ax.scatter(coords[3:, 0], coords[3:, 1], coords[3:, 2], c='red', label='Tratamento')
plt.show()


# ============================================================
# EXEMPLO 8: Análise de Critérios de Filtro
# ============================================================

import numpy as np

# Testa diferentes thresholds
p_values = [0.001, 0.01, 0.05, 0.1]
fc_values = [1.5, 2.0, 3.0, 5.0]

for p_thresh in p_values:
    for fc_thresh in fc_values:
        results, filtered = filtering.filter_genes(
            normalized_data,
            control_indices=[0, 1, 2],
            treatment_indices=[3, 4, 5],
            p_value_threshold=p_thresh,
            fold_change_threshold=fc_thresh
        )
        print(f"p={p_thresh}, FC={fc_thresh}: {len(filtered)} genes")


# ============================================================
# EXEMPLO 9: Exportar Dados para R/Bioconductor
# ============================================================

# Salva em formato compatível com R
normalized_data.to_csv("expressao_matrix.csv")  # Para DESeq2, edgeR, etc.

# Metadata
metadata = pd.DataFrame({
    'Sample': normalized_data.columns,
    'Group': ['Control']*3 + ['Treatment']*3,
    'Replicate': [1, 2, 3, 1, 2, 3]
})
metadata.to_csv("metadata.csv", index=False)

# Em R:
# expr <- read.csv("expressao_matrix.csv", row.names=1)
# metadata <- read.csv("metadata.csv")
# library(DESeq2)
# dds <- DESeqDataSetFromMatrix(countData=expr, colData=metadata, design=~Group)


# ============================================================
# EXEMPLO 10: Troubleshooting
# ============================================================

# Problema 1: Arquivo não encontrado
try:
    data = reader.read_csv("arquivo_inexistente.txt")
except FileNotFoundError:
    print("❌ Arquivo não encontrado - verifique o caminho")

# Problema 2: Formato incorreto
import traceback
try:
    data = pd.read_csv("arquivo.txt", sep=',')  # Tentou separador errado
except Exception as e:
    print(f"Erro: {e}")
    traceback.print_exc()

# Problema 3: Índices controle/tratamento incorretos
n_samples = normalized_data.shape[1]
print(f"Total de amostras: {n_samples}")
print(f"Use indices entre 0 e {n_samples-1}")

# Problema 4: Nenhum gene significativo encontrado
# → Reduza p_value_threshold
# → Reduza fold_change_threshold
# → Verifique se controle != tratamento


# ============================================================
# RESUMO DOS EXEMPLOS
# ============================================================

"""
✅ Exemplo 1: Interface Streamlit (MAIS FÁCIL)
   - Ideal para usuários finais
   - Não requer conhecimento de Python
   - Gráficos interativos

✅ Exemplo 2: Pipeline Automatizado
   - Executa todo o fluxo de uma vez
   - Bom para batchs de análises
   - Gera todos os outputs

✅ Exemplos 3-5: Módulos Individuais
   - Máxima flexibilidade
   - Ideal para análises customizadas
   - Para programadores

✅ Exemplos 6-10: Avançado
   - Workflows complexos
   - Análises multi-dataset
   - Integração com R
   - Troubleshooting
"""


# ============================================================
# PRÓXIMOS PASSOS
# ============================================================

"""
1. Execute a Interface Streamlit:
   .\.venv\Scripts\streamlit run streamlit_app.py

2. Carregue seus dados

3. Explore as visualizações

4. Customizar conforme necessário

5. Exporte os resultados

Boa análise! 🧬📊
"""
