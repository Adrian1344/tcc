# 🧬 Plataforma de Análise Interativa de Microarray

Sistema completo e automatizado para processamento, normalização, filtragem estatística e visualização de dados de expressão gênica.

## 📋 Características

### Pipeline de Análise
- ✅ **Carregamento**: Suporta múltiplos formatos (CSV, Excel, TXT, GZ)
- ✅ **Normalização RMA**: Background correction, quantile normalization, log-transform, median polish
- ✅ **Filtragem Estatística**: Teste t, correção FDR, fold-change e p-valor
- ✅ **Visualizações Avançadas**: 8+ tipos de gráficos interativos

### Visualizações Disponíveis
1. **PCA Scatter Plot** - Redução dimensional e agrupamento de amostras
2. **Box Plot** - Distribuição de expressão por amostra
3. **Expression Density Plot** - Distribuição de log2(expressão)
4. **Mean-Variance Trend Plot** - Relação entre média e variância
5. **Volcano Plot** - Genes significativos vs fold-change
6. **Heatmap** - Top genes com z-score normalizado
7. **Hierarchical Clustering** - Dendrograma de agrupamento
8. **Múltiplas visualizações integradas**

## 🚀 Como Usar

### 1. Instalação

```bash
cd c:\Users\Adrian\florum\tcc
.\.venv\Scripts\pip install -r requirements.txt
```

### 2. Executar a Interface Streamlit

```bash
.\.venv\Scripts\streamlit run streamlit_app.py
```

A aplicação abrirá em: `http://localhost:8501`

### 3. Workflow Recomendado

1. **Carregar Dados** (sidebar esquerdo)
   - Use exemplo ou faça upload de arquivo
   - Formatos suportados: `.txt`, `.csv`, `.xls`, `.xlsx`, `.gz`

2. **Normalizar** (sidebar)
   - Aplica normalização RMA em 4 etapas
   - Clique em "Normalizar"

3. **Filtrar Estatisticamente** (sidebar)
   - Defina índices de controle/tratamento
   - Configure p-valor (padrão: 0.05)
   - Configure fold-change (padrão: 2.0)
   - Clique em "Filtrar genes"

4. **Explorar Visualizações** (aba "Visualizações")
   - Box Plot
   - Density Plot
   - PCA Scatter
   - Mean-Variance Trend
   - Volcano Plot
   - Heatmap
   - Hierarchical Clustering

5. **Baixar Resultados** (aba "Download")
   - Dados brutos
   - Dados normalizados
   - Resultados estatísticos

## 📊 Interpretação dos Gráficos

### PCA Scatter Plot
- Cada ponto é uma amostra
- Azul = Controle, Vermelho = Tratamento
- Quanto mais separados, maior a diferença entre grupos

### Box Plot
- Mostra a distribuição de expressão por amostra
- Útil para detectar outliers ou problemas técnicos

### Expression Density Plot
- Distribuição de frequência de log2(expressão)
- Ajuda a identificar bimodalidade ou skewness

### Volcano Plot
- X: log2(fold-change) - magnitude da alteração
- Y: -log10(p-valor) - significância estatística
- Pontos vermelhos = upregulados
- Pontos azuis = downregulados

### Heatmap
- Cores quentes (vermelho) = expressão alta
- Cores frias (azul) = expressão baixa
- Permite identificar padrões entre amostras

### Hierarchical Clustering
- Dendrograma mostra similaridade entre amostras
- Amostras similares aparecem próximas

## 🔧 Estrutura de Arquivos

```
c:\Users\Adrian\florum\tcc\
├── microarray_reader.py          # Leitura de dados
├── rma_normalization.py          # Normalização RMA
├── statistical_filtering.py      # Filtragem estatística
├── pipeline.py                   # Pipeline automatizado
├── streamlit_app.py              # Interface Streamlit
├── requirements.txt              # Dependências
├── data/                         # Dados
│   ├── microarray_sample.txt     # Exemplo
│   ├── GSE5281_series_matrix.txt.gz  # Dataset real
│   └── pipeline_results/         # Resultados
└── .venv/                        # Ambiente virtual
```

## 📦 Dependências

- pandas, numpy
- scipy, scikit-learn
- matplotlib, seaborn
- streamlit
- GEOparse (opcional)

Instaladas em `.venv/`

## 💡 Dicas Úteis

### Para Dataset Grande
- Reduza o número de genes antes da filtragem
- Use o filtro de p-valor mais rigoroso (ex: 0.01)
- Aumente o fold-change threshold se houver muitos genes

### Para Melhor Performance
- Normalize os dados antes de visualizar
- Use PCA para datasets com >100 genes
- Heatmap é mais útil com <50 genes

### Para Reproduzibilidade
- Salve os parâmetros de filtragem
- Exporte os resultados em CSV
- Documente o dataset de origem

## 🔬 Metodologia Científica

### Normalização RMA
1. **Background Correction**: Remove sinais de background
2. **Quantile Normalization**: Normaliza distribuição entre arrays
3. **Log Transformation**: Transforma para escala log2
4. **Median Polish**: Remove efeitos de probe e array

### Filtragem Estatística
- **Teste t de Student**: Compara médias entre grupos
- **Correção FDR**: Benjamini-Hochberg para testes múltiplos
- **Critério de Significância**: p-valor ajustado < 0.05
- **Critério de Magnitude**: |fold-change| ≥ 2.0

## 📝 Referências

- Affymetrix GeneChip Operating Protocol
- Gentleman et al. (2004) - Bioconductor
- Benjamini & Hochberg (1995) - FDR Control
- Smyth GK (2005) - Limma Package

## 🤝 Suporte

Para problemas ou dúvidas:
1. Verifique o formato do arquivo de entrada
2. Confirme se as indexações de controle/tratamento estão corretas
3. Consulte os logs de erro na interface

## 📄 Licença

Desenvolvido para pesquisa em oncologia - UNIFESP

---

**Última atualização**: 14 de Abril de 2026
