# Filtro Biológico para Genes Diferencialmente Expressos (DEGs)

## Visão Geral

O `BiologicalFilter` é um módulo Python que implementa filtros específicos para identificar Genes Diferencialmente Expressos (DEGs) com perfis biológicos bem definidos. Ele foi desenvolvido especificamente para análise de doenças neurodegenerativas (como Alzheimer), onde há padrões claros de alteração de genes.

## Objetivos Principais

### 1. Genes UP-regulados (Resposta Imune/Inflamação)

**Contexto Biológico:** Em doenças neurodegenerativas como Alzheimer, há ativação excessiva da resposta imune inata no cérebro, particularmente das microglias (células imunológicas do sistema nervoso central).

**Critérios de Identificação:**
- **Processos Biológicos:** Resposta imune inata, ativação celular, produção de citocinas
- **Vias de Sinalização:** NF-κB, JAK-STAT, MAPK, PI3K
- **Biomarcadores Chave:**
  - `TREM2`: Receptor expressa em células mieloides, crucial para ativação microglial
  - `CLU` (Clusterin): Proteína envolvida em resposta inflamatória
  - Outros marcadores: APOE, CD14, CD11B, HLA-DR

**Exemplo de Genes Esperados:**
```
TREM2, CLU, APOE, CD14, CD11B, ITGAM, CXCL10, CCL2, IL6, TNF, IFNG, MHC-II
```

### 2. Genes DOWN-regulados (Sinalização Sináptica/Neuronal)

**Contexto Biológico:** Em Alzheimer e outras neurodegenerações, há colapso progressivo da função sináptica e morte neuronal, levando ao declínio cognitivo.

**Critérios de Identificação:**
- **Processos Biológicos:** 
  - Sinalização sináptica e plasticidade
  - Neurotransmissão (glutamato, GABA, acetilcolina)
  - Vesículas sinápticas e exocitose
  - Metabolismo energético mitocondrial (Ciclo do Ácido Cítrico)

- **Vias de Sinalização:** 
  - Sinapse glutamatérgica
  - Canais de cálcio
  - Cadeia de transporte de elétrons mitocondrial

- **Biomarcadores Chave:**
  - `REST`: Fator de transcrição repressor, declina em neurônios maduros
  - `NPTXR` (Neuronal Pentraxin Receptor): Envolvido em plasticidade sináptica
  - Outros marcadores: SYN1, SNAP25, CAMK2A, VAMP

**Exemplo de Genes Esperados:**
```
REST, NPTXR, SYN1, SNAP25, CAMK2A, BDNF, PSD95, GluA1, GluN1, GABA-A, ATP synthase
```

## Como Usar

### Instalação

O módulo não possui dependências externas além de `pandas` e `numpy`:

```bash
pip install pandas numpy scipy scikit-learn
```

### Uso Básico

```python
from biological_filter import BiologicalFilter
import pandas as pd

# Seus resultados de DEG analysis (com colunas: Fold_Change_log2, Pvalue_adjusted, Regulation)
deg_results = pd.DataFrame(...)  # carregado de suas análises

# Inicializa o filtro
bio_filter = BiologicalFilter()

# Aplica o filtro
results = bio_filter.apply_biological_filter(
    deg_results,
    score_threshold_up=0.1,      # Threshold para genes up-regulados
    score_threshold_down=0.1      # Threshold para genes down-regulados
)

# Acessa resultados
upregulated = results['upregulated']
downregulated = results['downregulated']
up_biomarkers = results['upregulated_key_biomarkers']
down_biomarkers = results['downregulated_key_biomarkers']
```

### Parâmetros Principais

#### `apply_biological_filter(deg_results, score_threshold_up, score_threshold_down)`

**Argumentos:**
- `deg_results` (pd.DataFrame): Resultados de análise de DEGs com colunas:
  - `Fold_Change_log2`: Log2 fold-change
  - `Fold_Change_abs`: Valor absoluto do fold-change
  - `Pvalue_adjusted`: P-valor corrigido
  - `Regulation`: 'Up' ou 'Down'

- `score_threshold_up` (float, 0.0-1.0): 
  - Score mínimo de relevância biológica para genes UP
  - **0.0**: Nenhum filtro (muito permissivo)
  - **0.1**: Relevância moderada (padrão)
  - **0.2+**: Relevância alta (muito restritivo)

- `score_threshold_down` (float, 0.0-1.0):
  - Score mínimo de relevância biológica para genes DOWN
  - Mesma escala que `score_threshold_up`

**Retorno:**
```python
{
    'upregulated': pd.DataFrame,           # Genes UP filtrados
    'downregulated': pd.DataFrame,         # Genes DOWN filtrados
    'upregulated_key_biomarkers': pd.DataFrame,    # Biomarcadores UP
    'downregulated_key_biomarkers': pd.DataFrame   # Biomarcadores DOWN
}
```

### Score de Relevância Biológica

Cada gene recebe um score entre 0.0 e 1.0 baseado em:

1. **Match com Keywords (peso: 0.7)**
   - Busca por termos biológicos relevantes no nome do gene
   - Exemplo: "cd14" contém "cd", "il-6" contém "il"

2. **Biomarcadores Chave (peso: 0.3)**
   - Match exato com genes biomarcadores conhecidos
   - TREM2, CLU para up-regulados
   - REST, NPTXR para down-regulados

### Thresholds Recomendados

Para diferentes tipos de análise:

```python
# Para doenças neurodegenerativas (recomendado)
results = bio_filter.apply_biological_filter(
    deg_results,
    score_threshold_up=0.15,      # Foco em ativação microglial
    score_threshold_down=0.20     # Foco forte em sinalização sináptica
)

# Para análise geral
results = bio_filter.apply_biological_filter(
    deg_results,
    score_threshold_up=0.10,
    score_threshold_down=0.10
)

# Para exploração inicial
results = bio_filter.apply_biological_filter(
    deg_results,
    score_threshold_up=0.05,
    score_threshold_down=0.05
)
```

## Saída do Análise

O módulo imprime um resumo detalhado:

```
================================================================================
FILTRO BIOLÓGICO - IDENTIFICAÇÃO DE GENES COM PERFIS ESPECÍFICOS
================================================================================

[1] Filtrando genes UP-REGULADOS com enriquecimento IMUNE/INFLAMAÇÃO...
[2] Filtrando genes DOWN-REGULADOS com enriquecimento SINÁPTICO/NEURONAL...

================================================================================
RESUMO DO FILTRO BIOLÓGICO
================================================================================

GENES UP-REGULADOS (Resposta Imune/Inflamação):
  Total identificado: 42
  Biomarcadores chave encontrados: 2
    - TREM2, CLU

GENES DOWN-REGULADOS (Sinalização Sináptica/Neuronal):
  Total identificado: 156
  Biomarcadores chave encontrados: 4
    - REST, NPTXR, SYN1, SNAP25

================================================================================
TOP 10 GENES POR RELEVÂNCIA BIOLÓGICA
================================================================================

UP-REGULADOS (Top 10):
 1. TREM2                | Score: 0.400 | FC:   12.34x | p-adj: 1.23e-08 [KEY BIOMARKER]
 2. CLU                  | Score: 0.400 | FC:    8.56x | p-adj: 4.56e-09 [KEY BIOMARKER]
 ...
```

## Resultados Salvos

O método `save_results()` gera 4 arquivos CSV:

```
data/biological_filter_upregulated_immune.csv
    └─ Todos os genes UP-regulados com anotações biológicas

data/biological_filter_downregulated_synaptic.csv
    └─ Todos os genes DOWN-regulados com anotações biológicas

data/biological_filter_key_biomarkers_up.csv
    └─ Apenas biomarcadores chave (TREM2, CLU, etc)

data/biological_filter_key_biomarkers_down.csv
    └─ Apenas biomarcadores chave (REST, NPTXR, etc)
```

### Estrutura dos Arquivos

Cada arquivo contém:

```
Gene              | Fold_Change_log2 | Fold_Change_abs | Pvalue | Pvalue_adjusted | 
biological_score  | is_key_biomarker | Regulation | Mean_Control | Mean_Treatment
```

**Colunas:**
- `biological_score`: Score de relevância biológica (0.0-1.0)
- `is_key_biomarker`: Boolean, True se gene é biomarcador chave
- Todas as colunas originais de DEG analysis

## Exemplos de Uso

### Exemplo 1: Pipeline Completo

```python
from biological_filter import BiologicalFilter
from statistical_filtering import StatisticalFiltering
import pandas as pd

# 1. Carregar dados
data = pd.read_csv("seu_arquivo.csv", index_col=0)

# 2. Análise estatística
stat_filter = StatisticalFiltering()
results_all, deg_results = stat_filter.filter_genes(
    data,
    control_indices=[0, 1, 2],
    treatment_indices=[3, 4, 5],
    p_value_threshold=0.05,
    fold_change_threshold=2.0
)

# 3. Filtro biológico
bio_filter = BiologicalFilter()
bio_results = bio_filter.apply_biological_filter(deg_results)

# 4. Salvar
bio_filter.save_results(bio_results)
```

### Exemplo 2: Análise Customizada

```python
# Apenas genes fortemente enriquecidos biologicamente
strict_results = bio_filter.apply_biological_filter(
    deg_results,
    score_threshold_up=0.25,      # Apenas genes altamente relevantes
    score_threshold_down=0.25
)

# Acessar biomarcadores
key_biomarkers = pd.concat([
    strict_results['upregulated_key_biomarkers'],
    strict_results['downregulated_key_biomarkers']
])
print(key_biomarkers.sort_values('biological_score', ascending=False))
```

### Exemplo 3: Validação com Biomarcadores

```python
# Verificar se biomarcadores esperados foram encontrados
expected_markers = ['TREM2', 'CLU', 'REST', 'NPTXR']

for marker in expected_markers:
    if marker in bio_results['upregulated_key_biomarkers'].index:
        print(f"✓ {marker} encontrado em UP-regulados")
    elif marker in bio_results['downregulated_key_biomarkers'].index:
        print(f"✓ {marker} encontrado em DOWN-regulados")
    else:
        print(f"✗ {marker} não foi significativamente alterado")
```

## Interpretação Biológica

### Genes UP-regulados Esperados

Em Alzheimer e neuroinflação:
- **TREM2, CLU**: Ativação microglial
- **CD14, CD11B**: Marcadores mieloides
- **IL-6, TNF, IFNG**: Citocinas pró-inflamatórias
- **CXCL10, CCL2**: Quimiocinas
- **MHC-II, HLA-DR**: Antígenos apresentadores

**Interpretação:** Resposta imune inata exagerada, ativação microglial patológica

### Genes DOWN-regulados Esperados

Em neurodegeneração:
- **REST, NPTXR**: Declínio funcional neuronal
- **SYN1, SNAP25**: Marcadores sinápticos
- **BDNF**: Neurotrofinas
- **CAMK2A**: Cascata de sinalização sináptica
- **ATP sintase, OXPHOS genes**: Metabolismo energético mitocondrial

**Interpretação:** Perda de função sináptica, disfunção mitocondrial

## Limitações e Considerações

1. **Keywords Limitadas:** O módulo usa um conjunto predefinido de keywords. Para análises muito específicas, considere expandir as palavras-chave.

2. **Score Heurístico:** O score biológico é baseado em heurísticas (keywords + biomarcadores), não em análise estatística formal de enriquecimento (GSEA, etc).

3. **Nomes de Genes:** O filtro funciona melhor com nomes de genes padronizados (HUGO/NCBI).

4. **Contexto de Doença:** As palavras-chave e biomarcadores são otimizados para doenças neurodegenerativas. Considere adaptações para outras condições.

## Extensões Futuras

Possíveis melhorias:

```python
# Integração com GSEA (Gene Set Enrichment Analysis)
bio_filter.add_gsea_annotation()

# Integração com bases de dados de interações proteína-proteína
bio_filter.add_protein_interaction_network()

# Análise de coexpressão
bio_filter.add_coexpression_analysis()

# Importância clínica (correlação com fenótipo)
bio_filter.add_clinical_correlation()
```

## Suporte e Debugging

Se a análise não identificar os biomarcadores esperados:

1. **Verificar nomes:** Confirme que seus gene names estão em uppercase (TREM2, não trem2)
2. **Abbaixar threshold:** Reduza o score threshold para 0.05
3. **Verificar DEG results:** Confirme que os genes estão sendo regulados na direção esperada
4. **Debug individual:** Use `score_biological_relevance()` para verificar score de genes específicos

```python
# Debug para gene específico
score = bio_filter.score_biological_relevance('TREM2', 'upregulated_immune')
print(f"Score de TREM2: {score}")  # Deve ser ~0.4
```

## Referências Biológicas

- **Microglial Activation:** Trem2, CD14, HLA-DR
- **Neuroinflammation:** IL-6, TNF-α, IFNG
- **Synaptic Plasticity:** NPTXR, REST, CAMK2A
- **Mitochondrial Function:** Complex I-IV, ATP synthase
- **Alzheimer's Disease:** APOE, TREM2, CLU (confirmed genetic risk factors)

---

**Autor:** Desenvolvido para análise de dados de microarray de doenças neurodegenerativas
**Última Atualização:** 2026
