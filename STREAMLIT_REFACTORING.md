# Streamlit Refactoring - Pipeline Biológico Integrado

## Objetivo
Simplificar o Streamlit usando o pipeline pronto do `example_biological_filtering.py` em vez de duplicar lógica.

## Arquivos Modificados

### 1. **biological_pipeline.py** (NOVO)
Módulo reutilizável que encapsula o pipeline completo de análise biológica:

```python
pipeline = BiologicalPipeline()
results = pipeline.run(
    data=microarray_data,
    control_indices=[0, 1, ..., 14],
    treatment_indices=[15, 16, ..., 29],
    score_threshold_up=0.1,
    score_threshold_down=0.1
)
```

**Funcionalidades:**
- `load_annotations()` - Carrega GPL570.annot
- `merge_with_annotations()` - Merge com gene symbols
- `run()` - Pipeline completo: filtro estatístico → anotações → filtro biológico
- Retorna dict com upregulated, downregulated, e biomarcadores

**Vantagens:**
- Código reutilizável em qualquer projeto Python
- Não depende de Streamlit
- Testes mais fáceis
- Lógica centralizada

### 2. **streamlit_app.py** (REFATORADO)
Simplificação significativa da Tab 3 (Filtro Biológico):

**Removido:**
- `load_gpl570_annotations()` - Agora em BiologicalPipeline
- `merge_with_annotations()` - Agora em BiologicalPipeline
- Centenas de linhas de código duplicado

**Adicionado:**
- Import: `from biological_pipeline import BiologicalPipeline`
- Botão "Aplicar Filtro Biológico" agora usa o pipeline:
  ```python
  pipeline = BiologicalPipeline()
  annotations = pipeline.load_annotations()
  deg_with_genes = pipeline.merge_with_annotations(deg_data)
  bio_results = bio_filter.apply_biological_filter(deg_with_genes, ...)
  ```

**Mudanças:**
- Tab 3 mais limpa e focada na UI
- Todos os passos de processamento vêm do pipeline
- Mantém funcionalidade de visualização e download
- Índices corrigidos automaticamente (Gene symbols)

## Fluxo de Dados

```
Streamlit Tab 2 (Resultados DEG)
         ↓
    Thresholds do usuário
         ↓
BiologicalPipeline.load_annotations()
         ↓
BiologicalPipeline.merge_with_annotations()
         ↓
BiologicalFilter.apply_biological_filter()
         ↓
Set index to Gene symbol (para display)
         ↓
Streamlit Tab 3 (Visualização + Download)
```

## Benefícios da Refatoração

1. **Reutilização:** BiologicalPipeline pode ser usado em scripts, notebooks, apps, etc.
2. **Testabilidade:** Pipeline testável independentemente do Streamlit
3. **Manutenção:** Lógica centralizada - mudança única em um lugar
4. **Clareza:** Streamlit agora é só UI, pipeline é só lógica
5. **Consistência:** example_biological_filtering.py e Streamlit usam mesma pipeline

## Verificação

✅ Ambos os arquivos compilam sem erros
✅ Importação de BiologicalPipeline OK
✅ Funções antigas removidas com segurança
✅ Funcionalidade mantida

## Como Usar

### Via Streamlit
```bash
streamlit run streamlit_app.py
# Aba 2: Executar análise estatística
# Aba 3: Ajustar thresholds → Clicar "Aplicar Filtro Biológico" → Ver resultados
```

### Via Script
```python
from biological_pipeline import BiologicalPipeline
import pandas as pd

pipeline = BiologicalPipeline()
data = pd.read_csv("data/GSE5281_test_balanced_10k.csv", index_col=0)

results = pipeline.run(
    data=data,
    control_indices=list(range(15)),
    treatment_indices=list(range(15, 30)),
    score_threshold_up=0.1,
    score_threshold_down=0.1,
    verbose=True
)

print(f"UP: {len(results['upregulated'])}")
print(f"DOWN: {len(results['downregulated'])}")
```

## Próximas Melhorias (Opcionais)

1. **Cache:** Usar @st.cache_resource para carregar anotações uma única vez
2. **Logging:** Adicionar logging estruturado ao pipeline
3. **Teste:** Criar testes unitários para BiologicalPipeline
4. **Config:** Usar arquivo .json para parâmetros predefinidos

## Compatibilidade

- Python 3.8+
- Pandas 1.3+
- Streamlit 1.0+ (se usado)
- Não há quebra de compatibilidade com código existente
