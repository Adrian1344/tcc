"""
Debug: Comparar resultados do filtro biológico entre streamlit e example_biological_filtering
"""
import pandas as pd
from biological_pipeline import BiologicalPipeline
from biological_filter import BiologicalFilter
from statistical_filtering import StatisticalFiltering

print("="*80)
print("DEBUG: Filtragem Biológica - Streamlit vs Example")
print("="*80)

# 1. Carregar dados
print("\n[1] Carregando dados...")
data = pd.read_csv("data/GSE5281_test_balanced.csv", index_col=0)
print(f"Shape: {data.shape}")
print(f"Índice: {data.index.name}")
print(f"Primeiras 5 amostras: {data.columns[:5].tolist()}")

# 2. Definir grupos
control_idx = list(range(15))
treatment_idx = list(range(15, 30))

# 3. Filtro estatístico
print("\n[2] Aplicando filtro estatístico...")
stat_filter = StatisticalFiltering()
results_all, results_filtered = stat_filter.filter_genes(
    data,
    control_indices=control_idx,
    treatment_indices=treatment_idx,
    p_value_threshold=0.05,
    fold_change_threshold=2.0,
    use_fdr=True
)

print(f"Results after statistical filter:")
print(f"  - Shape: {results_filtered.shape}")
print(f"  - Index name: {results_filtered.index.name}")
print(f"  - Columns: {results_filtered.columns.tolist()}")
print(f"  - First index value: {results_filtered.index[0]}")
print(f"  - Index type: {type(results_filtered.index[0])}")

# 4. ABORDAGEM STREAMLIT
print("\n[3] ABORDAGEM STREAMLIT: Usando BiologicalPipeline...")
pipeline = BiologicalPipeline(gpl570_path="data/GPL570.annot")

deg_data = results_filtered.copy()
print(f"deg_data (antes de merge):")
print(f"  - Index: {deg_data.index.name} (type: {type(deg_data.index[0])})")
print(f"  - Columns: {deg_data.columns.tolist()}")

annotations = pipeline.load_annotations()
deg_with_genes = pipeline.merge_with_annotations(deg_data)

print(f"deg_with_genes (depois de merge):")
print(f"  - Shape: {deg_with_genes.shape}")
print(f"  - Index: {deg_with_genes.index}")
print(f"  - Columns: {deg_with_genes.columns.tolist()}")
if "Gene symbol" in deg_with_genes.columns:
    print(f"  - Primeiros Gene Symbols: {deg_with_genes['Gene symbol'].head(3).tolist()}")
else:
    print(f"  - AVISO: 'Gene symbol' não encontrado!")

bio_filter = BiologicalFilter()
bio_results_streamlit = bio_filter.apply_biological_filter(
    deg_with_genes,
    score_threshold_up=0.1,
    score_threshold_down=0.1
)

print(f"\nResultados Streamlit:")
print(f"  - UP-regulados: {len(bio_results_streamlit['upregulated'])}")
print(f"  - UP-biomarcadores: {len(bio_results_streamlit['upregulated_key_biomarkers'])}")
print(f"  - DOWN-regulados: {len(bio_results_streamlit['downregulated'])}")
print(f"  - DOWN-biomarcadores: {len(bio_results_streamlit['downregulated_key_biomarkers'])}")
if len(bio_results_streamlit['downregulated_key_biomarkers']) > 0:
    print(f"  - DOWN-biomarcadores names: {bio_results_streamlit['downregulated_key_biomarkers'].index.tolist()}")

# 5. ABORDAGEM EXAMPLE_BIOLOGICAL_FILTERING
print("\n[4] ABORDAGEM EXAMPLE: Como em example_biological_filtering.py...")

# Replicar exatamente o que example_biological_filtering faz
print("\nPASSO 1: Reset index explícito")
results_filtered_copy = results_filtered.copy()
results_filtered_copy = results_filtered_copy.reset_index()
print(f"  - Colunas após reset_index: {results_filtered_copy.columns.tolist()}")
print(f"  - Primeiro nome de coluna: {results_filtered_copy.columns[0]}")

print("\nPASSO 2: Rename do índice para 'ID'")
results_filtered_copy.rename(columns={"Gene": "ID"}, inplace=True)
print(f"  - Colunas após rename: {results_filtered_copy.columns.tolist()}")

print("\nPASSO 3: Load annotations e merge")
annotations_example = pd.read_csv(
    "data/GPL570.annot",
    sep="\t",
    encoding="latin1",
    skiprows=lambda x: x < 10 if x < 10 else (pd.read_csv("data/GPL570.annot", sep="\t", encoding="latin1", nrows=20).iloc[x].astype(str)[0].startswith(("^", "!", "#")))
)
print(f"  - Annotations loaded: {len(annotations_example)}")

# Simplificar: carregar annotations manualmente
annotations_data = []
with open("data/GPL570.annot", "r", encoding="latin1") as f:
    for line in f:
        if line.startswith("^") or line.startswith("!") or line.startswith("#"):
            continue
        parts = line.strip().split("\t")
        if len(parts) >= 18:
            annotations_data.append({
                "ID": parts[0].strip(),
                "Gene title": parts[1].strip() if len(parts) > 1 else "",
                "Gene symbol": parts[2].strip() if len(parts) > 2 else "",
            })

annotations_example = pd.DataFrame(annotations_data)
print(f"  - Annotations: {len(annotations_example)} genes")

print("\nPASSO 4: Merge")
results_filtered_copy = results_filtered_copy.merge(
    annotations_example,
    on="ID",
    how="left"
)
print(f"  - Após merge: {results_filtered_copy.shape}")
print(f"  - Colunas: {results_filtered_copy.columns.tolist()}")

print("\nPASSO 5: Fill Gene symbol")
results_filtered_copy["Gene symbol"] = results_filtered_copy["Gene symbol"].fillna(results_filtered_copy["ID"])
print(f"  - Gene symbols preenchidos")

print("\nPASSO 6: Aplicar filtro biológico")
bio_filter_example = BiologicalFilter()
bio_results_example = bio_filter_example.apply_biological_filter(
    results_filtered_copy,
    score_threshold_up=0.1,
    score_threshold_down=0.1
)

print(f"\nResultados Example:")
print(f"  - UP-regulados: {len(bio_results_example['upregulated'])}")
print(f"  - UP-biomarcadores: {len(bio_results_example['upregulated_key_biomarkers'])}")
print(f"  - DOWN-regulados: {len(bio_results_example['downregulated'])}")
print(f"  - DOWN-biomarcadores: {len(bio_results_example['downregulated_key_biomarkers'])}")
if len(bio_results_example['downregulated_key_biomarkers']) > 0:
    print(f"  - DOWN-biomarcadores names: {bio_results_example['downregulated_key_biomarkers'].index.tolist()}")

# 6. Comparação
print("\n[5] COMPARAÇÃO")
print("="*80)
print(f"Streamlit DOWN-biomarcadores: {len(bio_results_streamlit['downregulated_key_biomarkers'])}")
print(f"Example  DOWN-biomarcadores: {len(bio_results_example['downregulated_key_biomarkers'])}")
print(f"Diferença: {len(bio_results_streamlit['downregulated_key_biomarkers']) - len(bio_results_example['downregulated_key_biomarkers'])}")

if len(bio_results_streamlit['downregulated_key_biomarkers']) > 0:
    print(f"\nStreamlit biomarcadores: {bio_results_streamlit['downregulated_key_biomarkers'].index.tolist()}")
if len(bio_results_example['downregulated_key_biomarkers']) > 0:
    print(f"Example biomarcadores: {bio_results_example['downregulated_key_biomarkers'].index.tolist()}")
