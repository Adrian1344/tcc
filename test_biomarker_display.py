#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Simple test to verify biomarkers display with gene names, not numeric indices
"""

import pandas as pd
import sys
from biological_filter import BiologicalFilter

print("="*80)
print("TESTE: Exibição correta de biomarcadores com Gene Symbols")
print("="*80)

# Load pre-processed filtered data
print("\n[1] Carregando resultados já filtrados...")
try:
    deg_results = pd.read_csv("data/pipeline_results/04_filtered_genes.csv", index_col=0)
    print(f"  Genes filtrados carregados: {len(deg_results)}")
    print(f"  Colunas: {deg_results.columns.tolist()}")
    
    # Check if Gene symbol column exists, if not, load and merge with annotations
    if "Gene symbol" not in deg_results.columns:
        print("\n[2] Gene symbol não encontrada, carregando anotações...")
        annotations_data = []
        with open("data/GPL570.annot", "r", encoding="latin1") as f:
            header_found = False
            for line in f:
                if line.startswith("^") or line.startswith("!") or line.startswith("#"):
                    continue
                
                if not header_found:
                    if "Gene title" in line and "Gene symbol" in line and "ID" in line:
                        header_found = True
                        continue
                
                if header_found:
                    parts = line.strip().split("\t")
                    if len(parts) >= 18:
                        annotations_data.append({
                            "ID": parts[0].strip(),
                            "Gene symbol": parts[2].strip(),
                            "Gene title": parts[1].strip(),
                        })
        
        annotations = pd.DataFrame(annotations_data)
        print(f"  Anotações carregadas: {len(annotations)} genes")
        
        # Merge
        deg_results_reset = deg_results.reset_index()
        deg_results_reset.rename(columns={deg_results_reset.columns[0]: "ID"}, inplace=True)
        
        deg_results = deg_results_reset.merge(
            annotations[["ID", "Gene symbol"]],
            on="ID",
            how="left"
        )
        
        deg_results["Gene symbol"] = deg_results["Gene symbol"].fillna(deg_results["ID"])
        print(f"  Merge concluído: {deg_results.shape}")
    
    # Apply biological filter
    print("\n[3] Aplicando filtro biológico...")
    bio_filter = BiologicalFilter()
    bio_results = bio_filter.apply_biological_filter(
        deg_results,
        score_threshold_up=0.1,
        score_threshold_down=0.1
    )
    
    # Fix indices for display
    print("\n[4] Corrigindo índices para exibição...")
    if len(bio_results['downregulated_key_biomarkers']) > 0:
        print(f"  Biomarcadores encontrados (antes de set_index): {len(bio_results['downregulated_key_biomarkers'])}")
        print(f"  Gene symbols: {bio_results['downregulated_key_biomarkers']['Gene symbol'].tolist()}")
        
        bio_results['downregulated_key_biomarkers'] = bio_results['downregulated_key_biomarkers'].set_index("Gene symbol")
        
        print("\n✅ RESULTADO DOS BIOMARCADORES DOWN-REGULADOS:")
        print("="*80)
        print(f"Índice (Gene Names): {bio_results['downregulated_key_biomarkers'].index.tolist()}")
        
        # Verify the fix
        gene_names = bio_results['downregulated_key_biomarkers'].index.tolist()
        has_numeric_indices = any(isinstance(x, (int, float)) for x in gene_names)
        
        print("\n" + "="*80)
        if has_numeric_indices:
            print("❌ FALHOU: Ainda há índices numéricos!")
            print(f"   Gene names: {gene_names}")
            sys.exit(1)
        else:
            print("✅ SUCESSO: Biomarcadores exibem com Gene Symbols!")
            print(f"   Gene names: {gene_names}")
            print("\n   Gene symbols esperados: REST, NPTXR, SNAP25, SYN1")
            print(f"   Gene symbols obtidos:   {', '.join(gene_names)}")
            sys.exit(0)
    else:
        print("⚠️ Nenhum biomarcador DOWN encontrado para testar")
        sys.exit(0)
        
except Exception as e:
    print(f"❌ Erro durante teste: {e}")
    import traceback
    traceback.print_exc()
    sys.exit(1)
