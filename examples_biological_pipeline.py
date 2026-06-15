#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Exemplo de uso do BiologicalPipeline
Demonstra como usar o novo módulo reutilizável
"""

import pandas as pd
from biological_pipeline import BiologicalPipeline


def example_1_complete_pipeline():
    """Exemplo 1: Pipeline completo em uma chamada"""
    print("\n" + "="*80)
    print("EXEMPLO 1: Pipeline Completo")
    print("="*80)
    
    # Carrega dados
    data = pd.read_csv("data/GSE5281_test_balanced_10k.csv", index_col=0)
    data = data.astype('float32')
    
    # Define grupos
    control_idx = list(range(15))
    treatment_idx = list(range(15, 30))
    
    # Cria e executa pipeline
    pipeline = BiologicalPipeline()
    results = pipeline.run(
        data=data,
        control_indices=control_idx,
        treatment_indices=treatment_idx,
        score_threshold_up=0.1,
        score_threshold_down=0.1,
        verbose=True
    )
    
    print("\n[RESULTADO]")
    print(f"  UP-regulados: {len(results['upregulated'])} genes ({len(results['upregulated_key_biomarkers'])} biomarcadores)")
    print(f"  DOWN-regulados: {len(results['downregulated'])} genes ({len(results['downregulated_key_biomarkers'])} biomarcadores)")
    
    if len(results['downregulated_key_biomarkers']) > 0:
        print(f"\nBiomarcadores DOWN: {results['downregulated_key_biomarkers'].index.tolist()}")


def example_2_step_by_step():
    """Exemplo 2: Execução passo-a-passo (controle fino)"""
    print("\n" + "="*80)
    print("EXEMPLO 2: Passo-a-Passo")
    print("="*80)
    
    from statistical_filtering import StatisticalFiltering
    from biological_filter import BiologicalFilter
    
    # Passo 1: Carrega dados
    print("\n[1] Carregando dados...")
    data = pd.read_csv("data/GSE5281_test_balanced_10k.csv", index_col=0)
    data = data.astype('float32')
    print(f"    {data.shape}")
    
    # Passo 2: Filtro estatístico
    print("\n[2] Aplicando filtro estatístico...")
    sf = StatisticalFiltering()
    results_all, results_filtered = sf.filter_genes(
        data,
        control_indices=list(range(15)),
        treatment_indices=list(range(15, 30)),
        p_value_threshold=0.05,
        fold_change_threshold=2.0,
        use_fdr=True
    )
    print(f"    {len(results_filtered)} genes significativos")
    
    # Passo 3: Merge com anotações
    print("\n[3] Fazendo merge com anotações...")
    pipeline = BiologicalPipeline()
    pipeline.load_annotations()
    deg_with_genes = pipeline.merge_with_annotations(results_filtered)
    print(f"    {len(deg_with_genes)} genes com anotações")
    
    # Passo 4: Filtro biológico
    print("\n[4] Aplicando filtro biológico...")
    bio_filter = BiologicalFilter()
    bio_results = bio_filter.apply_biological_filter(
        deg_with_genes,
        score_threshold_up=0.15,
        score_threshold_down=0.20
    )
    
    print(f"\n[RESULTADO]")
    print(f"  UP: {len(bio_results['upregulated'])}")
    print(f"  DOWN: {len(bio_results['downregulated'])}")
    print(f"  Biomarkers DOWN: {len(bio_results['downregulated_key_biomarkers'])}")


def example_3_different_thresholds():
    """Exemplo 3: Comparar diferentes thresholds"""
    print("\n" + "="*80)
    print("EXEMPLO 3: Diferentes Thresholds")
    print("="*80)
    
    data = pd.read_csv("data/GSE5281_test_balanced_10k.csv", index_col=0)
    data = data.astype('float32')
    
    presets = {
        "Exploração (Permissiva)": (0.05, 0.05),
        "Geral (Moderada)": (0.10, 0.10),
        "Neurodegenerativo (Rigorosa)": (0.15, 0.20),
    }
    
    pipeline = BiologicalPipeline()
    
    for name, (th_up, th_down) in presets.items():
        print(f"\n{name} (UP={th_up}, DOWN={th_down}):")
        
        results = pipeline.run(
            data=data,
            control_indices=list(range(15)),
            treatment_indices=list(range(15, 30)),
            score_threshold_up=th_up,
            score_threshold_down=th_down,
            verbose=False
        )
        
        print(f"  UP-regulados: {len(results['upregulated'])} genes ({len(results['upregulated_key_biomarkers'])} biomarkers)")
        print(f"  DOWN-regulados: {len(results['downregulated'])} genes ({len(results['downregulated_key_biomarkers'])} biomarkers)")


def example_4_export_results():
    """Exemplo 4: Exportar resultados"""
    print("\n" + "="*80)
    print("EXEMPLO 4: Exportar Resultados")
    print("="*80)
    
    data = pd.read_csv("data/GSE5281_test_balanced_10k.csv", index_col=0)
    data = data.astype('float32')
    
    pipeline = BiologicalPipeline()
    results = pipeline.run(
        data=data,
        control_indices=list(range(15)),
        treatment_indices=list(range(15, 30)),
        score_threshold_up=0.1,
        score_threshold_down=0.1,
        verbose=False
    )
    
    # Exporta cada resultado
    if len(results['upregulated']) > 0:
        results['upregulated'].to_csv('data/example_upregulated.csv')
        print("[OK] Exportado: data/example_upregulated.csv")
    
    if len(results['downregulated']) > 0:
        results['downregulated'].to_csv('data/example_downregulated.csv')
        print("[OK] Exportado: data/example_downregulated.csv")
    
    if len(results['downregulated_key_biomarkers']) > 0:
        results['downregulated_key_biomarkers'].to_csv('data/example_biomarkers_down.csv')
        print("[OK] Exportado: data/example_biomarkers_down.csv")
    
    print("\n[Genes WITH Gene symbols as index (ready for display)]")
    if len(results['downregulated_key_biomarkers']) > 0:
        print(results['downregulated_key_biomarkers'][['Fold_Change_log2', 'biological_score']])


if __name__ == "__main__":
    print("\n" + "█"*80)
    print("EXEMPLOS DE USO: BiologicalPipeline")
    print("█"*80)
    
    example_1_complete_pipeline()
    example_2_step_by_step()
    example_3_different_thresholds()
    example_4_export_results()
    
    print("\n" + "█"*80)
    print("EXEMPLOS CONCLUÍDOS")
    print("█"*80)
