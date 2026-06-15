"""
Exemplo de Uso: Filtro Biológico para Análise de DEGs
Demonstra como integrar o filtro biológico com seus dados de microarray
"""


import pandas as pd
import sys
from biological_filter import BiologicalFilter
from statistical_filtering import StatisticalFiltering
from microarray_reader import MicroarrayReader


def main():
    """
    Exemplo completo de pipeline:
    1. Carrega dados de microarray
    2. Aplica filtragem estatística (DEG analysis)
    3. Aplica filtro biológico (perfis específicos)
    4. Salva resultados
    """
    
    print("="*80)
    print("PIPELINE COMPLETO: FILTRO ESTATÍSTICO + FILTRO BIOLÓGICO")
    print("="*80)
    
    # PASSO 1: Carregar dados
    print("\n[PASSO 1] Carregando dados de microarray...")
    print("-" * 80)
    
    reader = MicroarrayReader()
    
    # Tenta carregar dados do GSE5281 (reduzido para performance)
    try:
        data = pd.read_csv("data/GSE5281_test_balanced_10k.csv", index_col=0)
        data.columns = [col.strip('"') if isinstance(col, str) else col for col in data.columns]
        # Otimiza memória/performance
        data = data.astype('float32')
        print(f"[OK] Dados carregados: {data.shape[0]} genes x {data.shape[1]} amostras")
        print(f"  - Primeiras 15 amostras: Controle")
        print(f"  - Últimas 15 amostras: Afetado (Alzheimer)")
    except Exception as e:
        print(f"[ERRO] Não foi possível carregar os dados: {e}")
        print("Usando dados de exemplo para demonstração...")
        # Cria dados de exemplo
        np.random.seed(42)
        n_genes = 100
        n_samples = 30
        data = pd.DataFrame(
            np.random.randn(n_genes, n_samples),
            index=[f"Gene_{i}" for i in range(n_genes)],
            columns=[f"Sample_{i}" for i in range(n_samples)]
        )
    
    # PASSO 2: Filtragem Estatística
    print("\n[PASSO 2] Aplicando filtragem estatística (DEG analysis)...")
    print("-" * 80)
    
    filtering = StatisticalFiltering()
    
    # Define grupos de amostras
    control_indices = list(range(15))      # Primeiras 15: Controle
    treatment_indices = list(range(15, 30)) # Últimas 15: Afetado
    
    results_all, results_filtered = filtering.filter_genes(
        data,
        control_indices=control_indices,
        treatment_indices=treatment_indices,
        p_value_threshold=0.05,
        fold_change_threshold=2.0,
        use_fdr=True,
        test_method='ttest'
    )
    
    print(f"\n[OK] Filtragem estatística concluída!")
    print(f"  - Total de genes: {len(results_all)}")
    print(f"  - Genes significativos (DEGs): {len(results_filtered)}")
    print("\n[PASSO EXTRA] Carregando anotações GPL570...")
    print("-" * 80)

    annotations_data = []

    with open("data/GPL570.annot", "r", encoding="latin1") as f:

        for line in f:

            # pula comentários
            if line.startswith("^") or line.startswith("!") or line.startswith("#"):
                continue

            parts = line.strip().split("\t")

            # garante colunas suficientes
            if len(parts) >= 19:

                annotations_data.append({
                    "ID": parts[0],
                    "Gene title": parts[1],
                    "Gene symbol": parts[2],
                    "GO:Function": parts[15],
                    "GO:Process": parts[16],
                    "GO:Component": parts[17]
                })

    annotations = pd.DataFrame(annotations_data)

    # print("[OK] Annotations carregadas!")
    # print(annotations.head())

    # print("[OK] Anotações carregadas!")
    # print(annotations.head())
    print("\nDEBUG ANNOTATIONS")
    print(annotations.columns.tolist())

    print("\nPRIMEIROS IDS:")
    print(annotations["ID"].head(10).tolist())
    print("\nDEBUG RESULTS_FILTERED")
    print(results_filtered.head())
    print("\nCOLUNAS:")
    print(results_filtered.columns.tolist())
    print("\nINDEX:")
    print(results_filtered.index[:10])
    # PASSO 3: Filtro Biológico
    print("\n[PASSO 3] Aplicando filtro biológico (perfis específicos)...")

    #correção das aspas
    results_filtered.index = (
    results_filtered.index
    .str.replace('"', '', regex=False)
    .str.strip()
    )

    annotations["ID"] = annotations["ID"].str.strip()
    # ============================================================
    # MERGE COM ANOTAÇÕES GPL570
    # ============================================================

    print("\n[PASSO EXTRA 2] Fazendo merge com annotations...")
    print("-" * 80)

    results_filtered = results_filtered.reset_index()

    results_filtered.rename(columns={"Gene": "ID"}, inplace=True)

    results_filtered = results_filtered.merge(
        annotations,
        on="ID",
        how="left"
    )

    print("[OK] Merge concluído!")
    print("\nCOLUNAS APÓS MERGE:")
    print(results_filtered.columns.tolist())
    print(results_filtered[
        ["ID", "Gene symbol", "Gene title"]
    ].head(10))
    
    # ============================================================
    # CORRIGIR ÍNDICE: Garantir Gene Symbol como coluna
    # ============================================================
    print("\n[PASSO EXTRA 3] Garantindo Gene Symbol como coluna...")
    print("-" * 80)
    
    # Garantir que a coluna Gene symbol existe e preencher valores vazios
    if "Gene symbol" not in results_filtered.columns:
        print("[WARNING] Coluna 'Gene symbol' não encontrada!")
        results_filtered["Gene symbol"] = ""
    
    # Preencher valores vazios de Gene symbol com ID
    results_filtered["Gene symbol"] = results_filtered["Gene symbol"].fillna(results_filtered["ID"])
    results_filtered["Gene symbol"] = results_filtered["Gene symbol"].astype(str)
    
    # Garantir que não há valores vazios
    mask_empty = (results_filtered["Gene symbol"] == "") | (results_filtered["Gene symbol"].isna())
    results_filtered.loc[mask_empty, "Gene symbol"] = results_filtered.loc[mask_empty, "ID"]
    
    print("[OK] Gene Symbols garantidos como coluna!")
    print(f"\nPrimeiros Gene Symbols:")
    print(results_filtered["Gene symbol"].head(10).tolist())
        
    bio_filter = BiologicalFilter()
    
    # Define thresholds para relevância biológica
    # score_threshold: 0.0 = qualquer relevância biológica
    #                  0.1 = relevância moderada
    #                  0.2 = relevância alta
    bio_results = bio_filter.apply_biological_filter(
        results_filtered,
        score_threshold_up=0.1,      # Genes up com score >= 0.1
        score_threshold_down=0.1      # Genes down com score >= 0.1
    )
    
    # Agora, após o filtro biológico, define o índice para exibição correta dos biomarcadores
    print("\n[PASSO EXTRA 4] Corrigindo índices dos resultados biológicos para exibição...")
    print("-" * 80)
    
    if len(bio_results['upregulated']) > 0:
        bio_results['upregulated'] = bio_results['upregulated'].set_index("Gene symbol")
    
    if len(bio_results['downregulated']) > 0:
        bio_results['downregulated'] = bio_results['downregulated'].set_index("Gene symbol")
    
    if len(bio_results['upregulated_key_biomarkers']) > 0:
        bio_results['upregulated_key_biomarkers'] = bio_results['upregulated_key_biomarkers'].set_index("Gene symbol")
    
    if len(bio_results['downregulated_key_biomarkers']) > 0:
        bio_results['downregulated_key_biomarkers'] = bio_results['downregulated_key_biomarkers'].set_index("Gene symbol")
    
    print("[OK] Índices corrigidos! Biomarcadores agora mostram Gene Symbols.")
    
    # PASSO 4: Resultados e Validação
    print("\n" + "="*80)
    print("PASSO 4: RESUMO E VALIDAÇÃO DOS RESULTADOS")
    print("="*80)
    
    up_count = len(bio_results['upregulated'])
    down_count = len(bio_results['downregulated'])
    up_biomarkers = len(bio_results['upregulated_key_biomarkers'])
    down_biomarkers = len(bio_results['downregulated_key_biomarkers'])
    
    print(f"\nRESULTADOS FINAIS:")
    print(f"  Genes UP-regulados (perfil imune/inflamação): {up_count}")
    print(f"    - Com biomarcadores chave (TREM2, CLU, etc): {up_biomarkers}")
    
    print(f"\n  Genes DOWN-regulados (perfil sináptico/neuronal): {down_count}")
    print(f"    - Com biomarcadores chave (REST, NPTXR, etc): {down_biomarkers}")
    
    # PASSO 5: Salvar Resultados
    print("\n[PASSO 5] Salvando resultados...")
    print("-" * 80)
    
    output_files = bio_filter.save_results(bio_results, output_dir="data")
    
    # Exibe top genes
    print("\n" + "="*80)
    print("TOP 5 GENES POR PERFIL BIOLÓGICO")
    print("="*80)
    
    if len(bio_results['upregulated']) > 0:
        print("\nTOP 5 GENES UP-REGULADOS (Imune/Inflamação):")
        print("-" * 80)
        top_up = bio_results['upregulated'].head(5)
        for idx, (gene, row) in enumerate(top_up.iterrows(), 1):
            fc_linear = 2 ** row['Fold_Change_log2']
            print(f"{idx}. {str(gene):20s} | FC: {fc_linear:7.2f}x | "
                  f"Score: {row['biological_score']:.3f} | p-adj: {row['Pvalue_adjusted']:.2e}")
    
    if len(bio_results['downregulated']) > 0:
        print("\nTOP 5 GENES DOWN-REGULADOS (Sináptico/Neuronal):")
        print("-" * 80)
        top_down = bio_results['downregulated'].head(5)
        for idx, (gene, row) in enumerate(top_down.iterrows(), 1):
            fc_linear = 2 ** abs(row['Fold_Change_log2'])
            print(f"{idx}. {str(gene):20s} | FC: {fc_linear:7.2f}x | "
                  f"Score: {row['biological_score']:.3f} | p-adj: {row['Pvalue_adjusted']:.2e}")
    
    # PASSO 6: Exportar para análise adicional
    print("\n" + "="*80)
    print("PASSO 6: RESUMO DOS ARQUIVOS SALVOS")
    print("="*80)
    
    print("\nArquivos gerados:")
    for key, filepath in output_files.items():
        if len(bio_results[key]) > 0:
            print(f"  [OK] {filepath} ({len(bio_results[key])} genes)")
    
    print("\n" + "="*80)
    print("ANÁLISE CONCLUÍDA COM SUCESSO!")
    print("="*80)
    
    return bio_results, results_filtered


# Classe auxiliar para ajustar thresholds
class BiologicalFilterConfig:
    """
    Configurações recomendadas para o filtro biológico
    """
    
    # Score threshold levels
    STRICT = 0.3      # Apenas genes com alta relevância biológica
    MODERATE = 0.1    # Genes com relevância moderada (padrão)
    PERMISSIVE = 0.0  # Todos os genes com qualquer relevância biológica
    
    # Recomendações para diferentes tipos de análise
    RECOMMENDATIONS = {
        'neurodegenerative': {
            'description': 'Análise de doenças neurodegenerativas (ex: Alzheimer)',
            'threshold_up': 0.15,    # Foco em resposta imune (ativação microglial)
            'threshold_down': 0.20   # Foco forte em sinalização sináptica
        },
        'general': {
            'description': 'Análise geral de DEGs',
            'threshold_up': 0.10,
            'threshold_down': 0.10
        },
        'exploration': {
            'description': 'Exploração inicial dos dados',
            'threshold_up': 0.05,
            'threshold_down': 0.05
        }
    }
    
    @staticmethod
    def get_recommended_thresholds(analysis_type='general'):
        """
        Retorna thresholds recomendados para um tipo específico de análise
        
        Args:
            analysis_type (str): 'neurodegenerative', 'general', ou 'exploration'
            
        Returns:
            dict: Thresholds recomendados
        """
        return BiologicalFilterConfig.RECOMMENDATIONS.get(
            analysis_type, 
            BiologicalFilterConfig.RECOMMENDATIONS['general']
        )


def example_with_config():
    """
    Exemplo usando configurações predefinidas
    """
    print("\n" + "="*80)
    print("EXEMPLO: Usando Configurações Recomendadas")
    print("="*80)
    
    # Para análise de doenças neurodegenerativas (como Alzheimer)
    config = BiologicalFilterConfig.get_recommended_thresholds('neurodegenerative')
    print(f"\nTipo de análise: {config['description']}")
    print(f"  Threshold para genes up: {config['threshold_up']}")
    print(f"  Threshold para genes down: {config['threshold_down']}")
    
    print("\nEstas configurações priorizam:")
    print("  - Genes UP: Processos inflamatórios e ativação microglial")
    print("  - Genes DOWN: Falha na sinalização sináptica e neurotransmissão")


if __name__ == "__main__":
    import numpy as np
    
    # Executa pipeline completo
    bio_results, deg_results = main()
    
    # Exemplo com configurações
    example_with_config()
    
    print("\n" + "="*80)
    print("Você pode agora:")
    print("  1. Carregar os arquivos salvos em 'data/' para análise adicional")
    print("  2. Ajustar os thresholds e reexecutar a análise")
    print("  3. Integrar este pipeline no seu Streamlit app")
    print("="*80)
