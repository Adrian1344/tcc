"""
Biological Pipeline - Pipeline completo de análise biológica
Integra: Carregamento > Filtro Estatístico > Anotações GPL570 > Filtro Biológico

Uso:
    pipeline = BiologicalPipeline()
    results = pipeline.run(data, control_indices, treatment_indices, thresholds)
"""

import pandas as pd
import numpy as np
from biological_filter import BiologicalFilter
from statistical_filtering import StatisticalFiltering


class BiologicalPipeline:
    """Pipeline completo de análise biológica"""
    
    def __init__(self, gpl570_path="data/GPL570.annot"):
        """
        Inicializa pipeline
        
        Args:
            gpl570_path (str): Caminho para arquivo GPL570.annot
        """
        self.gpl570_path = gpl570_path
        self.annotations = None
        self.biological_filter = BiologicalFilter()
        self.statistical_filtering = StatisticalFiltering()
    
    def load_annotations(self):
        """Carrega anotações GPL570"""
        print("[*] Carregando anotações GPL570...")
        annotations_data = []
        
        try:
            with open(self.gpl570_path, "r", encoding="latin1") as f:
                for line in f:
                    if line.startswith("^") or line.startswith("!") or line.startswith("#"):
                        continue
                    
                    parts = line.strip().split("\t")
                    if len(parts) >= 18:
                        annotations_data.append({
                            "ID": parts[0].strip(),
                            "Gene title": parts[1].strip() if len(parts) > 1 else "",
                            "Gene symbol": parts[2].strip() if len(parts) > 2 else "",
                            "GO:Function": parts[15].strip() if len(parts) > 15 else "",
                            "GO:Process": parts[16].strip() if len(parts) > 16 else "",
                            "GO:Component": parts[17].strip() if len(parts) > 17 else "",
                        })
        
            self.annotations = pd.DataFrame(annotations_data)
            print(f"[OK] {len(self.annotations)} genes anotados")
            return self.annotations
        
        except FileNotFoundError:
            print(f"[ERRO] Arquivo {self.gpl570_path} não encontrado")
            return None
    
    def merge_with_annotations(self, deg_results):
        """
        Faz merge dos resultados DEG com anotações GPL570
        
        Args:
            deg_results (DataFrame): Resultados do filtro estatístico
        
        Returns:
            DataFrame: Resultados com Gene symbols adicionados
        """
        if self.annotations is None:
            print("[ERRO] Anotações não carregadas. Chamando load_annotations()...")
            self.load_annotations()
        
        if self.annotations is None or len(self.annotations) == 0:
            print("[WARNING] Sem anotações disponíveis, retornando dados originais")
            return deg_results
        
        print("[*] Fazendo merge com anotações GPL570...")
        
        try:
            # Limpa índice
            deg_results = deg_results.copy()
            deg_results.index = (deg_results.index
                               .astype(str)
                               .str.replace('"', '', regex=False)
                               .str.strip())
            
            # Reset index para merge
            deg_results_reset = deg_results.reset_index()
            deg_results_reset.rename(columns={deg_results_reset.columns[0]: "ID"}, inplace=True)
            
            # Faz merge
            deg_results_merged = deg_results_reset.merge(
                self.annotations[["ID", "Gene symbol", "Gene title", "GO:Function", "GO:Process", "GO:Component"]],
                on="ID",
                how="left"
            )
            
            # Preenche GO terms vazios
            deg_results_merged["GO:Function"] = deg_results_merged["GO:Function"].fillna("")
            deg_results_merged["GO:Process"] = deg_results_merged["GO:Process"].fillna("")
            deg_results_merged["GO:Component"] = deg_results_merged["GO:Component"].fillna("")
            
            # Garante que Gene symbol está preenchido (usa ID como fallback)
            deg_results_merged["Gene symbol"] = deg_results_merged["Gene symbol"].fillna(deg_results_merged["ID"])
            deg_results_merged["Gene symbol"] = deg_results_merged["Gene symbol"].astype(str)
            
            # Garante que não há valores vazios
            mask_empty = (deg_results_merged["Gene symbol"] == "") | (deg_results_merged["Gene symbol"].isna())
            deg_results_merged.loc[mask_empty, "Gene symbol"] = deg_results_merged.loc[mask_empty, "ID"]
            
            print(f"[OK] Merge concluído! {len(deg_results_merged)} genes com anotações")
            return deg_results_merged
        
        except Exception as e:
            print(f"[ERRO] Erro ao fazer merge: {e}")
            return deg_results
    
    def run(self, data, control_indices, treatment_indices, 
            score_threshold_up=0.1, score_threshold_down=0.1,
            p_value_threshold=0.05, fold_change_threshold=2.0,
            use_fdr=True, test_method='ttest', verbose=True):
        """
        Executa pipeline completo
        
        Args:
            data (DataFrame): Dados de expressão gênica (genes x amostras)
            control_indices (list): Índices das amostras controle
            treatment_indices (list): Índices das amostras tratamento
            score_threshold_up (float): Threshold de score para genes UP (0.0-1.0)
            score_threshold_down (float): Threshold de score para genes DOWN (0.0-1.0)
            p_value_threshold (float): Threshold p-value (ex: 0.05)
            fold_change_threshold (float): Threshold fold-change absoluto (ex: 2.0)
            use_fdr (bool): Aplicar correção FDR
            test_method (str): 'ttest' ou 'mannwhitneyu'
            verbose (bool): Mostrar mensagens de progresso
        
        Returns:
            dict: {
                'upregulated': DataFrame com genes UP,
                'downregulated': DataFrame com genes DOWN,
                'upregulated_key_biomarkers': DataFrame com biomarcadores UP,
                'downregulated_key_biomarkers': DataFrame com biomarcadores DOWN,
                'deg_results': Todos os resultados DEG com anotações
            }
        """
        
        if verbose:
            print("="*80)
            print("PIPELINE BIOLÓGICO COMPLETO")
            print("="*80)
        
        # PASSO 1: Filtro Estatístico
        if verbose:
            print("\n[1] Aplicando filtro estatístico...")
        
        results_all, results_filtered = self.statistical_filtering.filter_genes(
            data,
            control_indices=control_indices,
            treatment_indices=treatment_indices,
            p_value_threshold=p_value_threshold,
            fold_change_threshold=fold_change_threshold,
            use_fdr=use_fdr,
            test_method=test_method
        )
        
        if verbose:
            print(f"[OK] {len(results_filtered)} genes significativos encontrados")
        
        # PASSO 2: Carregar e fazer merge com anotações
        if self.annotations is None:
            self.load_annotations()
        
        deg_with_genes = self.merge_with_annotations(results_filtered)
        
        # PASSO 3: Aplicar filtro biológico
        if verbose:
            print(f"\n[2] Aplicando filtro biológico (thresholds: UP={score_threshold_up}, DOWN={score_threshold_down})...")
        
        bio_results = self.biological_filter.apply_biological_filter(
            deg_with_genes,
            score_threshold_up=score_threshold_up,
            score_threshold_down=score_threshold_down
        )
        
        # PASSO 4: Corrigir índices para exibição (CRÍTICO!)
        if verbose:
            print(f"\n[3] Ajustando indices para exibição...")
        
        if len(bio_results['upregulated']) > 0:
            bio_results['upregulated'] = bio_results['upregulated'].set_index("Gene symbol")
        
        if len(bio_results['downregulated']) > 0:
            bio_results['downregulated'] = bio_results['downregulated'].set_index("Gene symbol")
        
        if len(bio_results['upregulated_key_biomarkers']) > 0:
            bio_results['upregulated_key_biomarkers'] = bio_results['upregulated_key_biomarkers'].set_index("Gene symbol")
        
        if len(bio_results['downregulated_key_biomarkers']) > 0:
            bio_results['downregulated_key_biomarkers'] = bio_results['downregulated_key_biomarkers'].set_index("Gene symbol")
        
        if verbose:
            print(f"[OK] Pipeline concluído!")
            print(f"     UP-regulados: {len(bio_results['upregulated'])} genes ({len(bio_results['upregulated_key_biomarkers'])} biomarcadores)")
            print(f"     DOWN-regulados: {len(bio_results['downregulated'])} genes ({len(bio_results['downregulated_key_biomarkers'])} biomarcadores)")
        
        # Adiciona resultados completos do DEG
        bio_results['deg_results'] = deg_with_genes
        
        return bio_results
