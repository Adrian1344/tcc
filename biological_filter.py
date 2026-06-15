"""
Filtro Biológico para Identificação de Genes Diferencialmente Expressos (DEGs)
Análise baseada em anotações biológicas, vias e biomarcadores chave
"""

import pandas as pd
import numpy as np
import warnings
warnings.filterwarnings('ignore')


class BiologicalFilter:
    """
    Filtragem biológica de genes diferencialmente expressos
    Identifica DEGs com base em características biológicas específicas:
    - Genes up-regulados: Resposta imune e inflamação
    - Genes down-regulados: Sinalização sináptica e metabolismo neuronal
    """
    
    def __init__(self):
        self.deg_results = None
        self.biological_annotations = self._initialize_annotations()
        self.biomarkers = self._initialize_biomarkers()
        
    def _initialize_annotations(self):
        """
        Inicializa dicionário com anotações biológicas para cada perfil
        Baseado em termos de Gene Ontology (GO) e literatura biomédica
        """
        annotations = {
            'upregulated_immune': {
                'keywords': [
                    # Resposta imune inata
                    'immune response', 'innate immune', 'toll-like', 'tlr',
                    'interferon', 'ifn', 'nf-kappa-b', 'nfkb', 'tnf-alpha', 'tnf-α',
                    
                    # Inflamação
                    'inflammation', 'inflammatory', 'cytokine', 'chemokine',
                    'interleukin', 'il-', 'il6', 'il1', 'il12', 'il17', 'il23',
                    'tnf', 'tumor necrosis factor', 'cxcl', 'ccl',
                    
                    # Ativação celular
                    'cell activation', 'immune activation', 'lymphocyte activation',
                    't cell activation', 'b cell activation', 'immune cell',
                    'leukocyte activation', 'myeloid', 'macrophage activation',
                    
                    # Produção de citocinas
                    'cytokine production', 'chemokine production',
                    'cytokine secretion', 'il production', 'ifn production',
                    
                    # Vias inflamatórias
                    'mapk signaling', 'jak-stat', 'janus kinase', 'stat',
                    'pi3k signaling', 'erk', 'p38 mapk', 'nf-κb signaling',
                    
                    # Marcadores de microglia/imunidade
                    'trem2', 'cluster of differentiation', 'cd14', 'cd11b',
                    'iba1', 'clu', 'apolipoprotein e', 'apoe', 'mhc',
                    'major histocompatibility', 'hla-dr', 'hla-',
                    'ly6', 'cd16', 'cd86', 'cd80'
                ],
                'go_terms': [
                    'GO:0006954',  # inflammatory response
                    'GO:0045087',  # innate immune response
                    'GO:0006955',  # immune response
                    'GO:0051249',  # lysosomal localization
                    'GO:0002757',  # immune response to antigen
                ]
            },
            'downregulated_synaptic': {
                'keywords': [
                    # Sinalização sináptica
                    'synaptic', 'synapse', 'synaptic transmission',
                    'synaptic plasticity', 'long-term potentiation', 'ltp',
                    'long-term depression', 'ltd', 'synaptic vesicle',
                    
                    # Neurotransmissão
                    'neurotransmission', 'neurotransmitter', 'glutamate',
                    'gaba', 'gababr', 'acetylcholine', 'dopamine',
                    'serotonin', 'synaptic transmission, glutamatergic',
                    'ampa', 'nmda', 'receptor', 'ionotropic glutamate',
                    
                    # Vesículas sinápticas
                    'synaptic vesicle', 'snare', 'snap25', 'vamp',
                    'syntaxin', 'synaptobrevin', 'vesicle trafficking',
                    'exocytosis', 'calcium signaling',
                    
                    # Metabolismo energético mitocondrial
                    'mitochondrial', 'mitochondria', 'citric acid cycle',
                    'krebs cycle', 'tca cycle', 'oxidative phosphorylation',
                    'atp production', 'electron transport chain',
                    'complex i', 'complex ii', 'complex iii', 'complex iv',
                    'energy metabolism', 'metabolic process',
                    
                    # Biomarcadores neurais
                    'rest', 'repressor element 1', 'nptxr', 'nptx', 'nptn',
                    'neuronal pentraxin', 'camkii', 'cam kinase',
                    'psd', 'postsynaptic density', 'syn1', 'synapsin',
                    'mapk1', 'erk1', 'erk2', 'learning', 'memory',
                    'dendritic spine', 'dendrite', 'axon', 'axonal',
                    'neuroplasticity', 'neurite'
                ],
                'go_terms': [
                    'GO:0098984',  # neuron-to-neuron synapse
                    'GO:0099537',  # trans-synaptic signaling
                    'GO:0048812',  # neuron projection morphogenesis
                    'GO:0007268',  # synaptic transmission
                    'GO:0051056',  # regulation of cambium cell differentiation
                    'GO:0042391',  # regulation of membrane potential
                    'GO:0070588',  # calcium ion transmembrane transport
                ]
            }
        }
        return annotations
    
    def _initialize_biomarkers(self):
        """
        Inicializa biomarcadores chave para validação
        """
        biomarkers = {
            'upregulated_key': [
                'TREM2', 'trem2',  # Triggering receptor expressed on myeloid cells 2
                'CLU', 'clu',      # Clusterin - resposta imunológica
                'APOE', 'apoe',    # Apolipoprotein E
                'CD14', 'cd14',    # Monocyte marker
                'CD11B', 'cd11b',  # Integrin alpha M
                'ITGAM', 'itgam',  # Integrin alpha M
            ],
            'downregulated_key': [
                'REST', 'rest',      # Repressor Element 1 Silencing Transcription factor
                'NPTXR', 'nptxr',    # Neuronal Pentraxin Receptor
                'NPTX1', 'nptx1',    # Neuronal Pentraxin I
                'NPTX2', 'nptx2',    # Neuronal Pentraxin II
                'SYN1', 'syn1',      # Synapsin I
                'SNAP25', 'snap25',  # Synaptosomal Associated Protein 25
                'CAMK2A', 'camk2a',  # Calcium/calmodulin-dependent protein kinase II alpha
            ]
        }
        return biomarkers
    
    def match_keywords(self, gene_name, keywords):
        """
        Verifica se um gene corresponde a qualquer palavra-chave
        Busca case-insensitive
        
        Args:
            gene_name (str): Nome do gene
            keywords (list): Lista de palavras-chave para buscar
            
        Returns:
            bool: True se há match
        """
        gene_lower = str(gene_name).lower()
        for keyword in keywords:
            if keyword.lower() in gene_lower:
                return True
        return False
    
    def score_biological_relevance(self, gene_name, annotation_type='upregulated_immune'):
        """
        Calcula score de relevância biológica para um gene
        Score baseado em match de keywords e proximidade a biomarcadores
        
        Args:
            gene_name (str): Nome do gene
            annotation_type (str): Tipo de anotação ('upregulated_immune' ou 'downregulated_synaptic')
            
        Returns:
            float: Score entre 0 e 1
        """
        if annotation_type not in self.biological_annotations:
            return 0.0
        
        annotation = self.biological_annotations[annotation_type]
        score = 0.0
        
        # Score por match de keywords (peso: 0.7)
        keyword_matches = sum(1 for kw in annotation['keywords'] 
                             if kw.lower() in str(gene_name).lower())
        if keyword_matches > 0:
            score += min(0.7, 0.1 * keyword_matches)  # Cap em 0.7
        
        # Score por biomarcador chave (peso: 0.3)
        if annotation_type == 'upregulated_immune':
            biomarker_list = self.biomarkers['upregulated_key']
        else:
            biomarker_list = self.biomarkers['downregulated_key']
        
        if any(bm.lower() == str(gene_name).lower() for bm in biomarker_list):
            score += 0.3
        
        return min(score, 1.0)
    
    def filter_upregulated_immune(self, deg_results, score_threshold=0.1):
        """
        Filtra genes up-regulados com enriquecimento para resposta imune
        
        Args:
            deg_results (pd.DataFrame): Resultados de análise de DEG com colunas:
                                       ['Fold_Change_log2', 'Pvalue_adjusted', 'Regulation']
            score_threshold (float): Threshold mínimo de relevância biológica
            
        Returns:
            pd.DataFrame: Genes up-regulados com anotações biológicas
        """
        # Filtra genes up-regulados
        upregulated = deg_results[deg_results['Regulation'] == 'Up'].copy()
        
        # Calcula score de relevância biológica para cada gene
        upregulated['biological_score'] = upregulated.apply(
        lambda row: self.score_biological_relevance(
            f"{row['Gene symbol']} {row['Gene title']} {row['GO:Process']} {row['GO:Function']}",
            'upregulated_immune'
        ),
        axis=1
    )
        
        # Filtra por score mínimo
        filtered = upregulated[upregulated['biological_score'] >= score_threshold].copy()
        
        # Marca biomarcadores chave
        filtered['is_key_biomarker'] = filtered['Gene symbol'].apply(
            lambda gene: any(
                bm.lower() in str(gene).lower()
                for bm in self.biomarkers['upregulated_key']
            )
        )
        
        # Ordena por score biológico e fold-change
        filtered = filtered.sort_values(
            ['is_key_biomarker', 'biological_score', 'Fold_Change_abs'],
            ascending=[False, False, False]
        )
        
        return filtered
    
    def filter_downregulated_synaptic(self, deg_results, score_threshold=0.1):
        """
        Filtra genes down-regulados com enriquecimento para sinalização sináptica
        
        Args:
            deg_results (pd.DataFrame): Resultados de análise de DEG
            score_threshold (float): Threshold mínimo de relevância biológica
            
        Returns:
            pd.DataFrame: Genes down-regulados com anotações biológicas
        """
        # Filtra genes down-regulados
        downregulated = deg_results[deg_results['Regulation'] == 'Down'].copy()
        
        # Calcula score de relevância biológica para cada gene
    
        downregulated['biological_score'] = downregulated.apply(
        lambda row: self.score_biological_relevance(
            f"{row['Gene symbol']} {row['Gene title']} {row['GO:Process']} {row['GO:Function']}",
            'downregulated_synaptic'
        ),
        axis=1
    )
        
        # Filtra por score mínimo
        filtered = downregulated[downregulated['biological_score'] >= score_threshold].copy()
        
        # Marca biomarcadores chave
        filtered['is_key_biomarker'] = filtered['Gene symbol'].apply(
            lambda gene: any(
                bm.lower() in str(gene).lower()
                for bm in self.biomarkers['downregulated_key']
            )
)
        
        # Ordena por score biológico e fold-change (absoluto, descendente)
        filtered = filtered.sort_values(
            ['is_key_biomarker', 'biological_score', 'Fold_Change_abs'],
            ascending=[False, False, False]
        )
        
        return filtered
    
    def apply_biological_filter(self, deg_results, score_threshold_up=0.1, 
                               score_threshold_down=0.1):
        """
        Aplica filtro biológico completo a resultados de DEG
        
        Args:
            deg_results (pd.DataFrame): Resultados com colunas de DEG analysis
            score_threshold_up (float): Threshold para genes up-regulados
            score_threshold_down (float): Threshold para genes down-regulados
            
        Returns:
            dict: Dicionário com resultados filtrados
        """
        print("="*80)
        print("FILTRO BIOLÓGICO - IDENTIFICAÇÃO DE GENES COM PERFIS ESPECÍFICOS")
        print("="*80)
        
        self.deg_results = deg_results.copy()
        
        # Filtra genes up-regulados
        print("\n[1] Filtrando genes UP-REGULADOS com enriquecimento IMUNE/INFLAMAÇÃO...")
        print("-" * 80)
        upregulated_filtered = self.filter_upregulated_immune(
            deg_results, 
            score_threshold_up
        )
        
        # Filtra genes down-regulados
        print("\n[2] Filtrando genes DOWN-REGULADOS com enriquecimento SINÁPTICO/NEURONAL...")
        print("-" * 80)
        downregulated_filtered = self.filter_downregulated_synaptic(
            deg_results, 
            score_threshold_down
        )
        
        # Resumo dos resultados
        print("\n" + "="*80)
        print("RESUMO DO FILTRO BIOLÓGICO")
        print("="*80)
        
        print(f"\nGENES UP-REGULADOS (Resposta Imune/Inflamação):")
        print(f"  Total identificado: {len(upregulated_filtered)}")
        if len(upregulated_filtered) > 0:
            biomarkers_up = upregulated_filtered[upregulated_filtered['is_key_biomarker']]
            print(f"  Biomarcadores chave encontrados: {len(biomarkers_up)}")
            if len(biomarkers_up) > 0:
                # Usar Gene symbol em vez do índice
                gene_symbols = biomarkers_up["Gene symbol"].tolist() if "Gene symbol" in biomarkers_up.columns else biomarkers_up.index.tolist()
                print(f"    - {', '.join(map(str, gene_symbols))}")
        
        print(f"\nGENES DOWN-REGULADOS (Sinalização Sináptica/Neuronal):")
        print(f"  Total identificado: {len(downregulated_filtered)}")
        if len(downregulated_filtered) > 0:
            biomarkers_down = downregulated_filtered[downregulated_filtered['is_key_biomarker']]
            print(f"  Biomarcadores chave encontrados: {len(biomarkers_down)}")
            if len(biomarkers_down) > 0:
                # Usar Gene symbol em vez do índice
                gene_symbols = biomarkers_down["Gene symbol"].tolist() if "Gene symbol" in biomarkers_down.columns else biomarkers_down.index.tolist()
                print(f"    - {', '.join(map(str, gene_symbols))}")
        
        # Top genes por score biológico
        print(f"\n" + "="*80)
        print("TOP 10 GENES POR RELEVÂNCIA BIOLÓGICA")
        print("="*80)
        
        if len(upregulated_filtered) > 0:
            print(f"\nUP-REGULADOS (Top 10):")
            print("-" * 80)
            top_up = upregulated_filtered.head(10)
            for idx, (gene, row) in enumerate(top_up.iterrows(), 1):
                marker = "[KEY BIOMARKER]" if row['is_key_biomarker'] else ""
                fc_linear = 2 ** row['Fold_Change_log2']
                print(f"{idx:2d}. {str(gene):20s} | Score: {row['biological_score']:.3f} | "
                      f"FC: {fc_linear:7.2f}x | p-adj: {row['Pvalue_adjusted']:.2e} {marker}")
        
        if len(downregulated_filtered) > 0:
            print(f"\nDOWN-REGULADOS (Top 10):")
            print("-" * 80)
            top_down = downregulated_filtered.head(10)
            for idx, (gene, row) in enumerate(top_down.iterrows(), 1):
                marker = "[KEY BIOMARKER]" if row['is_key_biomarker'] else ""
                fc_linear = 2 ** abs(row['Fold_Change_log2'])
                print(f"{idx:2d}. {str(gene):20s} | Score: {row['biological_score']:.3f} | "
                      f"FC: {fc_linear:7.2f}x | p-adj: {row['Pvalue_adjusted']:.2e} {marker}")
        
        return {
            'upregulated': upregulated_filtered,
            'downregulated': downregulated_filtered,
            'upregulated_key_biomarkers': upregulated_filtered[upregulated_filtered['is_key_biomarker']],
            'downregulated_key_biomarkers': downregulated_filtered[downregulated_filtered['is_key_biomarker']]
        }
    
    def save_results(self, biological_results, output_dir="data"):
        """
        Salva resultados do filtro biológico em arquivos
        
        Args:
            biological_results (dict): Resultados do apply_biological_filter
            output_dir (str): Diretório para salvar resultados
        """
        import os
        os.makedirs(output_dir, exist_ok=True)
        
        output_files = {
            'upregulated': f"{output_dir}/biological_filter_upregulated_immune.csv",
            'downregulated': f"{output_dir}/biological_filter_downregulated_synaptic.csv",
            'upregulated_key_biomarkers': f"{output_dir}/biological_filter_key_biomarkers_up.csv",
            'downregulated_key_biomarkers': f"{output_dir}/biological_filter_key_biomarkers_down.csv"
        }
        
        for key, filepath in output_files.items():
            if len(biological_results[key]) > 0:
                biological_results[key].to_csv(filepath)
                print(f"[OK] Salvo: {filepath} ({len(biological_results[key])} genes)")
            else:
                print(f"[--] Nenhum gene para: {key}")
        
        return output_files


# Exemplo de uso
if __name__ == "__main__":
    print("TESTE: Filtro Biológico de DEGs")
    print("="*80)
    
    # Carrega resultados de DEG simulados para teste
    # Estrutura esperada: índice = nome do gene, colunas = DEG statistics
    
    # Dados de exemplo
    example_data = pd.DataFrame({
        'Mean_Control': [10.5, 12.3, 8.7, 15.2, 9.1, 11.4],
        'Mean_Treatment': [45.2, 3.5, 42.1, 2.8, 38.9, 5.2],
        'Fold_Change_log2': [2.11, -1.81, 2.27, -2.44, 2.09, -1.19],
        'Fold_Change_abs': [2.11, 1.81, 2.27, 2.44, 2.09, 1.19],
        'Pvalue': [0.001, 0.002, 0.001, 0.001, 0.005, 0.01],
        'Pvalue_adjusted': [0.01, 0.02, 0.01, 0.01, 0.05, 0.05],
        'Regulation': ['Up', 'Down', 'Up', 'Down', 'Up', 'Down']
    }, index=['TREM2', 'NPTXR', 'CLU', 'REST', 'APOE', 'SYN1'])
    
    # Aplica filtro biológico
    bio_filter = BiologicalFilter()
    results = bio_filter.apply_biological_filter(example_data)
    
    print("\n" + "="*80)
    print("Resultados obtidos com sucesso!")
    print("="*80)
