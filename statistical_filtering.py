import pandas as pd
import numpy as np
from scipy import stats
import warnings
warnings.filterwarnings('ignore')


class StatisticalFiltering:
    """
    Filtragem estatística de dados de microarray
    Calcula p-valor (teste t) e fold-change para identificar genes
    significativamente alterados
    """
    
    def __init__(self):
        self.raw_data = None
        self.control_samples = None
        self.treatment_samples = None
        self.results = None
        self.filtered_data = None
    
    def identify_sample_groups(self, data, control_indices=None, treatment_indices=None):
        """
        Identifica amostras de controle e tratamento
        
        Args:
            data (pd.DataFrame): Matriz de expressão
            control_indices (list): Índices das amostras controle (0-based)
            treatment_indices (list): Índices das amostras tratamento (0-based)
            
        Returns:
            tuple: (control_data, treatment_data)
        """
        print("Identificando grupos de amostras...")
        
        if control_indices is None:
            # Assume primeira metade como controle
            control_indices = list(range(data.shape[1] // 2))
        
        if treatment_indices is None:
            # Assume segunda metade como tratamento
            treatment_indices = list(range(data.shape[1] // 2, data.shape[1]))
        
        self.control_samples = data.iloc[:, control_indices]
        self.treatment_samples = data.iloc[:, treatment_indices]
        
        print(f"[OK] Controle: {len(control_indices)} amostras (indices: {control_indices})")
        print(f"[OK] Tratamento: {len(treatment_indices)} amostras (indices: {treatment_indices})")
        
        return self.control_samples, self.treatment_samples
    
    def calculate_fold_change(self, control_group, treatment_group):
        """
        Calcula fold-change (razão de médias)
        Para dados já em escala log2: fold_change = mean_treatment - mean_control
        Para dados em escala linear: fold_change = log2(mean_treatment / mean_control)
        
        Args:
            control_group (pd.DataFrame): Dados do controle
            treatment_group (pd.DataFrame): Dados do tratamento
            
        Returns:
            pd.Series: Fold-change em escala log2
        """
        mean_control = control_group.mean(axis=1)
        mean_treatment = treatment_group.mean(axis=1)
        
        # Detecta se os dados já estão em escala log2 (valores negativos ou muito pequenos)
        # Se min < -5, provavelmente já são log2-transformados
        if mean_control.min() < -5 or mean_treatment.min() < -5:
            print("[INFO] Detectados dados em escala log2 - usando SUBTRACAO para fold-change")
            # Dados em escala log2: fold-change = diferença
            fold_change = mean_treatment - mean_control
        else:
            print("[INFO] Detectados dados em escala linear - usando DIVISAO para fold-change")
            # Dados em escala linear: fold-change = razão
            mean_control = np.maximum(mean_control, 0.001)
            mean_treatment = np.maximum(mean_treatment, 0.001)
            fold_change = np.log2(mean_treatment / mean_control)
        
        return fold_change
    
    def calculate_pvalue_ttest(self, control_group, treatment_group):
        """
        Calcula p-valores usando t-test vetorizado
        Muito mais rápido que iterar gene por gene.
        """

        from scipy.stats import ttest_ind
        import pandas as pd

        stat, pvalues = ttest_ind(
            control_group.values,
            treatment_group.values,
            axis=1,
            equal_var=False,
            nan_policy='omit'
        )

        return pd.Series(
            pvalues,
            index=control_group.index
        )
    
    def calculate_pvalue_mannwhitneyu(self, control_group, treatment_group):
        """
        Calcula p-valor usando teste não-paramétrico Mann-Whitney U
        Mais robusto para dados que não seguem distribuição normal
        
        Args:
            control_group (pd.DataFrame): Dados do controle
            treatment_group (pd.DataFrame): Dados do tratamento
            
        Returns:
            pd.Series: p-valores
        """
        pvalues = []
        
        for idx in control_group.index:
            ctrl_values = control_group.loc[idx].values
            treat_values = treatment_group.loc[idx].values
            
            # Teste Mann-Whitney U (two-tailed)
            stat, pval = stats.mannwhitneyu(ctrl_values, treat_values, alternative='two-sided')
            pvalues.append(pval)
        
        return pd.Series(pvalues, index=control_group.index)
    
    def apply_fdr_correction(self, pvalues, method='benjamini_hochberg'):
        """
        Aplica correção para testes múltiplos (FDR)
        
        Args:
            pvalues (pd.Series): P-valores não corrigidos
            method (str): Método de correção ('benjamini_hochberg' ou 'bonferroni')
            
        Returns:
            pd.Series: P-valores corrigidos
        """
        print(f"\nAplicando correção FDR ({method})...")
        
        if method == 'benjamini_hochberg':
            # Benjamini-Hochberg correction
            n = len(pvalues)
            sorted_idx = np.argsort(pvalues.values)
            sorted_pvalues = pvalues.iloc[sorted_idx].values
            
            # Calcula valores BH ajustados
            bh_values = sorted_pvalues * n / (np.arange(n) + 1)
            
            # Garante que valores aumentam monotonicamente
            for i in range(len(bh_values) - 2, -1, -1):
                bh_values[i] = min(bh_values[i], bh_values[i + 1])
            
            # Reconstrói a série na ordem original
            corrected = np.empty_like(bh_values)
            corrected[sorted_idx] = bh_values
            
            return pd.Series(corrected, index=pvalues.index)
        
        elif method == 'bonferroni':
            # Bonferroni correction
            n = len(pvalues)
            corrected = pvalues * n
            corrected = np.minimum(corrected, 1.0)
            return pd.Series(corrected, index=pvalues.index)
        
        else:
            print(f"Método desconhecido: {method}")
            return pvalues
    
    def filter_genes(self, data, control_indices=None, treatment_indices=None,
                    p_value_threshold=0.05, fold_change_threshold=2.0,
                    use_fdr=True, test_method='ttest'):
        """
        Aplica filtragem estatística completa
        
        Args:
            data (pd.DataFrame): Matriz de expressão
            control_indices (list): Índices das amostras controle
            treatment_indices (list): Índices das amostras tratamento
            p_value_threshold (float): Limite de p-valor (ex: 0.05)
            fold_change_threshold (float): Limite de fold-change absoluto (ex: 2.0)
            use_fdr (bool): Aplicar correção FDR
            test_method (str): 'ttest' ou 'mannwhitneyu'
            
        Returns:
            pd.DataFrame: Resultados completos
        """
        print("="*70)
        print("FILTRAGEM ESTATÍSTICA DE GENES")
        print("="*70)
        print(f"P-valor limite: {p_value_threshold}")
        print(f"Fold-change absoluto limite: {fold_change_threshold:.1f}x")
        print(f"Correção FDR: {use_fdr}")
        print(f"Teste estatístico: {test_method}\n")
        
        self.raw_data = data.copy()
        
        # Identifica grupos
        self.identify_sample_groups(data, control_indices, treatment_indices)
        
        print(f"\n{'='*70}")
        print("Calculando fold-change...")
        print(f"{'='*70}")
        fold_change = self.calculate_fold_change(self.control_samples, self.treatment_samples)
        fold_change_abs = np.abs(fold_change)
        
        print(f"\nEstatísticas de fold-change:")
        print(f"  Mínimo: {fold_change.min():.4f}")
        print(f"  Máximo: {fold_change.max():.4f}")
        print(f"  Média: {fold_change.mean():.4f}")
        print(f"  Mediana: {fold_change.median():.4f}")
        
        print(f"\n{'='*70}")
        print(f"Calculando p-valores ({test_method})...")
        print(f"{'='*70}")
        
        if test_method == 'mannwhitneyu':
            pvalues = self.calculate_pvalue_mannwhitneyu(self.control_samples, self.treatment_samples)
        else:  # ttest
            pvalues = self.calculate_pvalue_ttest(self.control_samples, self.treatment_samples)
        
        print(f"\nEstatísticas de p-valor (antes da correção):")
        print(f"  Mínimo: {pvalues.min():.2e}")
        print(f"  Máximo: {pvalues.max():.2e}")
        print(f"  Mediana: {pvalues.median():.2e}")
        
        # Aplica correção FDR se solicitado
        if use_fdr:
            pvalues_adjusted = self.apply_fdr_correction(pvalues)
            print(f"\nEstatísticas de p-valor (após correção FDR):")
            print(f"  Mínimo: {pvalues_adjusted.min():.2e}")
            print(f"  Máximo: {pvalues_adjusted.max():.2e}")
            print(f"  Mediana: {pvalues_adjusted.median():.2e}")
        else:
            pvalues_adjusted = pvalues
        
        # Cria tabela de resultados
        self.results = pd.DataFrame({
            'Gene': data.index,
            'Mean_Control': self.control_samples.mean(axis=1),
            'Mean_Treatment': self.treatment_samples.mean(axis=1),
            'Fold_Change_log2': fold_change,
            'Fold_Change_abs': fold_change_abs,
            'Pvalue': pvalues,
            'Pvalue_adjusted': pvalues_adjusted,
            'Regulation': ['Up' if fc > 0 else 'Down' for fc in fold_change]
        })
        
        self.results = self.results.set_index('Gene')
        
        print(f"\n{'='*70}")
        print("APLICANDO FILTROS")
        print(f"{'='*70}")
        
        # Aplica filtros
        sig_pvalue = self.results['Pvalue_adjusted'] < p_value_threshold
        sig_foldchange = self.results['Fold_Change_abs'] >= np.log2(fold_change_threshold)
        
        filtered = self.results[sig_pvalue & sig_foldchange]
        
        print(f"\n{'='*70}")
        print("RESUMO DE FILTRAGEM")
        print(f"{'='*70}")
        print(f"\nGenes totais: {len(self.results)}")
        print(f"\nGenes significativos por p-valor (<{p_value_threshold}): {sig_pvalue.sum()}")
        print(f"Fold-change threshold LINEAR: {fold_change_threshold:.1f}x = LOG2: {np.log2(fold_change_threshold):.3f}")
        print(f"Genes significativos por fold-change (>={np.log2(fold_change_threshold):.3f} em log2): {sig_foldchange.sum()}")
        
        # Debug: mostrar distribuição
        print(f"\nDistribuição de Fold_Change_abs:")
        print(f"  Min: {self.results['Fold_Change_abs'].min():.4f}")
        print(f"  Max: {self.results['Fold_Change_abs'].max():.4f}")
        print(f"  Média: {self.results['Fold_Change_abs'].mean():.4f}")
        print(f"  Mediana: {self.results['Fold_Change_abs'].median():.4f}")
        
        print(f"\nGenes que passam EM AMBOS os critérios: {len(filtered)}")
        
        # Separa upregulados e downregulados
        upregulated = filtered[filtered['Regulation'] == 'Up']
        downregulated = filtered[filtered['Regulation'] == 'Down']
        
        print(f"  Upregulados: {len(upregulated)}")
        print(f"  Downregulados: {len(downregulated)}")
        
        # Exibe top genes
        print(f"\n{'='*70}")
        print("TOP 10 GENES MAIS SIGNIFICATIVOS (por fold-change)")
        print(f"{'='*70}")
        top_genes = filtered.sort_values('Fold_Change_abs', ascending=False).head(10)
        for idx, (gene, row) in enumerate(top_genes.iterrows(), 1):
            fc_linear = 2 ** row['Fold_Change_log2']
            print(f"{idx:2d}. {gene:20s} | FC: {fc_linear:7.2f}x | p-adj: {row['Pvalue_adjusted']:.2e} | {row['Regulation']}")
        
        self.filtered_data = filtered
        
        return self.results, filtered
    
    def save_results(self, output_all="data/statistical_results_all.csv",
                    output_filtered="data/statistical_results_filtered.csv"):
        """Salva resultados em arquivos"""
        if self.results is None:
            print("Erro: Execute filter_genes() primeiro")
            return False
        
        self.results.to_csv(output_all)
        print(f"\n✅ Resultados completos salvos em: {output_all}")
        
        if self.filtered_data is not None:
            self.filtered_data.to_csv(output_filtered)
            print(f"✅ Genes filtrados salvos em: {output_filtered}")
        
        return True


# Exemplo de uso
if __name__ == "__main__":
    from microarray_reader import MicroarrayReader
    
    print("TESTE: Filtragem Estatística de Microarray")
    print("="*70 + "\n")
    
    # Lê dados
    reader = MicroarrayReader()
    data = reader.read_csv("data/microarray_sample.txt", sep='\t')
    
    if data is not None:
        # Aplica filtragem
        # Assumindo: primeiras 3 colunas = controle, últimas 3 = tratamento
        filtering = StatisticalFiltering()
        
        results_all, results_filtered = filtering.filter_genes(
            data,
            control_indices=[0, 1, 2],      # Samples 1, 2, 3 (controle)
            treatment_indices=[3, 4, 5],    # Samples 4, 5, 6 (MIH2.4)
            p_value_threshold=0.05,
            fold_change_threshold=2.0,
            use_fdr=True,
            test_method='ttest'
        )
        
        # Salva resultados
        filtering.save_results()
        
        print("\n" + "="*70)
        print("Exemplos de genes filtrados:")
        print("="*70)
        print(results_filtered.head(10))
