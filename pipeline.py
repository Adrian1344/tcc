"""
Pipeline Completo de Análise de Microarray
- Leitura de dados
- Normalização RMA
- Filtragem estatística
- Visualizações (Scatter plot, Heatmap)
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
import warnings
warnings.filterwarnings('ignore')

from microarray_reader import MicroarrayReader
from rma_normalization import RMANormalization
from statistical_filtering import StatisticalFiltering


class MicroarrayPipeline:
    """Pipeline completo de análise de microarray"""
    
    def __init__(self, verbose=True):
        self.verbose = verbose
        self.raw_data = None
        self.normalized_data = None
        self.filtering_results = None
        self.filtered_genes = None
        self.pca_coords = None
    
    def log_step(self, message):
        """Imprime mensagem de passo"""
        if self.verbose:
            print(f"\n{'='*70}")
            print(message)
            print(f"{'='*70}")
    
    def step1_load_data(self, filepath):
        """Passo 1: Carrega dados"""
        self.log_step("PASSO 1: CARREGAMENTO DE DADOS")
        
        reader = MicroarrayReader()
        
        # Detecta formato e lê arquivo
        if filepath.endswith('.gz'):
            self.raw_data = reader.read_txt_gz(filepath)
        elif filepath.endswith('.xls') or filepath.endswith('.xlsx'):
            self.raw_data = reader.read_excel(filepath)
        else:
            self.raw_data = reader.read_csv(filepath, sep='\t')
        
        print(f"\n✅ Dados carregados: {self.raw_data.shape[0]} genes × {self.raw_data.shape[1]} amostras")
        return self.raw_data
    
    def step2_normalize(self, apply_steps=['background', 'quantile', 'log', 'median_polish']):
        """Passo 2: Normalização RMA"""
        self.log_step("PASSO 2: NORMALIZAÇÃO RMA")
        
        if self.raw_data is None:
            print("Erro: Carregue os dados primeiro (step1_load_data)")
            return None
        
        rma = RMANormalization()
        self.normalized_data = rma.normalize_rma(self.raw_data, steps=apply_steps)
        
        print(f"\n✅ Dados normalizados: {self.normalized_data.shape}")
        return self.normalized_data
    
    def step3_statistical_filtering(self, control_indices=None, treatment_indices=None,
                                   p_value_threshold=0.05, fold_change_threshold=2.0):
        """Passo 3: Filtragem estatística"""
        self.log_step("PASSO 3: FILTRAGEM ESTATÍSTICA")
        
        if self.normalized_data is None:
            print("Erro: Normalize os dados primeiro (step2_normalize)")
            return None
        
        if control_indices is None:
            control_indices = list(range(self.normalized_data.shape[1] // 2))
        if treatment_indices is None:
            treatment_indices = list(range(self.normalized_data.shape[1] // 2, 
                                          self.normalized_data.shape[1]))
        
        filtering = StatisticalFiltering()
        self.filtering_results, self.filtered_genes = filtering.filter_genes(
            self.normalized_data,
            control_indices=control_indices,
            treatment_indices=treatment_indices,
            p_value_threshold=p_value_threshold,
            fold_change_threshold=fold_change_threshold,
            use_fdr=True
        )
        
        print(f"\n✅ Genes filtrados: {len(self.filtered_genes)}")
        return self.filtering_results, self.filtered_genes
    
    def step4_dimensionality_reduction(self, n_components=2):
        """Passo 4: Redução de dimensionalidade (PCA)"""
        self.log_step("PASSO 4: REDUÇÃO DE DIMENSIONALIDADE (PCA)")
        
        if self.normalized_data is None:
            print("Erro: Normalize os dados primeiro")
            return None
        
        print(f"Aplicando PCA com {n_components} componentes...")
        
        # Padroniza dados
        scaler = StandardScaler()
        data_scaled = scaler.fit_transform(self.normalized_data.T)  # Amostras × Genes
        
        # Aplica PCA
        pca = PCA(n_components=n_components)
        self.pca_coords = pca.fit_transform(data_scaled)
        
        explained_var = pca.explained_variance_ratio_
        cumsum_var = np.cumsum(explained_var)
        
        print(f"\n✅ PCA concluído")
        print(f"Variância explicada por PC:")
        for i, (var, cum_var) in enumerate(zip(explained_var, cumsum_var), 1):
            print(f"  PC{i}: {var*100:.2f}% (acumulado: {cum_var*100:.2f}%)")
        
        return self.pca_coords
    
    def visualize_pca_scatter(self, control_indices=None, treatment_indices=None,
                             output_path="data/pca_scatter_plot.png"):
        """Visualização: PCA Scatter Plot"""
        if self.pca_coords is None:
            print("Erro: Execute step4_dimensionality_reduction primeiro")
            return None
        
        print(f"\nGerando PCA Scatter Plot...")
        
        fig, ax = plt.subplots(figsize=(10, 8))
        
        if control_indices is None:
            control_indices = list(range(self.normalized_data.shape[1] // 2))
        if treatment_indices is None:
            treatment_indices = list(range(self.normalized_data.shape[1] // 2,
                                          self.normalized_data.shape[1]))
        
        # Plotar controle
        ctrl_coords = self.pca_coords[control_indices]
        ax.scatter(ctrl_coords[:, 0], ctrl_coords[:, 1], 
                  c='blue', s=200, alpha=0.7, label='Controle', marker='o', edgecolors='black')
        
        # Plotar tratamento
        treat_coords = self.pca_coords[treatment_indices]
        ax.scatter(treat_coords[:, 0], treat_coords[:, 1],
                  c='red', s=200, alpha=0.7, label='Tratamento', marker='^', edgecolors='black')
        
        ax.set_xlabel(f'PC1 ({self.pca_coords.shape[1]} componentes)', fontsize=12)
        ax.set_ylabel(f'PC2', fontsize=12)
        ax.set_title('PCA Scatter Plot - Análise de Microarray', fontsize=14, fontweight='bold')
        ax.legend(fontsize=11)
        ax.grid(True, alpha=0.3)
        
        plt.tight_layout()
        plt.savefig(output_path, dpi=300, bbox_inches='tight')
        print(f"✅ Gráfico salvo: {output_path}")
        
        return fig
    
    def visualize_heatmap(self, top_n=20, output_path="data/heatmap_top_genes.png"):
        """Visualização: Heatmap dos genes mais significativos"""
        if self.filtered_genes is None or self.raw_data is None:
            print("Erro: Execute step3_statistical_filtering primeiro")
            return None
        
        print(f"\nGerando Heatmap dos {top_n} genes mais significativos...")
        
        # Seleciona top genes
        top_genes = self.filtered_genes.sort_values('Fold_Change_abs', ascending=False).head(top_n)
        
        if len(top_genes) == 0:
            print("Nenhum gene filtrado para visualizar")
            return None
        
        # Extrai dados dos dados brutos para melhor visualização
        heatmap_data = self.raw_data.loc[top_genes.index]
        
        # Normaliza para visualização (z-score por gene)
        heatmap_normalized = heatmap_data.copy()
        for idx in heatmap_normalized.index:
            row_vals = heatmap_normalized.loc[idx].values.astype(float)
            row_mean = np.nanmean(row_vals)
            row_std = np.nanstd(row_vals)
            if row_std > 0:
                heatmap_normalized.loc[idx] = (row_vals - row_mean) / row_std
            else:
                heatmap_normalized.loc[idx] = row_vals - row_mean
        
        # Cria heatmap
        fig, ax = plt.subplots(figsize=(12, 10))
        sns.heatmap(heatmap_normalized, 
                   cmap='RdBu_r', center=0,
                   xticklabels=heatmap_data.columns,
                   yticklabels=heatmap_data.index,
                   cbar_kws={'label': 'Expressão Normalizada (Z-score)'},
                   ax=ax)
        
        ax.set_title(f'Heatmap - Top {min(top_n, len(top_genes))} Genes Significativos', 
                    fontsize=14, fontweight='bold', pad=20)
        ax.set_xlabel('Amostras', fontsize=12)
        ax.set_ylabel('Genes', fontsize=12)
        
        plt.tight_layout()
        plt.savefig(output_path, dpi=300, bbox_inches='tight')
        print(f"✅ Gráfico salvo: {output_path}")
        
        return fig
    
    def visualize_volcano_plot(self, p_value_threshold=0.05, fold_change_threshold=2.0,
                              output_path="data/volcano_plot.png"):
        """Visualização: Volcano Plot"""
        if self.filtering_results is None:
            print("Erro: Execute step3_statistical_filtering primeiro")
            return None
        
        print(f"\nGerando Volcano Plot...")
        
        fig, ax = plt.subplots(figsize=(12, 8))
        
        results = self.filtering_results.copy()
        results['-log10(pvalue)'] = -np.log10(results['Pvalue_adjusted'] + 1e-300)
        
        # Cor baseada em significância
        colors = []
        for idx, row in results.iterrows():
            if (row['Pvalue_adjusted'] < p_value_threshold and 
                row['Fold_Change_abs'] >= np.log2(fold_change_threshold)):
                if row['Regulation'] == 'Up':
                    colors.append('red')
                else:
                    colors.append('blue')
            else:
                colors.append('gray')
        
        scatter = ax.scatter(results['Fold_Change_log2'], 
                           results['-log10(pvalue)'],
                           c=colors, alpha=0.6, s=100, edgecolors='black', linewidth=0.5)
        
        # Linhas de referência
        ax.axhline(-np.log10(p_value_threshold), color='black', linestyle='--', 
                  linewidth=1, alpha=0.5, label=f'p-valor = {p_value_threshold}')
        ax.axvline(np.log2(fold_change_threshold), color='black', linestyle='--',
                  linewidth=1, alpha=0.5, label=f'FC = {fold_change_threshold}x')
        ax.axvline(-np.log2(fold_change_threshold), color='black', linestyle='--',
                  linewidth=1, alpha=0.5)
        
        ax.set_xlabel('log2(Fold Change)', fontsize=12)
        ax.set_ylabel('-log10(p-valor ajustado)', fontsize=12)
        ax.set_title('Volcano Plot - Genes Significativos', fontsize=14, fontweight='bold')
        ax.legend(fontsize=10)
        ax.grid(True, alpha=0.3)
        
        plt.tight_layout()
        plt.savefig(output_path, dpi=300, bbox_inches='tight')
        print(f"✅ Gráfico salvo: {output_path}")
        
        return fig
    
    def save_pipeline_results(self, output_dir="data/pipeline_results"):
        """Salva todos os resultados do pipeline"""
        import os
        os.makedirs(output_dir, exist_ok=True)
        
        print(f"\nSalvando resultados do pipeline em {output_dir}...")
        
        if self.raw_data is not None:
            self.raw_data.to_csv(f"{output_dir}/01_raw_data.csv")
            print(f"  ✅ Dados brutos")
        
        if self.normalized_data is not None:
            self.normalized_data.to_csv(f"{output_dir}/02_normalized_data.csv")
            print(f"  ✅ Dados normalizados")
        
        if self.filtering_results is not None:
            self.filtering_results.to_csv(f"{output_dir}/03_statistical_results_all.csv")
            print(f"  ✅ Resultados estatísticos (todos)")
        
        if self.filtered_genes is not None:
            self.filtered_genes.to_csv(f"{output_dir}/04_filtered_genes.csv")
            print(f"  ✅ Genes filtrados")
        
        print(f"\n✅ Resultados salvos em: {output_dir}/")


# Script principal
if __name__ == "__main__":
    print("\n" + "="*70)
    print("PIPELINE COMPLETO DE ANÁLISE DE MICROARRAY")
    print("="*70)
    
    # Cria pipeline
    pipeline = MicroarrayPipeline(verbose=True)
    
    # Passo 1: Carrega dados
    pipeline.step1_load_data("data/microarray_sample.txt")
    
    # Passo 2: Normaliza (RMA)
    pipeline.step2_normalize()
    
    # Passo 3: Filtragem estatística
    pipeline.step3_statistical_filtering(
        control_indices=[0, 1, 2],
        treatment_indices=[3, 4, 5],
        p_value_threshold=0.05,
        fold_change_threshold=2.0
    )
    
    # Passo 4: Redução de dimensionalidade
    pipeline.step4_dimensionality_reduction(n_components=2)
    
    # Visualizações
    print("\n" + "="*70)
    print("GERANDO VISUALIZAÇÕES")
    print("="*70)
    
    pipeline.visualize_pca_scatter(
        control_indices=[0, 1, 2],
        treatment_indices=[3, 4, 5],
        output_path="data/01_pca_scatter.png"
    )
    
    pipeline.visualize_heatmap(
        top_n=20,
        output_path="data/02_heatmap_top20.png"
    )
    
    pipeline.visualize_volcano_plot(
        p_value_threshold=0.05,
        fold_change_threshold=2.0,
        output_path="data/03_volcano_plot.png"
    )
    
    # Salva resultados
    pipeline.save_pipeline_results("data/pipeline_results")
    
    print("\n" + "="*70)
    print("✅ PIPELINE CONCLUÍDO COM SUCESSO!")
    print("="*70)
    print("\nArquivos gerados:")
    print("  - PCA Scatter Plot: data/01_pca_scatter.png")
    print("  - Heatmap: data/02_heatmap_top20.png")
    print("  - Volcano Plot: data/03_volcano_plot.png")
    print("  - Resultados: data/pipeline_results/")
