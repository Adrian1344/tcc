"""
Interface Streamlit para Análise de Microarray
Dashboard interativo para carregamento, normalização, filtragem e visualização de dados
"""

import streamlit as st
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import KMeans
from scipy.cluster.hierarchy import dendrogram, linkage
from scipy.spatial.distance import pdist
import warnings
warnings.filterwarnings('ignore')

from microarray_reader import MicroarrayReader
from rma_normalization import RMANormalization
from statistical_filtering import StatisticalFiltering
from biological_filter import BiologicalFilter
from biological_pipeline import BiologicalPipeline
from io import BytesIO
import openpyxl
from geo_series_parser import parse_series_matrix, load_geo_dataset
from visualization_progress import ChartRenderer


# Configuração da página
st.set_page_config(
    page_title="Análise de Microarray",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded"
)

# Estilo
st.markdown("""
    <style>
    .main-header { font-size: 2.5rem; color: #1f77b4; font-weight: bold; }
    .section-header { font-size: 1.8rem; color: #2ca02c; margin-top: 20px; font-weight: bold; }
    </style>
    """, unsafe_allow_html=True)


def init_session_state():
    """Inicializa o estado da sessão"""
    if 'raw_data' not in st.session_state:
        st.session_state.raw_data = None
    if 'normalized_data' not in st.session_state:
        st.session_state.normalized_data = None
    if 'filtering_results' not in st.session_state:
        st.session_state.filtering_results = None
    if 'filtered_genes' not in st.session_state:
        st.session_state.filtered_genes = None
    if 'bio_results' not in st.session_state:
        st.session_state.bio_results = None
    if 'threshold_up' not in st.session_state:
        st.session_state.threshold_up = 0.1
    if 'threshold_down' not in st.session_state:
        st.session_state.threshold_down = 0.1


# Inicializa session state na primeira execução
init_session_state()


def load_data(uploaded_file=None, example=False, geo_dataset=None):
    """Carrega dados do arquivo, exemplo ou dataset GEO"""
    reader = MicroarrayReader()
    
    if geo_dataset == "GSE5281_test":
        try:
            # Use reduced 10k dataset for better performance
            data = pd.read_csv("data/GSE5281_test_balanced_10k.csv", index_col=0)
            # Clean column names from quotes
            data.columns = [col.strip('"') if isinstance(col, str) else col for col in data.columns]
            st.success("✅ GSE5281 Dataset carregado: 10,000 probes (15 Control + 15 Affected)")
            return data
        except Exception as e:
            st.error(f"Erro ao carregar GSE5281: {e}")
            return None
    
    if example:
        try:
            data = reader.read_csv("data/microarray_sample.txt", sep='\t')
            return data
        except:
            st.error("Arquivo de exemplo não encontrado")
            return None
    
    if uploaded_file is not None:
        try:
            if uploaded_file.name.endswith('.gz'):
                import tempfile
                import os
                with tempfile.NamedTemporaryFile(delete=False, suffix='.gz') as tmp:
                    tmp.write(uploaded_file.getbuffer())
                    tmp_path = tmp.name
                data = reader.read_txt_gz(tmp_path)
                os.remove(tmp_path)
            elif uploaded_file.name.endswith(('.xls', '.xlsx')):
                data = reader.read_excel(uploaded_file)
            else:
                data = pd.read_csv(uploaded_file, sep='\t', index_col=0)
            return data
        except Exception as e:
            st.error(f"Erro ao carregar arquivo: {e}")
            return None
    
    return None


def normalize_data(raw_data, steps):
    """Normaliza dados com RMA"""
    rma = RMANormalization()
    normalized = rma.normalize_rma(raw_data, steps=steps)
    return normalized


def filter_genes(normalized_data, control_idx, treatment_idx, p_threshold, fc_threshold):
    """Filtra genes significativos"""
    filtering = StatisticalFiltering()
    results, filtered = filtering.filter_genes(
        normalized_data,
        control_indices=control_idx,
        treatment_indices=treatment_idx,
        p_value_threshold=p_threshold,
        fold_change_threshold=fc_threshold,
        use_fdr=True
    )
    return results, filtered


def plot_pca_scatter(normalized_data, control_idx, treatment_idx):
    """Cria PCA Scatter Plot"""
    try:
        scaler = StandardScaler()
        data_scaled = scaler.fit_transform(normalized_data.T)
        
        pca = PCA(n_components=2)
        coords = pca.fit_transform(data_scaled)
        
        fig = plt.figure(figsize=(10, 8))
        ax = fig.add_subplot(111)
        
        ctrl_coords = coords[control_idx]
        treat_coords = coords[treatment_idx]
        
        ax.scatter(ctrl_coords[:, 0], ctrl_coords[:, 1],
                  c='blue', s=200, alpha=0.7, label='Controle', marker='o', edgecolors='black', linewidth=2)
        ax.scatter(treat_coords[:, 0], treat_coords[:, 1],
                  c='red', s=200, alpha=0.7, label='Tratamento', marker='^', edgecolors='black', linewidth=2)
        
        ax.set_xlabel(f'PC1 ({pca.explained_variance_ratio_[0]*100:.1f}%)', fontsize=12)
        ax.set_ylabel(f'PC2 ({pca.explained_variance_ratio_[1]*100:.1f}%)', fontsize=12)
        ax.set_title('PCA Scatter Plot', fontsize=14, fontweight='bold')
        ax.legend(fontsize=11)
        ax.grid(True, alpha=0.3)
        
        fig.tight_layout()
        return fig
    except Exception as e:
        return None


def plot_boxplot(raw_data):
    """Cria Box Plot da expressão gênica"""
    try:
        # Otimizar: usar apenas top 100 genes por variancia (ao invés de 10k)
        print("[PLOT_BOXPLOT] Iniciando - calculando variancia...")
        variances = raw_data.var(axis=1)
        top_genes_idx = variances.nlargest(100).index
        data_subset = raw_data.loc[top_genes_idx]
        
        print(f"[PLOT_BOXPLOT] Renderizando Box Plot com {len(top_genes_idx)} genes...")
        fig = plt.figure(figsize=(12, 6))
        ax = fig.add_subplot(111)
        
        data_for_plot = data_subset.T  # Amostras × Genes
        
        bp = ax.boxplot([data_for_plot[col].values for col in data_for_plot.columns],
                        labels=data_for_plot.columns, patch_artist=True)
        
        # Colorir caixas
        colors = ['lightblue'] * (len(bp['boxes']) // 2) + ['lightcoral'] * (len(bp['boxes']) - len(bp['boxes']) // 2)
        for patch, color in zip(bp['boxes'], colors):
            patch.set_facecolor(color)
        
        ax.set_xlabel('Amostras', fontsize=12)
        ax.set_ylabel('Expressao Genica', fontsize=12)
        ax.set_title('Box Plot - Top 100 Genes por Variancia', fontsize=14, fontweight='bold')
        ax.grid(True, alpha=0.3, axis='y')
        
        plt.setp(ax.xaxis.get_majorticklabels(), rotation=45, ha='right')
        fig.tight_layout()
        print("[PLOT_BOXPLOT] Concluido")
        return fig
    except Exception as e:
        print(f"[PLOT_BOXPLOT] ERRO: {e}")
        return None


def plot_expression_density(raw_data):
    """Cria Density Plot de expressão"""
    try:
        print("[PLOT_DENSITY] Iniciando renderizacao...")
        fig = plt.figure(figsize=(12, 6))
        ax = fig.add_subplot(111)
        
        for sample in raw_data.columns:
            data_sample = raw_data[sample].values[raw_data[sample].values > 0]
            if len(data_sample) > 0:
                ax.hist(np.log2(data_sample + 1), bins=50, alpha=0.5, label=sample, density=True)
        
        ax.set_xlabel('log2(Expressao + 1)', fontsize=12)
        ax.set_ylabel('Densidade', fontsize=12)
        ax.set_title('Expression Density Plot - Distribuicao de log2(Expressao)', fontsize=14, fontweight='bold')
        ax.legend(fontsize=9, loc='best')
        ax.grid(True, alpha=0.3)
        
        fig.tight_layout()
        print("[PLOT_DENSITY] Concluido")
        return fig
    except Exception as e:
        print(f"[PLOT_DENSITY] ERRO: {e}")
        return None


def plot_mean_variance_trend(normalized_data):
    """Cria Mean-Variance Trend Plot"""
    try:
        fig = plt.figure(figsize=(10, 8))
        ax = fig.add_subplot(111)
        
        means = normalized_data.mean(axis=1)
        variances = normalized_data.var(axis=1)
        
        # Remove valores inválidos
        valid_idx = (means > -np.inf) & (variances > 0)
        means = means[valid_idx]
        variances = variances[valid_idx]
        
        # Scatter plot
        scatter = ax.scatter(means, variances, alpha=0.6, s=100, c=variances, 
                            cmap='viridis', edgecolors='black', linewidth=0.5)
        
        # Linha de tendencia
        if len(means) > 1:
            z = np.polyfit(means, variances, 2)
            p = np.poly1d(z)
            x_line = np.linspace(means.min(), means.max(), 100)
            ax.plot(x_line, p(x_line), "r--", linewidth=2, label='Tendencia')
        
        ax.set_xlabel('Media de Expressao', fontsize=12)
        ax.set_ylabel('Variancia', fontsize=12)
        ax.set_title('Mean-Variance Trend Plot', fontsize=14, fontweight='bold')
        ax.grid(True, alpha=0.3)
        
        if len(means) > 1:
            ax.legend(fontsize=10)
        
        cbar = plt.colorbar(scatter, ax=ax)
        cbar.set_label('Variancia', fontsize=10)
        
        fig.tight_layout()
        return fig
    except Exception as e:
        return None


def plot_volcano_plot(results):
    """Cria Volcano Plot"""
    try:
        fig = plt.figure(figsize=(12, 8))
        ax = fig.add_subplot(111)
        
        results_copy = results.copy()
        results_copy['-log10(pvalue)'] = -np.log10(results_copy['Pvalue_adjusted'] + 1e-300)
        
        colors = []
        for idx, row in results_copy.iterrows():
            if (row['Pvalue_adjusted'] < 0.05 and row['Fold_Change_abs'] >= 1):
                if row['Regulation'] == 'Up':
                    colors.append('red')
                else:
                    colors.append('blue')
            else:
                colors.append('gray')
        
        scatter = ax.scatter(results_copy['Fold_Change_log2'],
                            results_copy['-log10(pvalue)'],
                            c=colors, alpha=0.6, s=100, edgecolors='black', linewidth=0.5)
        
        ax.axhline(-np.log10(0.05), color='black', linestyle='--', linewidth=1, alpha=0.5)
        ax.axvline(1, color='black', linestyle='--', linewidth=1, alpha=0.5)
        ax.axvline(-1, color='black', linestyle='--', linewidth=1, alpha=0.5)
        
        ax.set_xlabel('log2(Fold Change)', fontsize=12)
        ax.set_ylabel('-log10(p-valor ajustado)', fontsize=12)
        ax.set_title('Volcano Plot - Genes Significativos', fontsize=14, fontweight='bold')
        ax.grid(True, alpha=0.3)
        
        fig.tight_layout()
        return fig
    except Exception as e:
        return None


def plot_heatmap(raw_data, filtered_genes, top_n=20):
    """Cria Heatmap"""
    try:
        if len(filtered_genes) == 0:
            return None
        
        top_genes = filtered_genes.sort_values('Fold_Change_abs', ascending=False).head(top_n)
        heatmap_data = raw_data.loc[top_genes.index]
        
        # Normaliza
        heatmap_normalized = heatmap_data.copy()
        for idx in heatmap_normalized.index:
            row_vals = heatmap_normalized.loc[idx].values.astype(float)
            row_mean = np.nanmean(row_vals)
            row_std = np.nanstd(row_vals)
            if row_std > 0:
                heatmap_normalized.loc[idx] = (row_vals - row_mean) / row_std
        
        fig = plt.figure(figsize=(10, max(6, len(top_genes) * 0.3)))
        ax = fig.add_subplot(111)
        sns.heatmap(heatmap_normalized, cmap='RdBu_r', center=0,
                   xticklabels=heatmap_data.columns,
                   yticklabels=heatmap_data.index,
                   cbar_kws={'label': 'Z-score'},
                   ax=ax)
        
        ax.set_title(f'Heatmap - Top {len(top_genes)} Genes', fontsize=14, fontweight='bold')
        fig.tight_layout()
        return fig
    except Exception as e:
        return None


def plot_hierarchical_clustering(normalized_data):
    """Cria dendrograma de clustering hierarquico"""
    try:
        fig = plt.figure(figsize=(12, 6))
        ax = fig.add_subplot(111)
        
        # Calcula distancia euclidiana entre amostras
        distances = pdist(normalized_data.T, metric='euclidean')
        linkage_matrix = linkage(distances, method='ward')
        
        dendrogram(linkage_matrix, labels=normalized_data.columns, ax=ax)
        
        ax.set_xlabel('Amostras', fontsize=12)
        ax.set_ylabel('Distancia', fontsize=12)
        ax.set_title('Hierarchical Clustering - Dendrograma', fontsize=14, fontweight='bold')
        plt.setp(ax.xaxis.get_majorticklabels(), rotation=45, ha='right')
        
        fig.tight_layout()
        return fig
    except Exception as e:
        return None


# ==================== INTERFACE PRINCIPAL ====================

st.markdown("# 🧬 Análise Interativa de Microarray")
st.markdown("Plataforma completa para processamento e visualização de dados de expressão gênica")

init_session_state()

# Sidebar
with st.sidebar:
    st.markdown("### ⚙️ Controle do Pipeline")
    
    # Seção de dados
    st.markdown("#### 📁 1. Carregar Dataset")
    
    dataset_choice = st.radio(
        "Escolha a fonte de dados:",
        options=["GSE5281 (Real Data)", "Exemplo Local", "Upload Arquivo"],
        index=0
    )
    
    if dataset_choice == "GSE5281 (Real Data)":
        st.write("🧬 **GSE5281 Dataset**")
        st.caption("15 Control + 15 Affected = 54,675 probes")
        if st.button("Carregar GSE5281", use_container_width=True):
            st.session_state.raw_data = load_data(geo_dataset="GSE5281_test")
    
    elif dataset_choice == "Exemplo Local":
        st.write("📊 **Exemplo Local**")
        st.caption("microarray_sample.txt - 56 probes")
        if st.button("Carregar Exemplo", use_container_width=True):
            st.session_state.raw_data = load_data(example=True)
    
    else:  # Upload Arquivo
        st.write("📤 **Upload Arquivo**")
        uploaded_file = st.file_uploader(
            "Selecione arquivo",
            type=["txt", "csv", "xls", "xlsx", "gz"]
        )
        if uploaded_file is not None:
            if st.button("Carregar Arquivo", use_container_width=True):
                st.session_state.raw_data = load_data(uploaded_file=uploaded_file)

    # Seção de normalização
    if st.session_state.raw_data is not None:
        st.markdown("#### 🔧 2. Normalização RMA")
        
        # Check if data is already normalized (GSE5281)
        is_geo_data = False
        try:
            metadata = pd.read_csv("data/GSE5281_test_balanced_metadata.csv")
            if len(metadata) == st.session_state.raw_data.shape[1]:
                is_geo_data = True
                st.info("✓ Dados já normalizados (GSE5281). Pulando RMA...")
                st.session_state.normalized_data = st.session_state.raw_data
        except:
            pass
        
        if not is_geo_data:
            apply_norm = st.checkbox("Aplicar normalização RMA", value=True)
            
            if apply_norm and st.button("Normalizar"):
                with st.spinner("Normalizando dados..."):
                    st.session_state.normalized_data = normalize_data(
                        st.session_state.raw_data,
                        steps=['background', 'quantile', 'log', 'median_polish']
                    )
                    st.success("✅ Normalização concluída!")
    
    # Seção de filtragem
    if st.session_state.normalized_data is not None:
        st.markdown("#### 🎯 3. Selecionar Grupos & Parâmetros")
        
        n_samples = st.session_state.normalized_data.shape[1]
        
        # Seleção de grupos
        st.markdown("**Selecione as amostras de cada grupo:**")
        
        all_samples = list(st.session_state.normalized_data.columns)
        
        # Auto-detect groups if GSE5281 metadata is available
        group1_samples_default = all_samples[:max(1, len(all_samples)//2)]
        group2_samples_default = all_samples[max(1, len(all_samples)//2):]
        
        try:
            metadata = pd.read_csv("data/GSE5281_test_balanced_metadata.csv")
            if len(metadata) == len(all_samples):
                control_samples_meta = metadata[metadata['Group'] == 'Control']['Sample_ID'].tolist()
                control_samples_meta = [s.strip('"') if isinstance(s, str) else s for s in control_samples_meta]
                affected_samples_meta = metadata[metadata['Group'] == 'Affected']['Sample_ID'].tolist()
                affected_samples_meta = [s.strip('"') if isinstance(s, str) else s for s in affected_samples_meta]
                
                if control_samples_meta and affected_samples_meta:
                    group1_samples_default = control_samples_meta
                    group2_samples_default = affected_samples_meta
        except:
            pass  # Use default if metadata not available
        
        col_group1, col_group2 = st.columns(2)
        
        with col_group1:
            group1_name = st.text_input(
                "Nome do Grupo 1",
                value="Control",
                key="group1_name"
            )
            group1_samples = st.multiselect(
                f"Amostras {group1_name}",
                options=all_samples,
                default=group1_samples_default,
                key="group1_samples"
            )
        
        with col_group2:
            group2_name = st.text_input(
                "Nome do Grupo 2",
                value="Affected",
                key="group2_name"
            )
            remaining_samples = [s for s in all_samples if s not in group1_samples]
            group2_samples = st.multiselect(
                f"Amostras {group2_name}",
                options=all_samples,
                default=group2_samples_default,
                key="group2_samples"
            )
        
        # Validação
        if not group1_samples:
            st.error("Selecione pelo menos uma amostra para o Grupo 1")
        elif not group2_samples:
            st.error("Selecione pelo menos uma amostra para o Grupo 2")
        else:
            group1_idx = [i for i, col in enumerate(all_samples) if col in group1_samples]
            group2_idx = [i for i, col in enumerate(all_samples) if col in group2_samples]
            
            st.markdown("**Parâmetros de Filtragem:**")
            
            col_p, col_fc = st.columns(2)
            
            with col_p:
                p_threshold = st.slider(
                    "P-valor limite",
                    0.001, 0.1, 0.1, 0.001,
                    key="p_threshold_main"
                )
            
            with col_fc:
                fc_threshold = st.slider(
                    "Log2(FC) mínimo",
                    0.1, 3.0, 0.5, 0.1,
                    key="fc_threshold_main"
                )
            
            # Botão "Run Analysis"
            st.markdown("---")
            if st.button(
                f"▶️ Executar Análise ({group1_name} vs {group2_name})",
                use_container_width=True,
                type="primary"
            ):
                st.info(f"""
                **Configuração:**
                - {group1_name}: {len(group1_samples)} amostras: {group1_samples}
                - {group2_name}: {len(group2_samples)} amostras: {group2_samples}
                """)
                
                with st.spinner("Processando... isto pode levar alguns momentos"):
                    results, filtered = filter_genes(
                        st.session_state.normalized_data,
                        group1_idx, group2_idx,
                        p_threshold, 2**fc_threshold
                    )
                    st.session_state.filtering_results = results
                    st.session_state.filtered_genes = filtered
                    
                    if len(filtered) > 0:
                        st.success(f"✅ Análise concluída! {len(filtered)} genes significativos encontrados!")
                    else:
                        st.warning(f"⚠️ Nenhum gene encontrado com os critérios. Tente ajustar os filtros.")
            
            st.markdown("---")


# Main content
if st.session_state.raw_data is None:
    st.info("👈 Carregue os dados usando o painel à esquerda para começar!")
else:
    # Show results summary first if analysis was done
    if st.session_state.filtered_genes is not None and len(st.session_state.filtered_genes) > 0:
        st.success(f"✅ **Análise Concluída!** {len(st.session_state.filtered_genes)} genes significativos encontrados")
        
        # Quick stats
        col1, col2, col3, col4 = st.columns(4)
        with col1:
            st.metric("Genes Significativos", len(st.session_state.filtered_genes))
        with col2:
            upregulated = len(st.session_state.filtered_genes[st.session_state.filtered_genes['Regulation'] == 'Up'])
            st.metric("Upregulados", upregulated)
        with col3:
            downregulated = len(st.session_state.filtered_genes[st.session_state.filtered_genes['Regulation'] == 'Down'])
            st.metric("Downregulados", downregulated)
        with col4:
            min_p = st.session_state.filtered_genes['Pvalue_adjusted'].min()
            st.metric("Min p-value", f"{min_p:.2e}")
        
        # Expandable section for top genes
        with st.expander("📋 **Top 50 Genes Significativos**", expanded=False):
            top_genes_display = st.session_state.filtered_genes.sort_values('Fold_Change_abs', ascending=False).head(50).copy()
            
            # Format for display
            display_df = top_genes_display[['Mean_Control', 'Mean_Treatment', 'Fold_Change_log2', 'Pvalue', 'Pvalue_adjusted', 'Regulation']].copy()
            display_df.columns = ['Mean Control', 'Mean Treatment', 'log2(FC)', 'p-value', 'p-adj', 'Regulation']
            display_df['log2(FC)'] = display_df['log2(FC)'].apply(lambda x: f"{x:.4f}")
            display_df['p-value'] = display_df['p-value'].apply(lambda x: f"{x:.2e}")
            display_df['p-adj'] = display_df['p-adj'].apply(lambda x: f"{x:.2e}")
            
            st.dataframe(display_df, use_container_width=True)
            
            # Download buttons inside expander
            col1, col2 = st.columns(2)
            
            with col1:
                csv_data = top_genes_display.to_csv()
                st.download_button(
                    label="📥 Baixar Top 50 (CSV)",
                    data=csv_data,
                    file_name="top_50_genes.csv",
                    mime="text/csv",
                    key="download_top50_csv"
                )
            
            with col2:
                # Excel export
                excel_buffer = BytesIO()
                with pd.ExcelWriter(excel_buffer, engine='openpyxl') as writer:
                    top_genes_display.to_excel(writer, sheet_name='Top 50 Genes')
                excel_buffer.seek(0)
                
                st.download_button(
                    label="📊 Baixar Top 50 (Excel)",
                    data=excel_buffer.getvalue(),
                    file_name="top_50_genes.xlsx",
                    mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
                    key="download_top50_xlsx"
                )
        
        st.markdown("---")
    
    # Título dinâmico
    group1_display = st.session_state.get("group1_name", "Control")
    group2_display = st.session_state.get("group2_name", "Alzheimer")
    
    if st.session_state.filtering_results is not None:
        st.markdown(f"# 🧬 Análise: {group1_display} vs {group2_display}")
    
    # Informações dos dados
    col1, col2, col3 = st.columns(3)
    with col1:
        st.metric("Genes", st.session_state.raw_data.shape[0])
    with col2:
        st.metric("Amostras", st.session_state.raw_data.shape[1])
    with col3:
        if st.session_state.filtered_genes is not None:
            st.metric("Genes Significativos", len(st.session_state.filtered_genes))
        else:
            st.metric("Status", "Aguardando análise")
    
    # Abas
    tab1, tab2, tab3, tab4, tab5 = st.tabs([
        "📊 Visualizações", 
        "📈 Análise Estatística", 
        "🧬 Filtro Biológico",
        "📉 Dados", 
        "💾 Download"
    ])
    
    with tab1:
        st.markdown("### Visualizações Interativas")
        
        # Inicializar renderer para logging progressivo
        renderer = ChartRenderer()
        
        # Seção 1: Gráficos de Qualidade dos Dados (sempre visíveis)
        st.markdown("#### 📊 Qualidade dos Dados")
        
        # Renderizar sequencialmente - Box Plot
        st.markdown("**Box Plot - Distribuição por Amostra**")
        fig_box = renderer.render_chart(
            "Box Plot",
            plot_boxplot,
            st.session_state.raw_data
        )
        if fig_box:
            st.pyplot(fig_box, use_container_width=True)
        
        st.markdown("---")
        
        # Expression Density Plot
        st.markdown("**Expression Density Plot**")
        fig_density = renderer.render_chart(
            "Expression Density Plot",
            plot_expression_density,
            st.session_state.raw_data
        )
        if fig_density:
            st.pyplot(fig_density, use_container_width=True)
        
        st.markdown("---")
        
        # Seção 2: Gráficos de Normalização (se dados normalizados)
        if st.session_state.normalized_data is not None:
            st.markdown("#### 🔧 Análise de Normalização")
            
            # Mean-Variance Trend Plot
            st.markdown("**Mean-Variance Trend Plot**")
            fig_mv = renderer.render_chart(
                "Mean-Variance Trend Plot",
                plot_mean_variance_trend,
                st.session_state.normalized_data
            )
            if fig_mv:
                st.pyplot(fig_mv, use_container_width=True)
            
            st.markdown("---")
            
            # Hierarchical Clustering
            st.markdown("**Hierarchical Clustering - Dendrograma**")
            fig_dendro = renderer.render_chart(
                "Hierarchical Clustering Dendrograma",
                plot_hierarchical_clustering,
                st.session_state.normalized_data
            )
            if fig_dendro:
                st.pyplot(fig_dendro, use_container_width=True)
            
            st.markdown("---")
        
        # Seção 3: PCA (se dados normalizados)
        if st.session_state.normalized_data is not None:
            st.markdown("#### 🧮 Análise de Componentes Principais")
            n_samples = st.session_state.normalized_data.shape[1]
            control_n = st.number_input("Amostras controle (PCA)", 1, n_samples-1, n_samples//2, key="pca_control_n")
            control_idx = list(range(control_n))
            treatment_idx = list(range(control_n, n_samples))
            
            fig_pca = renderer.render_chart(
                "PCA Scatter Plot",
                plot_pca_scatter,
                st.session_state.normalized_data,
                control_idx,
                treatment_idx
            )
            if fig_pca:
                st.pyplot(fig_pca, use_container_width=True)
            
            st.markdown("---")
        
        # Seção 4: Gráficos de Análise Diferencial (após executar análise)
        if st.session_state.filtering_results is not None and st.session_state.filtered_genes is not None:
            st.markdown("#### 🎯 Análise Diferencial")
            st.warning("⏳ Renderizando análise diferencial (pode levar alguns segundos)...")
            
            # Volcano Plot
            st.markdown("**Volcano Plot - Genes Significativos**")
            fig_volcano = renderer.render_chart(
                "Volcano Plot",
                plot_volcano_plot,
                st.session_state.filtering_results
            )
            if fig_volcano:
                st.pyplot(fig_volcano, use_container_width=True)
            
            st.markdown("---")
            
            # Heatmap
            st.markdown("**Heatmap - Top Genes**")
            top_n = st.slider("Top N genes para heatmap", 5, 50, 20, key="heatmap_top_n")
            
            fig_heatmap = renderer.render_chart(
                f"Heatmap (Top {top_n} genes)",
                plot_heatmap,
                st.session_state.raw_data,
                st.session_state.filtered_genes,
                top_n
            )
            if fig_heatmap:
                st.pyplot(fig_heatmap, use_container_width=True)
            
            st.markdown("---")
            
            # Mostrar resumo de renderização no terminal
            renderer.print_summary()
            
            st.success("✅ Todos os gráficos renderizados com sucesso!")
        else:
            if st.session_state.normalized_data is not None:
                st.info("⏳ **Análise Pendente** - Execute a análise na barra lateral para visualizar Volcano Plot e Heatmap")
    
    with tab2:
        st.markdown("### Resultados Estatísticos")
        
        if st.session_state.filtering_results is not None:
            col1, col2, col3, col4 = st.columns(4)
            with col1:
                st.metric("Genes Totais", len(st.session_state.filtering_results))
            with col2:
                # Contagem baseada nos genes realmente filtrados (com p-valor E fold-change)
                if st.session_state.filtered_genes is not None and len(st.session_state.filtered_genes) > 0:
                    sig_genes = len(st.session_state.filtered_genes)
                else:
                    sig_genes = (st.session_state.filtering_results['Pvalue_adjusted'] < 0.05).sum()
                st.metric("Significativos", sig_genes)
            with col3:
                # Contar upregulados apenas entre os genes significativos filtrados
                if st.session_state.filtered_genes is not None and len(st.session_state.filtered_genes) > 0:
                    upregulated = (st.session_state.filtered_genes['Regulation'] == 'Up').sum()
                else:
                    upregulated = 0
                st.metric("Upregulados", upregulated)
            with col4:
                # Contar downregulados apenas entre os genes significativos filtrados
                if st.session_state.filtered_genes is not None and len(st.session_state.filtered_genes) > 0:
                    downregulated = (st.session_state.filtered_genes['Regulation'] == 'Down').sum()
                else:
                    downregulated = 0
                st.metric("Downregulados", downregulated)
            
            # Filtros dinâmicos
            st.markdown("#### ⚙️ Filtros Dinâmicos")
            filter_col1, filter_col2, filter_col3 = st.columns(3)
            
            with filter_col1:
                p_value_filter = st.slider(
                    "P-valor limite (visualização)",
                    0.001, 0.1, 0.05, 0.001,
                    key="p_value_viz"
                )
            
            with filter_col2:
                logfc_filter = st.slider(
                    "Log2(FC) mínimo (visualização)",
                    0.0, 3.0, 0.0, 0.1,
                    key="logfc_viz"
                )
            
            with filter_col3:
                regulation_filter = st.multiselect(
                    "Tipo de regulação",
                    ["Up", "Down"],
                    default=["Up", "Down"],
                    key="regulation_viz"
                )
            
            # Busca por palavra-chave
            st.markdown("#### 🔍 Buscar Gene")
            search_term = st.text_input(
                "Digite nome do gene ou ID",
                placeholder="Ex: TP53, BRCA1, etc",
                key="gene_search"
            )
            
            # Aplicar filtros
            filtered_display = st.session_state.filtered_genes.copy()
            
            # Filtro por p-valor
            filtered_display = filtered_display[
                filtered_display['Pvalue_adjusted'] < p_value_filter
            ]
            
            # Filtro por logFC
            filtered_display = filtered_display[
                filtered_display['Fold_Change_log2'].abs() >= logfc_filter
            ]
            
            # Filtro por regulação
            filtered_display = filtered_display[
                filtered_display['Regulation'].isin(regulation_filter)
            ]
            
            # Filtro por palavra-chave
            if search_term:
                search_term_lower = search_term.lower()
                filtered_display = filtered_display[
                    filtered_display.index.str.lower().str.contains(search_term_lower, na=False)
                ]
            
            st.markdown(f"#### 📊 Tabela de Resultados ({len(filtered_display)} genes)")
            
            if len(filtered_display) > 0:
                display_cols = ['Mean_Control', 'Mean_Treatment', 'Fold_Change_log2', 'Pvalue_adjusted', 'Regulation']
                st.dataframe(
                    filtered_display[display_cols].sort_values('Pvalue_adjusted').style.format({
                        'Mean_Control': '{:.2f}',
                        'Mean_Treatment': '{:.2f}',
                        'Fold_Change_log2': '{:.3f}',
                        'Pvalue_adjusted': '{:.2e}'
                    }), 
                    use_container_width=True
                )
                
                # Exportar resultados filtrados
                st.download_button(
                    "📥 Download Resultados Filtrados",
                    filtered_display[display_cols].to_csv(),
                    "filtered_results.csv",
                    "text/csv"
                )
            else:
                st.warning("Nenhum gene encontrado com os critérios aplicados")
    
    with tab3:
        st.markdown("### Filtro Biológico - Genes com Perfis Específicos")
        
        if st.session_state.filtering_results is None:
            st.info("⏳ Execute a análise estatística primeiro (aba anterior) para usar o filtro biológico.")
        else:
            st.markdown("""
            Identifica genes com perfis biológicos específicos:
            - **UP-regulados:** Resposta imune e inflamação (TREM2, CLU, APOE)
            - **DOWN-regulados:** Sinalização sináptica e neuronal (REST, NPTXR, SYN1)
            """)
            
            col_config, col_apply = st.columns([1, 1])
            
            with col_config:
                st.markdown("#### ⚙️ Configuração")
                
                threshold_up = st.slider(
                    "Score mínimo (Genes UP)",
                    min_value=0.0,
                    max_value=1.0,
                    value=0.1,
                    step=0.05,
                    help="0.0 = qualquer relevância | 0.1 = moderado | 0.2+ = alto"
                )
                
                threshold_down = st.slider(
                    "Score mínimo (Genes DOWN)",
                    min_value=0.0,
                    max_value=1.0,
                    value=0.1,
                    step=0.05,
                    help="0.0 = qualquer relevância | 0.1 = moderado | 0.2+ = alto"
                )
                
                st.markdown("**Presets Rápidos:**")
                col_preset1, col_preset2 = st.columns(2)
                
                with col_preset1:
                    if st.button("Neurodegenerativo", use_container_width=True, key="preset_neuro"):
                        st.session_state.threshold_up = 0.15
                        st.session_state.threshold_down = 0.20
                        st.info("✓ Thresholds ajustados para análise neurodegenerativa")
                
                with col_preset2:
                    if st.button("Exploração", use_container_width=True, key="preset_explore"):
                        st.session_state.threshold_up = 0.05
                        st.session_state.threshold_down = 0.05
                        st.info("✓ Thresholds ajustados para exploração inicial")
            
            with col_apply:
                st.markdown("#### ▶️ Executar")
                st.write("")  # Espacamento
                
                if st.button("Aplicar Filtro Biológico", use_container_width=True, type="primary", key="run_bio_filter"):
                    with st.spinner("Executando pipeline biológico (carregamento de anotações + filtro)..."):
                        try:
                            # Usar o pipeline pronto (já contém todo o processamento)
                            pipeline = BiologicalPipeline(gpl570_path="data/GPL570.annot")
                            
                            # IMPORTANTE: Aplicar filtro APENAS aos genes já significativos (filtrados)
                            # Isso garante que os filtros são acumulativos
                            if st.session_state.filtered_genes is None or len(st.session_state.filtered_genes) == 0:
                                st.error("❌ Nenhum gene significativo encontrado. Execute a análise estatística primeiro.")
                            else:
                                deg_data = st.session_state.filtered_genes.copy()
                                
                                # O merge_with_annotations já cuida de:
                                # 1. Reset index corretamente
                                # 2. Limpar aspas
                                # 3. Carregar anotações
                                # 4. Fazer merge com anotações
                                # 5. Preencher Gene symbol vazio
                                deg_with_genes = pipeline.merge_with_annotations(deg_data)
                                
                                # Aplica filtro biológico
                                st.info("Aplicando filtro biológico...")
                                bio_filter = BiologicalFilter()
                                bio_results = bio_filter.apply_biological_filter(
                                    deg_with_genes,
                                    score_threshold_up=threshold_up,
                                    score_threshold_down=threshold_down
                                )
                                
                                # Corrige índices para exibição (Gene symbol como índice)
                                if len(bio_results['upregulated']) > 0:
                                    bio_results['upregulated'] = bio_results['upregulated'].set_index("Gene symbol")
                                
                                if len(bio_results['downregulated']) > 0:
                                    bio_results['downregulated'] = bio_results['downregulated'].set_index("Gene symbol")
                                
                                if len(bio_results['upregulated_key_biomarkers']) > 0:
                                    bio_results['upregulated_key_biomarkers'] = bio_results['upregulated_key_biomarkers'].set_index("Gene symbol")
                                
                                if len(bio_results['downregulated_key_biomarkers']) > 0:
                                    bio_results['downregulated_key_biomarkers'] = bio_results['downregulated_key_biomarkers'].set_index("Gene symbol")
                                
                                # Armazena resultados na sessão
                                st.session_state.bio_results = bio_results
                                st.success("✅ Filtro biológico aplicado com sucesso!")
                                
                                # Resumo
                                up_count = len(bio_results['upregulated'])
                                down_count = len(bio_results['downregulated'])
                                up_bio = len(bio_results['upregulated_key_biomarkers'])
                                down_bio = len(bio_results['downregulated_key_biomarkers'])
                                
                                st.info(f"📊 **Resultado:** {up_count} UP-regulados ({up_bio} biomarcadores) + {down_count} DOWN-regulados ({down_bio} biomarcadores)")
                            
                        except Exception as e:
                            st.error(f"❌ Erro ao aplicar filtro: {e}")
                            import traceback
                            st.error(traceback.format_exc())
            
            # Exibir resultados
            if st.session_state.bio_results is not None:
                st.markdown("---")
                st.markdown("#### 📊 Resultados do Filtro Biológico")
                
                col_up, col_down = st.columns(2)
                
                with col_up:
                    up_count = len(st.session_state.bio_results['upregulated'])
                    up_biomarkers = len(st.session_state.bio_results['upregulated_key_biomarkers'])
                    st.metric(
                        "Genes UP-regulados",
                        up_count,
                        f"{up_biomarkers} biomarcadores"
                    )
                
                with col_down:
                    down_count = len(st.session_state.bio_results['downregulated'])
                    down_biomarkers = len(st.session_state.bio_results['downregulated_key_biomarkers'])
                    st.metric(
                        "Genes DOWN-regulados",
                        down_count,
                        f"{down_biomarkers} biomarcadores"
                    )
                
                # Abas de resultados
                tab_up, tab_down, tab_markers = st.tabs([
                    "⬆️ UP-regulados (Imune/Inflamação)",
                    "⬇️ DOWN-regulados (Sináptico/Neuronal)",
                    "⭐ Biomarcadores Chave"
                ])
                
                with tab_up:
                    upregulated = st.session_state.bio_results['upregulated']
                    if len(upregulated) > 0:
                        st.markdown(f"**{len(upregulated)} genes identificados**")
                        
                        display_up = upregulated[['Fold_Change_log2', 'Fold_Change_abs', 'biological_score', 
                                                  'Pvalue_adjusted', 'is_key_biomarker']].copy()
                        
                        # Adiciona Gene Title se disponível
                        if 'Gene title' in upregulated.columns:
                            display_up.insert(0, 'Gene Title', upregulated['Gene title'])
                        
                        display_up.columns = ['Gene Title', 'log2(FC)', 'Abs(FC)', 'Bio Score', 'p-adj', 'Biomarker'] if 'Gene title' in upregulated.columns else ['log2(FC)', 'Abs(FC)', 'Bio Score', 'p-adj', 'Biomarker']
                        
                        st.dataframe(
                            display_up.sort_values('Bio Score', ascending=False).style.format({
                                'log2(FC)': '{:.3f}',
                                'Abs(FC)': '{:.3f}',
                                'Bio Score': '{:.3f}',
                                'p-adj': '{:.2e}'
                            }),
                            use_container_width=True,
                            height=400
                        )
                        
                        # Download
                        csv_up = upregulated.to_csv()
                        st.download_button(
                            "📥 Baixar UP-regulados (CSV)",
                            csv_up,
                            "genes_upregulated_immune.csv",
                            "text/csv",
                            key="download_up"
                        )
                    else:
                        st.info("Nenhum gene UP-regulado encontrado com este threshold")
                
                with tab_down:
                    downregulated = st.session_state.bio_results['downregulated']
                    if len(downregulated) > 0:
                        st.markdown(f"**{len(downregulated)} genes identificados**")
                        
                        display_down = downregulated[['Fold_Change_log2', 'Fold_Change_abs', 'biological_score',
                                                      'Pvalue_adjusted', 'is_key_biomarker']].copy()
                        
                        # Adiciona Gene Title se disponível
                        if 'Gene title' in downregulated.columns:
                            display_down.insert(0, 'Gene Title', downregulated['Gene title'])
                        
                        display_down.columns = ['Gene Title', 'log2(FC)', 'Abs(FC)', 'Bio Score', 'p-adj', 'Biomarker'] if 'Gene title' in downregulated.columns else ['log2(FC)', 'Abs(FC)', 'Bio Score', 'p-adj', 'Biomarker']
                        
                        st.dataframe(
                            display_down.sort_values('Bio Score', ascending=False).style.format({
                                'log2(FC)': '{:.3f}',
                                'Abs(FC)': '{:.3f}',
                                'Bio Score': '{:.3f}',
                                'p-adj': '{:.2e}'
                            }),
                            use_container_width=True,
                            height=400
                        )
                        
                        # Download
                        csv_down = downregulated.to_csv()
                        st.download_button(
                            "📥 Baixar DOWN-regulados (CSV)",
                            csv_down,
                            "genes_downregulated_synaptic.csv",
                            "text/csv",
                            key="download_down"
                        )
                    else:
                        st.info("Nenhum gene DOWN-regulado encontrado com este threshold")
                
                with tab_markers:
                    col_markers_up, col_markers_down = st.columns(2)
                    
                    with col_markers_up:
                        st.markdown("**Biomarcadores UP-regulados**")
                        up_markers = st.session_state.bio_results['upregulated_key_biomarkers']
                        if len(up_markers) > 0:
                            markers_up_display = up_markers[['Fold_Change_log2', 'biological_score', 'Pvalue_adjusted']].copy()
                            markers_up_display.columns = ['log2(FC)', 'Score', 'p-adj']
                            st.dataframe(
                                markers_up_display.style.format({
                                    'log2(FC)': '{:.3f}',
                                    'Score': '{:.3f}',
                                    'p-adj': '{:.2e}'
                                }),
                                use_container_width=True
                            )
                        else:
                            st.info("Nenhum biomarcador UP encontrado")
                    
                    with col_markers_down:
                        st.markdown("**Biomarcadores DOWN-regulados**")
                        down_markers = st.session_state.bio_results['downregulated_key_biomarkers']
                        if len(down_markers) > 0:
                            markers_down_display = down_markers[['Fold_Change_log2', 'biological_score', 'Pvalue_adjusted']].copy()
                            markers_down_display.columns = ['log2(FC)', 'Score', 'p-adj']
                            st.dataframe(
                                markers_down_display.style.format({
                                    'log2(FC)': '{:.3f}',
                                    'Score': '{:.3f}',
                                    'p-adj': '{:.2e}'
                                }),
                                use_container_width=True
                            )
                        else:
                            st.info("Nenhum biomarcador DOWN encontrado")
                
                # Visualizações
                st.markdown("---")
                st.markdown("#### 📈 Visualizações")
                
                col_viz1, col_viz2 = st.columns(2)
                
                with col_viz1:
                    if len(st.session_state.bio_results['upregulated']) > 0:
                        fig_up = plt.figure(figsize=(8, 6))
                        ax = fig_up.add_subplot(111)
                        
                        upregulated = st.session_state.bio_results['upregulated']
                        scatter = ax.scatter(
                            upregulated['biological_score'],
                            upregulated['Fold_Change_log2'],
                            s=100,
                            alpha=0.6,
                            c=upregulated['Pvalue_adjusted'],
                            cmap='RdYlGn_r',
                            edgecolors='black'
                        )
                        
                        # Anotar biomarcadores
                        for gene in upregulated[upregulated['is_key_biomarker']].index:
                            row = upregulated.loc[gene]
                            if isinstance(row, pd.DataFrame):
                                row = row.iloc[0]
                            ax.annotate(gene, (float(row['biological_score']), float(row['Fold_Change_log2'])),
                                      fontsize=9, fontweight='bold', ha='center')
                        
                        ax.set_xlabel("Score Biológico")
                        ax.set_ylabel("Fold-Change (log2)")
                        ax.set_title("UP-regulados\n(Resposta Imune)")
                        ax.grid(True, alpha=0.3)
                        plt.colorbar(scatter, ax=ax, label="p-value ajustado")
                        st.pyplot(fig_up, use_container_width=True)
                
                with col_viz2:
                    if len(st.session_state.bio_results['downregulated']) > 0:
                        fig_down = plt.figure(figsize=(8, 6))
                        ax = fig_down.add_subplot(111)
                        
                        downregulated = st.session_state.bio_results['downregulated']
                        scatter = ax.scatter(
                            downregulated['biological_score'],
                            downregulated['Fold_Change_log2'],
                            s=100,
                            alpha=0.6,
                            c=downregulated['Pvalue_adjusted'],
                            cmap='RdYlGn_r',
                            edgecolors='black'
                        )
                        
                        # Anotar biomarcadores
                        for gene in downregulated[downregulated['is_key_biomarker']].index:
                            row = downregulated.loc[gene]
                            if isinstance(row, pd.DataFrame):
                                row = row.iloc[0]
                            ax.annotate(gene, (float(row['biological_score']), float(row['Fold_Change_log2'])),
                                      fontsize=9, fontweight='bold', ha='center')
                        
                        ax.set_xlabel("Score Biológico")
                        ax.set_ylabel("Fold-Change (log2)")
                        ax.set_title("DOWN-regulados\n(Sinalização Sináptica)")
                        ax.grid(True, alpha=0.3)
                        plt.colorbar(scatter, ax=ax, label="p-value ajustado")
                        st.pyplot(fig_down, use_container_width=True)

    
    with tab4:
        st.markdown("### Dados Carregados")
        
        col1, col2 = st.columns(2)
        
        with col1:
            st.markdown("#### Dados Brutos")
            st.dataframe(st.session_state.raw_data.head(10), use_container_width=True)
        
        with col2:
            if st.session_state.normalized_data is not None:
                st.markdown("#### Dados Normalizados")
                st.dataframe(st.session_state.normalized_data.head(10), use_container_width=True)
    
    with tab5:
        st.markdown("### Download de Resultados")
        
        col1, col2, col3, col4 = st.columns(4)
        
        with col1:
            csv_raw = st.session_state.raw_data.to_csv()
            st.download_button(
                "📥 Dados Brutos (CSV)",
                csv_raw,
                "raw_data.csv",
                "text/csv"
            )
        
        with col2:
            if st.session_state.normalized_data is not None:
                csv_norm = st.session_state.normalized_data.to_csv()
                st.download_button(
                    "📥 Dados Normalizados (CSV)",
                    csv_norm,
                    "normalized_data.csv",
                    "text/csv"
                )
        
        with col3:
            if st.session_state.filtering_results is not None:
                csv_results = st.session_state.filtering_results.to_csv()
                st.download_button(
                    "📥 Resultados Estatísticos (CSV)",
                    csv_results,
                    "statistical_results.csv",
                    "text/csv"
                )
        
        with col4:
            if st.session_state.bio_results is not None:
                col_bio1, col_bio2 = st.columns(2)
                
                with col_bio1:
                    up_bio = st.session_state.bio_results['upregulated'].to_csv()
                    st.download_button(
                        "📥 Genes UP (CSV)",
                        up_bio,
                        "genes_upregulated_biological.csv",
                        "text/csv",
                        key="download_up_bio"
                    )
                
                with col_bio2:
                    down_bio = st.session_state.bio_results['downregulated'].to_csv()
                    st.download_button(
                        "📥 Genes DOWN (CSV)",
                        down_bio,
                        "genes_downregulated_biological.csv",
                        "text/csv",
                        key="download_down_bio"
                    )

st.markdown("---")
st.markdown("🧬 **Desenvolvido para análise de dados de microarray em pesquisa oncológica**")
