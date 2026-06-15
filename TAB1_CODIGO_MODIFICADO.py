"""
CÓDIGO MODIFICADO PARA ADICIONAR AO streamlit_app.py
Copie as seções abaixo e substitua no seu arquivo
"""

# ================================================================
# SEÇÃO 1: Adicione no topo (após imports do geo_series_parser)
# ================================================================

from visualization_progress import ChartRenderer


# ================================================================
# SEÇÃO 2: Substitua a função que cria as abas (procure por "tab1, tab2, tab3, tab4 = st.tabs")
# ================================================================

# Abas
tab1, tab2, tab3, tab4 = st.tabs([
    "📊 Visualizações", 
    "📈 Análise Estatística", 
    "📉 Dados", 
    "💾 Download"
])

with tab1:
    """Aba de Visualizações com renderização progressiva"""
    st.markdown("### Visualizações Interativas")
    
    # Inicializar renderizador
    renderer = ChartRenderer()
    
    # Contar total de gráficos
    total_charts = 0
    if st.session_state.raw_data is not None:
        total_charts += 2  # Box Plot, Density
    if st.session_state.normalized_data is not None:
        total_charts += 3  # M-V, Dendro, PCA
    if st.session_state.filtering_results is not None:
        total_charts += 2  # Volcano, Heatmap
    
    # Criar containers para progresso
    progress_placeholder = st.empty()
    progress_bar = st.progress(0)
    current_chart = 0
    
    # ===== SEÇÃO 1: Qualidade dos Dados =====
    st.markdown("#### 📊 Qualidade dos Dados")
    
    viz_col1, viz_col2 = st.columns(2)
    
    with viz_col1:
        st.markdown("**Box Plot - Distribuição por Amostra**")
        fig_box = renderer.render_chart(
            "Box Plot",
            plot_boxplot,
            st.session_state.raw_data
        )
        if fig_box:
            st.pyplot(fig_box, use_container_width=True)
        current_chart += 1
        with progress_placeholder.container():
            st.info(f"📊 {current_chart}/{total_charts} gráficos completos")
        progress_bar.progress(current_chart / max(total_charts, 1))
    
    with viz_col2:
        st.markdown("**Expression Density Plot**")
        fig_density = renderer.render_chart(
            "Expression Density Plot",
            plot_expression_density,
            st.session_state.raw_data
        )
        if fig_density:
            st.pyplot(fig_density, use_container_width=True)
        current_chart += 1
        with progress_placeholder.container():
            st.info(f"📊 {current_chart}/{total_charts} gráficos completos")
        progress_bar.progress(current_chart / max(total_charts, 1))
    
    # ===== SEÇÃO 2: Análise de Normalização =====
    if st.session_state.normalized_data is not None:
        st.markdown("#### 🔧 Análise de Normalização")
        
        col1, col2 = st.columns(2)
        
        with col1:
            st.markdown("**Mean-Variance Trend Plot**")
            fig_mv = renderer.render_chart(
                "Mean-Variance Trend Plot",
                plot_mean_variance_trend,
                st.session_state.normalized_data
            )
            if fig_mv:
                st.pyplot(fig_mv, use_container_width=True)
            current_chart += 1
            with progress_placeholder.container():
                st.info(f"📊 {current_chart}/{total_charts} gráficos completos")
            progress_bar.progress(current_chart / max(total_charts, 1))
        
        with col2:
            st.markdown("**Hierarchical Clustering - Dendrograma**")
            fig_dendro = renderer.render_chart(
                "Hierarchical Clustering",
                plot_hierarchical_clustering,
                st.session_state.normalized_data
            )
            if fig_dendro:
                st.pyplot(fig_dendro, use_container_width=True)
            current_chart += 1
            with progress_placeholder.container():
                st.info(f"📊 {current_chart}/{total_charts} gráficos completos")
            progress_bar.progress(current_chart / max(total_charts, 1))
    
    # ===== SEÇÃO 3: PCA =====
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
        current_chart += 1
        with progress_placeholder.container():
            st.info(f"📊 {current_chart}/{total_charts} gráficos completos")
        progress_bar.progress(current_chart / max(total_charts, 1))
    
    # ===== SEÇÃO 4: Análise Diferencial =====
    if st.session_state.filtering_results is not None and st.session_state.filtered_genes is not None:
        st.markdown("#### 🎯 Análise Diferencial")
        st.warning("⚠️ Os próximos gráficos podem levar mais tempo para renderizar")
        
        col1, col2 = st.columns(2)
        
        with col1:
            st.markdown("**Volcano Plot - Genes Significativos**")
            fig_volcano = renderer.render_chart(
                "Volcano Plot",
                plot_volcano_plot,
                st.session_state.filtering_results
            )
            if fig_volcano:
                st.pyplot(fig_volcano, use_container_width=True)
            current_chart += 1
            with progress_placeholder.container():
                st.info(f"📊 {current_chart}/{total_charts} gráficos completos")
            progress_bar.progress(current_chart / max(total_charts, 1))
        
        with col2:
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
            current_chart += 1
            with progress_placeholder.container():
                st.info(f"📊 {current_chart}/{total_charts} gráficos completos")
            progress_bar.progress(current_chart / max(total_charts, 1))
        
        # Mostrar resumo final
        st.success("✅ Todos os gráficos renderizados com sucesso!")
        
        # Imprimir no terminal o resumo
        print("\n" + "="*70)
        print("📊 RESUMO DE RENDERIZAÇÃO DE GRÁFICOS - ANÁLISE COMPLETA")
        print("="*70)
        renderer.print_summary()
        print("="*70 + "\n")
    
    else:
        if st.session_state.normalized_data is not None:
            st.info("⏳ **Análise Pendente** - Execute a análise na barra lateral para visualizar Volcano Plot e Heatmap")
    
    # Limpar containers
    progress_placeholder.empty()
