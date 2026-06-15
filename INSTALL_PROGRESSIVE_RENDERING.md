"""
INSTRUÇÕES PARA ADICIONAR SISTEMA DE RENDERIZAÇÃO PROGRESSIVA
===============================================================

Este arquivo mostra exatamente o que fazer no streamlit_app.py

PASSO 1: Adicione esta importação no topo do arquivo (após "from geo_series_parser import...")
"""

# ============ ADICIONE ISTO NO TOPO DO streamlit_app.py ============
from visualization_progress import ChartRenderer

# Criar instância global do renderizador
chart_renderer = None


# ============ SUBSTITUA A SEÇÃO "with tab1:" EXISTENTE POR ISTO ============

def render_tabs_with_progress():
    """Renderiza todas as abas com feedback progressivo"""
    global chart_renderer
    
    tab1, tab2, tab3, tab4 = st.tabs([
        "📊 Visualizações", 
        "📈 Análise Estatística", 
        "📉 Dados", 
        "💾 Download"
    ])
    
    with tab1:
        """
        IMPLEMENTAÇÃO COM RENDERIZAÇÃO PROGRESSIVA
        """
        st.markdown("### Visualizações Interativas")
        
        # Inicializar renderizador quando entrar em tab1
        chart_renderer = ChartRenderer()
        
        progress_bar = st.progress(0)
        progress_text = st.empty()
        total_charts = 0
        
        # Contar total de gráficos
        if st.session_state.raw_data is not None:
            total_charts += 2  # Box Plot, Density
        if st.session_state.normalized_data is not None:
            total_charts += 3  # M-V, Dendro, PCA
        if st.session_state.filtering_results is not None:
            total_charts += 2  # Volcano, Heatmap
        
        current_chart = 0
        
        # ===== SEÇÃO 1: Qualidade dos Dados =====
        st.markdown("#### 📊 Qualidade dos Dados")
        
        viz_col1, viz_col2 = st.columns(2)
        
        with viz_col1:
            st.markdown("**Box Plot - Distribuição por Amostra**")
            fig_box = chart_renderer.render_chart(
                "Box Plot",
                plot_boxplot,
                st.session_state.raw_data
            )
            if fig_box:
                st.pyplot(fig_box, use_container_width=True)
            current_chart += 1
            progress_bar.progress(min(current_chart / max(total_charts, 1), 1.0))
            progress_text.info(f"Gráficos: {current_chart}/{max(total_charts, 1)}")
        
        with viz_col2:
            st.markdown("**Expression Density Plot**")
            fig_density = chart_renderer.render_chart(
                "Expression Density Plot",
                plot_expression_density,
                st.session_state.raw_data
            )
            if fig_density:
                st.pyplot(fig_density, use_container_width=True)
            current_chart += 1
            progress_bar.progress(min(current_chart / max(total_charts, 1), 1.0))
            progress_text.info(f"Gráficos: {current_chart}/{max(total_charts, 1)}")
        
        # ===== SEÇÃO 2: Análise de Normalização =====
        if st.session_state.normalized_data is not None:
            st.markdown("#### 🔧 Análise de Normalização")
            
            col1, col2 = st.columns(2)
            
            with col1:
                st.markdown("**Mean-Variance Trend Plot**")
                fig_mv = chart_renderer.render_chart(
                    "Mean-Variance Trend Plot",
                    plot_mean_variance_trend,
                    st.session_state.normalized_data
                )
                if fig_mv:
                    st.pyplot(fig_mv, use_container_width=True)
                current_chart += 1
                progress_bar.progress(min(current_chart / max(total_charts, 1), 1.0))
                progress_text.info(f"Gráficos: {current_chart}/{max(total_charts, 1)}")
            
            with col2:
                st.markdown("**Hierarchical Clustering - Dendrograma**")
                fig_dendro = chart_renderer.render_chart(
                    "Hierarchical Clustering",
                    plot_hierarchical_clustering,
                    st.session_state.normalized_data
                )
                if fig_dendro:
                    st.pyplot(fig_dendro, use_container_width=True)
                current_chart += 1
                progress_bar.progress(min(current_chart / max(total_charts, 1), 1.0))
                progress_text.info(f"Gráficos: {current_chart}/{max(total_charts, 1)}")
        
        # ===== SEÇÃO 3: PCA =====
        if st.session_state.normalized_data is not None:
            st.markdown("#### 🧮 Análise de Componentes Principais")
            n_samples = st.session_state.normalized_data.shape[1]
            control_n = st.number_input("Amostras controle (PCA)", 1, n_samples-1, n_samples//2, key="pca_control_n")
            control_idx = list(range(control_n))
            treatment_idx = list(range(control_n, n_samples))
            
            fig_pca = chart_renderer.render_chart(
                "PCA Scatter Plot",
                plot_pca_scatter,
                st.session_state.normalized_data,
                control_idx,
                treatment_idx
            )
            if fig_pca:
                st.pyplot(fig_pca, use_container_width=True)
            current_chart += 1
            progress_bar.progress(min(current_chart / max(total_charts, 1), 1.0))
            progress_text.info(f"Gráficos: {current_chart}/{max(total_charts, 1)}")
        
        # ===== SEÇÃO 4: Análise Diferencial =====
        if st.session_state.filtering_results is not None and st.session_state.filtered_genes is not None:
            st.markdown("#### 🎯 Análise Diferencial")
            st.warning("⚠️ Os próximos gráficos podem levar mais tempo para renderizar (Volcano Plot e Heatmap)")
            
            col1, col2 = st.columns(2)
            
            with col1:
                st.markdown("**Volcano Plot - Genes Significativos**")
                fig_volcano = chart_renderer.render_chart(
                    "Volcano Plot",
                    plot_volcano_plot,
                    st.session_state.filtering_results
                )
                if fig_volcano:
                    st.pyplot(fig_volcano, use_container_width=True)
                current_chart += 1
                progress_bar.progress(min(current_chart / max(total_charts, 1), 1.0))
                progress_text.info(f"Gráficos: {current_chart}/{max(total_charts, 1)}")
            
            with col2:
                st.markdown("**Heatmap - Top Genes**")
                top_n = st.slider("Top N genes para heatmap", 5, 50, 20, key="heatmap_top_n")
                
                fig_heatmap = chart_renderer.render_chart(
                    f"Heatmap (Top {top_n} genes)",
                    plot_heatmap,
                    st.session_state.raw_data,
                    st.session_state.filtered_genes,
                    top_n
                )
                if fig_heatmap:
                    st.pyplot(fig_heatmap, use_container_width=True)
                current_chart += 1
                progress_bar.progress(min(current_chart / max(total_charts, 1), 1.0))
                progress_text.info(f"Gráficos: {current_chart}/{max(total_charts, 1)}")
            
            # Mostrar resumo de performance
            st.success("✅ Renderização de gráficos completa!")
            chart_renderer.print_summary()
        
        else:
            if st.session_state.normalized_data is not None:
                st.info("⏳ **Análise Pendente** - Execute a análise na barra lateral para visualizar Volcano Plot e Heatmap")
        
        # Limpar progresso
        progress_bar.empty()
        progress_text.empty()
    
    # ===== AS OUTRAS ABAS CONTINUAM IGUAL =====
    with tab2:
        # ... código tab2 existente ...
        pass
    
    with tab3:
        # ... código tab3 existente ...
        pass
    
    with tab4:
        # ... código tab4 existente ...
        pass


# ============ E NO TOPO DO BLOCO "# Abas" SUBSTITUA =============

# Remova a linha:
#   tab1, tab2, tab3, tab4 = st.tabs([...])
#   with tab1:
#
# E substitua por:
#   render_tabs_with_progress()


# ============ RESUMO DAS MUDANÇAS =============
"""
1. Copie o arquivo visualization_progress.py para o mesmo diretório

2. No streamlit_app.py, após "from geo_series_parser import...":
   - Adicione: from visualization_progress import ChartRenderer

3. Substitua a seção "with tab1:" INTEIRA pela função render_tabs_with_progress()

4. Garanta que as funções de plot estão disponíveis:
   - plot_boxplot()
   - plot_expression_density()
   - plot_mean_variance_trend()
   - plot_hierarchical_clustering()
   - plot_pca_scatter()
   - plot_volcano_plot()
   - plot_heatmap()

RESULTADO:
- Terminal mostra: ✅ Chart completo em 2.34s
- Streamlit mostra: Barra de progresso atualiza em tempo real
- Logs detalhados de qual gráfico está demorando
"""
