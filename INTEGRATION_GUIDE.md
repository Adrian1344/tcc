# Integração do Filtro Biológico no Streamlit App

## Instruções Rápidas

Para integrar o filtro biológico no seu `streamlit_app.py`, adicione as seguintes seções:

### 1. Importar o Módulo

No topo do arquivo, adicione:
```python
from biological_filter import BiologicalFilter
```

### 2. Adicionar Nova Seção na Interface

Após a seção de filtragem estatística, adicione:

```python
# SEÇÃO: FILTRO BIOLÓGICO
st.markdown("<h2 class='section-header'>Filtro Biológico - Genes com Perfis Específicos</h2>", 
            unsafe_allow_html=True)

if st.session_state.filtering_results is not None:
    col1, col2 = st.columns(2)
    
    with col1:
        st.subheader("Configuração do Filtro")
        st.write("""
        Identifica genes com perfis biológicos específicos:
        - **UP-regulados:** Resposta imune e inflamação
        - **DOWN-regulados:** Sinalização sináptica e neuronal
        """)
        
        # Seletores de threshold
        threshold_up = st.slider(
            "Score mínimo (Genes UP)",
            min_value=0.0,
            max_value=1.0,
            value=0.1,
            step=0.05,
            help="0.0 = qualquer relevância; 0.1 = moderado; 0.2+ = alto"
        )
        
        threshold_down = st.slider(
            "Score mínimo (Genes DOWN)",
            min_value=0.0,
            max_value=1.0,
            value=0.1,
            step=0.05,
            help="0.0 = qualquer relevância; 0.1 = moderado; 0.2+ = alto"
        )
        
        # Presets
        if st.button("Perfil: Neurodegenerativo", use_container_width=True):
            st.session_state.threshold_up = 0.15
            st.session_state.threshold_down = 0.20
        
        if st.button("Perfil: Geral", use_container_width=True):
            st.session_state.threshold_up = 0.10
            st.session_state.threshold_down = 0.10
    
    with col2:
        st.subheader("Aplicar Filtro")
        
        if st.button("Executar Filtro Biológico", use_container_width=True, key="run_bio_filter"):
            with st.spinner("Aplicando filtro biológico..."):
                try:
                    # Aplicar filtro
                    bio_filter = BiologicalFilter()
                    bio_results = bio_filter.apply_biological_filter(
                        st.session_state.filtering_results,
                        score_threshold_up=threshold_up,
                        score_threshold_down=threshold_down
                    )
                    
                    # Salvar resultados
                    st.session_state.bio_results = bio_results
                    
                    # Exibir resumo
                    st.success("Filtro aplicado com sucesso!")
                    
                    col_up, col_down = st.columns(2)
                    with col_up:
                        st.metric(
                            "Genes UP",
                            len(bio_results['upregulated']),
                            f"Biomarcadores: {len(bio_results['upregulated_key_biomarkers'])}"
                        )
                    with col_down:
                        st.metric(
                            "Genes DOWN",
                            len(bio_results['downregulated']),
                            f"Biomarcadores: {len(bio_results['downregulated_key_biomarkers'])}"
                        )
                    
                except Exception as e:
                    st.error(f"Erro ao aplicar filtro: {e}")
    
    # Exibir resultados
    if 'bio_results' in st.session_state:
        st.markdown("---")
        
        tab1, tab2, tab3 = st.tabs([
            "UP-regulados (Imune/Inflamação)",
            "DOWN-regulados (Sináptico/Neuronal)",
            "Biomarcadores Chave"
        ])
        
        with tab1:
            upregulated = st.session_state.bio_results['upregulated']
            if len(upregulated) > 0:
                st.dataframe(
                    upregulated[['Fold_Change_log2', 'Fold_Change_abs', 'biological_score', 
                                 'Pvalue_adjusted', 'is_key_biomarker']].head(20),
                    use_container_width=True
                )
                
                # Download
                csv = upregulated.to_csv()
                st.download_button(
                    label="Download UP-regulados (CSV)",
                    data=csv,
                    file_name="genes_upregulated_immune.csv",
                    mime="text/csv"
                )
            else:
                st.info("Nenhum gene UP-regulado encontrado com este threshold.")
        
        with tab2:
            downregulated = st.session_state.bio_results['downregulated']
            if len(downregulated) > 0:
                st.dataframe(
                    downregulated[['Fold_Change_log2', 'Fold_Change_abs', 'biological_score',
                                   'Pvalue_adjusted', 'is_key_biomarker']].head(20),
                    use_container_width=True
                )
                
                # Download
                csv = downregulated.to_csv()
                st.download_button(
                    label="Download DOWN-regulados (CSV)",
                    data=csv,
                    file_name="genes_downregulated_synaptic.csv",
                    mime="text/csv"
                )
            else:
                st.info("Nenhum gene DOWN-regulado encontrado com este threshold.")
        
        with tab3:
            col_up, col_down = st.columns(2)
            
            with col_up:
                st.subheader("Biomarcadores UP-regulados")
                up_biomarkers = st.session_state.bio_results['upregulated_key_biomarkers']
                if len(up_biomarkers) > 0:
                    st.dataframe(up_biomarkers[['Fold_Change_log2', 'biological_score', 
                                               'Pvalue_adjusted']], use_container_width=True)
                else:
                    st.info("Nenhum biomarcador UP encontrado.")
            
            with col_down:
                st.subheader("Biomarcadores DOWN-regulados")
                down_biomarkers = st.session_state.bio_results['downregulated_key_biomarkers']
                if len(down_biomarkers) > 0:
                    st.dataframe(down_biomarkers[['Fold_Change_log2', 'biological_score',
                                                  'Pvalue_adjusted']], use_container_width=True)
                else:
                    st.info("Nenhum biomarcador DOWN encontrado.")
        
        # Visualizações
        st.markdown("---")
        st.subheader("Visualizações")
        
        col_viz1, col_viz2 = st.columns(2)
        
        with col_viz1:
            # Scatter plot: Score vs Fold-Change (UP)
            upregulated = st.session_state.bio_results['upregulated']
            if len(upregulated) > 0:
                fig, ax = plt.subplots(figsize=(8, 6))
                
                scatter = ax.scatter(
                    upregulated['biological_score'],
                    upregulated['Fold_Change_log2'],
                    s=100,
                    alpha=0.6,
                    c=upregulated['Pvalue_adjusted'],
                    cmap='RdYlGn_r',
                    edgecolors='black'
                )
                
                # Anotações para biomarcadores
                for gene in upregulated[upregulated['is_key_biomarker']].index:
                    row = upregulated.loc[gene]
                    ax.annotate(gene, (row['biological_score'], row['Fold_Change_log2']),
                              fontsize=9, fontweight='bold')
                
                ax.set_xlabel("Score Biológico")
                ax.set_ylabel("Fold-Change (log2)")
                ax.set_title("Genes UP-regulados\n(Resposta Imune)")
                ax.grid(True, alpha=0.3)
                plt.colorbar(scatter, ax=ax, label="p-value ajustado")
                
                st.pyplot(fig)
        
        with col_viz2:
            # Scatter plot: Score vs Fold-Change (DOWN)
            downregulated = st.session_state.bio_results['downregulated']
            if len(downregulated) > 0:
                fig, ax = plt.subplots(figsize=(8, 6))
                
                scatter = ax.scatter(
                    downregulated['biological_score'],
                    downregulated['Fold_Change_log2'],
                    s=100,
                    alpha=0.6,
                    c=downregulated['Pvalue_adjusted'],
                    cmap='RdYlGn_r',
                    edgecolors='black'
                )
                
                # Anotações para biomarcadores
                for gene in downregulated[downregulated['is_key_biomarker']].index:
                    row = downregulated.loc[gene]
                    ax.annotate(gene, (row['biological_score'], row['Fold_Change_log2']),
                              fontsize=9, fontweight='bold')
                
                ax.set_xlabel("Score Biológico")
                ax.set_ylabel("Fold-Change (log2)")
                ax.set_title("Genes DOWN-regulados\n(Sinalização Sináptica)")
                ax.grid(True, alpha=0.3)
                plt.colorbar(scatter, ax=ax, label="p-value ajustado")
                
                st.pyplot(fig)
else:
    st.info("Execute primeiro a filtragem estatística para usar o filtro biológico.")
```

### 3. Inicializar Estado da Sessão

Na função `init_session_state()`, adicione:

```python
def init_session_state():
    """Inicializa o estado da sessão"""
    # ... seu código existente ...
    if 'bio_results' not in st.session_state:
        st.session_state.bio_results = None
    if 'threshold_up' not in st.session_state:
        st.session_state.threshold_up = 0.1
    if 'threshold_down' not in st.session_state:
        st.session_state.threshold_down = 0.1
```

## Integração Completa (Exemplo Reduzido)

Aqui está um exemplo de como adicionar tudo junto:

```python
# No topo do arquivo
from biological_filter import BiologicalFilter

# Na seção de filtragem
st.header("Análise de Genes Diferencialmente Expressos")

# ... seu código de filtragem estatística ...

# NOVA SEÇÃO: Filtro Biológico
if st.session_state.filtering_results is not None:
    st.subheader("Filtro Biológico")
    
    threshold = st.slider("Score mínimo", 0.0, 1.0, 0.1)
    
    if st.button("Aplicar Filtro Biológico"):
        bio_filter = BiologicalFilter()
        bio_results = bio_filter.apply_biological_filter(
            st.session_state.filtering_results,
            score_threshold_up=threshold,
            score_threshold_down=threshold
        )
        
        # Mostrar resultados
        col1, col2 = st.columns(2)
        with col1:
            st.metric("UP-regulados", len(bio_results['upregulated']))
        with col2:
            st.metric("DOWN-regulados", len(bio_results['downregulated']))
        
        # Mostrar tabelas
        st.dataframe(bio_results['upregulated'].head(10))
        st.dataframe(bio_results['downregulated'].head(10))
```

## Checklist de Integração

- [ ] Adicionar `from biological_filter import BiologicalFilter` no topo
- [ ] Inicializar `bio_results` em `init_session_state()`
- [ ] Adicionar seção de filtro biológico após filtragem estatística
- [ ] Testar com seus dados reais
- [ ] Ajustar thresholds conforme necessário
- [ ] Adicionar visualizações (opcionais)
- [ ] Adicionar botões de download (opcionais)

## Próximos Passos

1. Execute o exemplo completo em `example_biological_filtering.py`
2. Integre o código acima no seu `streamlit_app.py`
3. Teste com seus dados GSE5281
4. Ajuste os thresholds e keywords conforme necessário
5. Leia a documentação em `BIOLOGICAL_FILTER_GUIDE.md` para mais detalhes

---

Dúvidas? Consulte a documentação completa em `BIOLOGICAL_FILTER_GUIDE.md`
