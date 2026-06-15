"""
Sistema de renderizacao de graficos com feedback progressivo e logging detalhado
"""

import streamlit as st
import time
import logging
from datetime import datetime
import sys

# Detectar se esta em Windows
IS_WINDOWS = sys.platform.startswith('win')

# Configurar logging compativel com Windows
if IS_WINDOWS:
    log_format = '[%(asctime)s] GRAFICOS - %(levelname)s: %(message)s'
else:
    log_format = '[%(asctime)s] [GRAFICOS] %(levelname)s: %(message)s'

logging.basicConfig(
    level=logging.INFO,
    format=log_format,
    datefmt='%H:%M:%S'
)
logger = logging.getLogger(__name__)


class ChartRenderer:
    """Renderizador de charts com feedback progressivo"""
    
    def __init__(self):
        self.charts_rendered = []
        self.start_time = time.time()
        print("\n" + "="*70)
        print("RENDERIZACAO DE GRAFICOS - INICIADA")
        print("="*70 + "\n")
    
    def log_start(self, chart_name):
        """Log quando inicia renderizacao"""
        time_str = datetime.now().strftime('%H:%M:%S')
        msg = f"[{time_str}] INICIANDO: {chart_name}..."
        logger.info(msg)
        print(f"[...] {msg}")
    
    def log_complete(self, chart_name, duration):
        """Log quando completa renderizacao"""
        time_str = datetime.now().strftime('%H:%M:%S')
        msg = f"[{time_str}] OK: {chart_name} concluido em {duration:.2f}s"
        logger.info(msg)
        print(f"[OK] {msg}")
        self.charts_rendered.append((chart_name, duration))
    
    def log_error(self, chart_name, error):
        """Log de erro"""
        time_str = datetime.now().strftime('%H:%M:%S')
        msg = f"[{time_str}] ERRO: {chart_name}"
        error_msg = str(error)[:100]  # Limitar a 100 caracteres
        logger.error(f"{msg}: {error_msg}")
        print(f"[ERR] {msg}: {error_msg}")
    
    def render_chart(self, chart_name, plot_function, *args, **kwargs):
        """
        Renderiza um grafico com feedback progressivo
        
        Args:
            chart_name: Nome do grafico para logging
            plot_function: Funcao que gera o grafico
            *args, **kwargs: Argumentos para a funcao
        
        Returns:
            fig (matplotlib figure) ou None se erro
        """
        start_time = time.time()
        self.log_start(chart_name)
        
        # Mostrar apenas mensagem simples (sem container dinamico)
        st.info(f"Gerando {chart_name}... (por favor aguarde)")
        
        try:
            # Renderizar grafico
            fig = plot_function(*args, **kwargs)
            
            duration = time.time() - start_time
            self.log_complete(chart_name, duration)
            
            # Mensagem de sucesso
            st.success(f"OK: {chart_name} concluido em {duration:.2f}s")
            
            return fig
        
        except Exception as e:
            duration = time.time() - start_time
            self.log_error(chart_name, e)
            st.error(f"Erro ao gerar {chart_name}: {str(e)[:80]}")
            return None
    
    def print_summary(self):
        """Imprime resumo de todos os graficos renderizados"""
        if not self.charts_rendered:
            return
        
        total_time = time.time() - self.start_time
        
        print("\n" + "="*70)
        print("RESUMO DE RENDERIZACAO DE GRAFICOS")
        print("="*70)
        
        for i, (chart_name, duration) in enumerate(self.charts_rendered, 1):
            percentage = (duration / total_time * 100) if total_time > 0 else 0
            bar_length = int(percentage / 5)
            bar = "#" * bar_length + "-" * (20 - bar_length)
            print(f"{i}. {chart_name:35s} | {duration:7.2f}s | [{bar}] {percentage:5.1f}%")
        
        print("-" * 70)
        print(f"{'TEMPO TOTAL':35s} | {total_time:7.2f}s")
        print("="*70)
        
        logger.info(f"Todos os graficos concluidos em {total_time:.2f}s")
        print(f"\n[OK] RENDERIZACAO CONCLUIDA EM {total_time:.2f}s\n")
