#!/usr/bin/env python3
"""
Script para adicionar sistema de renderização progressiva ao streamlit_app.py
Executa: python apply_progressive_rendering.py
"""

import re
import os
from pathlib import Path


def apply_progressive_rendering():
    """Aplica o sistema de renderização progressiva ao streamlit_app.py"""
    
    app_file = Path("streamlit_app.py")
    
    if not app_file.exists():
        print("❌ Erro: streamlit_app.py não encontrado")
        return False
    
    print("📝 Lendo streamlit_app.py...")
    with open(app_file, 'r', encoding='utf-8') as f:
        content = f.read()
    
    # PASSO 1: Adicionar import
    print("✓ Passo 1: Adicionando import do ChartRenderer...")
    
    import_line = "from visualization_progress import ChartRenderer"
    if import_line not in content:
        # Encontrar a última linha de import
        last_import_match = None
        for match in re.finditer(r'^from .* import .*$', content, re.MULTILINE):
            last_import_match = match
        
        if last_import_match:
            insert_pos = last_import_match.end()
            content = content[:insert_pos] + f"\n{import_line}" + content[insert_pos:]
            print("  ✅ Import adicionado")
        else:
            print("  ⚠️ Não foi possível encontrar posição para import")
    else:
        print("  ℹ️ Import já existe")
    
    # PASSO 2: Adicionar inicialização do chart_renderer após init_session_state()
    print("✓ Passo 2: Adicionando inicialização do ChartRenderer...")
    
    init_renderer = """
# Inicializar renderizador de gráficos com feedback progressivo
if 'chart_renderer' not in st.session_state:
    st.session_state.chart_renderer = None
"""
    
    if "chart_renderer" not in content:
        # Encontrar onde adicionar (após init_session_state())
        pattern = r"(init_session_state\(\)\n)"
        replacement = r"\1" + init_renderer
        content = re.sub(pattern, replacement, content, count=1)
        print("  ✅ Inicialização adicionada")
    else:
        print("  ℹ️ chart_renderer já existe")
    
    # Salvar arquivo modificado
    print("💾 Salvando streamlit_app.py...")
    with open(app_file, 'w', encoding='utf-8') as f:
        f.write(content)
    
    print("\n✅ Modificações aplicadas com sucesso!")
    print("\n📋 PRÓXIMOS PASSOS:")
    print("   1. Importe ChartRenderer no inicio do seu tab1")
    print("   2. Use chart_renderer.render_chart() em vez de chamar diretamente")
    print("   3. Execute: streamlit run streamlit_app.py")
    
    return True


if __name__ == "__main__":
    print("="*60)
    print("🚀 Aplicando Sistema de Renderização Progressiva")
    print("="*60 + "\n")
    
    apply_progressive_rendering()
