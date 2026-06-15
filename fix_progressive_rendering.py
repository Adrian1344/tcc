#!/usr/bin/env python3
"""
Script para aplicar automaticamente o sistema de renderização progressiva
Execução: python fix_progressive_rendering.py
"""

import re
from pathlib import Path

print("="*70)
print("🔧 APLICANDO SISTEMA DE RENDERIZAÇÃO PROGRESSIVA")
print("="*70 + "\n")

# Arquivo de entrada
app_file = Path("streamlit_app.py")
backup_file = Path("streamlit_app.py.backup")

if not app_file.exists():
    print("❌ Erro: streamlit_app.py não encontrado")
    exit(1)

print(f"📝 Lendo {app_file}...")

# Ler arquivo original
with open(app_file, 'r', encoding='utf-8') as f:
    content = f.read()

# Fazer backup
print(f"💾 Criando backup: {backup_file}")
with open(backup_file, 'w', encoding='utf-8') as f:
    f.write(content)

# ============ PASSO 1: Adicionar import ============
print("\n✓ Passo 1: Adicionando import do ChartRenderer...")

if "from visualization_progress import ChartRenderer" not in content:
    # Encontrar a primeira linha que começa com "from" e não é comentário
    lines = content.split('\n')
    import_idx = 0
    for i, line in enumerate(lines):
        if line.startswith('from ') or line.startswith('import '):
            import_idx = i
    
    # Ir para o último import
    for i in range(import_idx, len(lines)):
        if not (lines[i].startswith('from ') or lines[i].startswith('import ') or lines[i].strip() == ''):
            import_idx = i - 1
            break
    
    # Inserir novo import
    lines.insert(import_idx + 1, "from visualization_progress import ChartRenderer")
    content = '\n'.join(lines)
    print("  ✅ Import adicionado")
else:
    print("  ℹ️ Import já existe")

# ============ PASSO 2: Encontrar e substituir a seção tab1 ============
print("✓ Passo 2: Localizando seção 'with tab1:'...")

# Padrão para encontrar "with tab1:"
pattern = r'(\s+)with tab1:\n(.*?)(?=\n\s+with tab2:|st\.markdown\("---"\)\nst\.markdown\("🧬 \*\*Desenvolvido)'

# Ler o código modificado
tab1_file = Path("TAB1_CODIGO_MODIFICADO.py")
if tab1_file.exists():
    with open(tab1_file, 'r', encoding='utf-8') as f:
        tab1_code = f.read()
    
    # Extrair apenas o código da seção (entre os comentários)
    start_marker = "# Abas\ntab1, tab2"
    end_marker = "# ===== AS OUTRAS ABAS"
    
    if start_marker in tab1_code and end_marker in tab1_code:
        start_idx = tab1_code.find(start_marker)
        end_idx = tab1_code.find(end_marker)
        tab1_replacement = tab1_code[start_idx:end_idx].strip()
        
        # Tentar substituir
        if re.search(pattern, content, re.DOTALL):
            content = re.sub(
                pattern,
                tab1_replacement,
                content,
                count=1,
                flags=re.DOTALL
            )
            print("  ✅ Seção tab1 substituída")
        else:
            print("  ⚠️ Padrão não encontrado, talvez a estrutura tenha mudado")
            print("     Você pode copiar manualmente de TAB1_CODIGO_MODIFICADO.py")
    else:
        print("  ⚠️ Marcadores não encontrados em TAB1_CODIGO_MODIFICADO.py")
else:
    print("  ⚠️ TAB1_CODIGO_MODIFICADO.py não encontrado")

# Salvar arquivo modificado
print(f"\n💾 Salvando {app_file}...")
with open(app_file, 'w', encoding='utf-8') as f:
    f.write(content)

print("\n" + "="*70)
print("✅ PROCESSO CONCLUÍDO!")
print("="*70)
print("\n📋 Próximos passos:")
print("   1. Verifique se as mudanças foram aplicadas corretamente")
print("   2. Execute: streamlit run streamlit_app.py")
print("   3. Veja os logs no terminal para feedback em tempo real")
print("   4. Backup salvo em: streamlit_app.py.backup")
print()
