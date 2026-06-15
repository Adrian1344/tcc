"""
Exibir informações sobre o dataset GSE5281
"""

import pandas as pd

metadata = pd.read_csv('data/GSE5281_test_balanced_metadata.csv')

print("\n" + "="*70)
print(" "*15 + "📊 INFORMACOES DO DATASET GSE5281")
print("="*70)

# Escrever info geral
print(f"\n{'TIPO DE DADOS:':<25} Transcriptômica (Microarray)")
print(f"{'ORGANISMO:':<25} Homo sapiens (Humanos)")
print(f"{'TECIDO:':<25} Brain - Entorhinal Cortex (Córtex Entorrinal)")
print(f"{'PLATAFORMA:':<25} GPL570 - Affymetrix HG-U133 Plus 2.0")
print(f"{'TOTAL DE PROBES:':<25} 54,675")

# Estudo de doença
unique_designs = metadata['Sample_description'].unique()
print(f"\n{'ESTUDO:':<25} Alzheimer's Disease (AD) Comparison")
print(f"{'COMPARACAO:':<25} Controle vs Pacientes com Alzheimer")

# Grupos
print(f"\n{'GRUPOS DE AMOSTRAS:':<25}")
for group in metadata['Group'].unique():
    count = len(metadata[metadata['Group'] == group])
    if group == 'Control':
        print(f"  - {group:<20} {count} amostras (EC control - sem Alzheimer)")
    else:
        print(f"  - {group:<20} {count} amostras (EC affected - com Alzheimer)")

# Ages
print(f"\n{'IDADES DAS AMOSTRAS:':<25}")
ages = []
for idx, row in metadata.iterrows():
    char = row['Sample_characteristics_ch1']
    if 'Age:' in str(char):
        age_str = str(char).split('Age:')[1].strip()
        print(f"  {row['Sample_title']:<25} Age: {age_str}")

# Detalhes do estudo
print(f"\n{'INFORMACOES DO ESTUDO:':<25}")
print(f"  Instituição: {metadata['Sample_contact_institute'].iloc[0]}")
print(f"  Pesquisador: {metadata['Sample_contact_name'].iloc[0]}")
print(f"  Email: {metadata['Sample_contact_email'].iloc[0]}")
print(f"  Localização: {metadata['Sample_contact_city'].iloc[0]}, {metadata['Sample_contact_state'].iloc[0]}")

# Data
print(f"\n{'DATA DA PUBLICACAO:':<25}")
print(f"  Submissão: {metadata['Sample_submission_date'].iloc[0]}")
print(f"  Status: {metadata['Sample_status'].iloc[0]}")

print("\n" + "="*70)
print(" "*10 + "RESUMO: Dataset de comparação de expressão gênica")
print(" "*10 + "ENTORHINAL CORTEX: Controles saudáveis vs Pacientes com Alzheimer")
print("="*70 + "\n")
