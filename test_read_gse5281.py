from microarray_reader import MicroarrayReader

reader = MicroarrayReader()

print("=" * 70)
print("TESTANDO LEITURA: GSE5281_series_matrix.txt.gz")
print("=" * 70 + "\n")

# Tenta ler o arquivo
df = reader.read_txt_gz("data/GSE5281_series_matrix.txt.gz")

if df is not None:
    print(f"\n✅ SUCESSO! Arquivo lido corretamente!")
    print(f"\n{'='*70}")
    print(f"Dimensões: {df.shape[0]:,} genes x {df.shape[1]} amostras")
    print(f"{'='*70}")
    
    print(f"\nAmostras (colunas):")
    for i, col in enumerate(df.columns[:10], 1):
        print(f"  {i}. {col}")
    if len(df.columns) > 10:
        print(f"  ... e mais {len(df.columns) - 10} amostras")
    
    print(f"\nPrimeiros genes (linhas):")
    for i, gene in enumerate(df.index[:10], 1):
        print(f"  {i}. {gene}")
    if len(df.index) > 10:
        print(f"  ... e mais {len(df.index) - 10} genes")
    
    print(f"\nEstatísticas básicas:")
    print(df.iloc[:, :3].describe().round(2))
    
    # Salva processado
    print(f"\n{'='*70}")
    print("Salvando arquivo processado...")
    reader.save_data("data/GSE5281_processed.csv")
