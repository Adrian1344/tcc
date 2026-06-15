import GEOparse
import pandas as pd
import os

def download_gse_data(gse_id="GSE148537", output_dir="data"):
    """
    Baixa dados reais do NCBI GEO usando GEOparse
    
    Args:
        gse_id (str): ID do experimento (ex: GSE148537)
        output_dir (str): Diretório de saída
    """
    os.makedirs(output_dir, exist_ok=True)
    
    print(f"Baixando {gse_id} do NCBI GEO...")
    print("Isso pode levar alguns minutos na primeira vez...\n")
    
    try:
        # Baixa os dados
        gse = GEOparse.get_GEO(geo=gse_id, destdir=output_dir)
        
        print(f"\n✅ Dados baixados com sucesso!")
        print(f"Número de plataformas: {len(gse.gpls)}")
        print(f"Número de amostras: {len(gse.gsms)}")
        
        # Extrai a matriz de expressão
        for gpl_name in gse.gpls:
            gpl = gse.gpls[gpl_name]
            print(f"\nPlataforma: {gpl_name}")
            print(f"Número de sondas: {len(gpl.table)}")
        
        # Monta dataframe com dados brutos
        print("\n" + "="*60)
        print("Processando dados...")
        print("="*60)
        
        # Extrai valores de expressão das amostras
        expression_data = []
        sample_names = []
        
        for gsm_name in gse.gsms:
            gsm = gse.gsms[gsm_name]
            sample_names.append(gsm_name)
            print(f"Processando amostra: {gsm_name}")
            expression_data.append(gsm.table['VALUE'].astype(float))
        
        # Cria dataframe
        df = pd.DataFrame({name: data.values for name, data in zip(sample_names, expression_data)})
        df.index = gse.gsms[sample_names[0]].table.index
        
        print(f"\n✅ Matriz de expressão criada!")
        print(f"Dimensões: {df.shape} (genes x amostras)")
        print(f"\nPrimeiras linhas:")
        print(df.head())
        
        # Salva em CSV
        csv_path = os.path.join(output_dir, f"{gse_id}_expression_matrix.csv")
        df.to_csv(csv_path)
        print(f"\n✅ Dados salvos em: {csv_path}")
        
        return df
        
    except Exception as e:
        print(f"❌ Erro ao baixar dados: {e}")
        print(f"Dica: Verifique sua conexão com internet e se o ID {gse_id} existe no GEO.")
        return None


if __name__ == "__main__":
    # Baixa o dataset real
    df = download_gse_data("GSE148537", "data")
    
    if df is not None:
        print("\n" + "="*60)
        print("Resumo dos dados:")
        print("="*60)
        print(f"Total de genes: {df.shape[0]}")
        print(f"Total de amostras: {df.shape[1]}")
        print(f"\nAmostras: {list(df.columns)}")
        print(f"\nPrimeiros 10 genes: {list(df.index[:10])}")
