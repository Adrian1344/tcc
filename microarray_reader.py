import pandas as pd
import numpy as np
from pathlib import Path
import os
import urllib.request
import gzip
import shutil
import warnings
warnings.filterwarnings('ignore')

class MicroarrayReader:
    """Classe para ler e processar dados de microarray"""
    
    def __init__(self):
        self.data = None
        self.metadata = None
    
    def read_excel(self, filepath):
        """
        Lê arquivo .xls/.xlsx de microarray
        
        Args:
            filepath (str): Caminho para o arquivo Excel
            
        Returns:
            pd.DataFrame: Dados do microarray com genes nas linhas e amostras nas colunas
        """
        try:
            # Tenta ler o arquivo Excel
            excel_file = pd.ExcelFile(filepath)
            
            print(f"Abas disponíveis: {excel_file.sheet_names}")
            
            # Lê a primeira aba (geralmente contém os dados)
            self.data = pd.read_excel(filepath, sheet_name=0)
            
            print(f"Dados carregados com sucesso!")
            print(f"Dimensões: {self.data.shape} (genes x amostras)")
            print(f"\nPrimeiras linhas:")
            print(self.data.head())
            
            return self.data
            
        except FileNotFoundError:
            print(f"Erro: Arquivo '{filepath}' não encontrado.")
            return None
        except Exception as e:
            print(f"Erro ao ler arquivo: {e}")
            return None
    
    def read_csv(self, filepath, sep=None):
        """
        Lê arquivo CSV/TSV de microarray
        
        Args:
            filepath (str): Caminho para o arquivo
            sep (str): Separador do arquivo (auto-detecta se None)
            
        Returns:
            pd.DataFrame: Dados do microarray
        """
        try:
            if sep is None:
                # Tenta detectar o separador
                with open(filepath, 'r', encoding='utf-8') as f:
                    first_line = f.readline()
                    if '\t' in first_line:
                        sep = '\t'
                    elif ',' in first_line:
                        sep = ','
                    else:
                        sep = '\s+'
            
            self.data = pd.read_csv(filepath, sep=sep, index_col=0)
            
            print(f"Dados carregados com sucesso!")
            print(f"Dimensões: {self.data.shape} (genes x amostras)")
            print(f"\nPrimeiras linhas:")
            print(self.data.head())
            
            return self.data
            
        except FileNotFoundError:
            print(f"Erro: Arquivo '{filepath}' não encontrado.")
            return None
        except Exception as e:
            print(f"Erro ao ler arquivo: {e}")
            return None
    
    def read_txt_gz(self, filepath, skip_rows=None):
        """
        Lê arquivo .txt.gz (formato padrão do GEO)
        
        Args:
            filepath (str): Caminho para o arquivo .txt.gz
            skip_rows (int): Número de linhas de cabeçalho para pular
            
        Returns:
            pd.DataFrame: Dados do microarray
        """
        try:
            print(f"Lendo arquivo comprimido: {filepath}")
            
            # Se skip_rows não for especificado, tenta auto-detectar
            if skip_rows is None:
                with gzip.open(filepath, 'rt', encoding='utf-8', errors='ignore') as f:
                    # Procura pela primeira linha com 'ID_REF'
                    for i, line in enumerate(f):
                        if 'ID_REF' in line or line.startswith('AFFX'):
                            skip_rows = i
                            print(f"Encontrada linha de cabeçalho em linha {i}")
                            break
                    else:
                        print(f"Aviso: Não encontrada linha ID_REF, usando skip_rows=None")
                        skip_rows = None
            
            # Lê o arquivo
            self.data = pd.read_csv(
                filepath, 
                sep='\t', 
                skiprows=skip_rows,
                compression='gzip',
                index_col=0,
                na_values=['null', 'None', ''],
                engine='python'
            )
            
            # Remove qualquer linha que comece com ! (metadados residuais)
            if self.data.index.dtype == 'object':
                self.data = self.data[~self.data.index.astype(str).str.startswith('!')]
            
            # Converte colunas para float se possível
            for col in self.data.columns:
                try:
                    self.data[col] = pd.to_numeric(self.data[col], errors='coerce')
                except:
                    pass
            
            print(f"Dados carregados com sucesso!")
            print(f"Dimensões: {self.data.shape} (genes x amostras)")
            print(f"\nPrimeiras linhas:")
            print(self.data.head())
            
            return self.data
            
        except FileNotFoundError:
            print(f"Erro: Arquivo '{filepath}' não encontrado.")
            return None
        except Exception as e:
            print(f"Erro ao ler arquivo: {e}")
            return None
    
    def get_data_info(self):
        """Retorna informações sobre os dados carregados"""
        if self.data is None:
            print("Nenhum dado carregado.")
            return None
        
        info = {
            'n_genes': self.data.shape[0],
            'n_amostras': self.data.shape[1],
            'nomes_genes': self.data.index.tolist(),
            'nomes_amostras': self.data.columns.tolist(),
            'tipo_dados': self.data.dtypes.unique()
        }
        
        print(f"\n=== Informações dos Dados ===")
        print(f"Número de genes: {info['n_genes']}")
        print(f"Número de amostras: {info['n_amostras']}")
        print(f"Tipos de dados: {info['tipo_dados']}")
        
        return info
    
    def save_data(self, output_path, format='csv'):
        """Salva os dados processados"""
        if self.data is None:
            print("Nenhum dado para salvar.")
            return False
        
        try:
            if format == 'csv':
                self.data.to_csv(output_path)
            elif format == 'excel':
                self.data.to_excel(output_path)
            
            print(f"Dados salvos em: {output_path}")
            return True
        except Exception as e:
            print(f"Erro ao salvar: {e}")
            return False
    
    def download_gse_sample(self, gse_id="GSE148537", output_dir="data"):
        """
        Baixa dados de exemplo do NCBI GEO
        
        Args:
            gse_id (str): ID do experimento (ex: GSE148537)
            output_dir (str): Diretório de saída
            
        Returns:
            pd.DataFrame: Dados do microarray ou None se erro
        """
        try:
            os.makedirs(output_dir, exist_ok=True)
            
            # Constrói URL correta para FTP do NCBI GEO
            # GSE148537 -> GSE14nnn onde nnn=537
            gse_num = int(gse_id[3:])  # Remove "GSE" e pega número
            gse_prefix = f"GSE{str(gse_num)[:2]}"  # Ex: GSE14 de GSE148537
            url = f"ftp://ftp.ncbi.nlm.nih.gov/geo/series/{gse_prefix}nnn/{gse_id}/matrix/{gse_id}_series_matrix.txt.gz"
            
            filepath = os.path.join(output_dir, f"{gse_id}_series_matrix.txt.gz")
            extracted_path = os.path.join(output_dir, f"{gse_id}_series_matrix.txt")
            
            print(f"Baixando {gse_id} do NCBI GEO...")
            print(f"URL: {url}")
            
            # Baixar arquivo
            urllib.request.urlretrieve(url, filepath)
            print(f"Arquivo baixado: {filepath}")
            
            # Descompactar
            with gzip.open(filepath, 'rb') as f_in:
                with open(extracted_path, 'wb') as f_out:
                    shutil.copyfileobj(f_in, f_out)
            
            print(f"Arquivo descompactado: {extracted_path}")
            
            # Ler o arquivo (pulando linhas de metadados do GEO)
            self.data = pd.read_csv(extracted_path, sep='\t', skiprows=lambda x: x < 29, index_col=0)
            
            print(f"\nDados carregados com sucesso!")
            print(f"Dimensões: {self.data.shape} (genes x amostras)")
            print(f"\nPrimeiras linhas:")
            print(self.data.head())
            
            return self.data
            
        except Exception as e:
            print(f"Erro ao baixar dados: {e}")
            print(f"Dica: Certifique-se de ter conexão com internet.")
            return None


# Exemplo de uso
if __name__ == "__main__":
    reader = MicroarrayReader()
    
    # Exemplo 1: Ler arquivo de teste local
    print("=" * 60)
    print("TESTE 1: Lendo arquivo de microarray local (.txt)")
    print("=" * 60)
    reader.read_csv("data/microarray_sample.txt", sep='\t')
    
    if reader.data is not None:
        print("\n" + "=" * 60)
        print("Informações dos dados:")
        print("=" * 60)
        reader.get_data_info()
        
        # Exemplo 2: Salvar em CSV
        print("\n" + "=" * 60)
        print("Salvando dados...")
        print("=" * 60)
        reader.save_data("data/microarray_processed.csv", format='csv')
    
    # Exemplo 3: Ler arquivo comprimido .txt.gz (formato GEO)
    print("\n\n" + "=" * 60)
    print("TESTE 2: Lendo arquivo comprimido (.txt.gz)")
    print("=" * 60)
    print("Se você tiver um arquivo .txt.gz baixado do GEO,")
    print("use: reader.read_txt_gz('caminho/do/arquivo.txt.gz')")
    print("\nExemplo:")
    print("  reader.read_txt_gz('data/GSE148537_series_matrix.txt.gz')")
    print("  reader.read_txt_gz('data/seu_arquivo.txt.gz', skip_rows=29)  # Se souber linhas")
    
    # Descomente para testar se tiver arquivo .txt.gz
    # reader.read_txt_gz("data/GSE148537_series_matrix.txt.gz")
