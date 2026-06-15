"""
RMA Pipeline com pyAffy e mapeamento de GEO series_matrix
Processa arquivos CEL brutos do GEO e mapeia probe IDs para nomes de genes
"""

import pandas as pd
import numpy as np
import gzip
import os
import tarfile
import urllib.request
from pathlib import Path

class GEORMAProcessor:
    """
    Processa dados brutos de Affymetrix do GEO usando pyAffy
    Requer: pyAffy, GEOparse
    """
    
    def __init__(self):
        self.raw_data = None
        self.normalized_data = None
        self.phenotype_data = None
        self.probe_annotation = None
    
    def download_geo_data(self, gse_id, output_dir="data"):
        """
        Baixa dados brutos (CEL files) do GEO
        
        Args:
            gse_id (str): ID do dataset (ex: GSE5281)
            output_dir (str): Diretório para salvar arquivos
            
        Returns:
            str: Caminho do arquivo TAR extraído
        """
        print(f"Baixando dados brutos de {gse_id}...")
        
        os.makedirs(output_dir, exist_ok=True)
        
        # URL padrão do GEO
        url = f"https://www.ncbi.nlm.nih.gov/geo/download/?acc={gse_id}&format=file"
        
        output_file = os.path.join(output_dir, f"{gse_id}_RAW.tar")
        
        try:
            print(f"Baixando de: {url}")
            urllib.request.urlretrieve(url, output_file)
            print(f"[OK] Arquivo baixado: {output_file}")
            return output_file
        except Exception as e:
            print(f"[ERRO] Falha ao baixar: {e}")
            return None
    
    def extract_cel_files(self, tar_file, extract_dir=None):
        """
        Extrai arquivos CEL do TAR
        
        Args:
            tar_file (str): Caminho do arquivo TAR
            extract_dir (str): Diretório de extração
            
        Returns:
            list: Lista de caminhos dos arquivos CEL extraídos
        """
        if extract_dir is None:
            extract_dir = os.path.dirname(tar_file)
        
        print(f"\nExtraindo arquivos CEL de {tar_file}...")
        
        try:
            with tarfile.open(tar_file, 'r') as tar:
                tar.extractall(path=extract_dir)
            
            # Procura por arquivos CEL
            cel_files = []
            for root, dirs, files in os.walk(extract_dir):
                for file in files:
                    if file.endswith('.CEL') or file.endswith('.cel'):
                        cel_files.append(os.path.join(root, file))
            
            print(f"[OK] {len(cel_files)} arquivos CEL encontrados")
            return cel_files
        
        except Exception as e:
            print(f"[ERRO] Falha ao extrair: {e}")
            return []
    
    def parse_series_matrix(self, series_matrix_file):
        """
        Extrai informações do arquivo series_matrix.txt.gz
        Contém:
        - Mapeamento de samples (phenotype data)
        - Anotações de probes
        - Metadados do experimento
        
        Args:
            series_matrix_file (str): Caminho do arquivo .gz
            
        Returns:
            tuple: (phenotype_df, probe_annotation_df, metadata)
        """
        print(f"\nParsando series_matrix: {series_matrix_file}...")
        
        try:
            if series_matrix_file.endswith('.gz'):
                with gzip.open(series_matrix_file, 'rt') as f:
                    content = f.read()
            else:
                with open(series_matrix_file, 'r') as f:
                    content = f.read()
            
            lines = content.split('\n')
            
            # Extrai seções
            metadata = {}
            phenotype_lines = []
            probe_lines = []
            data_lines = []
            current_section = None
            
            for line in lines:
                if line.startswith('!'):
                    # Metadados
                    if '=' in line:
                        key, val = line[1:].split('=', 1)
                        metadata[key.strip()] = val.strip()
                elif line.startswith('^'):
                    # Início de próxima seção
                    current_section = line[1:].strip()
                elif line.startswith('"'):
                    # Phenotype data
                    phenotype_lines.append(line)
                elif line.startswith('!') or line.startswith('#'):
                    pass  # Skip comentários
                elif line and not line.startswith('\n'):
                    data_lines.append(line)
            
            print(f"[OK] Metadados: {len(metadata)} itens")
            print(f"[OK] Linhas de dados: {len(data_lines)}")
            
            # Parse dados expressos
            if data_lines:
                # Primeira linha tem headers
                headers = data_lines[0].split('\t')
                data = []
                for line in data_lines[1:]:
                    values = line.split('\t')
                    data.append(values)
                
                expr_df = pd.DataFrame(data, columns=headers)
                print(f"[OK] Expression data: {expr_df.shape}")
                return metadata, expr_df
            
            else:
                print("[AVISO] Nenhuma linha de expressão encontrada")
                return metadata, None
        
        except Exception as e:
            print(f"[ERRO] Falha ao parsear series_matrix: {e}")
            return {}, None
    
    def process_with_pyaffy(self, cel_files, output_file=None):
        """
        Processa arquivos CEL com pyAffy (RMA real)
        
        REQUER: pip install pyAffy
        
        Args:
            cel_files (list): Lista de arquivos CEL
            output_file (str): Arquivo para salvar resultados normalizados
            
        Returns:
            pd.DataFrame: Dados normalizados pelo RMA
        """
        try:
            import affy
        except ImportError:
            print("[ERRO] pyAffy não instalado!")
            print("Instale com: pip install pyAffy")
            return None
        
        print(f"\n{'='*70}")
        print("PROCESSAMENTO RMA COM pyAFFY (Algoritmo Real)")
        print(f"{'='*70}")
        print(f"Processando {len(cel_files)} arquivos CEL...")
        
        try:
            # Carrega dados dos arquivos CEL
            data = affy.read_celfiles(cel_files)
            print(f"[OK] Dados carregados: {data.shape}")
            
            # Aplica RMA
            print("Aplicando normalização RMA...")
            expr = affy.rma(data)
            print(f"[OK] RMA aplicado")
            
            # Converte para DataFrame
            expr_df = pd.DataFrame(expr, index=data.rownames, columns=data.colnames)
            
            # Log2 (RMA já aplica log, mas verificamos)
            expr_df = np.log2(np.maximum(expr_df, 0.1))
            
            self.normalized_data = expr_df
            
            if output_file:
                expr_df.to_csv(output_file)
                print(f"[OK] Resultados salvos em: {output_file}")
            
            return expr_df
        
        except Exception as e:
            print(f"[ERRO] Falha no processamento RMA: {e}")
            return None
    
    def map_probes_to_genes(self, probe_expr_df, annotation_df):
        """
        Mapeia probe IDs para nomes de genes usando series_matrix
        Agrega múltiplos probes por gene (média)
        
        Args:
            probe_expr_df (pd.DataFrame): Expressão por probe (índice=Probe_ID)
            annotation_df (pd.DataFrame): Anotação (precisa ter colunas probe_id e gene_name)
            
        Returns:
            pd.DataFrame: Expressão agregada por gene
        """
        print(f"\n{'='*70}")
        print("MAPEAMENTO PROBE -> GENE")
        print(f"{'='*70}")
        
        print(f"Probes: {len(probe_expr_df)}")
        print(f"Linhas de anotação: {len(annotation_df)}")
        
        # Cria dicionário probe -> gene
        probe_map = {}
        
        # Tenta diferentes nomes de colunas
        probe_col = None
        gene_col = None
        
        for col in annotation_df.columns:
            if 'probe' in col.lower() or 'id' in col.lower():
                probe_col = col
            if 'gene' in col.lower() or 'symbol' in col.lower():
                gene_col = col
        
        if probe_col is None or gene_col is None:
            print(f"[AVISO] Colunas não encontradas. Colunas disponíveis: {annotation_df.columns.tolist()}")
            return probe_expr_df  # Retorna sem mapear
        
        print(f"Usando colunas: probe={probe_col}, gene={gene_col}")
        
        for _, row in annotation_df.iterrows():
            probe_id = str(row[probe_col])
            gene_name = str(row[gene_col])
            if gene_name != 'nan' and gene_name:
                probe_map[probe_id] = gene_name
        
        print(f"[OK] {len(probe_map)} probes mapeados para genes")
        
        # Agrega por gene (média)
        gene_expr = {}
        for probe_id, expr_values in probe_expr_df.iterrows():
            gene_name = probe_map.get(str(probe_id), str(probe_id))
            
            if gene_name not in gene_expr:
                gene_expr[gene_name] = []
            gene_expr[gene_name].append(expr_values.values)
        
        # Calcula média por gene
        gene_expr_df = pd.DataFrame({
            gene: np.mean(values, axis=0)
            for gene, values in gene_expr.items()
        }).T
        
        gene_expr_df.columns = probe_expr_df.columns
        
        print(f"[OK] Agregação completa: {len(gene_expr_df)} genes únicos")
        
        self.normalized_data = gene_expr_df
        return gene_expr_df
    
    def save_normalized(self, output_path):
        """Salva dados normalizados"""
        if self.normalized_data is not None:
            self.normalized_data.to_csv(output_path)
            print(f"[OK] Dados salvos em: {output_path}")
        else:
            print("[ERRO] Nenhum dado normalizado para salvar")


# ==============================================================================
# EXEMPLO DE USO
# ==============================================================================

if __name__ == "__main__":
    processor = GEORMAProcessor()
    
    # 1. Baixar dados (opcional, se não tiver)
    # tar_file = processor.download_geo_data("GSE5281")
    
    # 2. Extrair CEL files
    # cel_files = processor.extract_cel_files(tar_file)
    
    # 3. Parsear series_matrix
    metadata, expr_df = processor.parse_series_matrix("data/GSE5281_series_matrix.txt.gz")
    
    print("\n[INFO] Metadata samples:")
    for key, val in list(metadata.items())[:5]:
        print(f"  {key}: {val[:100]}")
    
    if expr_df is not None:
        print(f"\nExpression data shape: {expr_df.shape}")
        print(f"Primeiras colunas: {expr_df.columns[0:5].tolist()}")
        print(f"Primeiras linhas:")
        print(expr_df.iloc[:5, :3])
