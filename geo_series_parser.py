"""
Parser for NCBI GEO series_matrix.txt.gz files
Extracts expression matrix, sample metadata, and probe annotations
"""

import gzip
import pandas as pd
import re
from typing import Dict, List, Tuple
import traceback


def parse_series_matrix(file_path: str) -> Dict:
    """
    Parse a GEO series_matrix.txt.gz file
    
    Returns:
        Dict with keys:
        - 'expression': DataFrame (probes x samples)
        - 'metadata': Dict of sample metadata
        - 'phenotypes': List of sample phenotypes (if available)
        - 'sample_ids': List of GEO sample IDs (GSM...)
    """
    
    result = {
        'expression': None,
        'metadata': {},
        'phenotypes': [],
        'sample_ids': [],
        'probe_annotations': {}
    }
    
    try:
        with gzip.open(file_path, 'rt', encoding='utf-8', errors='replace') as f:
            lines = f.readlines()
        
        # Find matrix start
        matrix_start = None
        for i, line in enumerate(lines):
            if '!series_matrix_table_begin' in line:
                matrix_start = i + 1
                break
        
        if matrix_start is None:
            raise ValueError("Could not find !series_matrix_table_begin marker")
        
        print(f"[OK] Matriz de expressao comeca na linha {matrix_start}")
        
        # Parse header line (sample IDs)
        header_line = lines[matrix_start].strip()
        cols = header_line.split('\t')
        sample_ids = cols[1:]  # Skip "ID_REF"
        result['sample_ids'] = sample_ids
        print(f"[OK] {len(sample_ids)} amostras encontradas: {sample_ids[:3]}... {sample_ids[-3:]}")
        
        # Parse expression data
        expression_data = {}
        probe_count = 0
        
        for i in range(matrix_start + 1, len(lines)):
            line = lines[i].strip()
            if not line or line.startswith('!'):
                break
            
            parts = line.split('\t')
            if len(parts) != len(sample_ids) + 1:
                continue
            
            probe_id = parts[0]
            values = []
            
            for j in range(1, len(parts)):
                try:
                    val = float(parts[j])
                    values.append(val)
                except ValueError:
                    values.append(None)
            
            if all(v is not None for v in values):  # Only keep complete rows
                expression_data[probe_id] = values
                probe_count += 1
        
        print(f"[OK] {probe_count} probes com dados completos")
        
        # Create expression DataFrame
        result['expression'] = pd.DataFrame(
            expression_data, 
            index=sample_ids
        ).T  # Transpose: probes x samples
        
        print(f"[OK] Matrix shape: {result['expression'].shape}")
        
        # Parse metadata (lines starting with !)
        for line in lines[:matrix_start]:
            if not line.startswith('!'):
                continue
            
            line = line.strip()
            
            # Extract metadata key and values
            if line.startswith('!Sample_'):
                parts = line.split('\t')
                key = parts[0].replace('!', '')
                values = parts[1:]
                
                # Store per-sample metadata
                for sample_id, value in zip(sample_ids, values):
                    if sample_id not in result['metadata']:
                        result['metadata'][sample_id] = {}
                    result['metadata'][sample_id][key] = value.strip('"')
        
        print(f"[OK] {len(result['metadata'])} amostras com metadados")
        
        # Extract phenotype information if available
        phenotypes = set()
        for sample_id in sample_ids:
            if sample_id in result['metadata']:
                # Look for disease, condition, treatment, group, phenotype fields
                meta = result['metadata'][sample_id]
                for key in ['Sample_characteristics_ch1', 'Sample_characteristics_ch2', 
                           'Sample_source_name_ch1', 'Sample_title']:
                    if key in meta:
                        phenotypes.add(meta[key])
        
        result['phenotypes'] = sorted(list(phenotypes))[:10]  # Limit to 10
        if result['phenotypes']:
            print(f"[OK] Feotipos detectados: {result['phenotypes']}")
        
        return result
    
    except Exception as e:
        print(f"[ERRO] Falha ao parsear series_matrix: {str(e)}")
        traceback.print_exc()
        return result


def load_geo_dataset(file_path: str, sample_indices: List[int] = None) -> pd.DataFrame:
    """
    Load GEO series_matrix and optionally select subset of samples
    
    Args:
        file_path: Path to .txt.gz file
        sample_indices: List of column indices to keep (default: all)
    
    Returns:
        Expression matrix (probes x samples)
    """
    
    parsed = parse_series_matrix(file_path)
    expr = parsed['expression']
    
    if sample_indices is not None:
        sample_ids = parsed['sample_ids']
        selected = [sample_ids[i] for i in sample_indices if i < len(sample_ids)]
        expr = expr[selected]
        print(f"[OK] {len(selected)} amostras selecionadas")
    
    return expr


def get_sample_info(file_path: str) -> pd.DataFrame:
    """Returns DataFrame with sample metadata"""
    
    parsed = parse_series_matrix(file_path)
    
    if not parsed['metadata']:
        return pd.DataFrame()
    
    rows = []
    for sample_id in parsed['sample_ids']:
        if sample_id in parsed['metadata']:
            row = {'Sample_ID': sample_id}
            row.update(parsed['metadata'][sample_id])
            rows.append(row)
    
    return pd.DataFrame(rows)


if __name__ == '__main__':
    # Test: Parse GSE5281
    import sys
    
    file_path = 'data/GSE5281_series_matrix.txt.gz'
    
    print("\n=== TESTANDO PARSER GEO ===\n")
    
    result = parse_series_matrix(file_path)
    
    print(f"\nExpression matrix shape: {result['expression'].shape}")
    print(f"Expression matrix sample:\n{result['expression'].iloc[:3, :3]}")
    
    if result['sample_ids']:
        print(f"\nPrimeiras 3 amostras: {result['sample_ids'][:3]}")
        print(f"Ultimas 3 amostras: {result['sample_ids'][-3:]}")
    
    print(f"\nPrimeira amostra metadados:")
    if result['sample_ids'] and result['sample_ids'][0] in result['metadata']:
        meta = result['metadata'][result['sample_ids'][0]]
        for k, v in list(meta.items())[:5]:
            print(f"  {k}: {v}")
    
    print(f"\nFeotipos: {result['phenotypes'][:3] if result['phenotypes'] else 'Nenhum'}")
    
    # Test subsetting
    print("\n\n=== TESTANDO SUBSET ===\n")
    subset = load_geo_dataset(file_path, sample_indices=[0, 1, 2, 70, 71, 72])
    print(f"Subset shape: {subset.shape}")
    print(f"Subset columns: {list(subset.columns)}")
