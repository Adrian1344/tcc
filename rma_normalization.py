import pandas as pd
import numpy as np
from scipy import stats
import warnings
warnings.filterwarnings('ignore')


class RMANormalization:
    """
    Implementa o algoritmo RMA (Robust Multi-array Average)
    para normalização de dados de microarray
    """
    
    def __init__(self):
        self.raw_data = None
        self.normalized_data = None
        self.pm_data = None  # Perfect Match probes
        self.mm_data = None  # Mismatch probes
    
    def background_correct(self, data, method='rma'):
        """
        Correção de background usando RMA
        
        Args:
            data (pd.DataFrame): Dados brutos
            method (str): Método de correção ('rma', 'none')
            
        Returns:
            pd.DataFrame: Dados com background corrigido
        """
        print(f"Aplicando correção de background ({method})...")
        
        if method == 'rma':
            # RMA background: assume distribuição normal + exponencial
            # Para cada probe (linha), calcula estatísticas
            corrected = data.copy()
            
            for idx in data.index:
                values = data.loc[idx].values.astype(float)
                # Remove NaN
                values = values[~np.isnan(values)]
                
                if len(values) > 0:
                    # Estima parâmetros da distribuição
                    mean_val = np.mean(values)
                    std_val = np.std(values)
                    
                    # RMA background: log-normal background model
                    # Calcula o sinal background esperado
                    if mean_val > 0 and std_val > 0:
                        # Aplica transformação log com offset pequeno
                        corrected.loc[idx] = np.maximum(
                            values - (mean_val * 0.15),  # Remove 15% como background
                            0.1  # Valor mínimo para evitar log(0)
                        )
            
            print(f"[OK] Background corrigido")
            return corrected
        else:
            return data
    
    def log_transform(self, data, base=2):
        """
        Transforma dados para escala logarítmica
        
        Args:
            data (pd.DataFrame): Dados brutos (intensidades)
            base (int): Base do logaritmo (2, e, ou 10)
            
        Returns:
            pd.DataFrame: Dados em escala log
        """
        print(f"Aplicando transformacao logaritmica (base {base})...")
        
        log_data = data.copy()
        
        for col in log_data.columns:
            values = log_data[col].values.astype(float)
            # Adiciona pequeno offset para evitar log(0)
            values = np.maximum(values, 0.1)
            if base == 2:
                log_data[col] = np.log2(values)
            elif base == 'e':
                log_data[col] = np.log(values)
            else:  # base 10
                log_data[col] = np.log10(values)
        
        print(f"[OK] Transformacao logaritmica aplicada")
        return log_data
    
    def quantile_normalize(self, data):
        """
        Quantile normalization para remover variações técnicas
        entre arrays
        
        Args:
            data (pd.DataFrame): Dados brutos
            
        Returns:
            pd.DataFrame: Dados normalizados
        """
        print("Aplicando quantile normalization...")
        
        # Cria cópia dos dados
        df = data.copy()
        
        # Ordena valores em cada coluna
        sorted_data = np.sort(df.values, axis=0)
        
        # Calcula média das fileiras ordenadas
        sorted_data_mean = np.mean(sorted_data, axis=1)
        
        # Reconstrói os dados com médias
        normalized_data = np.empty_like(df.values)
        
        for i in range(df.shape[1]):
            # Obtém ranking dos valores originais
            rank = np.argsort(np.argsort(df.iloc[:, i].values))
            # Substitui pelos valores normalizados
            normalized_data[rank, i] = sorted_data_mean
        
        result = pd.DataFrame(
            normalized_data,
            index=df.index,
            columns=df.columns
        )
        
        print(f"[OK] Quantile normalization aplicada")
        return result
    
    def median_polish(self, data, max_iter=10):
        """
        Median Polish para remover efeitos de probe e array
        
        Args:
            data (pd.DataFrame): Dados em escala log
            max_iter (int): Máximo de iterações
            
        Returns:
            pd.DataFrame: Dados após median polish
        """
        print(f"Aplicando median polish ({max_iter} iterações)...")
        
        values = data.values.astype(float).copy()
        n_probes, n_arrays = values.shape
        
        # Inicializa com a mediana global
        grand_mean = np.nanmedian(values)
        
        # Arrays e probe effects
        array_effects = np.zeros(n_arrays)
        probe_effects = np.zeros(n_probes)
        
        # Iterações
        for iteration in range(max_iter):
            # Calcula resíduos
            residuals = values - (grand_mean + probe_effects[:, np.newaxis] + 
                                 array_effects[np.newaxis, :])
            
            # Atualiza array effects (mediana por coluna)
            for j in range(n_arrays):
                col_residuals = residuals[:, j]
                col_median = np.nanmedian(col_residuals)
                array_effects[j] += col_median
            
            # Atualiza probe effects (mediana por linha)
            for i in range(n_probes):
                row_residuals = residuals[i, :]
                row_median = np.nanmedian(row_residuals)
                probe_effects[i] += row_median
            
            # Atualiza grand mean
            all_residuals = residuals - (probe_effects[:, np.newaxis] + 
                                        array_effects[np.newaxis, :])
            grand_mean_update = np.nanmedian(all_residuals)
            grand_mean += grand_mean_update
        
        # Reconstrói dados normalizados
        normalized = grand_mean + probe_effects[:, np.newaxis] + array_effects[np.newaxis, :]
        
        result = pd.DataFrame(
            normalized,
            index=data.index,
            columns=data.columns
        )
        
        print(f"[OK] Median polish aplicado")
        return result
    
    def normalize_rma(self, data, steps=['background', 'quantile', 'log', 'median_polish']):
        """
        Aplica pipeline completo de normalização RMA
        
        Args:
            data (pd.DataFrame): Dados brutos de intensidade
            steps (list): Etapas a aplicar em ordem
            
        Returns:
            pd.DataFrame: Dados normalizados
        """
        print("="*70)
        print("NORMALIZACAO RMA (Robust Multi-array Average)")
        print("="*70)
        print(f"Dimensoes iniciais: {data.shape}")
        print(f"Etapas: {' -> '.join(steps)}\n")
        
        self.raw_data = data.copy()
        current_data = data.copy()
        
        # Aplica etapas na ordem especificada
        for step in steps:
            if step == 'background':
                current_data = self.background_correct(current_data, method='rma')
            elif step == 'quantile':
                current_data = self.quantile_normalize(current_data)
            elif step == 'log':
                current_data = self.log_transform(current_data, base=2)
            elif step == 'median_polish':
                current_data = self.median_polish(current_data)
            else:
                print(f"⚠️  Etapa desconhecida: {step}")
        
        self.normalized_data = current_data
        
        print("\n" + "="*70)
        print("NORMALIZAÇÃO CONCLUÍDA")
        print("="*70)
        print(f"Dimensões finais: {self.normalized_data.shape}")
        print(f"\nEstatísticas dos dados normalizados:")
        print(self.normalized_data.describe().round(2))
        
        return self.normalized_data
    
    def compare_before_after(self):
        """Compara dados brutos vs normalizados"""
        if self.raw_data is None or self.normalized_data is None:
            print("Erro: Execute normalize_rma() primeiro")
            return None
        
        print("\n" + "="*70)
        print("COMPARAÇÃO: ANTES vs DEPOIS DA NORMALIZAÇÃO")
        print("="*70)
        
        print("\n📊 DADOS BRUTOS:")
        print(self.raw_data.describe().round(2))
        
        print("\n📊 DADOS NORMALIZADOS:")
        print(self.normalized_data.describe().round(2))
        
        # Calcula variância entre arrays
        raw_var = self.raw_data.var(axis=1).mean()
        norm_var = self.normalized_data.var(axis=1).mean()
        
        print(f"\n[INFO] Variancia media entre amostras:")
        print(f"  Brutos:      {raw_var:.4f}")
        print(f"  Normalizados: {norm_var:.4f}")
        print(f"  Redução:     {((raw_var - norm_var) / raw_var * 100):.1f}%")
    
    def save_normalized(self, output_path):
        """Salva dados normalizados em arquivo"""
        if self.normalized_data is None:
            print("Erro: Nenhum dado normalizado. Execute normalize_rma() primeiro.")
            return False
        
        self.normalized_data.to_csv(output_path)
        print(f"\n✅ Dados normalizados salvos em: {output_path}")
        return True


# Exemplo de uso
if __name__ == "__main__":
    from microarray_reader import MicroarrayReader
    
    # Lê dados
    print("TESTE: Normalização RMA")
    print("="*70 + "\n")
    
    reader = MicroarrayReader()
    data = reader.read_csv("data/microarray_sample.txt", sep='\t')
    
    if data is not None:
        # Aplica RMA
        rma = RMANormalization()
        normalized = rma.normalize_rma(data)
        
        # Compara
        rma.compare_before_after()
        
        # Salva resultado
        rma.save_normalized("data/microarray_rma_normalized.csv")
