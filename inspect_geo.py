import gzip

with gzip.open('data/GSE5281_series_matrix.txt.gz', 'rt') as f:
    lines = f.readlines()
    for i, line in enumerate(lines[:100]):
        print(f"{i}: {line.rstrip()}")
