"""
Analyze GSE5281 sample groups
Extract phenotype/condition information
"""

from geo_series_parser import parse_series_matrix
import pandas as pd

file_path = 'data/GSE5281_series_matrix.txt.gz'
parsed = parse_series_matrix(file_path)

print("\n=== ANALISE DE GRUPOS GSE5281 ===\n")

# Extract titles
titles = {}
for sample_id in parsed['sample_ids']:
    if sample_id in parsed['metadata']:
        title = parsed['metadata'][sample_id].get('Sample_title', 'Unknown')
        titles[sample_id] = title

# Group by title pattern
control_samples = []
ad_samples = []
other_samples = []

for sample_id, title in titles.items():
    title_lower = title.lower()
    
    if 'control' in title_lower or 'ec control' in title_lower:
        control_samples.append((sample_id, title))
    elif 'affected' in title_lower or 'disease' in title_lower or 'ad ' in title_lower:
        ad_samples.append((sample_id, title))
    else:
        other_samples.append((sample_id, title))

print(f"Control samples: {len(control_samples)}")
for sid, title in control_samples[:5]:
    print(f"  {sid}: {title}")

print(f"\nAlzheimer samples: {len(ad_samples)}")
for sid, title in ad_samples[:5]:
    print(f"  {sid}: {title}")

print(f"\nOther samples: {len(other_samples)}")
for sid, title in other_samples[:5]:
    print(f"  {sid}: {title}")

# Show unique titles
print(f"\n\nUnique titles (first 20):")
unique_titles = set(titles.values())
for title in sorted(list(unique_titles))[:20]:
    count = sum(1 for t in titles.values() if t == title)
    print(f"  [{count}x] {title}")
