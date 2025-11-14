# scripts/process_tmb.py
import pandas as pd
import sys
import re
from pathlib import Path

def parse_tmb_file(filepath):
    """Parse single TMB output file and extract relevant metrics."""
    metrics = {}
    with open(filepath, 'r') as f:
        content = f.read()

        # Extract sample name from filepath
        sample = Path(filepath).parent.parent.name#.stem
        metrics['sample'] = sample

        # Extract key metrics using regex
        total_variants = re.search(r'Total number of variants= (\d+)', content)
        variants_after = re.search(r'Variants after filters= (\d+)', content)
        genome_size = re.search(r'Effective Genome Size= (\d+)', content)
        tmb = re.search(r'TMB= ([\d.]+)', content)

        metrics['total_variants'] = int(total_variants.group(1)) if total_variants else None
        metrics['filtered_variants'] = int(variants_after.group(1)) if variants_after else None
        metrics['effective_genome_size'] = int(genome_size.group(1)) if genome_size else None
        metrics['tmb'] = float(tmb.group(1)) if tmb else None

    return metrics

def main():
    # Get list of TMB files from command line
    tmb_files = sys.argv[1:-1]  # All arguments except the last one are input files
    output_file = sys.argv[-1]   # Last argument is output file

    # Process each TMB file
    results = []
    for tmb_file in tmb_files:
        metrics = parse_tmb_file(tmb_file)
        results.append(metrics)

    # Convert to DataFrame and save
    df = pd.DataFrame(results)
    df.to_csv(output_file, sep='\t', index=False)

if __name__ == "__main__":
    main()
