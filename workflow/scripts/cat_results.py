import numpy as np
import pandas as pd
import argparse
import logging
import re
from pathlib import Path

def setup_logging(args):
    """Configure logging based on verbosity arguments."""
    if args.quiet:
        level = logging.ERROR
    elif args.verbose:
        level = logging.DEBUG
    else:
        level = logging.INFO

    logging.basicConfig(
        format='%(asctime)s - %(levelname)s - %(message)s',
        level=level
    )

def parse_tmb_file(filepath):
    """Parse TMB output file that's already been processed into a table."""
    try:
        # Read the TMB data
        df = pd.read_csv(filepath, sep='\t')
        logging.debug(f"Initial TMB data shape: {df.shape}")
        logging.debug(f"Initial columns: {df.columns.tolist()}")
        logging.debug(f"First few rows:\n{df.head()}")

        # Extract HRD rows (rows where TMB columns are not empty)
        hrd_rows = df[df['total_variants'].notna()]
        #print(hrd_rows)
        # Extract TMB rows
        tmb_rows = df   #[df['sample'].str]
        #print(tmb_rows)

        # Create mapping of TMB values to samples
        tmb_values = {}
        for i, tmb_row in enumerate(tmb_rows.itertuples()):
            sample = tmb_row.sample
            tmb_values[sample] = {
                'total_variants': tmb_row.total_variants,
                'filtered_variants': tmb_row.filtered_variants,
                'effective_genome_size': tmb_row.effective_genome_size,
                'tmb': tmb_row.tmb
            }

        # Create final DataFrame
        result = pd.DataFrame.from_dict(tmb_values, orient='index')
        result.reset_index(inplace=True)
        result.rename(columns={'index': 'sample'}, inplace=True)

        logging.debug(f"Final TMB data shape: {result.shape}")
        return result

    except Exception as e:
        logging.error(f"Error reading TMB file {filepath}: {str(e)}")
        raise  # Re-raise the exception for debugging

def parse_hrd_file(filepath):
    """Parse HRD output file and return as DataFrame."""
    try:
        # Read the HRD data
        df = pd.read_csv(filepath, sep='\t')

        # Filter out comment rows and empty rows
        df = df[~df['sample'].str.startswith('#', na=False)]
        df = df.dropna(how='all')

        # Convert numeric columns
        numeric_cols = ['hrd', 'tai', 'lst', 'loh']
        for col in numeric_cols:
            if col in df.columns:
                df[col] = pd.to_numeric(df[col], errors='coerce')

        logging.debug(f"HRD data shape: {df.shape}")
        return df

    except Exception as e:
        logging.error(f"Error parsing HRD file {filepath}: {str(e)}")
        return None

def main():
    parser = argparse.ArgumentParser(description='Combine results for tumor analyses')
    parser.add_argument('--hrd_file', help='Path to HRD output file')
    parser.add_argument('--tmb_file', help='Path to TMB output file')
    parser.add_argument('--output', '-o', help='Path to output file')
    parser.add_argument('--verbose', '-v', action='store_true', help='Enable verbose output')
    parser.add_argument('--quiet', '-q', action='store_true', help='Suppress all console output except errors')
    args = parser.parse_args()

    # Setup logging
    setup_logging(args)

    try:
        # Parse TMB file
        tmb_df = parse_tmb_file(args.tmb_file)
        if tmb_df is None or tmb_df.empty:
            logging.error("Failed to process TMB file or file is empty")
            return 1

        # Parse HRD file
        hrd_df = parse_hrd_file(args.hrd_file)
        if hrd_df is None or hrd_df.empty:
            logging.error("Failed to process HRD file or file is empty")
            return 1

        # Merge results
        result = pd.merge(hrd_df, tmb_df, on='sample', how='outer')

        # Reorder columns for clarity
        column_order = ['sample', 'total_variants', 'filtered_variants',
                       'effective_genome_size', 'tmb', 'hrd', 'tai', 'lst', 'loh']

        # Ensure all columns exist
        for col in column_order:
            if col not in result.columns:
                result[col] = None

        result = result[column_order]

        # Write output
        result.to_csv(args.output, sep='\t', index=False)
        logging.info(f"Successfully wrote combined results to {args.output}")

    except Exception as e:
        logging.error(f"Error in processing: {str(e)}")
        return 1

    return 0

if __name__ == "__main__":
    exit(main())
