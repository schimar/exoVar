import numpy as np
import pandas as pd
import argparse
import logging
from pathlib import Path

class HRDScoreCalculator:
    def __init__(self, min_segment_size=15000000, logger=None):
        """
        Initialize HRD score calculator

        Parameters:
        min_segment_size (int): Minimum segment size in base pairs (default: 15Mb)
        logger (logging.Logger): Logger instance
        """
        self.min_segment_size = min_segment_size
        self.logger = logger or logging.getLogger(__name__)

    def process_cnvkit_calls(self, segments_df):
        """
        Process CNVkit call data into required format
        """
        self.logger.info(f"Processing CNVkit calls data with {len(segments_df)} segments")

        # CNVkit call output has 'cn' (total copy number) and 'cn1' (minor allele) columns
        segments_df = segments_df.rename(columns={
            'cn': 'total_cn',
            'cn1': 'minor_cn'
        })

        # Clean chromosome names
        segments_df['chromosome'] = segments_df['chromosome'].str.replace('chr', '')

        # Remove any segments with too few probes
        if 'probes' in segments_df.columns:
            original_len = len(segments_df)
            segments_df = segments_df[segments_df['probes'] >= 3]
            filtered_count = original_len - len(segments_df)
            if filtered_count > 0:
                self.logger.info(f"Filtered out {filtered_count} segments with fewer than 3 probes")

        self.logger.debug(f"Processed data summary:\n"
                         f"Number of chromosomes: {len(segments_df['chromosome'].unique())}\n"
                         f"Total segments: {len(segments_df)}")

        return segments_df

    def calculate_tai(self, segments_df):
        """
        Calculate Telomeric Allelic Imbalance score
        """
        self.logger.info("Calculating TAI score")
        tai_count = 0

        for chrom in segments_df['chromosome'].unique():
            chrom_segs = segments_df[segments_df['chromosome'] == chrom].sort_values('start')
            self.logger.debug(f"Processing chromosome {chrom} with {len(chrom_segs)} segments")

            # Check first and last segments of each chromosome
            for idx in [0, -1]:
                if len(chrom_segs) > abs(idx):
                    segment = chrom_segs.iloc[idx]
                    if (segment['total_cn'] >= 2 and segment['minor_cn'] == 1):
                        tai_count += 1
                        self.logger.debug(f"Found TAI at {chrom} {'start' if idx == 0 else 'end'}")

        self.logger.info(f"Final TAI score: {tai_count}")
        return tai_count

    def calculate_lst(self, segments_df):
        """
        Calculate Large-scale State Transitions score
        """
        self.logger.info("Calculating LST score")
        lst_count = 0

        for chrom in segments_df['chromosome'].unique():
            chrom_segs = segments_df[segments_df['chromosome'] == chrom].sort_values('start')
            self.logger.debug(f"Processing chromosome {chrom} with {len(chrom_segs)} segments")

            if len(chrom_segs) < 2:
                self.logger.debug(f"Skipping chromosome {chrom} - insufficient segments")
                continue

            for i in range(len(chrom_segs) - 1):
                current_seg = chrom_segs.iloc[i]
                next_seg = chrom_segs.iloc[i + 1]

                current_size = current_seg['end'] - current_seg['start']
                next_size = next_seg['end'] - next_seg['start']

                if (current_size >= self.min_segment_size and next_size >= self.min_segment_size):
                    cn_diff = abs(current_seg['total_cn'] - next_seg['total_cn'])
                    if cn_diff >= 2:
                        lst_count += 1
                        self.logger.debug(
                            f"Found LST on {chrom} at position {current_seg['end']} "
                            f"(CN change: {current_seg['total_cn']} -> {next_seg['total_cn']})"
                        )

        self.logger.info(f"Final LST score: {lst_count}")
        return lst_count

    def calculate_loh(self, segments_df, min_loh_size=15000000):
        """
        Calculate Loss of Heterozygosity score
        """
        self.logger.info("Calculating LOH score")
        loh_count = 0

        for chrom in segments_df['chromosome'].unique():
            chrom_segs = segments_df[segments_df['chromosome'] == chrom].sort_values('start')
            self.logger.debug(f"Processing chromosome {chrom} with {len(chrom_segs)} segments")

            current_loh_start = None

            for idx, segment in chrom_segs.iterrows():
                if segment['minor_cn'] == 0:
                    if current_loh_start is None:
                        current_loh_start = segment['start']
                        self.logger.debug(f"Started potential LOH region at {chrom}:{current_loh_start}")
                else:
                    if current_loh_start is not None:
                        loh_size = segment['start'] - current_loh_start
                        if loh_size >= min_loh_size:
                            loh_count += 1
                            self.logger.debug(f"Found LOH region on {chrom} of size {loh_size:,}bp")
                        current_loh_start = None

            # Check if last segment extends to chromosome end
            if current_loh_start is not None:
                last_segment = chrom_segs.iloc[-1]
                loh_size = last_segment['end'] - current_loh_start
                if loh_size >= min_loh_size:
                    loh_count += 1
                    self.logger.debug(f"Found LOH region at {chrom} end of size {loh_size:,}bp")

        self.logger.info(f"Final LOH score: {loh_count}")
        return loh_count

    def calculate_hrd_score(self, segments_df):
        """
        Calculate total HRD score
        """
        self.logger.info("Starting HRD score calculation")

        processed_df = self.process_cnvkit_calls(segments_df)

        tai_score = self.calculate_tai(processed_df)
        lst_score = self.calculate_lst(processed_df)
        loh_score = self.calculate_loh(processed_df)

        total_score = tai_score + lst_score + loh_score

        self.logger.info(f"Completed HRD score calculation. Total score: {total_score}")

        return {
            'tai_score': tai_score,
            'lst_score': lst_score,
            'loh_score': loh_score,
            'total_hrd_score': total_score
        }

def setup_logging(log_file=None, log_level=logging.INFO):
    """Set up logging configuration"""
    logger = logging.getLogger('HRDCalculator')
    # Clear any existing handlers
    logger.handlers = []
    # Set to lowest level to catch everything
    logger.setLevel(logging.DEBUG)

    # Create formatters
    detailed_formatter = logging.Formatter(
        '%(asctime)s - %(name)s - %(levelname)s - %(message)s'
    )
    simple_formatter = logging.Formatter('%(levelname)s - %(message)s')

    # Console handler with user-specified level
    console_handler = logging.StreamHandler()
    console_handler.setLevel(log_level)
    console_handler.setFormatter(simple_formatter)
    logger.addHandler(console_handler)

    # File handler always at DEBUG level if log_file specified
    if log_file:
        file_handler = logging.FileHandler(log_file)
        file_handler.setLevel(logging.DEBUG)  # Always capture everything in file
        file_handler.setFormatter(detailed_formatter)
        logger.addHandler(file_handler)

    return logger

def main():
    parser = argparse.ArgumentParser(description='Calculate HRD scores from CNVkit call data')
    parser.add_argument('input_file', help='Path to CNVkit call output file')
    parser.add_argument('--output', '-o', help='Path to output file (optional)')
    parser.add_argument('--sample-name', '-s', help='Sample name (default: derived from input filename)')
    parser.add_argument('--log-file', help='Path to log file (optional)')
    parser.add_argument('--verbose', '-v', action='store_true', help='Enable verbose output')
    parser.add_argument('--quiet', '-q', action='store_true', help='Suppress all console output except errors')
    parser.add_argument('--min-segment-size', type=int, default=15000000,
                      help='Minimum segment size in base pairs (default: 15Mb)')

    args = parser.parse_args()

    try:
        # Determine log level
        if args.quiet:
            console_level = logging.ERROR
        elif args.verbose:
            console_level = logging.DEBUG
        else:
            console_level = logging.INFO

        logger = setup_logging(args.log_file, console_level)

        # Determine sample name
        if args.sample_name:
            sample_name = args.sample_name
        else:
            # Extract from input filename
            sample_name = Path(args.input_file).stem
            # Remove common suffixes
            for suffix in ['.call', '.cns', '.cnv']:
                sample_name = sample_name.replace(suffix, '')

        logger.info(f"Processing sample: {sample_name}")

        # Read CNVkit call data
        segments_df = pd.read_table(args.input_file)

        # Initialize calculator and get scores
        calculator = HRDScoreCalculator(min_segment_size=args.min_segment_size, logger=logger)
        scores = calculator.calculate_hrd_score(segments_df)

        # Create output in tabular format
        header = "#sample\thrd\ttai\tlst\tloh"
        result_line = f"{sample_name}\t{scores['total_hrd_score']}\t{scores['tai_score']}\t{scores['lst_score']}\t{scores['loh_score']}"
        output_str = f"{header}\n{result_line}"

        # Write or print results
        if args.output:
            with open(args.output, 'w') as f:
                f.write(output_str + '\n')
            logger.info(f"Results written to {args.output}")
        else:
            print(output_str)

    except Exception as e:
        logger.error(f"Error during execution: {str(e)}", exc_info=True)
        return 1

    return 0

if __name__ == "__main__":
    exit(main())
