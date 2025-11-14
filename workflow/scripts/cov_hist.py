import argparse
import logging
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

def extract_depths(file_path):
    """Extract last column values using NumPy only (super fast)."""
    try:
        data = np.loadtxt(file_path, dtype=np.int32, usecols=(-1,))
        logging.info(f"Loaded {len(data)} depth values using NumPy.")
        return data
    except Exception as e:
        logging.error(f"Failed to load file with NumPy: {e}")
        exit(1)

def calculate_metrics(depths):
    """Calculate coverage metrics for the target region."""
    # Calculate zero coverage proportion and coverage breadth
    zero_proportion = np.sum(depths == 0) / len(depths)
    coverage_breadth = 1.0 - zero_proportion  # % of bases with >0 coverage

    # Only calculate evenness if we have covered bases
    if coverage_breadth > 0:
        # Calculate mean depth of covered regions
        covered_depths = depths[depths > 0]
        mean_depth = np.mean(covered_depths)

        # Calculate evenness score (as per Nature paper)
        # Proportion of target bases with coverage above 0.2x mean / proportion of target bases with coverage above 0
        threshold = 0.2 * mean_depth
        bases_above_threshold = np.sum(depths >= threshold)
        bases_above_zero = np.sum(depths > 0)
        evenness_score = bases_above_threshold / bases_above_zero

        # Calculate target capture efficiency (simplified as mean depth / total reads)
        # This is a placeholder - actual calculation would require total read count
        # In this simplified version, we'll just report the percentage of bases with >10x coverage
        target_capture_efficiency = np.sum(depths >= 10) / len(depths)
    else:
        mean_depth = 0
        evenness_score = 0
        target_capture_efficiency = 0

    return coverage_breadth, evenness_score, mean_depth, target_capture_efficiency

def plot_histogram(depths, bins, output_file, logy, density, smooth):
    """Plot histogram with an optional KDE smoothing curve."""
    plt.figure(figsize=(10, 6))

    # Calculate metrics
    coverage_breadth, evenness_score, mean_depth, target_capture_efficiency = calculate_metrics(depths)

    # Histogram
    counts, bin_edges = np.histogram(depths, bins=bins, density=density)
    plt.step(bin_edges[:-1], counts, where="mid", color="blue", linewidth=1.5, label="Histogram")

    # KDE Smoothing (if enabled)
    if smooth:
        sns.kdeplot(depths, bw_adjust=0.5, fill=True, color="red", alpha=0.3, label="Smoothed KDE")
        logging.info("Added KDE smoothing.")

    # Add metrics text to the upper right
    metrics_text = (f"Coverage breadth (target bases > 0x) : {coverage_breadth:.2%}\n"
                   f"Evenness score (>= 0.2x): {evenness_score:.3f}\n"
                   f"Mean depth: {mean_depth:.1f}x\n"
                   f"Target bases >10x: {target_capture_efficiency:.2%}")

    # Position text in upper right with some padding
    plt.text(0.95, 0.95, metrics_text,
             transform=plt.gca().transAxes,
             verticalalignment='top',
             horizontalalignment='right',
             bbox=dict(facecolor='white', alpha=0.7, edgecolor='gray', boxstyle='round,pad=0.5'))

    plt.xlabel("Coverage Depth (Number of Reads)")
    plt.ylabel("Proportion of Positions" if density else "Number of Positions (Bases)")
    plt.title("Histogram of Coverage Depth across exome target (35 Mb)")
    plt.legend()
    plt.grid(axis="y", linestyle="--", alpha=0.7)

    if logy:
        plt.yscale("log")
        logging.info("Using logarithmic scale for Y-axis.")

    # Save or show plot
    if output_file:
        plt.savefig(output_file, dpi=300, bbox_inches="tight")
        logging.info(f"Histogram saved as {output_file}.")
    else:
        plt.show()

def parse_arguments():
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(description="Generate a smoothed histogram from 'bedtools coverage' output.")
    parser.add_argument("input_file", help="Path to the bedtools coverage output file.")
    parser.add_argument("--output", type=str, default=None, help="Path to save the histogram as a PNG file.")
    parser.add_argument("--bins", type=int, default=50, help="Number of bins in the histogram (default: 50).")
    parser.add_argument("--logy", action="store_true", help="Use a logarithmic scale for the Y-axis.")
    parser.add_argument("--density", action="store_true", help="Show density instead of counts.")
    parser.add_argument("--smooth", action="store_true", help="Enable KDE smoothing.")
    return parser.parse_args()

def main():
    """Main function."""
    args = parse_arguments()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s")
    logging.info("Starting histogram generation...")

    depths = extract_depths(args.input_file)
    if depths.size == 0:
        logging.warning("No depth values found. Exiting.")
        exit(1)

    plot_histogram(depths, args.bins, args.output, args.logy, args.density, args.smooth)
    logging.info("Histogram generation completed.")

if __name__ == "__main__":
    main()
