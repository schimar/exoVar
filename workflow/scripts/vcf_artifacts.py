#!/usr/bin/env python3
"""
VCF Artifact Profiler - Calculate FFPE artifact metrics for QC
"""

import sys
import argparse
import numpy as np
from cyvcf2 import VCF
from collections import defaultdict


def parse_vcf(vcf_path):
    """Extract variant information from VCF"""
    vcf = VCF(vcf_path)

    data = {
        'substitutions': [],
        'vaf': [],
        'tlod': [],
        'depth': [],
        'qual': []
    }

    # Debug: check first variant for TLOD
    first_variant = True

    for variant in vcf:
        # Get substitution type
        ref = variant.REF
        alt = variant.ALT[0] if variant.ALT else ''

        if len(ref) == 1 and len(alt) == 1:
            sub_type = f"{ref}>{alt}"
            data['substitutions'].append(sub_type)
        else:
            data['substitutions'].append('INDEL')

        # Extract VAF
        vaf = np.nan
        format_af = variant.format('AF')
        if format_af is not None and len(format_af) > 0:
            try:
                af_val = format_af[0][0] if hasattr(format_af[0], '__len__') else format_af[0]
                if af_val is not None:
                    vaf = float(af_val)
            except (TypeError, ValueError, IndexError):
                pass

        if np.isnan(vaf):
            ad = variant.format('AD')
            if ad is not None and len(ad) > 0 and ad[0] is not None:
                try:
                    if hasattr(ad[0], '__len__') and len(ad[0]) >= 2:
                        ref_depth = int(ad[0][0]) if ad[0][0] is not None else 0
                        alt_depth = int(ad[0][1]) if ad[0][1] is not None else 0
                        total = ref_depth + alt_depth
                        vaf = alt_depth / total if total > 0 else np.nan
                except (TypeError, ValueError, IndexError):
                    pass

        data['vaf'].append(vaf)

        # Extract TLOD
        tlod = np.nan
        tlod_val = variant.INFO.get('TLOD')

        # Debug first variant
        if first_variant:
            import sys
            print(f"DEBUG: First variant TLOD raw value: {tlod_val}, type: {type(tlod_val)}", file=sys.stderr)
            first_variant = False

        if tlod_val is not None:
            try:
                if isinstance(tlod_val, (list, tuple, np.ndarray)):
                    tlod = float(tlod_val[0])
                else:
                    tlod = float(tlod_val)
            except (TypeError, ValueError, IndexError) as e:
                if first_variant:
                    print(f"DEBUG: Error extracting TLOD: {e}", file=sys.stderr)

        data['tlod'].append(tlod)

        # Extract depth
        dp = 0
        format_dp = variant.format('DP')
        if format_dp is not None and len(format_dp) > 0:
            try:
                dp = int(format_dp[0][0]) if hasattr(format_dp[0], '__len__') else int(format_dp[0])
            except (TypeError, ValueError, IndexError):
                pass
        if dp == 0 and 'DP' in variant.INFO:
            dp = variant.INFO.get('DP', 0)
        data['depth'].append(dp)

        # Extract QUAL
        qual = np.nan
        if variant.QUAL is not None:
            try:
                if not np.isnan(variant.QUAL):
                    qual = float(variant.QUAL)
            except (TypeError, ValueError):
                pass
        data['qual'].append(qual)

    return data


def calculate_metrics(data, sample_name):
    """Calculate summary metrics"""

    # Substitution counts
    sub_counts = defaultdict(int)
    snv_count = 0
    indel_count = 0

    for sub in data['substitutions']:
        if sub == 'INDEL':
            indel_count += 1
        else:
            snv_count += 1
            sub_counts[sub] += 1

    total_variants = len(data['substitutions'])

    # Artifact percentages
    ct_count = sub_counts.get('C>T', 0)
    ga_count = sub_counts.get('G>A', 0)
    artifact_count = ct_count + ga_count

    ct_ratio = ct_count / snv_count if snv_count > 0 else 0
    ga_ratio = ga_count / snv_count if snv_count > 0 else 0
    artifact_ratio = artifact_count / snv_count if snv_count > 0 else 0

    # VAF statistics
    vaf_clean = [v for v in data['vaf'] if not np.isnan(v)]
    vaf_mean = np.mean(vaf_clean) if vaf_clean else np.nan
    vaf_median = np.median(vaf_clean) if vaf_clean else np.nan
    vaf_std = np.std(vaf_clean) if vaf_clean else np.nan
    vaf_q25 = np.percentile(vaf_clean, 25) if vaf_clean else np.nan
    vaf_q75 = np.percentile(vaf_clean, 75) if vaf_clean else np.nan

    # Count variants in different VAF ranges
    vaf_0_05 = sum(1 for v in vaf_clean if v <= 0.05)
    vaf_05_10 = sum(1 for v in vaf_clean if 0.05 < v <= 0.10)
    vaf_10_20 = sum(1 for v in vaf_clean if 0.10 < v <= 0.20)
    vaf_20_plus = sum(1 for v in vaf_clean if v > 0.20)

    # Calculate artifact percentages at different VAF thresholds
    # For variants with VAF > 0.05
    vaf_gt_005 = [(v, s) for v, s in zip(data['vaf'], data['substitutions'])
                  if not np.isnan(v) and v > 0.05]
    snv_gt_005 = sum(1 for v, s in vaf_gt_005 if s != 'INDEL')
    ct_gt_005 = sum(1 for v, s in vaf_gt_005 if s == 'C>T')
    ga_gt_005 = sum(1 for v, s in vaf_gt_005 if s == 'G>A')
    artifact_ratio_gt_005 = (ct_gt_005 + ga_gt_005) / snv_gt_005 if snv_gt_005 > 0 else 0

    # For variants with VAF > 0.10
    vaf_gt_010 = [(v, s) for v, s in zip(data['vaf'], data['substitutions'])
                  if not np.isnan(v) and v > 0.10]
    snv_gt_010 = sum(1 for v, s in vaf_gt_010 if s != 'INDEL')
    ct_gt_010 = sum(1 for v, s in vaf_gt_010 if s == 'C>T')
    ga_gt_010 = sum(1 for v, s in vaf_gt_010 if s == 'G>A')
    artifact_ratio_gt_010 = (ct_gt_010 + ga_gt_010) / snv_gt_010 if snv_gt_010 > 0 else 0

    # TLOD statistics
    tlod_clean = [t for t in data['tlod'] if not np.isnan(t)]
    tlod_mean = np.mean(tlod_clean) if tlod_clean else np.nan
    tlod_median = np.median(tlod_clean) if tlod_clean else np.nan
    tlod_std = np.std(tlod_clean) if tlod_clean else np.nan
    tlod_min = np.min(tlod_clean) if tlod_clean else np.nan
    tlod_max = np.max(tlod_clean) if tlod_clean else np.nan

    # Depth statistics
    depth_clean = [d for d in data['depth'] if d > 0]
    depth_mean = np.mean(depth_clean) if depth_clean else np.nan
    depth_median = np.median(depth_clean) if depth_clean else np.nan
    depth_std = np.std(depth_clean) if depth_clean else np.nan

    # Quality statistics
    qual_clean = [q for q in data['qual'] if not np.isnan(q)]
    qual_mean = np.mean(qual_clean) if qual_clean else np.nan
    qual_median = np.median(qual_clean) if qual_clean else np.nan

    # Calculate Ti/Tv ratio
    transitions = sub_counts.get('A>G', 0) + sub_counts.get('G>A', 0) + \
                  sub_counts.get('C>T', 0) + sub_counts.get('T>C', 0)
    transversions = sub_counts.get('A>C', 0) + sub_counts.get('A>T', 0) + \
                    sub_counts.get('C>A', 0) + sub_counts.get('C>G', 0) + \
                    sub_counts.get('G>C', 0) + sub_counts.get('G>T', 0) + \
                    sub_counts.get('T>A', 0) + sub_counts.get('T>G', 0)
    ti_tv = transitions / transversions if transversions > 0 else np.nan

    # Compile metrics
    metrics = {
        'Sample': sample_name,
        'Total_Variants': total_variants,
        'SNVs': snv_count,
        'INDELs': indel_count,
        'C>T': ct_count,
        'G>A': ga_count,
        'C>T+G>A': artifact_count,
        'Artifact_Ratio': artifact_ratio,
        'Artifact_Ratio_VAF>0.05': artifact_ratio_gt_005,
        'Artifact_Ratio_VAF>0.10': artifact_ratio_gt_010,
        'C>T_Ratio': ct_ratio,
        'G>A_Ratio': ga_ratio,
        'Ti_Tv': ti_tv,
        'VAF_Mean': vaf_mean,
        'VAF_Median': vaf_median,
        'VAF_Std': vaf_std,
        'VAF_Q25': vaf_q25,
        'VAF_Q75': vaf_q75,
        'VAF_0-0.05': vaf_0_05,
        'VAF_0.05-0.10': vaf_05_10,
        'VAF_0.10-0.20': vaf_10_20,
        'VAF_>0.20': vaf_20_plus,
        'TLOD_Mean': tlod_mean,
        'TLOD_Median': tlod_median,
        'TLOD_Std': tlod_std,
        'TLOD_Min': tlod_min,
        'TLOD_Max': tlod_max,
        'Depth_Mean': depth_mean,
        'Depth_Median': depth_median,
        'Depth_Std': depth_std,
        'QUAL_Mean': qual_mean,
        'QUAL_Median': qual_median
    }

    # Add all substitution types
    for sub_type in ['A>C', 'A>G', 'A>T', 'C>A', 'C>G', 'C>T',
                     'G>A', 'G>C', 'G>T', 'T>A', 'T>C', 'T>G']:
        metrics[f'Sub_{sub_type}'] = sub_counts.get(sub_type, 0)

    return metrics


def print_table(metrics):
    """Print metrics as tab-separated table"""
    # Print header
    print('\t'.join(metrics.keys()))

    # Print values
    values = []
    for v in metrics.values():
        if isinstance(v, float):
            if np.isnan(v):
                values.append('NA')
            else:
                values.append(f'{v:.4f}')
        else:
            values.append(str(v))

    print('\t'.join(values))


def main():
    parser = argparse.ArgumentParser(
        description='Profile VCF for FFPE artifacts and quality metrics',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Example usage:
  python vcf_artifact_profiler.py -i sample.vcf -s sample1
  python vcf_artifact_profiler.py -i sample.vcf.gz -s sample1 > sample1_profile.tsv

Output columns include:
  - Variant counts (total, SNVs, INDELs)
  - Artifact metrics (C>T, G>A counts and percentages)
  - VAF statistics (mean, median, std, quartiles, range bins)
  - TLOD statistics (mean, median, std, min, max)
  - Depth statistics (mean, median, std)
  - Quality statistics
  - Ti/Tv ratio
  - Individual substitution counts
        """
    )

    parser.add_argument('-i', '--input', required=True,
                       help='Input VCF file (.vcf or .vcf.gz)')
    parser.add_argument('-s', '--sample-name', required=True,
                       help='Sample name for output')

    args = parser.parse_args()

    # Parse VCF
    data = parse_vcf(args.input)

    # Calculate metrics
    metrics = calculate_metrics(data, args.sample_name)

    # Print table
    print_table(metrics)


if __name__ == '__main__':
    main()
