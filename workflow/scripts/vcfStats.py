#!/usr/bin/env python3
"""
VCF Artifact Profiler - Calculate FFPE artifact metrics and FilterMutectCalls stats for QC
"""

import sys
import argparse
import numpy as np
import pandas as pd
from cyvcf2 import VCF
from collections import defaultdict, Counter


def parse_vcf(vcf_path):
    """Extract variant information from VCF"""
    vcf = VCF(vcf_path)

    data = {
        'substitutions': [],
        'vaf': [],
        'tlod': [],
        'depth': [],
        'qual': [],
        'filters': [],
        'pass_substitutions': [],
        'pass_vaf': []
    }

    for variant in vcf:
        # Get substitution type
        ref = variant.REF
        alt = variant.ALT[0] if variant.ALT else ''

        if len(ref) == 1 and len(alt) == 1:
            sub_type = f"{ref}>{alt}"
            data['substitutions'].append(sub_type)
        else:
            data['substitutions'].append('INDEL')
            sub_type = 'INDEL'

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
                        if total > 0:
                            vaf = alt_depth / total
                except (TypeError, ValueError, IndexError):
                    pass

        if not np.isnan(vaf):
            data['vaf'].append(vaf)

        # Extract TLOD
        tlod = variant.INFO.get('TLOD')
        if tlod is not None:
            try:
                tlod_val = tlod[0] if hasattr(tlod, '__len__') else tlod
                data['tlod'].append(float(tlod_val))
            except (TypeError, ValueError):
                pass

        # Extract depth
        dp = variant.INFO.get('DP', 0)
        if dp:
            data['depth'].append(dp)

        # Extract QUAL
        if variant.QUAL:
            data['qual'].append(variant.QUAL)

        # Extract filter status
        filter_str = variant.FILTER if variant.FILTER else 'PASS'
        data['filters'].append(filter_str)

        # Track PASS variants only
        if filter_str == 'PASS' or filter_str is None:
            data['pass_substitutions'].append(sub_type)
            if not np.isnan(vaf):
                data['pass_vaf'].append(vaf)

    return data


def parse_filter_stats(filter_stats_path):
    """Parse FilterMutectCalls filtering stats file"""
    filter_data = {}

    try:
        with open(filter_stats_path, 'r') as f:
            header = None
            for line in f:
                line = line.strip()
                if not line or line.startswith('##'):
                    continue

                if line.startswith('#'):
                    header = line[1:].split('\t')
                    continue

                if header:
                    fields = line.split('\t')
                    if len(fields) >= len(header):
                        row_dict = dict(zip(header, fields))
                        filter_name = row_dict.get('Filter', '')

                        if filter_name and filter_name != 'Filter':
                            filter_data[filter_name] = {
                                'FP': float(row_dict.get('FP', 0)),
                                'FN': float(row_dict.get('FN', 0)),
                                'FDR': float(row_dict.get('FDR', 0)) if row_dict.get('FDR') else 0,
                                'FNR': float(row_dict.get('FNR', 0)) if row_dict.get('FNR') else 0
                            }
    except FileNotFoundError:
        pass

    return filter_data


def count_filter_occurrences(filters_list):
    """Count how many variants have each filter"""
    filter_counts = Counter()
    pass_count = 0
    fail_count = 0

    for filter_str in filters_list:
        if filter_str == 'PASS' or filter_str is None:
            pass_count += 1
        else:
            fail_count += 1
            individual_filters = filter_str.split(';')
            for filt in individual_filters:
                filter_counts[filt] += 1

    return pass_count, fail_count, filter_counts


def calculate_statistics(data):
    """Calculate summary statistics"""
    stats = {}

    # Total variants
    total_variants = len(data['substitutions'])
    stats['total_variants'] = total_variants

    # Substitution analysis
    sub_counts = Counter(data['substitutions'])

    # Calculate fixation artifacts (C>T and G>A)
    ct_count = sub_counts.get('C>T', 0)
    ga_count = sub_counts.get('G>A', 0)
    fixation_artifacts = ct_count + ga_count

    snv_count = sum(v for k, v in sub_counts.items() if k != 'INDEL')

    stats['CT_count'] = ct_count
    stats['GA_count'] = ga_count
    stats['fixation_artifacts'] = fixation_artifacts
    stats['fixation_artifact_ratio'] = (fixation_artifacts / snv_count) if snv_count > 0 else 0

    # All 12 substitution type counts
    for sub in ['C>A', 'C>G', 'C>T', 'T>A', 'T>C', 'T>G',
                'A>C', 'A>G', 'A>T', 'G>A', 'G>C', 'G>T']:
        stats[f'{sub}_count'] = sub_counts.get(sub, 0)

    stats['INDEL_count'] = sub_counts.get('INDEL', 0)
    stats['INDEL_ratio'] = (sub_counts.get('INDEL', 0) / total_variants) if total_variants > 0 else 0

    # Ti/Tv ratio
    transitions = sub_counts.get('A>G', 0) + sub_counts.get('G>A', 0) + sub_counts.get('C>T', 0) + sub_counts.get('T>C', 0)
    transversions = (sub_counts.get('A>C', 0) + sub_counts.get('A>T', 0) + sub_counts.get('G>C', 0) +
                    sub_counts.get('G>T', 0) + sub_counts.get('C>A', 0) + sub_counts.get('C>G', 0) +
                    sub_counts.get('T>A', 0) + sub_counts.get('T>G', 0))
    stats['Ti_Tv'] = (transitions / transversions) if transversions > 0 else np.nan

    # Calculate fixation artifacts for PASS variants only
    pass_sub_counts = Counter(data['pass_substitutions'])
    pass_ct_count = pass_sub_counts.get('C>T', 0)
    pass_ga_count = pass_sub_counts.get('G>A', 0)
    pass_fixation_artifacts = pass_ct_count + pass_ga_count
    pass_snv_count = sum(v for k, v in pass_sub_counts.items() if k != 'INDEL')

    stats['PASS_CT_count'] = pass_ct_count
    stats['PASS_GA_count'] = pass_ga_count
    stats['PASS_fixation_artifacts'] = pass_fixation_artifacts
    stats['PASS_fixation_artifact_ratio'] = (pass_fixation_artifacts / pass_snv_count) if pass_snv_count > 0 else 0

    # VAF bins
    vaf_array = np.array(data['vaf'])
    stats['vaf_0_01'] = np.sum((vaf_array > 0) & (vaf_array <= 0.01))
    stats['vaf_01_05'] = np.sum((vaf_array > 0.01) & (vaf_array <= 0.05))
    stats['vaf_05_10'] = np.sum((vaf_array > 0.05) & (vaf_array <= 0.10))
    stats['vaf_10_20'] = np.sum((vaf_array > 0.10) & (vaf_array <= 0.20))
    stats['vaf_20_50'] = np.sum((vaf_array > 0.20) & (vaf_array <= 0.50))
    stats['vaf_50_100'] = np.sum(vaf_array > 0.50)

    # VAF summary statistics
    if len(vaf_array) > 0:
        stats['vaf_mean'] = np.mean(vaf_array)
        stats['vaf_median'] = np.median(vaf_array)
        stats['vaf_min'] = np.min(vaf_array)
        stats['vaf_max'] = np.max(vaf_array)
    else:
        stats['vaf_mean'] = np.nan
        stats['vaf_median'] = np.nan
        stats['vaf_min'] = np.nan
        stats['vaf_max'] = np.nan

    # Fixation artifacts at different VAF thresholds
    # For variants with VAF > 0.05
    vaf_gt_005_indices = vaf_array > 0.05
    if np.sum(vaf_gt_005_indices) > 0:
        subs_gt_005 = [data['substitutions'][i] for i in range(len(data['substitutions'])) if i < len(data['vaf']) and data['vaf'][i] > 0.05]
        sub_counts_gt_005 = Counter(subs_gt_005)
        ct_gt_005 = sub_counts_gt_005.get('C>T', 0)
        ga_gt_005 = sub_counts_gt_005.get('G>A', 0)
        snv_gt_005 = sum(v for k, v in sub_counts_gt_005.items() if k != 'INDEL')
        stats['fixation_artifacts_gt_005'] = ct_gt_005 + ga_gt_005
        stats['fixation_artifact_ratio_gt_005'] = ((ct_gt_005 + ga_gt_005) / snv_gt_005) if snv_gt_005 > 0 else 0
    else:
        stats['fixation_artifacts_gt_005'] = 0
        stats['fixation_artifact_ratio_gt_005'] = 0

    # For variants with VAF > 0.1
    vaf_gt_01_indices = vaf_array > 0.1
    if np.sum(vaf_gt_01_indices) > 0:
        subs_gt_01 = [data['substitutions'][i] for i in range(len(data['substitutions'])) if i < len(data['vaf']) and data['vaf'][i] > 0.1]
        sub_counts_gt_01 = Counter(subs_gt_01)
        ct_gt_01 = sub_counts_gt_01.get('C>T', 0)
        ga_gt_01 = sub_counts_gt_01.get('G>A', 0)
        snv_gt_01 = sum(v for k, v in sub_counts_gt_01.items() if k != 'INDEL')
        stats['fixation_artifacts_gt_01'] = ct_gt_01 + ga_gt_01
        stats['fixation_artifact_ratio_gt_01'] = ((ct_gt_01 + ga_gt_01) / snv_gt_01) if snv_gt_01 > 0 else 0
    else:
        stats['fixation_artifacts_gt_01'] = 0
        stats['fixation_artifact_ratio_gt_01'] = 0

    # TLOD statistics
    if data['tlod']:
        stats['tlod_mean'] = np.mean(data['tlod'])
        stats['tlod_median'] = np.median(data['tlod'])
        stats['tlod_std'] = np.std(data['tlod'])
        stats['tlod_min'] = np.min(data['tlod'])
        stats['tlod_max'] = np.max(data['tlod'])
    else:
        stats['tlod_mean'] = np.nan
        stats['tlod_median'] = np.nan
        stats['tlod_std'] = np.nan
        stats['tlod_min'] = np.nan
        stats['tlod_max'] = np.nan

    # Depth statistics
    if data['depth']:
        stats['depth_mean'] = np.mean(data['depth'])
        stats['depth_median'] = np.median(data['depth'])
        stats['depth_std'] = np.std(data['depth'])
    else:
        stats['depth_mean'] = np.nan
        stats['depth_median'] = np.nan
        stats['depth_std'] = np.nan

    # Quality statistics
    if data['qual']:
        stats['qual_mean'] = np.mean(data['qual'])
        stats['qual_median'] = np.median(data['qual'])
        stats['qual_std'] = np.std(data['qual'])
    else:
        stats['qual_mean'] = np.nan
        stats['qual_median'] = np.nan
        stats['qual_std'] = np.nan

    return stats


def main():
    parser = argparse.ArgumentParser(
        description='Profile VCF for FFPE artifacts and filtering statistics',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  %(prog)s -vcf sample.vcf
  %(prog)s -vcf sample.vcf -s SAMPLE_001
  %(prog)s -vcf sample.vcf --filter-stats sample.filtering_stats.tsv
  %(prog)s -vcf sample.vcf -s SAMPLE_001 -f sample.filtering_stats.tsv -o results.tsv
        """
    )

    parser.add_argument('-vcf', '--vcf', required=True, help='Input VCF file')
    parser.add_argument('-s', '--sample',
                       help='Sample name (default: derived from VCF filename)')
    parser.add_argument('-f', '--filter-stats',
                       help='FilterMutectCalls filtering stats file (optional)')
    parser.add_argument('-o', '--output',
                       help='Output file (default: stdout)')

    args = parser.parse_args()

    # Parse VCF
    data = parse_vcf(args.vcf)

    # Calculate statistics
    stats = calculate_statistics(data)

    # Count filter occurrences from VCF
    pass_count, fail_count, filter_counts = count_filter_occurrences(data['filters'])

    # Parse filter stats if provided
    filter_stats = {}
    if args.filter_stats:
        filter_stats = parse_filter_stats(args.filter_stats)

    # Build output columns in order
    sample_name = args.sample if args.sample else args.vcf.split('/')[-1].replace('.vcf', '').replace('.gz', '')
    output = {
        'sample': sample_name,
        'total_variants': stats['total_variants'],
        'PASS': pass_count,
        'not_PASS': fail_count,
    }

    # Add filter category counts (from VCF FILTER column)
    for filter_name in ['slippage', 'germline', 'orientation', 'weak_evidence',
                       'strand_bias', 'haplotype']:
        output[filter_name] = filter_counts.get(filter_name, 0)

    # Add fixation artifact stats
    output.update({
        'CT_count': stats['CT_count'],
        'GA_count': stats['GA_count'],
        'fixation_artifacts': stats['fixation_artifacts'],
        'fixation_artifact_ratio': stats['fixation_artifact_ratio'],
        'PASS_CT_count': stats['PASS_CT_count'],
        'PASS_GA_count': stats['PASS_GA_count'],
        'PASS_fixation_artifacts': stats['PASS_fixation_artifacts'],
        'PASS_fixation_artifact_ratio': stats['PASS_fixation_artifact_ratio'],
        'fixation_artifacts_gt_005': stats['fixation_artifacts_gt_005'],
        'fixation_artifact_ratio_gt_005': stats['fixation_artifact_ratio_gt_005'],
        'fixation_artifacts_gt_01': stats['fixation_artifacts_gt_01'],
        'fixation_artifact_ratio_gt_01': stats['fixation_artifact_ratio_gt_01'],
    })

    # Add all substitution type counts
    for sub in ['C>A', 'C>G', 'C>T', 'T>A', 'T>C', 'T>G',
                'A>C', 'A>G', 'A>T', 'G>A', 'G>C', 'G>T']:
        output[f'{sub}_count'] = stats[f'{sub}_count']

    # Add INDEL stats and Ti/Tv
    output['INDEL_count'] = stats['INDEL_count']
    output['INDEL_ratio'] = stats['INDEL_ratio']
    output['Ti_Tv'] = stats['Ti_Tv']

    # Add VAF bins
    output.update({
        'vaf_0_01': stats['vaf_0_01'],
        'vaf_01_05': stats['vaf_01_05'],
        'vaf_05_10': stats['vaf_05_10'],
        'vaf_10_20': stats['vaf_10_20'],
        'vaf_20_50': stats['vaf_20_50'],
        'vaf_50_100': stats['vaf_50_100'],
    })

    # Add VAF summary statistics
    output.update({
        'vaf_mean': stats['vaf_mean'],
        'vaf_median': stats['vaf_median'],
        'vaf_min': stats['vaf_min'],
        'vaf_max': stats['vaf_max'],
    })

    # Add TLOD, depth, and quality stats
    output.update({
        'tlod_mean': stats['tlod_mean'],
        'tlod_median': stats['tlod_median'],
        'tlod_std': stats['tlod_std'],
        'tlod_min': stats['tlod_min'],
        'tlod_max': stats['tlod_max'],
        'depth_mean': stats['depth_mean'],
        'depth_median': stats['depth_median'],
        'depth_std': stats['depth_std'],
        'qual_mean': stats['qual_mean'],
        'qual_median': stats['qual_median'],
        'qual_std': stats['qual_std'],
    })

    # Add FP, FN, FDR, FNR rates from FilterMutectCalls stats (at the end)
    for filter_name in ['slippage', 'germline', 'orientation', 'weak_evidence',
                       'strand_bias', 'haplotype']:
        if filter_name in filter_stats:
            output[f'{filter_name}_FP'] = filter_stats[filter_name]['FP']
            output[f'{filter_name}_FN'] = filter_stats[filter_name]['FN']
            output[f'{filter_name}_FDR'] = filter_stats[filter_name]['FDR']
            output[f'{filter_name}_FNR'] = filter_stats[filter_name]['FNR']
        else:
            output[f'{filter_name}_FP'] = np.nan
            output[f'{filter_name}_FN'] = np.nan
            output[f'{filter_name}_FDR'] = np.nan
            output[f'{filter_name}_FNR'] = np.nan

    # Convert to DataFrame and output
    df = pd.DataFrame([output])

    if args.output:
        df.to_csv(args.output, sep='\t', index=False, float_format='%.4f', lineterminator='\n')
    else:
        output_str = df.to_csv(sep='\t', index=False, float_format='%.4f', lineterminator='\n')
        sys.stdout.write(output_str)


if __name__ == "__main__":
    main()
