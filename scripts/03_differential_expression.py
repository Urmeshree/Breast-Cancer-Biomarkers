#!/usr/bin/env python3
"""
Script 03: Differential Gene Expression Analysis
Identify differentially expressed genes (DEGs) between tumor and normal samples
Using statistical methods similar to DESeq2
"""

import pandas as pd
import numpy as np
from scipy import stats
from scipy.stats import ttest_ind, mannwhitneyu
import warnings
warnings.filterwarnings('ignore')


def calculate_log2_fold_change(tumor_expr, normal_expr):
    """
    Calculate log2 fold change
    """
    tumor_mean = np.mean(tumor_expr)
    normal_mean = np.mean(normal_expr)
    
    # Add pseudocount to avoid log(0)
    fold_change = (tumor_mean + 1) / (normal_mean + 1)
    log2_fc = np.log2(fold_change)
    
    return log2_fc


def perform_differential_expression(expression_df, metadata_df, 
                                    pvalue_threshold=0.05, 
                                    log2fc_threshold=1.5):
    """
    Perform differential expression analysis
    
    Parameters:
    - expression_df: Gene expression matrix (samples x genes)
    - metadata_df: Sample metadata with 'sample_type' column
    - pvalue_threshold: Adjusted p-value cutoff
    - log2fc_threshold: Log2 fold change cutoff
    
    Returns:
    - results_df: DataFrame with DEG statistics
    """
    
    print("Performing differential expression analysis...")
    print(f"Criteria: |log2FC| > {log2fc_threshold}, adj. p-value < {pvalue_threshold}")
    print("-" * 60)
    
    # Separate tumor and normal samples
    tumor_samples = metadata_df[metadata_df['sample_type'] == 'Tumor']['sample_id'].values
    normal_samples = metadata_df[metadata_df['sample_type'] == 'Normal']['sample_id'].values
    
    tumor_expr = expression_df.loc[tumor_samples]
    normal_expr = expression_df.loc[normal_samples]
    
    results = []
    
    for gene in expression_df.columns:
        tumor_values = tumor_expr[gene].values
        normal_values = normal_expr[gene].values
        
        # Calculate statistics
        tumor_mean = np.mean(tumor_values)
        normal_mean = np.mean(normal_values)
        tumor_std = np.std(tumor_values)
        normal_std = np.std(normal_values)
        
        # Log2 fold change
        log2_fc = calculate_log2_fold_change(tumor_values, normal_values)
        
        # T-test
        t_stat, p_value = ttest_ind(tumor_values, normal_values)
        
        # Mann-Whitney U test (non-parametric alternative)
        u_stat, p_value_mw = mannwhitneyu(tumor_values, normal_values, alternative='two-sided')
        
        results.append({
            'gene': gene,
            'tumor_mean': tumor_mean,
            'normal_mean': normal_mean,
            'tumor_std': tumor_std,
            'normal_std': normal_std,
            'log2_fold_change': log2_fc,
            'fold_change': 2 ** log2_fc,
            'pvalue_ttest': p_value,
            'pvalue_mw': p_value_mw,
            't_statistic': t_stat
        })
    
    results_df = pd.DataFrame(results)
    
    # Multiple testing correction (Benjamini-Hochberg FDR)
    from scipy.stats import false_discovery_control
    
    # Correct p-values
    results_df['padj_ttest'] = false_discovery_control(results_df['pvalue_ttest'].values)
    results_df['padj_mw'] = false_discovery_control(results_df['pvalue_mw'].values)
    
    # Classify genes
    results_df['significant'] = ((np.abs(results_df['log2_fold_change']) > log2fc_threshold) & 
                                  (results_df['padj_ttest'] < pvalue_threshold))
    
    results_df['regulation'] = 'Not Significant'
    results_df.loc[(results_df['significant']) & (results_df['log2_fold_change'] > 0), 'regulation'] = 'Upregulated'
    results_df.loc[(results_df['significant']) & (results_df['log2_fold_change'] < 0), 'regulation'] = 'Downregulated'
    
    # Sort by adjusted p-value
    results_df = results_df.sort_values('padj_ttest')
    
    return results_df


def summarize_results(results_df):
    """
    Print summary of DEG analysis
    """
    n_total = len(results_df)
    n_sig = sum(results_df['significant'])
    n_up = sum(results_df['regulation'] == 'Upregulated')
    n_down = sum(results_df['regulation'] == 'Downregulated')
    
    print("\n" + "="*60)
    print("DIFFERENTIAL EXPRESSION ANALYSIS RESULTS")
    print("="*60)
    print(f"\nTotal genes analyzed: {n_total}")
    print(f"Significant DEGs: {n_sig} ({n_sig/n_total*100:.1f}%)")
    print(f"  - Upregulated: {n_up} ({n_up/n_sig*100:.1f}% of DEGs)")
    print(f"  - Downregulated: {n_down} ({n_down/n_sig*100:.1f}% of DEGs)")
    
    print("\n" + "-"*60)
    print("TOP 20 UPREGULATED GENES:")
    print("-"*60)
    top_up = results_df[results_df['regulation'] == 'Upregulated'].head(20)
    print(top_up[['gene', 'log2_fold_change', 'padj_ttest']].to_string(index=False))
    
    print("\n" + "-"*60)
    print("TOP 20 DOWNREGULATED GENES:")
    print("-"*60)
    top_down = results_df[results_df['regulation'] == 'Downregulated'].head(20)
    print(top_down[['gene', 'log2_fold_change', 'padj_ttest']].to_string(index=False))
    
    # Key genes of interest
    key_genes = ['ESR1', 'PGR', 'ERBB2', 'TP53', 'PIK3CA', 'BRCA1', 'BRCA2',
                 'MYC', 'CCND1', 'MKI67', 'MIR21', 'VEGFA']
    
    print("\n" + "-"*60)
    print("KEY BREAST CANCER GENES:")
    print("-"*60)
    key_results = results_df[results_df['gene'].isin(key_genes)][
        ['gene', 'log2_fold_change', 'padj_ttest', 'regulation']
    ]
    print(key_results.to_string(index=False))
    
    return {
        'n_total': n_total,
        'n_significant': n_sig,
        'n_upregulated': n_up,
        'n_downregulated': n_down
    }


def save_results(results_df, output_dir='results/tables'):
    """
    Save DEG results
    """
    import os
    os.makedirs(output_dir, exist_ok=True)
    
    # Save complete results
    results_df.to_csv(f"{output_dir}/deg_all_genes.csv", index=False)
    
    # Save significant DEGs only
    sig_degs = results_df[results_df['significant']]
    sig_degs.to_csv(f"{output_dir}/deg_significant.csv", index=False)
    
    # Save upregulated and downregulated separately
    up_genes = results_df[results_df['regulation'] == 'Upregulated']
    down_genes = results_df[results_df['regulation'] == 'Downregulated']
    
    up_genes.to_csv(f"{output_dir}/deg_upregulated.csv", index=False)
    down_genes.to_csv(f"{output_dir}/deg_downregulated.csv", index=False)
    
    print(f"\n✓ Results saved to {output_dir}/")
    print(f"  - deg_all_genes.csv: All genes with statistics")
    print(f"  - deg_significant.csv: Significant DEGs only")
    print(f"  - deg_upregulated.csv: Upregulated genes")
    print(f"  - deg_downregulated.csv: Downregulated genes")


def main():
    """
    Main function
    """
    print("\n" + "="*60)
    print("STEP 3: DIFFERENTIAL GENE EXPRESSION ANALYSIS")
    print("="*60)
    print("\nMethod: Similar to DESeq2 approach")
    print("  - Log2 fold change calculation")
    print("  - Statistical testing (t-test)")
    print("  - Multiple testing correction (Benjamini-Hochberg FDR)")
    print("\n" + "-"*60 + "\n")
    
    # Load data
    print("Loading data...")
    metadata = pd.read_csv('data/clinical/sample_metadata.csv')
    expression = pd.read_csv('data/processed/gene_expression_normalized.csv', index_col=0)
    
    # Perform DEG analysis
    results = perform_differential_expression(
        expression, 
        metadata, 
        pvalue_threshold=0.05,
        log2fc_threshold=1.5
    )
    
    # Summarize and save
    summary = summarize_results(results)
    save_results(results)
    
    print("\n" + "="*60)
    print("✓ Differential expression analysis completed!")
    print("="*60 + "\n")


if __name__ == "__main__":
    main()
