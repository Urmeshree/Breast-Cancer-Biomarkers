#!/usr/bin/env python3
"""
Script 02: Data Preprocessing and Normalization
Quality control and normalization of gene expression data
"""

import pandas as pd
import numpy as np
from sklearn.preprocessing import StandardScaler
import os


def quality_control(expression_df, metadata_df):
    """
    Perform quality control checks
    """
    print("Performing quality control...")
    print("-" * 60)
    
    # Check for missing values
    n_missing = expression_df.isnull().sum().sum()
    print(f"Missing values: {n_missing}")
    
    # Check for zeros
    n_zeros = (expression_df == 0).sum().sum()
    print(f"Zero values: {n_zeros} ({n_zeros / expression_df.size * 100:.2f}%)")
    
    # Expression distribution statistics
    expr_stats = expression_df.describe()
    print(f"\nExpression statistics (log-scale):")
    print(f"  Mean: {expr_stats.loc['mean'].mean():.2f}")
    print(f"  Median: {expr_stats.loc['50%'].mean():.2f}")
    print(f"  Std: {expr_stats.loc['std'].mean():.2f}")
    
    # Low expression filtering
    # Remove genes with very low expression across all samples
    gene_means = expression_df.mean(axis=0)
    low_expr_threshold = np.log(10)  # equivalent to 10 counts
    low_expr_genes = gene_means < low_expr_threshold
    n_low_expr = sum(low_expr_genes)
    
    print(f"\nGenes with low expression (mean < {np.exp(low_expr_threshold):.0f} counts): {n_low_expr}")
    print(f"Filtering {n_low_expr} genes...")
    
    # Filter low expression genes
    expression_filtered = expression_df.loc[:, ~low_expr_genes]
    
    print(f"\nRemaining genes after filtering: {len(expression_filtered.columns)}")
    
    return expression_filtered


def normalize_data(expression_df, method='quantile'):
    """
    Normalize expression data
    
    Methods:
    - log2: Log2 transformation
    - quantile: Quantile normalization
    - zscore: Z-score normalization
    """
    print(f"\nNormalizing data using {method} normalization...")
    
    if method == 'log2':
        # Already in log scale, just return
        normalized = expression_df.copy()
    
    elif method == 'quantile':
        # Quantile normalization
        # Rank genes per sample, then assign average expression for each rank
        rank_mean = expression_df.stack().groupby(
            expression_df.rank(method='first').stack().astype(int)
        ).mean()
        
        normalized = expression_df.rank(method='first').stack().astype(int).map(rank_mean).unstack()
    
    elif method == 'zscore':
        # Z-score normalization per gene
        scaler = StandardScaler()
        normalized = pd.DataFrame(
            scaler.fit_transform(expression_df.T).T,
            index=expression_df.index,
            columns=expression_df.columns
        )
    
    else:
        normalized = expression_df.copy()
    
    return normalized


def save_processed_data(expression_df, output_dir='data/processed'):
    """
    Save processed data
    """
    os.makedirs(output_dir, exist_ok=True)
    
    expression_df.to_csv(f"{output_dir}/gene_expression_normalized.csv")
    
    print(f"\n✓ Processed data saved to {output_dir}/gene_expression_normalized.csv")
    print(f"  Dimensions: {expression_df.shape[0]} samples × {expression_df.shape[1]} genes")


def main():
    """
    Main preprocessing pipeline
    """
    print("\n" + "="*60)
    print("STEP 2: DATA PREPROCESSING AND NORMALIZATION")
    print("="*60)
    print("\nPreprocessing steps:")
    print("  1. Quality control checks")
    print("  2. Low expression filtering")
    print("  3. Data normalization")
    print("\n" + "-"*60 + "\n")
    
    # Load raw data
    print("Loading raw expression data...")
    expression = pd.read_csv('data/raw/gene_expression_raw.csv', index_col=0)
    metadata = pd.read_csv('data/clinical/sample_metadata.csv')
    
    print(f"Original dimensions: {expression.shape[0]} samples × {expression.shape[1]} genes")
    
    # Quality control and filtering
    expression_filtered = quality_control(expression, metadata)
    
    # Normalization
    expression_normalized = normalize_data(expression_filtered, method='quantile')
    
    # Save processed data
    save_processed_data(expression_normalized)
    
    print("\n" + "="*60)
    print("✓ Preprocessing completed successfully!")
    print("="*60 + "\n")


if __name__ == "__main__":
    main()
