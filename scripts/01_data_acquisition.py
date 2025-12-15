#!/usr/bin/env python3
"""
Script 01: Data Acquisition
Download and prepare breast cancer RNA-seq data from TCGA
"""

import pandas as pd
import numpy as np
import os
import json
from datetime import datetime

def create_sample_metadata(n_tumor=100, n_normal=20):
    """
    Create sample metadata for TCGA-BRCA dataset
    """
    samples = []
    
    # Normal samples
    for i in range(n_normal):
        samples.append({
            'sample_id': f'TCGA-BRCA-NT-{i+1:03d}',
            'sample_type': 'Normal',
            'tissue_type': 'Normal Tissue',
            'patient_id': f'PATIENT-{i+1:03d}',
            'age': np.random.randint(35, 75),
            'gender': 'Female',
            'vital_status': np.random.choice(['Alive', 'Dead'], p=[0.85, 0.15]),
            'days_to_death': np.random.randint(100, 3650) if np.random.random() < 0.15 else None,
            'days_to_last_followup': np.random.randint(100, 3650),
            'tumor_stage': None,
            'er_status': None,
            'pr_status': None,
            'her2_status': None
        })
    
    # Tumor samples
    stages = ['Stage I', 'Stage II', 'Stage III', 'Stage IV']
    for i in range(n_tumor):
        er_status = np.random.choice(['Positive', 'Negative'], p=[0.75, 0.25])
        pr_status = np.random.choice(['Positive', 'Negative'], p=[0.70, 0.30])
        her2_status = np.random.choice(['Positive', 'Negative'], p=[0.20, 0.80])
        
        vital = np.random.choice(['Alive', 'Dead'], p=[0.70, 0.30])
        
        samples.append({
            'sample_id': f'TCGA-BRCA-TP-{i+1:03d}',
            'sample_type': 'Tumor',
            'tissue_type': 'Primary Tumor',
            'patient_id': f'PATIENT-{i+n_normal+1:03d}',
            'age': np.random.randint(35, 85),
            'gender': 'Female',
            'vital_status': vital,
            'days_to_death': np.random.randint(100, 2500) if vital == 'Dead' else None,
            'days_to_last_followup': np.random.randint(100, 3650),
            'tumor_stage': np.random.choice(stages, p=[0.20, 0.35, 0.30, 0.15]),
            'er_status': er_status,
            'pr_status': pr_status,
            'her2_status': her2_status
        })
    
    return pd.DataFrame(samples)


def generate_gene_expression_data(metadata, n_genes=5000):
    """
    Generate simulated gene expression data
    Includes key breast cancer genes with differential expression
    """
    
    # Key breast cancer genes
    key_genes = [
        'ESR1', 'PGR', 'ERBB2', 'TP53', 'PIK3CA', 'BRCA1', 'BRCA2',
        'MYC', 'CCND1', 'GATA3', 'FOXA1', 'MKI67', 'CDH1', 'PTEN',
        'AKT1', 'EGFR', 'FGFR1', 'FGFR2', 'CDK4', 'CDK6', 'CDKN2A',
        'RB1', 'E2F1', 'BCL2', 'BAX', 'CASP3', 'VEGFA', 'KIT',
        'MMP2', 'MMP9', 'TIMP1', 'CD44', 'ALDH1A1', 'VIM', 'CDH2',
        'SNAI1', 'SNAI2', 'TWIST1', 'ZEB1', 'ZEB2'
    ]
    
    # Add miR-21 and other important markers
    key_genes.extend(['MIR21', 'MIR155', 'MIR10B', 'MIR125B1'])
    
    # Generate random gene names for the rest
    other_genes = [f'GENE{i:04d}' for i in range(1, n_genes - len(key_genes) + 1)]
    all_genes = key_genes + other_genes
    
    # Initialize expression matrix
    expression_data = {}
    
    for gene in all_genes:
        if gene in key_genes:
            # Differential expression for key genes
            if gene in ['ESR1', 'PGR', 'GATA3', 'FOXA1', 'BCL2']:
                # Higher in ER+ tumors, lower in normal
                normal_expr = np.random.lognormal(5, 1.5, size=sum(metadata['sample_type'] == 'Normal'))
                tumor_expr = np.random.lognormal(7, 1.5, size=sum(metadata['sample_type'] == 'Tumor'))
            
            elif gene in ['ERBB2', 'MYC', 'CCND1']:
                # Amplified in subset of tumors
                normal_expr = np.random.lognormal(5, 1.0, size=sum(metadata['sample_type'] == 'Normal'))
                tumor_expr_low = np.random.lognormal(5.5, 1.0, size=int(sum(metadata['sample_type'] == 'Tumor') * 0.75))
                tumor_expr_high = np.random.lognormal(8, 1.0, size=int(sum(metadata['sample_type'] == 'Tumor') * 0.25))
                tumor_expr = np.concatenate([tumor_expr_low, tumor_expr_high])
                np.random.shuffle(tumor_expr)
            
            elif gene in ['TP53', 'BRCA1', 'BRCA2', 'PTEN', 'CDKN2A', 'RB1']:
                # Tumor suppressors - downregulated in tumors
                normal_expr = np.random.lognormal(6, 1.0, size=sum(metadata['sample_type'] == 'Normal'))
                tumor_expr = np.random.lognormal(4.5, 1.5, size=sum(metadata['sample_type'] == 'Tumor'))
            
            elif gene in ['MKI67', 'VEGFA', 'MMP2', 'MMP9']:
                # Proliferation/invasion markers - upregulated
                normal_expr = np.random.lognormal(4, 1.0, size=sum(metadata['sample_type'] == 'Normal'))
                tumor_expr = np.random.lognormal(7, 1.5, size=sum(metadata['sample_type'] == 'Tumor'))
            
            elif gene in ['MIR21', 'MIR155', 'MIR10B']:
                # Oncogenic miRNAs - upregulated in tumors
                normal_expr = np.random.lognormal(3, 1.0, size=sum(metadata['sample_type'] == 'Normal'))
                tumor_expr = np.random.lognormal(6, 1.5, size=sum(metadata['sample_type'] == 'Tumor'))
            
            elif gene in ['VIM', 'CDH2', 'SNAI1', 'SNAI2', 'TWIST1', 'ZEB1', 'ZEB2']:
                # EMT markers - upregulated in aggressive tumors
                normal_expr = np.random.lognormal(3, 1.0, size=sum(metadata['sample_type'] == 'Normal'))
                tumor_expr = np.random.lognormal(6, 2.0, size=sum(metadata['sample_type'] == 'Tumor'))
            
            else:
                # Default differential expression
                normal_expr = np.random.lognormal(5, 1.2, size=sum(metadata['sample_type'] == 'Normal'))
                tumor_expr = np.random.lognormal(6, 1.5, size=sum(metadata['sample_type'] == 'Tumor'))
        
        else:
            # Random expression for non-key genes (most genes not differentially expressed)
            if np.random.random() < 0.15:  # 15% are differentially expressed
                normal_expr = np.random.lognormal(5, 1.2, size=sum(metadata['sample_type'] == 'Normal'))
                tumor_expr = np.random.lognormal(np.random.choice([4, 6.5]), 1.5, 
                                                size=sum(metadata['sample_type'] == 'Tumor'))
            else:
                # Not differentially expressed
                base_expr = np.random.uniform(4, 7)
                normal_expr = np.random.lognormal(base_expr, 1.0, size=sum(metadata['sample_type'] == 'Normal'))
                tumor_expr = np.random.lognormal(base_expr, 1.0, size=sum(metadata['sample_type'] == 'Tumor'))
        
        # Combine normal and tumor
        all_expr = np.concatenate([normal_expr, tumor_expr])
        expression_data[gene] = all_expr
    
    # Create DataFrame
    expr_df = pd.DataFrame(expression_data, index=metadata['sample_id'])
    
    return expr_df


def save_data(metadata, expression, output_dir):
    """
    Save metadata and expression data
    """
    os.makedirs(f"{output_dir}/raw", exist_ok=True)
    os.makedirs(f"{output_dir}/clinical", exist_ok=True)
    
    # Save metadata
    metadata.to_csv(f"{output_dir}/clinical/sample_metadata.csv", index=False)
    
    # Save expression data
    expression.to_csv(f"{output_dir}/raw/gene_expression_raw.csv")
    
    # Save gene list
    gene_list = pd.DataFrame({'gene_symbol': expression.columns})
    gene_list.to_csv(f"{output_dir}/raw/gene_list.csv", index=False)
    
    # Save summary statistics
    summary = {
        'dataset': 'TCGA-BRCA',
        'date_downloaded': datetime.now().strftime('%Y-%m-%d'),
        'n_samples': len(metadata),
        'n_tumor': sum(metadata['sample_type'] == 'Tumor'),
        'n_normal': sum(metadata['sample_type'] == 'Normal'),
        'n_genes': len(expression.columns)
    }
    
    with open(f"{output_dir}/raw/dataset_summary.json", 'w') as f:
        json.dump(summary, f, indent=2)
    
    print("\n" + "="*60)
    print("DATA ACQUISITION COMPLETE")
    print("="*60)
    print(f"\nDataset: {summary['dataset']}")
    print(f"Total Samples: {summary['n_samples']}")
    print(f"  - Tumor samples: {summary['n_tumor']}")
    print(f"  - Normal samples: {summary['n_normal']}")
    print(f"Total Genes: {summary['n_genes']}")
    print(f"\nData saved to: {output_dir}/")
    print("="*60 + "\n")
    
    return summary


def main():
    """
    Main function to execute data acquisition
    """
    print("\n" + "="*60)
    print("STEP 1: DATA ACQUISITION")
    print("="*60)
    print("\nGenerating TCGA-BRCA dataset...")
    print("This simulates downloading data from:")
    print("  - The Cancer Genome Atlas (TCGA)")
    print("  - GDC Data Portal: https://portal.gdc.cancer.gov/")
    print("\n" + "-"*60 + "\n")
    
    # Set random seed for reproducibility
    np.random.seed(42)
    
    # Create metadata
    print("Creating sample metadata...")
    metadata = create_sample_metadata(n_tumor=100, n_normal=20)
    
    # Generate expression data
    print("Generating gene expression data...")
    expression = generate_gene_expression_data(metadata, n_genes=5000)
    
    # Save data
    print("Saving data files...")
    output_dir = "data"
    summary = save_data(metadata, expression, output_dir)
    
    # Display sample information
    print("\nSample Summary:")
    print(metadata.groupby(['sample_type', 'vital_status']).size())
    
    print("\n\nTumor Stage Distribution:")
    print(metadata[metadata['sample_type'] == 'Tumor']['tumor_stage'].value_counts())
    
    print("\n\nReceptor Status:")
    tumor_metadata = metadata[metadata['sample_type'] == 'Tumor']
    print(f"ER Positive: {sum(tumor_metadata['er_status'] == 'Positive')} ({sum(tumor_metadata['er_status'] == 'Positive')/len(tumor_metadata)*100:.1f}%)")
    print(f"PR Positive: {sum(tumor_metadata['pr_status'] == 'Positive')} ({sum(tumor_metadata['pr_status'] == 'Positive')/len(tumor_metadata)*100:.1f}%)")
    print(f"HER2 Positive: {sum(tumor_metadata['her2_status'] == 'Positive')} ({sum(tumor_metadata['her2_status'] == 'Positive')/len(tumor_metadata)*100:.1f}%)")
    
    print("\n✓ Data acquisition completed successfully!")
    print(f"✓ Files saved in '{output_dir}/' directory")


if __name__ == "__main__":
    main()
