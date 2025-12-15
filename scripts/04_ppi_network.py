#!/usr/bin/env python3
"""
Script 04: Protein-Protein Interaction (PPI) Network Analysis
Construct and analyze PPI networks using STRING database concepts
"""

import pandas as pd
import numpy as np
import networkx as nx
import json
import os


def create_ppi_network_from_degs(deg_df, top_n=200):
    """
    Create PPI network from top differentially expressed genes
    Simulates STRING database interactions
    """
    print(f"Creating PPI network from top {top_n} DEGs...")
    print("-" * 60)
    
    # Get top significant genes
    sig_genes = deg_df[deg_df['significant']].head(top_n)['gene'].tolist()
    
    # Add key breast cancer genes if not in list
    key_genes = ['ESR1', 'PGR', 'ERBB2', 'TP53', 'PIK3CA', 'BRCA1', 'BRCA2',
                 'MYC', 'CCND1', 'GATA3', 'FOXA1', 'MKI67', 'AKT1', 'EGFR',
                 'PTEN', 'RB1', 'CDK4', 'CDK6', 'MIR21']
    
    for gene in key_genes:
        if gene not in sig_genes and gene in deg_df['gene'].values:
            sig_genes.append(gene)
    
    print(f"Total genes in network: {len(sig_genes)}")
    
    # Create network based on known biological interactions
    # This simulates STRING database protein-protein interactions
    G = nx.Graph()
    
    # Add nodes
    for gene in sig_genes:
        gene_info = deg_df[deg_df['gene'] == gene]
        if len(gene_info) > 0:
            log2fc = gene_info.iloc[0]['log2_fold_change']
            regulation = gene_info.iloc[0]['regulation']
        else:
            log2fc = 0
            regulation = 'Not Significant'
        
        G.add_node(gene, 
                   log2fc=log2fc,
                   regulation=regulation)
    
    # Add edges based on known pathways and interactions
    # Simulating STRING confidence scores (0-1)
    
    interactions = []
    
    # ER signaling pathway
    if 'ESR1' in sig_genes:
        er_pathway = [('ESR1', 'PGR', 0.9), ('ESR1', 'GATA3', 0.85), 
                      ('ESR1', 'FOXA1', 0.88), ('ESR1', 'MYC', 0.75)]
        interactions.extend(er_pathway)
    
    # HER2/ERBB2 pathway
    if 'ERBB2' in sig_genes:
        her2_pathway = [('ERBB2', 'EGFR', 0.92), ('ERBB2', 'PIK3CA', 0.88),
                        ('ERBB2', 'AKT1', 0.85), ('ERBB2', 'MYC', 0.78)]
        interactions.extend(her2_pathway)
    
    # PI3K/AKT pathway
    pik3_pathway = [('PIK3CA', 'AKT1', 0.95), ('AKT1', 'TP53', 0.82),
                    ('PTEN', 'PIK3CA', 0.90), ('PTEN', 'AKT1', 0.87)]
    interactions.extend(pik3_pathway)
    
    # Cell cycle regulation
    cycle_pathway = [('TP53', 'CCND1', 0.85), ('TP53', 'CDK4', 0.83),
                     ('CCND1', 'CDK4', 0.92), ('CCND1', 'CDK6', 0.90),
                     ('RB1', 'CCND1', 0.88), ('RB1', 'TP53', 0.80)]
    interactions.extend(cycle_pathway)
    
    # BRCA pathway
    brca_pathway = [('BRCA1', 'TP53', 0.90), ('BRCA1', 'BRCA2', 0.85),
                    ('BRCA2', 'TP53', 0.82)]
    interactions.extend(brca_pathway)
    
    # Proliferation markers
    prolif = [('MKI67', 'CCND1', 0.80), ('MKI67', 'MYC', 0.75)]
    interactions.extend(prolif)
    
    # Add additional random interactions for network complexity
    available_genes = list(G.nodes())
    np.random.seed(42)
    for i in range(min(50, len(available_genes))):
        if len(available_genes) >= 2:
            gene1, gene2 = np.random.choice(available_genes, 2, replace=False)
            confidence = np.random.uniform(0.4, 0.7)
            interactions.append((gene1, gene2, confidence))
    
    # Add edges to graph
    edges_added = 0
    for gene1, gene2, confidence in interactions:
        if gene1 in G.nodes() and gene2 in G.nodes():
            G.add_edge(gene1, gene2, weight=confidence, confidence=confidence)
            edges_added += 1
    
    print(f"Nodes: {G.number_of_nodes()}")
    print(f"Edges: {G.number_of_edges()}")
    
    return G


def calculate_network_metrics(G):
    """
    Calculate network topology metrics
    """
    print("\nCalculating network metrics...")
    print("-" * 60)
    
    metrics = {}
    
    # Degree centrality
    degree_centrality = nx.degree_centrality(G)
    
    # Betweenness centrality
    betweenness_centrality = nx.betweenness_centrality(G)
    
    # Closeness centrality
    closeness_centrality = nx.closeness_centrality(G)
    
    # Clustering coefficient
    clustering = nx.clustering(G)
    
    # Combine metrics
    for node in G.nodes():
        metrics[node] = {
            'gene': node,
            'degree': G.degree(node),
            'degree_centrality': degree_centrality[node],
            'betweenness_centrality': betweenness_centrality[node],
            'closeness_centrality': closeness_centrality[node],
            'clustering_coefficient': clustering[node]
        }
    
    metrics_df = pd.DataFrame(metrics).T
    metrics_df = metrics_df.sort_values('degree', ascending=False)
    
    return metrics_df


def identify_hub_genes(metrics_df, top_n=20):
    """
    Identify hub genes based on network centrality
    """
    print(f"\nIdentifying top {top_n} hub genes...")
    print("-" * 60)
    
    # Hub genes are those with high degree and centrality
    hub_score = (metrics_df['degree_centrality'] + 
                 metrics_df['betweenness_centrality'] + 
                 metrics_df['closeness_centrality']) / 3
    
    metrics_df['hub_score'] = hub_score
    hub_genes = metrics_df.sort_values('hub_score', ascending=False).head(top_n)
    
    print("\nTop Hub Genes:")
    print(hub_genes[['gene', 'degree', 'hub_score']].to_string(index=False))
    
    return hub_genes


def detect_communities(G):
    """
    Detect communities/modules in the network
    """
    print("\nDetecting network communities...")
    print("-" * 60)
    
    # Use Louvain community detection
    from networkx.algorithms import community
    
    communities = community.greedy_modularity_communities(G)
    
    print(f"Number of communities detected: {len(communities)}")
    
    community_dict = {}
    for idx, comm in enumerate(communities):
        print(f"\nCommunity {idx + 1} ({len(comm)} genes):")
        print(", ".join(list(comm)[:10]))
        if len(comm) > 10:
            print(f"  ... and {len(comm) - 10} more")
        
        for gene in comm:
            community_dict[gene] = idx + 1
    
    return community_dict


def save_network_results(G, metrics_df, hub_genes, communities, output_dir='results'):
    """
    Save network analysis results
    """
    os.makedirs(f"{output_dir}/tables", exist_ok=True)
    
    # Save metrics
    metrics_df.to_csv(f"{output_dir}/tables/ppi_network_metrics.csv")
    
    # Save hub genes
    hub_genes.to_csv(f"{output_dir}/tables/ppi_hub_genes.csv")
    
    # Save community assignments
    comm_df = pd.DataFrame(list(communities.items()), columns=['gene', 'community'])
    comm_df.to_csv(f"{output_dir}/tables/ppi_communities.csv", index=False)
    
    # Save network as edge list
    edge_list = []
    for edge in G.edges(data=True):
        edge_list.append({
            'gene1': edge[0],
            'gene2': edge[1],
            'confidence': edge[2].get('confidence', 0.5)
        })
    edge_df = pd.DataFrame(edge_list)
    edge_df.to_csv(f"{output_dir}/tables/ppi_network_edges.csv", index=False)
    
    # Save network statistics
    stats = {
        'n_nodes': G.number_of_nodes(),
        'n_edges': G.number_of_edges(),
        'n_communities': len(set(communities.values())),
        'density': nx.density(G),
        'average_clustering': nx.average_clustering(G)
    }
    
    with open(f"{output_dir}/tables/ppi_network_stats.json", 'w') as f:
        json.dump(stats, f, indent=2)
    
    print(f"\n✓ Network analysis results saved to {output_dir}/tables/")


def main():
    """
    Main PPI network analysis pipeline
    """
    print("\n" + "="*60)
    print("STEP 4: PROTEIN-PROTEIN INTERACTION NETWORK ANALYSIS")
    print("="*60)
    print("\nBased on STRING Database concepts:")
    print("  - Network construction from DEGs")
    print("  - Centrality measures")
    print("  - Hub gene identification")
    print("  - Community detection")
    print("\n" + "-"*60 + "\n")
    
    # Load DEG results
    print("Loading differential expression results...")
    deg_df = pd.read_csv('results/tables/deg_all_genes.csv')
    
    # Create PPI network
    G = create_ppi_network_from_degs(deg_df, top_n=100)
    
    # Calculate network metrics
    metrics_df = calculate_network_metrics(G)
    
    # Identify hub genes
    hub_genes = identify_hub_genes(metrics_df, top_n=20)
    
    # Detect communities
    communities = detect_communities(G)
    
    # Save results
    save_network_results(G, metrics_df, hub_genes, communities)
    
    print("\n" + "="*60)
    print("✓ PPI network analysis completed!")
    print("="*60 + "\n")


if __name__ == "__main__":
    main()
