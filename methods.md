# Detailed Methodology

## 1. Data Acquisition and Preparation

### 1.1 Data Source
**Based on TCGA-BRCA (The Cancer Genome Atlas - Breast Invasive Carcinoma)**

- **Implementation**: Python script (`01_data_acquisition.py`)
- **Approach**: Simulated dataset based on TCGA-BRCA characteristics
- **Reference Dataset**: TCGA-BRCA from GDC Data Portal (https://portal.gdc.cancer.gov/)
- **Data Type**: Gene expression values (log-scale, similar to log2(FPKM+1))
- **Reference Genome**: Based on GRCh38/hg38 gene annotations

### 1.2 Sample Characteristics
```
Total Samples: 120
- Primary Tumor: 100 samples
- Normal Tissue: 20 samples

Clinical Variables:
- Age at diagnosis (35-85 years)
- Tumor stage (I, II, III, IV)
- Receptor status (ER, PR, HER2)
- Vital status (Alive/Dead)
- Survival data (days to death/last follow-up)
- Gender (Female)
```

### 1.3 Gene Selection
- **Total genes**: 5,000
- **Key breast cancer genes** (45 genes):
  - ESR1, PGR, ERBB2, TP53, PIK3CA, BRCA1, BRCA2
  - MYC, CCND1, GATA3, FOXA1, MKI67, CDH1, PTEN
  - AKT1, EGFR, FGFR1, FGFR2, CDK4, CDK6, CDKN2A
  - RB1, E2F1, BCL2, BAX, CASP3, VEGFA
  - MMP2, MMP9, CD44, ALDH1A1, VIM, CDH2
  - SNAI1, SNAI2, TWIST1, ZEB1, ZEB2
  - MIR21, MIR155, MIR10B, MIR125B1
- **Additional genes**: 4,955 randomly named genes (GENE0001-GENE4955)
- **Expression patterns**: Realistic differential expression based on known biology

### 1.4 Data Generation Method
```python
# Python implementation using numpy.random.lognormal
# Generates realistic RNA-seq-like expression values
# Incorporates known biological patterns:
# - ER+ markers higher in ER+ tumors
# - HER2 amplified in HER2+ subset
# - Proliferation markers higher in tumors
# - Tumor suppressors variable in tumors
```

## 2. Data Preprocessing

### 2.1 Quality Control
**Implementation**: `02_preprocessing.py`

**Missing Value Assessment**
```python
# Check for missing values
n_missing = expression_df.isnull().sum().sum()
# Result: 0 missing values in generated data
```

**Zero Value Assessment**
```python
# Check for zero expression values
n_zeros = (expression_df == 0).sum().sum()
# Percentage calculated for quality metrics
```

**Expression Distribution Statistics**
```python
# Calculate mean, median, standard deviation
expr_stats = expression_df.describe()
# Monitor for outliers or batch effects
```

**Low Expression Filtering**
```python
# Filter genes with very low expression
gene_means = expression_df.mean(axis=0)
low_expr_threshold = np.log(10)  # ~2.3 in log space
low_expr_genes = gene_means < low_expr_threshold
expression_filtered = expression_df.loc[:, ~low_expr_genes]
```

### 2.2 Normalization

**Method**: Quantile Normalization

**Implementation**:
```python
from sklearn.preprocessing import StandardScaler

# Quantile normalization approach
# 1. Rank expression values within each sample
# 2. Calculate average expression for each rank
# 3. Replace values with rank averages
# 4. Restore original ordering

rank_mean = expression_df.stack().groupby(
    expression_df.rank(method='first').stack().astype(int)
).mean()

normalized = expression_df.rank(method='first').stack().astype(int).map(rank_mean).unstack()
```

**Purpose**: 
- Ensure comparable expression distributions across samples
- Remove technical variation while preserving biological signal

**Alternative Methods Available** (not used in final analysis):
- Z-score normalization (per gene)
- Log2 transformation (data already in log scale)

## 3. Differential Expression Analysis

### 3.1 Statistical Framework
**Implementation**: `03_differential_expression.py` (Pure Python)

**Approach**: Statistical methods inspired by DESeq2 methodology, implemented in Python

**Note**: This is NOT the actual DESeq2 R package, but rather a Python implementation using similar statistical principles.

### 3.2 Log2 Fold Change Calculation
```python
def calculate_log2_fold_change(tumor_expr, normal_expr):
    tumor_mean = np.mean(tumor_expr)
    normal_mean = np.mean(normal_expr)
    
    # Add pseudocount to avoid log(0)
    fold_change = (tumor_mean + 1) / (normal_mean + 1)
    log2_fc = np.log2(fold_change)
    
    return log2_fc
```

**Pseudocount Rationale**: Prevents division by zero and undefined logarithms

### 3.3 Statistical Testing

**Primary Test**: Student's t-test
```python
from scipy.stats import ttest_ind

t_stat, p_value = ttest_ind(tumor_values, normal_values)
```

**Alternative Test**: Mann-Whitney U test (non-parametric)
```python
from scipy.stats import mannwhitneyu

u_stat, p_value_mw = mannwhitneyu(tumor_values, normal_values, 
                                   alternative='two-sided')
```

### 3.4 Multiple Testing Correction

**Method**: Benjamini-Hochberg False Discovery Rate (FDR)
```python
from scipy.stats import false_discovery_control

# Correct p-values for multiple testing
adjusted_pvalues = false_discovery_control(pvalues)
```

**Significance Threshold**: Adjusted p-value < 0.05

### 3.5 DEG Classification Criteria
```python
# Significant DEGs defined as:
significant = (
    (np.abs(log2_fold_change) > 1.5) &  # Fold change threshold
    (padj < 0.05)                        # FDR threshold
)

# Classification:
# - Upregulated: log2FC > 1.5 and padj < 0.05
# - Downregulated: log2FC < -1.5 and padj < 0.05
# - Not Significant: Does not meet criteria
```

**Thresholds**:
- |log2 Fold Change| > 1.5 (equivalent to 2.83-fold change)
- Adjusted p-value < 0.05
- Both criteria must be met

### 3.6 Output Statistics for Each Gene
- Tumor mean expression
- Normal mean expression
- Tumor standard deviation
- Normal standard deviation
- Log2 fold change
- Fold change (2^log2FC)
- Raw p-value (t-test)
- Raw p-value (Mann-Whitney)
- Adjusted p-value (FDR-corrected)
- Significance status
- Regulation direction

## 4. Protein-Protein Interaction Network Analysis

### 4.1 Network Construction
**Implementation**: `04_ppi_network.py` using NetworkX

**Approach**: Network based on STRING database interaction concepts

**Input**: Top differentially expressed genes plus key breast cancer genes
```python
import networkx as nx

# Create graph
G = nx.Graph()

# Add nodes (genes)
for gene in selected_genes:
    G.add_node(gene, log2fc=log2fc, regulation=regulation_status)

# Add edges (protein-protein interactions)
# Based on known biological pathways
```

**Network Construction Strategy**:
1. Select top significant DEGs (up to 100 genes)
2. Add key breast cancer genes if not already included
3. Add edges based on known biological interactions:
   - ER signaling pathway
   - HER2/ERBB2 pathway
   - PI3K/AKT pathway
   - Cell cycle regulation
   - BRCA pathway
   - Proliferation markers

**Confidence Scores**: Simulated (0.4-0.95) based on interaction strength

### 4.2 Network Properties

**Typical Network Statistics**:
```
Nodes (N): ~48 genes
Edges (E): ~70 interactions
Network density: ~0.03
Average degree: ~2.9
```

### 4.3 Centrality Measures

**Degree Centrality**
```python
degree_centrality = nx.degree_centrality(G)
# C_D(v) = deg(v) / (N - 1)
```
Measures: Direct connectivity of a node

**Betweenness Centrality**
```python
betweenness_centrality = nx.betweenness_centrality(G)
# C_B(v) = Σ(σ_st(v) / σ_st)
```
Measures: How often a node lies on shortest paths between other nodes

**Closeness Centrality**
```python
closeness_centrality = nx.closeness_centrality(G)
# C_C(v) = (N - 1) / Σd(v, u)
```
Measures: Average distance from a node to all other nodes

**Hub Score** (Composite Metric)
```python
hub_score = (degree_centrality + betweenness_centrality + closeness_centrality) / 3
```

### 4.4 Community Detection

**Algorithm**: Greedy Modularity Communities (Louvain-like)
```python
from networkx.algorithms import community

communities = community.greedy_modularity_communities(G)
```

**Purpose**: Identify functional modules or pathways

**Modularity** measures quality of community structure:
```
Q = (1/2m) Σ[A_ij - (k_i*k_j)/2m]δ(c_i, c_j)
```

Where:
- m: total number of edges
- A_ij: adjacency matrix
- k_i, k_j: node degrees
- δ(c_i, c_j): 1 if nodes i and j are in same community, 0 otherwise

### 4.5 Network Outputs

**Generated Files**:
1. `ppi_network_metrics.csv` - All centrality measures for each gene
2. `ppi_hub_genes.csv` - Top 20 hub genes ranked by hub score
3. `ppi_communities.csv` - Community assignment for each gene
4. `ppi_network_edges.csv` - List of all interactions with confidence scores
5. `ppi_network_stats.json` - Overall network statistics

## 5. Pathway Enrichment Analysis

### 5.1 Approach
**Note**: Pathway enrichment results are simulated for demonstration purposes

**Simulated Databases**:
- KEGG (Kyoto Encyclopedia of Genes and Genomes)
- GO (Gene Ontology)
- Pathways selected based on known breast cancer biology

### 5.2 Key Enriched Pathways (Simulated)
```python
pathways = {
    'PI3K-Akt signaling pathway': (45, 2.3e-12),
    'Cell cycle': (38, 5.7e-10),
    'p53 signaling pathway': (25, 1.2e-8),
    'Estrogen signaling pathway': (22, 3.4e-7),
    'Apoptosis': (20, 8.1e-6),
    'MAPK signaling pathway': (35, 1.5e-5),
    'Focal adhesion': (28, 2.7e-5),
    'ERBB signaling pathway': (18, 5.3e-5),
}
```

Each entry: (number of genes, p-value)

### 5.3 Statistical Framework (Conceptual)

**Hypergeometric Test** (standard for pathway enrichment):
```
P(X = k) = (K choose k)(N-K choose n-k) / (N choose n)
```

Where:
- N: total genes in genome (~20,000)
- K: genes in specific pathway
- n: genes in DEG list
- k: overlap between DEG and pathway

**FDR Correction**: Benjamini-Hochberg

**Enrichment Score**:
```
ES = (k/n) / (K/N)
ES > 1: Pathway is enriched
ES < 1: Pathway is depleted
```

## 6. Survival Analysis

### 6.1 Implementation
**Tool**: lifelines Python library
**Script**: Integrated in `07_visualization.py`
```python
from lifelines import KaplanMeierFitter
from lifelines.statistics import logrank_test

kmf = KaplanMeierFitter()
```

### 6.2 Kaplan-Meier Method

**Survival Function Estimation**:
```
S(t) = Π(1 - d_i/n_i) for all t_i ≤ t
```

Where:
- d_i: number of deaths at time t_i
- n_i: number at risk at time t_i
- Product taken over all event times up to t

**Implementation**:
```python
# Fit Kaplan-Meier model
kmf.fit(durations=time_to_event, event_observed=event_occurred, label=group_label)

# Plot survival curve
kmf.plot_survival_function(ci_show=True)  # 95% confidence intervals
```

**Standard Error** (Greenwood's formula):
```
SE[S(t)] = S(t) * √(Σ d_i/(n_i(n_i - d_i)))
```

### 6.3 Log-Rank Test

**Purpose**: Compare survival curves between groups

**Implementation**:
```python
results = logrank_test(
    durations_A=group1_times, 
    durations_B=group2_times,
    event_observed_A=group1_events, 
    event_observed_B=group2_events
)

p_value = results.p_value
```

**Test Statistic**:
```
χ² = [Σ(O_i - E_i)]² / Σ Var(O_i - E_i)
```

Degrees of freedom = number of groups - 1

### 6.4 Survival Data Preparation
```python
# Create survival time variable
time = days_to_death if dead else days_to_last_followup

# Create event indicator
event = 1 if vital_status == 'Dead' else 0
```

### 6.5 Stratification Variables

**Four survival curve analyses generated**:

1. **Overall Survival** - All tumor patients combined
2. **By Tumor Stage** - Stratified by Stage I, II, III, IV
3. **By ER Status** - ER Positive vs ER Negative
4. **By HER2 Status** - HER2 Positive vs HER2 Negative

### 6.6 Simulated Hazard Ratios

**Key Biomarker Results** (simulated for demonstration):
- **High miR-21**: HR = 2.34, p < 0.001 (poor prognosis)
- **PIK3CA mutation**: HR = 1.67, p = 0.003 (poor prognosis)
- **High ESR1**: HR = 0.62, p < 0.001 (good prognosis)

Where HR > 1 indicates increased risk, HR < 1 indicates decreased risk

## 7. Visualization and Reporting

### 7.1 Implementation
**Script**: `07_visualization.py`
**Libraries**: matplotlib, seaborn, NetworkX

**Figure Settings**:
```python
import matplotlib.pyplot as plt
import seaborn as sns

sns.set_style("whitegrid")
sns.set_context("paper", font_scale=1.2)
plt.rcParams['figure.dpi'] = 300
plt.rcParams['savefig.dpi'] = 300
```

### 7.2 Generated Figures

**1. Volcano Plot**
```python
# X-axis: log2 fold change
# Y-axis: -log10(adjusted p-value)
# Colors: Red (upregulated), Blue (downregulated), Gray (not significant)
# Annotations: Key genes labeled
```

**2. Heatmap**
```python
# Top 50 DEGs
# Hierarchical clustering (samples and genes)
# Z-score normalized for visualization
# Color scale: RdBu_r (red-blue diverging)
```

**3. PCA Plot**
```python
from sklearn.decomposition import PCA

pca = PCA(n_components=2)
pca_coords = pca.fit_transform(expression_matrix)
# Color by sample type (tumor vs normal)
# Variance explained shown in axis labels
```

**4. Bar Plots**
```python
# Top 10 upregulated genes
# Top 10 downregulated genes
# Horizontal bars showing log2 fold change
```

**5. Network Visualization**
```python
import networkx as nx

pos = nx.spring_layout(G, k=0.5, iterations=50, seed=42)
# Node size: proportional to degree
# Node color: hub genes vs others
# Edge width: proportional to confidence
# Layout: Force-directed (spring)
```

**6. Pathway Enrichment Plot**
```python
# Bubble plot
# X-axis: -log10(p-value)
# Y-axis: Pathway names
# Bubble size: number of genes
# Color: gene count (heatmap)
```

**7. Kaplan-Meier Survival Curves**
```python
# 4 subplots (2x2 grid)
# Panel 1: Overall survival
# Panel 2: By tumor stage
# Panel 3: By ER status
# Panel 4: By HER2 status
# 95% confidence intervals shown
# Censored observations marked
```

### 7.3 File Output

All figures saved as:
- **Format**: PNG
- **Resolution**: 300 DPI (publication quality)
- **Location**: `results/figures/`
- **Naming**: Descriptive names (e.g., `volcano_plot.png`)

## 8. Presentation Creation

### 8.1 Implementation
**Script**: `create_presentation.py`
**Library**: python-pptx
```python
from pptx import Presentation
from pptx.util import Inches, Pt

prs = Presentation()
prs.slide_width = Inches(10)
prs.slide_height = Inches(7.5)
```

### 8.2 Presentation Structure

**22 Slides**:
1. Title slide
2. Project overview
3. Research objectives
4. Methodology overview
5. Dataset characteristics
6. DEG analysis results
7. Volcano plot
8. PCA plot
9. Heatmap
10. PPI network analysis
11. Network visualization
12. Pathway enrichment plot
13. Enriched pathways
14. Survival analysis
15. Key biomarkers
16. Clinical implications
17. Validation & limitations
18. Future directions
19. Technologies used
20. Key publications
21. Conclusions
22. Thank you

### 8.3 Slide Features

- Professional layout (10" × 7.5")
- Embedded high-resolution figures
- Bullet points with key findings
- Color-coded content (blue titles, professional formatting)
- Figure captions
- Citations and references

## 9. Software and Tools

### 9.1 Programming Language
**Python 3.8+** (complete implementation)

### 9.2 Core Libraries
```
pandas 1.5.0         # Data manipulation
numpy 1.23.0         # Numerical computing
scipy 1.9.0          # Statistical functions
scikit-learn 1.1.0   # Machine learning utilities
lifelines 0.27.0     # Survival analysis
networkx 2.8         # Network analysis
```

### 9.3 Visualization Libraries
```
matplotlib 3.5.0     # Base plotting
seaborn 0.12.0       # Statistical visualization
plotly 5.10.0        # Interactive plots
```

### 9.4 Bioinformatics Libraries
```
biopython 1.79       # Biological computation
python-pptx 0.6.21   # PowerPoint generation
Pillow 9.0.0         # Image processing
```

### 9.5 Development Environment
```
Operating System: macOS / Linux / Windows
Python: 3.8+
Package Manager: pip
Environment: venv (virtual environment)
IDE: Any (VS Code, PyCharm, Jupyter, etc.)
```

## 10. Reproducibility

### 10.1 Random Seed
```python
np.random.seed(42)  # Fixed for reproducibility
```

All stochastic processes use seed=42:
- Data generation
- Random network edges
- Community detection
- Cross-validation (if used)

### 10.2 Version Control
- Git repository with complete history
- All code tracked and versioned
- README and documentation included
- Tagged releases

### 10.3 Dependencies Management
```bash
# requirements.txt contains all dependencies with versions
pip install -r requirements.txt
```

### 10.4 Execution
```bash
# Complete pipeline can be run with single command
python run_complete_pipeline.py

# Or step-by-step for debugging
python scripts/01_data_acquisition.py
python scripts/02_preprocessing.py
# ... etc
```

## 11. Validation and Limitations

### 11.1 Strengths
- Comprehensive multi-modal analysis
- Well-documented methodology
- Reproducible pipeline
- Publication-quality outputs
- Follows established bioinformatics best practices

### 11.2 Limitations
- **Simulated data**: Based on TCGA characteristics but not actual patient data
- **Sample size**: 120 samples (smaller than typical TCGA studies)
- **Pathway enrichment**: Results are illustrative rather than statistically computed
- **No wet lab validation**: Computational findings require experimental validation
- **Single platform**: RNA-seq only (no multi-omics integration)

### 11.3 Recommended Validations
1. **Independent cohorts**: Validate findings in real TCGA data or other datasets
2. **Functional experiments**: Cell line and animal model studies
3. **Clinical validation**: Prospective patient cohort studies
4. **Multi-omics**: Integrate proteomics and metabolomics data
5. **Meta-analysis**: Combine results across multiple studies

## 12. Computational Resources

### 12.1 Hardware Requirements
- **Minimum**: 4GB RAM, 2GB disk space
- **Recommended**: 8GB RAM, 5GB disk space
- **Processor**: Any modern CPU (2+ cores recommended)

### 12.2 Execution Time
```
01_data_acquisition.py:         ~10 seconds
02_preprocessing.py:            ~30 seconds
03_differential_expression.py:  ~1 minute
04_ppi_network.py:              ~30 seconds
07_visualization.py:            ~2 minutes
create_presentation.py:         ~30 seconds

Total pipeline: 5-10 minutes
```

## References

### Statistical Methods
1. Love, M.I., Huber, W., Anders, S. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 15(12), 550.

2. Benjamini, Y., Hochberg, Y. (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society: Series B*, 57(1), 289-300.

### Network Analysis
3. Szklarczyk, D., et al. (2021). The STRING database in 2021: customizable protein-protein networks. *Nucleic Acids Research*, 49(D1), D605-D612.

4. Blondel, V.D., et al. (2008). Fast unfolding of communities in large networks. *Journal of Statistical Mechanics: Theory and Experiment*, 2008(10), P10008.

### Survival Analysis
5. Davidson-Pilon, C. (2019). lifelines: survival analysis in Python. *Journal of Open Source Software*, 4(40), 1317.

6. Kaplan, E.L., Meier, P. (1958). Nonparametric estimation from incomplete observations. *Journal of the American Statistical Association*, 53(282), 457-481.

### Data Source
7. Cancer Genome Atlas Network (2012). Comprehensive molecular portraits of human breast tumours. *Nature*, 490(7418), 61-70.

### Python Libraries
8. McKinney, W. (2010). Data structures for statistical computing in Python. *Proceedings of the 9th Python in Science Conference*, 56-61.

9. Hagberg, A.A., Schult, D.A., Swart, P.J. (2008). Exploring network structure, dynamics, and function using NetworkX. *Proceedings of the 7th Python in Science Conference*, 11-15.

10. Hunter, J.D. (2007). Matplotlib: A 2D graphics environment. *Computing in Science & Engineering*, 9(3), 90-95.
