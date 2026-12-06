# UC_Discovery_Project

### Project Overview
#### Investigation Goals
This project aims to investigate the genetic drivers of ulcerative colitis (UC), an inflammatory bowel disease, through the use of both traditional differential expression analysis (DEA) derived from unsupervised cluster labels and supervised ML techniques (classifier models). Comparison will be made between the disease relevant genes and cell types observed through both methodologies.

### Dataset 
123,006 cells from epithelial tissue, 21784 genes, 3 disease states (healthy, inflammatory UC tissue, non-inflammatory UC tissue)
across 18 UC patients and 12 healthy patients

Source data from the Broad institute: https://singlecell.broadinstitute.org/single_cell/study/SCP259/intra-and-inter-cellular-rewiring-of-the-human-colon-during-ulcerative-colitis?label=Best4%2B%20Enterocytes&cluster=Epithelial%20tSNE&spatialGroups=--&annotation=Cluster--group--study&subsample=100000

#### Analysis Pipeline
1. Quality control and data preprocessing (removal of low quality cells, count normalization and log1 transformation)
2. Cell type re-annotation into broad categories 
3. PCA reduction and tSNE visualization
4. Leiden clustering with hyperparameter sweep
5. Sample pseudobulking at cell type level and cluster assignment level
6. DEA (using cluster level pseudobulked samples)
7. Classifier training/testing (using cell type level psuedobulked samples; 1 model per cell type)
8. Comparison of results from unsupervised vs. supervised approaches and literature review of top genes

### Repository structure notes
All AnnData objects can be downloaded from git release.
Use venvs/full_requirements.txt to set up venv capable of running all pipeline steps. 

### AI Use Disclosure
Claude AI (Claude) was used to support code generation and debugging. All code was reviewed and tested by the authors. All analyses, results and interpretations are our own. 
