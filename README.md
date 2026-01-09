## The data and python code for paper "Integrative analysis of single-cell and spatial transcriptomics identified tumor microenvironment heterogeneity and targeted therapies in glioblastoma".

### Data Description

-   **`HGNC.csv`** Mapping table for converting gene symbols to Entrez IDs.
-   **`DrugTargetNetwork.txt`** Drug–target association network.
-   **`HumanInteractome.tsv`** Edge list of the human protein–protein interaction (PPI) network.
-   **`HumanInteractome.npy`** Precomputed shortest-path distances between all protein pairs, available from *Zenodo (10.5281/zenodo.18182440)*.
-   **`CellTypeSpecificalPPIs.csv`** Cell-type-specific human protein–protein interaction networks.
-   **`MPGeneFrequency.csv`** Gene occurrence frequency within meta-program.

### Code Description

-   **`ModuleGeneration.py`** Generates disease modules from weighted disease gene signatures.
-   **`DrugPrediction.py`** Evaluates network overlap and proximity between drug targets and disease module genes.

## Tutorial: 

The code has been tested on Linux (Ubuntu 16.04) with Python 3.11.0 installed.

### Disease Module Generation

Disease modules are generated using the script `ModuleGeneration.py`. This script takes a weighted disease gene signature and a cell-type-specific protein–protein interaction (PPI) network as input, and performs multiple randomized experiments to construct disease-associated network modules under the scGPSnet framework.

#### Required Arguments

- `--genePath`  Path to the input disease gene signature file containing gene weights.
- `--ppiPath`  Path to the cell-type-specific human interactome edge list file.
- `--nExper`  Number of independent experiments to run.

Each experiment generates a disease module representing a connected subnetwork enriched for disease-related genes.

#### Example Usage

```bash
python ModuleGeneration.py \
  --genePath ./MPGeneFrequency.csv \
  --ppiPath ./CellTypeSpecificalPPIs.csv \
  --nExper 60000
```

The generated disease modules are saved to disk and used as input for downstream drug prediction analysis.

### Drug Prediction

Drug repurposing analysis is performed using the script `DrugPrediction.py`. This script predicts candidate drugs based on their network proximity to the disease modules.

#### Required Arguments

-   `--diseaseModulePath` Path to the generated disease module file.

#### Example Usage

```bash
python DrugPrediction.py \
  --diseaseModulePath ./output/DiseaseModuleSymbol.txt
```

This step prioritizes approved drugs whose targets are significantly close to the disease modules in the interactome, providing potential therapeutic candidates.

