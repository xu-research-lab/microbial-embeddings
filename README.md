# Ecological embeddings reveal microbial social niches that generalize across diseases

Code and data for the paper above. The social niche embeddings (SNEs) are learned
from >210,000 human gut microbiomes by the `membed` package in this repository.

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT) 

`membed` package adapts Natural Language Processing techniques to create Social Niche Embeddings (SNEs) for microbes based on their co-occurrence patterns across samples. These embeddings provide ecological representations of microbial taxa based on their community context.

![SNE](img/img1.png)

## Human gut microbiome resource

* **Pre-training Microbiome Biom Table:** [table_gut_all.biom](./data/table_gut_all.biom)
  * **Description:** This BIOM-format file contains **210,090 samples** and **14,093 microbial taxa** mapped to the SILVA SSU rRNA reference, representing one of the most comprehensive human gut microbiome datasets available.
* **SNEs (100-dimensional):** [social_niche_embedding_100.txt](./data/social_niche_embedding_100.txt)
  * **Description:** This Social Niche Embedding file provides 100-dimensional vectors encoding "social niche" for all 14,093 SILVA sequences representing human gut microbes, pretrained from the BIOM table described above.


## The `data/` directory

`data/` holds every input file the analyses read. Nothing in it is produced on
the fly: each file was either downloaded from a public database or built by the
pipelines in [`analysis/resources/`](./analysis/resources/). It contains:

* the two BIOM abundance tables - the full 210,090-sample gut compendium and the
  202,558-sample pre-training subset;
* the sample metadata for those tables, including the disease-benchmark labels;
* the pre-trained embeddings: the SNEs used in the paper, one SNE per
  co-occurrence metric, and the baseline embeddings (phylogeny-PCA, DNABERT-2)
  they are compared against;
* the SILVA 138.2 reference taxonomy and tree;
* `projects/`, the per-study ASV tables the compendium was assembled from.

See [data/README.md](./data/README.md) for a file-by-file description and for
how to load each format.


## Usage

**To reproduce our results, follow these steps to install and run the project.**

### Installation

We recommend using Conda to manage the environment and dependencies. Complete installation on a machine with 8 threads and 32GB of RAM usually takes around 45 minutes to download the repository (approx. 32GB total size) + 10 minutes for environment setup. Use a conda with the libmamba solver (conda >= 23.10, where it is the default) or mamba/micromamba: conda's older classic solver can spend well over half an hour and ~20 GB of RAM on this environment.

**Platform requirement & third-party license:** `membed glove-train` (Part 1, Step 4) shells out to the precompiled Stanford GloVe binaries bundled in `membed/glove_build/` (redistributed under the Apache-2.0 License; see `membed/glove_build/NOTICE` and `membed/glove_build/LICENSE-APACHE-2.0.txt`), which are x86-64 Linux executables. Generating SNEs therefore requires **Linux x86-64**; macOS and ARM machines cannot run the GloVe training step. Part 2 (classification with the provided pre-trained SNEs) is pure Python/PyTorch and runs on any platform.

0. **Clone the repository (recommended lightweight clone):**

   > **Important:** A plain `git clone` tries to pull all ~32 GB of Git LFS objects up front, which is slow and may fail if Git LFS is missing or hits bandwidth/quota limits. Always skip LFS smudging during clone and fetch only the data files you need in step 2. All code, notebooks, and small TSV fold lists are stored in regular Git and work immediately after cloning.

   ```bash
   GIT_LFS_SKIP_SMUDGE=1 git clone https://github.com/xu-research-lab/microbial-embeddings.git
   cd microbial-embeddings
   ```

1. **Create or Update Conda Environment:** Use the provided file to create a new, clean environment:

   ```bash
   # Create a new environment named 'membed'
   conda env create --name membed --file requirements_dev.yml
   conda activate membed
   ```

   The environment file pins `mkl<2024.1` and `setuptools<81`. PyTorch 1.10 does not work with newer versions of either: it fails with `undefined symbol: iJIT_NotifyEvent` or cannot import `pkg_resources`. If you install into an existing environment, apply the same pins: `conda install "mkl<2024.1" "setuptools<81"`.

   **GPU users:** the environment file pins only `pytorch=1.10.0`, so Conda installs the CPU build and classification silently falls back to CPU even when `--numb 0` is passed. To use a CUDA GPU, install the CUDA build into the same environment, picking the `cudatoolkit` version that matches your driver:

   ```bash
   conda install -n membed pytorch=1.10.0 cudatoolkit=11.3 "mkl<2024.1" -c pytorch -c conda-forge
   python -c "import torch; print(torch.cuda.is_available())"   # should print True
   ```

2. **Fetch the Git LFS data:**

   The `data/` directory is stored via [Git LFS](https://git-lfs.com). Until it is fetched, `data/` holds 134-byte text pointer files instead of the real data, and `biom.load_table()` fails with an uninformative parsing error. The Conda environment above already provides `git-lfs`. Without Conda, install it with your system package manager, e.g. `sudo apt install git-lfs`.

   ```bash
   git lfs install --local
   # Option A: fetch only specific large files needed for your task (recommended)
   git lfs pull --include="data/social_niche_embedding_100.txt,data/gut_pretraining.biom"
   # Option B: fetch the entire data/ directory
   # git lfs pull --include="data/*"
   # Self-check: this should report approx. 164M; a 134-byte file means LFS did not take effect
   ls -lh data/gut_pretraining.biom
   ```

   `.gitattributes` lists every LFS file by exact path. It carries no wildcard rules on purpose: the LFS quota is used up, so no new file may enter LFS. Large new data is published as a GitHub Release instead and added to `download_release_data.sh` (step 3).

3. **Fetch the Release-hosted analysis inputs (only needed to reproduce the analyses):**

   Some inputs under `analysis/` exceed GitHub's file size limits and are published as GitHub Releases. `git clone` never downloads Release files, so fetch them with one command from the repository root:

   ```bash
   bash download_release_data.sh                  # everything, ~5.7 GB download
   bash download_release_data.sh genome_mapping   # or only the groups you need
   ```

   | Group | Release | Files placed under `analysis/` |
   | --- | --- | --- |
   | `genome_mapping` | [genome-mapping-data-v1](https://github.com/xu-research-lab/microbial-embeddings/releases/tag/genome-mapping-data-v1) | `resources/genome_mapping/data/`: `bac120_metadata_r220.tsv.gz`, `barrnap.fna` |
   | `function_phylogeny_hgt` | [function-phylogeny-hgt-data-v1](https://github.com/xu-research-lab/microbial-embeddings/releases/tag/function-phylogeny-hgt-data-v1) | `function_phylogeny_hgt/data/`: `cooccur_otuembedding/table.co`, `picrust/bac_{KO,EC}_predicted.tsv` |
   | `metabolic_interaction` | [metabolic-interaction-data-v1](https://github.com/xu-research-lab/microbial-embeddings/releases/tag/metabolic-interaction-data-v1) | `metabolic_interaction/data/`: four `*.tsv` tables, `blast_output_bigg/`, `OTU_metabolic_model_M3/` |

   The script verifies each download by SHA-256, unpacks it into place and skips files that already exist, so it is safe to re-run. Without access to github.com, download an asset from the Release page by hand and put it in its target directory; the script then uses it. The unit and pipeline tests below do not need any of these files. The genome_mapping notebooks and `run_vsearch.sh` call the script for their own group automatically.

4. **Install the `membed` package:** Install in editable mode using pip (recommended for development):

   ```bash
   pip install -e .
   ```

   Alternatively, for a standard installation:

   ```bash
   pip install .
   ```

5. **Pip-only installation (without Conda):** If you already have Python >= 3.9 and do not want a Conda environment:

   ```bash
   pip install -r requirements.txt
   pip install .
   ```

   You still need `git-lfs` for step 2.

   The `requirements.txt` file lists the runtime dependencies (with lower bounds matching `requirements_dev.yml`); the Conda file additionally pins dev/analysis tools.

### Part 1: Generating SNEs

We adapt the **GloVe** (Global Vectors for Word Representation) model, a technique from natural language processing, to the field of microbiology. By learning from global co-occurrence statistics across more than 210,000 human gut microbiomes, the model embeds each microbe into a latent ecological space. 

- **Prerequisite:** A `biom` table (`table.biom`) containing OTU/ASV abundance data across many samples.

- **Step 1: Create a Feature Dictionary** This initial step creates a dictionary that maps each microbial feature (OTU/ASV) to a unique integer index and counts its non-zero occurrences across all samples. 

  ```bash
  membed dict -b table.biom -d feature-dict.csv
  ```

- **Step 2: Compute the Co-occurrence Matrix** A co-occurrence matrix is constructed by calculating the frequency or intensity of joint appearances for every pair of microbes across all samples.

  ```bash
  # Use the abundance_percentile metric
  membed cooccur -b table.biom -c table.co --metric abundance_percentile --cpus 28
  ```

  Note: You can see all available metrics with `membed cooccur --help`. The `abundance_percentile` metric was selected as the primary method in this study. 

  + **Parameters**:
    + `-b`: **[Required]** The input path for the BIOM-format file.
    + `-c`: **[Required]** The output path for the co-occurrence matrix file.
    + `--metric`: Specifies the method used to quantify the association strength between microbes. Options are presence/absence metrics (**russell_rao**, **jaccard**, **faith**), abundance-weighted metrics (**abundance_percentile**, **abundance_totalsum**), Bray-Curtis similarity (**braycurtis_percentile**, **braycurtis_totalsum**), and rank-weighted co-occurrence (**weighted_russell_rao**). The primary metric used in this study, `abundance_percentile`, is designed to overcome the limitations of other methods by assessing the **magnitude** of abundance for a more balanced evaluation, while also using a **percentile rank** transformation to ensure robustness against batch effects and extreme values.

- **Step 3: Calculate the `x_max` Hyperparameter**
  The `x_max` value is used to down-weight high-frequency co-occurrences during GloVe training, preventing them from dominating the loss function. For this purpose, the 80th percentile of the co-occurrence distribution is adopted as the threshold.

  ```bash
  membed build-x-max-file -c table.co -x xmax_file.npy --percentile_num 80
  ```

  + **Parameters**:
    + `-c`: **[Required]** The input co-occurrence matrix file generated in Step 2.
    + `-x`: **[Required]** The output path for the calculated `x_max` value, which will be saved in `.npy` format.
    + `--percentile_num`: The percentile of the co-occurrence distribution to use for calculating `x_max`. The recommended value is `80`.

- **Step 4: Train the GloVe Model to Generate Embeddings** The GloVe algorithm is trained using the co-occurrence matrix and the `x_max` value. 

  ```bash
  membed glove-train -d feature-dict.csv \
                     -c table.co \
                     -r ./result/ \
                     -x xmax_file.npy \
                     --lr 0.05 \
                     --embedding-size 100 \
                     --iter 100 \
                     --cpus 8
  ```
  
  - **Parameters**:
    - `-d`: **[Required]** The input feature dictionary file from Step 1.
    - `-c`: **[Required]** The input co-occurrence matrix file from Step 2.
    - `-x`: **[Required]** The input `x_max` file from Step 3.
    - `-r`: **[Required]** The output directory where results will be stored. The SNEs file will be saved in this directory with the name `embeddings_{embedding-size}.txt`.
    - `--lr`: Learning Rate. This hyperparameter controls the step size of weight updates during model optimization.
    - `--embedding-size`: Embedding Dimensionality. This defines the length of the vector that represents each microbe. A dimensionality of `100` was found to perform well in our study.
    - `--iter`: Number of Iterations. 
    - `--cpus`: Number of CPU Cores. 

### Part 2: Downstream Classification using SNE

The **membed class-attention** module is an attention-based classification model based on SNEs.

- **Prerequisites:**

  - Separate training, validation, and testing data (`train.biom`, `valid.biom`, `test.biom`)
  - A metadata file (`metadata.tsv`) mapping sample IDs from all three tables to their corresponding numeric class labels.
  - Pre-trained SNEs: `embeddings_100.txt`

- **Hardware Requirements:**
  - A CUDA GPU is recommended. The training loop falls back to CPU when `--numb` is negative (e.g. `--numb -1`) or when no CUDA device is available.
  - **Recommended:** At least 8GB VRAM for optimal performance.
  - `--numb` selects one zero-based CUDA device index; a negative value runs on CPU.
  - Memory: At least 32GB RAM for handling large datasets. 

- **Basic Example: Training an Attention-based Classifier (as used in our paper)**

  ```bash
  membed class-attention \
      --glove-embedding result/embeddings_100.txt \
      --train-biom train.biom \
      --valid-biom valid.biom \
      --test-biom test.biom \
      --metadata metadata.tsv \
      --labels-col group \
      --sample-id-col sample_id \
      --embedding-birnn attention_loo.pt \
      --plotfile-loss attention_loss.png \
      --plotfile-auc attention_auc.png \
      --pred-out predictions \
      --num-steps 600 \
      --num-epochs 100 \
      --loss BCEWithLogits \
      --p-drop 0.4 \
      --d-ff 200 \
      --head-hidden 64 \
      --d-model 100 \
      --n-layers 1 \
      --n-heads 1 \
      --weight-decay 0.0001 \
      --lr 0.001 \
      --batch-size 64 \
      --numb 0
  ```

  Alternatively, the same model configuration can be run directly from Python (as done in `analysis/Disease_classification_loo/run_attention_biom_with_SNEs.py`):

  ```python
  from membed.otu_attention import Attention_biom

  valid_record, test_metrics = Attention_biom(
      metadata="metadata.tsv",
      train_biom="train.biom",
      valid_biom="valid.biom",
      test_biom="test.biom",
      embedding_birnn="attention_loo.pt",
      plotfile_loss="attention_loss.png",
      plotfile_auc="attention_auc.png",
      pred_out="predictions",
      glove_embedding="result/embeddings_100.txt",
      labels_col="group",
      sample_id_col="sample_id",
      num_steps=600,
      num_epochs=100,
      loss="BCEWithLogits",
      p_drop=0.4,
      d_ff=200,
      head_hidden=64,
      d_model=100,
      n_layers=1,
      n_heads=1,
      weight_decay=0.0001,
      lr=0.001,
      batch_size=64,
      numb=0,
  )
  ```

  It returns `(valid_record, test_metrics)`: `valid_record` holds the metrics of the selected epoch, and `test_metrics` holds `auc`, `aupr`, `f1`, `mcc`, `acc`, and the confusion matrix `cm` at the frozen threshold.

  The validation table is never used for gradient updates. It selects the checkpoint and decision threshold; the test table is scored once with both choices frozen.

+ **Argument Explanation**
  + `--glove-embedding`, `--train-biom`, `--valid-biom`, `--test-biom`, `--metadata`: Specify the SNEs, three BIOM tables, and shared metadata. The metadata labels must already be numeric 0/1.
  + `--plotfile-loss`, `--plotfile-auc`, `--embedding-birnn`: Define the output paths for the training curves and selected model state. `--pred-out` writes `<prefix>_valid.csv` and `<prefix>_test.csv`.
  + `--labels-col group`: Informs the program that the column named `group` in the metadata file contains the classification labels.
  + `--num-epochs`, `--lr`, `--batch-size`, etc.: Set the model's hyperparameters, such as epochs, learning rate, batch size, and model dimensions, mirroring the definitions in your script.
  + The checkpoint is selected by validation loss with early stopping by default; other selection criteria (`select_by='auc'` or `select_by='last'`) are available through the Python API. Run `membed class-attention --help` for the full CLI option list.
  + `--numb 0`: Selects the single CUDA device `cuda:0`. A negative value (e.g. `--numb -1`) runs on CPU.
  + `--d-model 100`: Defines the model's internal dimensionality. **This value must exactly match the dimension of the input embeddings.**

## Running the tool on test data

To test the main functionalities of the `membed` package, we provide test data and scripts in the `tests/` directory.

### Test data

The test data includes:
- `tests/data/test_Glove.biom`: A small BIOM table for testing the GloVe embedding pipeline
- `tests/data/test_raw.biom`: A hand-made 5-feature by 3-sample table used by the pytest unit tests
- `tests/data/IBD_train.biom`, `tests/data/IBD_valid.biom`, `tests/data/IBD_test.biom`: Training, validation and testing data for classification
- `tests/data/metadata_IBD.txt`: Metadata file mapping sample IDs to labels. Note: the sample ID column in this file is named `sample` (not `sample_id`), so the classification commands above need `--sample-id-col sample` when run against this test data.

### Running the pytest test suite

The unit and smoke tests live in `tests/test_cooccur.py`, `tests/test_cli.py` and `tests/test_attention.py`:

```bash
conda activate membed
make test          # or: pytest
```

This runs the co-occurrence metrics and workflow tests (all 8 supported metrics against `tests/data/test_raw.biom`), CLI entry-point tests, and a 2-epoch CPU smoke test of the attention classifier on the IBD cohort (`tests/test_attention.py`, marked `slow`).

### Running the GloVe pipeline test

To test the GloVe embedding generation pipeline:

```bash
cd tests
bash run_glove.sh
```

**Expected output:** The script will generate embeddings in `tests/glove_output/` directory with detailed timing logs. Both test scripts write into `tests/glove_output/` and `tests/classification_output/`, which git ignores.

**Test results (on a machine with 32GB RAM, 8 CPU cores):**
- Total execution time: 00:04:24 (hh:mm:ss)
  - Feature dictionary: 00:00:34
  - Co-occurrence matrix: 00:01:09
  - x_max file: 00:00:04
  - GloVe training (100 iterations): 00:02:37
- Each step timing is recorded in `glove_output/pipeline_timing.log`

### Running the classification test

To test the attention-based classification module:

```bash
cd tests
bash run_classification.sh
```

**Device selection:** the script passes `--numb 0` (zero-based CUDA device index) by default and falls back to CPU automatically when no CUDA device is available. Override it via the `NUMB` environment variable, e.g. `NUMB=-1 bash run_classification.sh` to force CPU, or `NUMB=2 bash run_classification.sh` to use `cuda:2`.

**Expected output:** The script will train a classification model and save results in `tests/classification_output/` directory.

**Test results (on a machine with GeForce RTX 2080Ti GPU):**
- Total execution time: 00:00:45 (hh:mm:ss)
- Timing logs are saved in `classification_output/classification_time.txt`

### Notes:
- Ensure the Conda environment is activated before running tests: `conda activate membed`
- The test scripts include time tracking to help users estimate runtime on their own hardware
- Both scripts use conservative hyperparameters suitable for testing purposes

## Code Structure & Analysis Reproducibility


This repository is organized to reproduce every analysis presented in our paper. The `analysis/` directory contains subfolders, each corresponding to a specific figure or analytical theme. Each subfolder contains its own `README.md` with detailed descriptions and reproduction instructions.

- **`resources/`**: Scripts for building the pretraining 16S dataset and for collecting and mapping reference genomes to OTUs.
- **`sne_construction/`**: Co-occurrence metric comparison, SNE training, and embedding overview (t-SNE and tree visualizations). The reusable implementation lives in the `membed/` package; this folder retains the analysis wrappers and notebooks.
- **`synthetic_validation/`**: Validation of the SNE framework on synthetic CRM (consumer-resource model) communities (Fig. 1B-C, Extended Data Fig. 3), including data-size and embedding-dimension ablations.
- **`traits/`**: Trait analyses (Figure 2, Extended Data Fig. 5): trait annotation from BugBase, Traitar, and BacDive; PLS-DA against a phylogenetic null model; cross-database trait prediction; pretraining-size scaling.
- **`metabolic_interaction/`**: Pairwise metabolic interaction analysis (Fig. 3A-B): predicts BiGG gene profiles per OTU, builds CarveMe metabolic models, and scores pairs with SMETANA (MIP/MRO).
- **`function_phylogeny_hgt/`**: Ecological characterization of SNEs: agreement with phylogenetic distance and PICRUSt2-predicted function profiles, and prediction of horizontal gene transfer (HGT) between genome pairs.
- **`Disease_classification_loo/`**: Disease classification benchmark with leave-one-study-out / leave-one-disease-out validation: the SNE attention model vs. RF/SVM baselines, shuffled controls, alternative embeddings (phylo-PCA, DNABERT2), and model interpretation.

### Where each figure comes from

The Python notebooks need Jupyter, which `requirements_dev.yml` leaves out
(`conda install -n membed -c conda-forge jupyterlab`); the R notebooks need an R
kernel (IRkernel) with the packages listed in each directory's README.

Paths are under `analysis/`. "Yes" in the last column means the entry point was
executed end to end on a clean checkout of this repository and redrew the figure
from the result tables shipped here (and in the Releases), with no model training.

| Paper figure | Code | Redrawn from shipped results |
| --- | --- | --- |
| Fig. 1C | `synthetic_validation/data_size_ablation/datasize.py` | yes |
| Fig. 1B; Extended Data Fig. 3G-H | `synthetic_validation/embedding_validation/analysis_embedding.ipynb` | not as shipped: the notebook also reads `data/cooccurrence/table.co`, which is not included (see its README) |
| Extended Data Fig. 1B | `synthetic_validation/embedding_validation/analysis_distance_metrics.ipynb` | yes |
| Extended Data Fig. 3B | `synthetic_validation/visualization/box_plot_log.R` | yes |
| Fig. 2A-D; Extended Data Fig. 5 | `traits/traits_results.ipynb` (R); the Fig. 2A input comes from `traits/oxygen_vector.py` | yes |
| Fig. 3A-B | `metabolic_interaction/plot_resluts.R` | yes |
| Fig. 4A, 4D-G | `function_phylogeny_hgt/function_phylogeny_hgt_SNes_results.ipynb` (R) | yes |
| Fig. 4B-C | `function_phylogeny_hgt/run_SNE_phylo_function.py` | yes (KO and EC need the Release data) |
| Fig. 5A-I; Extended Data Figs. 7-9 | `Disease_classification_loo/disease_classification.ipynb` | yes |
| Extended Data Fig. 1A | `sne_construction/cooccurrence_metric_comparison/plot_metric_networks.R` | not tested |
| Extended Data Fig. 1C | `sne_construction/cooccurrence_metric_comparison/plot_mantel_heatmap.ipynb` | yes |
| Extended Data Fig. 3D | `sne_construction/sne_training/train_glove_embedding_size.sh` | trains the embeddings; no plotting script |
| Extended Data Fig. 4 | `sne_construction/embedding_overview/SNE_tree_overview.R` | yes |
| Extended Data Figs. 2, 3E-F, 6 | - | plotting code not included |

Fig. 1A and Extended Data Figs. 3A, 3C and 7A are schematics.

The compendium itself (`data/table_gut_all.biom`) is assembled from the
per-study tables in `data/projects/`; the per-study pipeline is in
`resources/16S_database/`, but the final merge and the compendium-level filters
described in the Methods are not scripted in this repository: studies keeping
under 90% of reads after closed-reference mapping, or with more than 25% chimeric
reads in more than 30% of their samples, were dropped, and samples with more than
5,000 reads and OTUs present in more than 100 samples were kept.
