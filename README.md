# SNPeBoT2

SNPeBoT2 is a downloadable package for predicting the effect of SNPs on transcription factor binding and disease association.

---

## Table of Contents

- [Installation](#installation)
  - [Build the rsID lookup database](#build-the-rsid-lookup-database)
- [Usage](#usage)
  - [Predict SNP Effect](#predict_snp_effectsh)
  - [Run Association Analysis](#runassocsh)

---

## Installation

1. **Download this repository**

2. **Create and activate the Conda environment** from the SNPeBoT2 directory. The environment targets Linux x86-64 and uses TensorFlow 2.18 on CPU.

   ```bash
   CONDA_CHANNEL_PRIORITY=strict conda env create -f environment.yml
   conda activate snpebot_2
   ```

3. **Install and configure ModCRElib in the same environment.** Use your existing packaged checkout or clone the upstream revision below. The editable install keeps ModCRElib's configuration and data paths tied to its checkout. [ModCRElib setup](https://github.com/structuralbioinformatics/ModCRElib/tree/f343b9a20f4365285601f971ec3cf6f3adaac259)

   ```bash
   git clone https://github.com/structuralbioinformatics/ModCRElib.git ../ModCRElib
   git -C ../ModCRElib checkout f343b9a20f4365285601f971ec3cf6f3adaac259
   python -m pip install --no-deps -e ../ModCRElib
   python -m pip check
   modcrelib pwm --help
   ```

   In the checkout's `ModCRElib/configure/config.ini`, set `python_path` and the paths for Conda-managed executables to the actual directory printed by `echo "$CONDA_PREFIX/bin"`. Configure the ModCRElib data and any external tools required by your workflow (such as X3DNA or licensed MODELLER) according to its installation instructions.

   The pipeline looks for the PDB and PBM databases at `ModCRElib/pdb` and `ModCRElib/pbm` relative to the SNPeBoT2 checkout. For databases elsewhere, set these variables before running the pipeline.

   ```bash
   export MODCRE_PDB_DIR=/path/to/ModCRElib/pdb
   export MODCRE_PBM_DIR=/path/to/ModCRElib/pbm
   ```

4. **For association analysis**, download the required data files into `AssociationFilter/`. Decompress the TFLink and ABC files.
   - [TFLink_Homo_sapiens_interactions_All_simpleFormat_v1.0.tsv.gz](https://cdn.netbiol.org/tflink/download_files/TFLink_Homo_sapiens_interactions_All_simpleFormat_v1.0.tsv.gz)
   - [AllPredictions.AvgHiC.ABC0.015.minus150.ForABCPaperV3.txt.gz](https://mitra.stanford.edu/engreitz/oak/public/Nasser2021/AllPredictions.AvgHiC.ABC0.015.minus150.ForABCPaperV3.txt.gz)
   - [disgenet/all_gene_disease_pmid_associations.tsv.gz](https://www.disgenet.org) **Store in AssociationFilter/disgenet/, An account is required to access disgenet (Free for academic purposes)**
   - [GENCODE v50 annotation](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/gencode.v50.annotation.gtf.gz), retained as `gencode.v50.annotation.gtf.gz`

### Build the rsID lookup database

Build `rsidMap/snp_harm.db` before using `Predict_SNP_effect.sh` with input type `file` or `rsid`. These modes resolve rsIDs to GRCh38 coordinates and alleles locally, then fetch flanking sequences from Ensembl REST. Preformatted `asb` input already contains the sequences and skips this step.

The source is the GRCh37/GRCh38 SNP Harmoniser archive based on dbSNP build 155. The download is about 5.5 GB, and the resulting SQLite database was about 32 GiB in our setup. Allow additional temporary disk space for SQLite to build the index. [SNP Harmoniser dataset and checksum](https://zenodo.org/records/20806170)

From the repository root with `snpebot_2` active, run the commands below. **The builder replaces an existing `rsidMap/snp_harm.db`.** Move an existing database aside if you want to keep it. The input archive should stay compressed.

```bash
archive=NCBI_Hsapiens_dbSNP155_GRCh37_GRCh38.p13_split_multiallelics_MAF0_0001_ALL_matches.txt.gz
curl --fail --location --output "rsidMap/$archive" \
  "https://zenodo.org/records/20806170/files/$archive?download=1" &&
  (cd rsidMap && python generate_db.py)
```

Wait for `Done! Database is completely rebuilt and ready to use.` The builder writes the database in `rsidMap/`. Run the prediction pipeline from the repository root so it can resolve that relative path.

### Set up ontology evaluation

The optional `evaluate_disease_predictions_v2.py` script uses Pronto from the Conda environment. Save at least one ontology under `ontologies/`, for example [Mondo as `mondo.obo`](https://purl.obolibrary.org/obo/mondo.obo). The evaluator also accepts [HPO as `hp.obo`](https://purl.obolibrary.org/obo/hp.obo), [EFO as `efo.owl`](https://www.ebi.ac.uk/efo/), and [Cell Ontology as `cl.owl`](https://purl.obolibrary.org/obo/cl.owl). Use the corresponding CLI options when the files are stored elsewhere.

---

## Usage

### `Predict_SNP_effect.sh`

Generates allele-specific binding (ASB) predictions for a list of reference and alternate sequences for a given transcription factor.

**Arguments:**

| # | Argument | Description |
|---|----------|-------------|
| 1 | `TF name` | Name or ID of the transcription factor (should match the ID used in arguments 3 and 4) |
| 2 | `job_id` | A unique job ID used to name output folders |
| 3 | `Variant input` | ASB file path, rsID-list file path, or a single rsID, as selected by argument 6 |
| 4 | `TF model` | Path to the model of the TF bound to DNA (can be generated with ModCRElib or another tool) |
| 5 | `template ID` | ID of the template used in the model. If ModCRElib was used, this can be found in the model filename. Otherwise, use `general` |
| 6 | `input type` | Use `asb` for preformatted input, `file` for an rsID list, or `rsid` for a single rsID |

Run both scripts from the checkout root with `snpebot_2` active. For example, `bash Predict_SNP_effect.sh SPI1 demo variants.tsv model.pdb general asb`. For `file` and `rsid` inputs, follow the [database setup instructions](#build-the-rsid-lookup-database).

**ASB input file format** (4 columns per SNP, tab-separated):

| Column | Description |
|--------|-------------|
| 1 | TF name |
| 2 | Reference sequence (51 nt, mutation at position 26) |
| 3 | Alternate sequence (51 nt, mutation at position 26) |
| 4 | SNP ID (recommended format: `{chr}-{position}-{ref allele}-{alt allele}-{TF name}`) |

Example row:
```
FIGLA   GGATTTATCCATGTTTTTGCATGTAGAGATGGCTTGAAAAACAAACTATAT   GGATTTATCCATGTTTTTGCATGTACAGATGGCTTGAAAAACAAACTATAT   chr7-133924858-G-C-FIGLA
```

**Output:**
- Models submitted by the user are stored in `Output_{job_id}/models_{job_id}/`
- SNP binding effect predictions are stored in `Output_{job_id}/Predictions_{job_id}.tsv`

---

### `RunAssoc.sh`

Predicts whether a SNP is associated with a disease, based on the output of `Predict_SNP_effect.sh`.

**Arguments:**

| # | Argument | Description |
|---|----------|-------------|
| 1 | `TF name` | UniProt ID of the transcription factor |
| 2 | `Chrom` | Chromosome on which the SNP is located |
| 3 | `Prediction` | Predicted binding effect from `Predict_SNP_effect.sh` (`gain`, `loss`, or `no-change`) |
| 4 | `Position` | Genomic position of the SNP |
| 5 | `job_id` | The job ID used in `Predict_SNP_effect.sh` |
| 6 | `Assembly` | Human genome assembly used for the SNP location (e.g. `hg38`) |
| 7 | `SNP ID` | The SNP ID as used in `Predict_SNP_effect.sh` |

**Output:**
- Results are stored in `Output_{job_id}/associations/assoc_{SNP_ID}.csv`

### `transfer_learning.py`

Fine tunes the general SNPeBoT2 model using transfer learning to user supplied data.

**Arguments:**
Details on input can be retrieved with the command `python transfer_learning.py --help`. 




