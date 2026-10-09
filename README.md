# AtlasMS
AtlasMS is a comprehensive MS² spectral library for food and environmental contaminants, together with the automated workflow used for its construction, harmonization, annotation, quality assessment, and maintenance. This is a resusable and scalable workflow. Users can add more LC-MS/MS spectra and expand AtlasMS.
 
The project integrates spectra from multiple public repositories and applies a reproducible processing pipeline to generate a curated, exposomics-oriented spectral resource for suspect screening and non-target analysis.

![Workflow overview](overview_figure.png)
*Figure. General representation of the workflow. GNPS, MoNA, Enveda-180, MSnLib, and MassBank were used as input candidate spectral libraries. Each library underwent the five different processing steps of the workflow (metadata harmonization, spectral cleaning, exposomics metadata tagging, spectral deduplication, and quality assessment score), resulting in an aggregated cleaned and harmonized “megalibrary”. The output of the workflow is the MGF file of the harmonized megalibrary, the SQLite database with the list of unique hashes (entries) in the megalibrary. In addition, an MGF file of the spectra that did not pass the requirements of the workflow and were filtered out, alongside a TXT file of the filtered-out report that states how many spectra were discarded by each function.*

## Overview
This workflow is divided into 5 different sections:
1. Metadata Harmonization
2. Spectral Cleaning
3. Exposomics Metadata Tagging
4. Spectral Deduplication
5. Spectral Quality Assessment

## Input
The candidate spectral libraries can be in multiple input formats: mzML, JSON, MGF, MSP, mzXML, USI, and pickle

Candidate Libraries used for AtlasMS:
- GNPS
- MoNA
- MassBank
- MSnLib
- Enveda-180

## Output
1.	An MGF file of the harmonized megalibrary
2.	An MGF file containing the filtered out spectra for further examination
3.	A TXT file containing a global removal report listing how many spectra each function filtered out
4.	A db file (SQLite database) containing the unique hashes (unique spectrum representations) of all added spectra

## Usage
This workflow works whether the user wants to expand AtlasMS or build a new aggregated spectral library.
The user has to provide the paths needed in the beginning of "workflow.ipynb" notebook:
1. cecscreen_path = Chemical List CECSCREEN excel file
2. pubchemlite_path = CSV file with PubChemLite annotations
3. norman_folder_path= path with the folder of the 18 csv files used from NORMAN
4. library_folder_path = Folder with candidate spectral libraries
5. user_db_path = Path to another excel or csv file with exposomics annotations.
      The workflow searhes for an "InChIKey" column, parses it and uses the info to store new annotations in the metadata. It searches for matches         of the full InChIKey and the first block (first 14 characters), and stores the info under two new metadata keys, using the name of the file           provided. For example:
           user_db file name: mzCloud_Compounds.csv then the metadata keys will be:
           MZCLOUD_COMPOUNDS_FULL=TRUE/FALSE
           MZCLOUD_COMPOUNDS_14=TRUE/FALSE
           

All files used for this specific project are available at Zenodo.

## Getting Started

### 1. Clone the Repository

```bash
git clone https://github.com/ioanniskontogiannis/automated_spectral_library_processing.git
cd automated_spectral_library_processing
```

### 2. Create the Conda Environment

Create the environment using the provided `environment.yml` file:

```bash
conda env create -f environment.yml
```

### 3. Activate the Environment

```bash
conda activate AtlasMS
```

### 4. Register the Environment as a Jupyter Kernel if the Python Environment is not visible

To make the environment available in Jupyter Notebook and Jupyter Lab:

```bash
python -m ipykernel install --user --name AtlasMS --display-name "Python (AtlasMS)"
```

### 5. Select the Correct Kernel

When opening a notebook, select:

```text
Python (AtlasMS)
```

from the available kernels.

