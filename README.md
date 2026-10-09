# AtlasMS
AtlasMS is a comprehensive MS² spectral library tagged for food and environmental contaminants, together with the automated workflow used for its construction, harmonization, annotation, quality assessment, and maintenance. The workflow is built around the [matchms] (https://github.com/matchms/matchms) Python library and provides a reusable, reproducible, and scalable framework for processing and curating tandem mass spectra. Users can add more MS² spectra and compound databases to expand AtlasMS.
 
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
### Navigate to the Scripts Directory

```bash
cd scripts
```

### 4. Launch Jupyter

```bash
jupyter lab
```

or

```bash
jupyter notebook
```

All notebooks should automatically run using the Python interpreter from the `AtlasMS` environment.

### 5. Running the notebook

## Preparing Input Files

Before running any scripts, ensure that all required input files are available and that the paths specified in the scripts are updated to match their locations on your system.


### Configure Input and Output Paths

1. Open worfklow.ipynb notebook.
2. Locate the path configuration section near the beginning of the script.
3. Replace the example paths with the locations of your files and directories.
