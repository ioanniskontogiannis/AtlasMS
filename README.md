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
