# **PeptAffinity**

*A Shiny app for exploring the relationship between MS–derived peptide intensities and paired Olink assays.*

Read the publication here: [DOI: 10.1038/s42004-025-01753-2](https://doi.org/10.1038/s42004-025-01753-2) and please cite if you use the app!

PeptAffinity maps peptides detected in plasma proteomics data by MS onto their parent protein sequences, annotates isoforms and features (InterPro/Prosite domains, structural features), and visualizes correlations between peptide abundances and Olink assay measurements. This helps identifying regions of a protein that correlate to Olink assay measurements, and might highlight structural or domain hotspots of functional relevance in the plasma proteome.

**Getting started**

The app can be accessed at: https://peptaffinity.serve.scilifelab.se/

**Using the app code**

The app is hosted by scilifelab serve. All datasets used in the app are available in the repository data folder. If you want to run/adapt the app yourself, you can clone the repository from the latest stable tag version, set up dependencies in the renv.lock file, and deploy a docker using the dockerfile. You should supply your own docker and google analytics credentials. A data preprocessing script is also provided in the preprocessing/ folder, this can be used e.g. to update protein annotations with a new database version. Proteome databases used in the app were last obtained: April 16, 2025. The structural models used in the app were last updated: December 1, 2026.

The app is organized by: setup section, functions section, app section. Constants and style preferences are defined in the first section, all major and plotting functions are defined in the second section, and the ui and server of the shiny app are established in the third.

### Running with local structure files

Run `shiny::runApp("PeptAffinity")` from the repository root using the project's R environment. Put each completed structure in `pdb/` at the repository root, for example `pdb/AF-P02766-F1-model_v6.pdb`. Keep the exact isoform accession, including any suffix. The Structure tab reads only the selected isoform and verifies its sequence and residue numbering before mapping the MS–Olink correlations. The Sequence and All proteins tabs also work for isoforms awaiting a structure.

On SciLifeLab Serve, the structure directory is mounted at `/home/project-vol/pdb`. On another host, set the variable `PEPTAFFINITY_PDB_DIR` to an absolute directory readable by the Shiny process, or put `pdb/` beside `app.R`. The same app and Dockerfile serve all three layouts. The model files can be installed on the volume independently of the image.

If you do not supply local structure files, the structural features in the app can still be run, by querying https://www.alphafold.ebi.ac.uk/

The Human Protein Atlas uses AlphaFold3 to predict the structure of the selected protein in complex with its interaction partner. Select **Predicted complex (HPA)** and choose an **Interaction partner** when several are available. The app matches the model's Ensembl protein version to the isoform FASTA already in PeptAffinity and fetches the selected complex on demand. Ribbon colors show the selected isoform's median MS–Olink correlations. [Human Protein Atlas interactions](https://www.proteinatlas.org/humanproteome/interaction)

**Experimental PDB** lists chains that PDBe assigns to the selected isoform first, followed by structures that share a region with it. Within each group, entries are ranked by observed residue coverage, resolution and release date. The highest-ranked entry opens automatically. Only matching residues can show the selected isoform’s MS–Olink correlations. For a related chain, its PDB link includes the mapped residue count in the tooltip. [PDBe sequence mappings](https://www.ebi.ac.uk/pdbe/docs/sifts/) · [RCSB structure metadata](https://data.rcsb.org/)

**Also present** filters the PDB list by other molecules in the same entry. Search by molecule name, gene symbol or identifier. Choose a type such as **Glycans** to browse its suggestions. You can switch types directly or choose **Show all** to see all available types again. Each PDB entry in the filtered list contains every molecule you select. Remove a selection or choose **Clear all** to broaden the PDB list.


**User guide**

Protein Filters panel:

* Peptide Correlation: Range of peptide‑Olink correlations (based on the mean, median, or center values of peptide correlation per protein)

* Peptide Correlation Spread: Range for the variance across samples (based on standard deviation - SD, interquartile range - IQR, or range of peptide correlation per protein)

* Number of Peptides (≥): Minimum number of distinct peptides per gene ID

* Number of Isoforms (≥): Minimum number of protein isoforms detected

* Click “Clear all” to reset filters to include all valid peptide correlations
* The filter panel updates values automatically
* The tab retracts when you click again

Peptide Filters panel:

* Samples with peptide: Define sample detection criteria for peptides plotted (does not impact gene symbol filtering or summary statistics)

Home tab:

* Here you can find the tabs' structure for the app

Sequence tab:

* Select Gene & Isoform: Choose a gene symbol and its UniProt isoform

* The Sequence tab opens with **UniProt** and fetches annotations for the selected isoform on demand. **InterPro** and **Prosite** are also available. For an alternative isoform, the app checks UniProt’s documented sequence changes against the app FASTA before mapping shared features. [UniProt sequence annotations](https://www.uniprot.org/help/sequence_annotation)

* Open **Features** to browse UniProt groups or search by name or residue range. Choose a group name to browse it, **+** to select its features, or **−** to remove that group’s features. The map shows your selections across groups, or the active group if the selection is empty. The double chevron closes the menu and keeps your selections. **Show all** browses every group.

* Interactive Heatmap of the protein: Rows show peptides mapped along sequence; color scale indicates correlation between MS abundance and Olink NPX values

* The gray crosshair marks the residue and row under the pointer. Peptide hover shows the annotation at that residue, peptide ID and sequence, inclusive peptide coverage, MS–Olink correlation and sample count. Overlapping measurements occupy separate rows.

Structure tab:

* Click "Spin" in order to rotate the structure 

* The ribbon shows the median peptide correlation between MS abundance and Olink NPX at each covered residue. The surface uses the same hues with slightly higher saturation at 13% opacity. Unmapped regions appear gray. Hover over the ribbon to read a residue's value or use **Download PNG** to save the current view.

All proteins tab:

* Use this tab to guide your selections in the filter panel and to see how much of the dataset meets your parameters

* Scatter plots: Mean vs. SD and center vs. range plots for gene ID‑level statistics

# Our paper (please cite if you use our app): [Sissala, N., Babačić, H., Leo, I.R. et al. Comparative evaluation of Olink Explore 3072 and mass spectrometry with peptide fractionation for plasma proteomics. Commun Chem 8, 327 (2025).](https://doi.org/10.1038/s42004-025-01753-2)
Our previous preprint: [https://www.researchsquare.com/article/rs-6501601/v1](https://doi.org/10.21203/rs.3.rs-6501601/v1)

© 2025 Isabelle Leo Noora Sissala Haris Babačić
Apache 2.0 license


