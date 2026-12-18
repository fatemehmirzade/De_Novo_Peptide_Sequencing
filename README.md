# Characterizing Unexpected Peptides in Human Proteomics Data Using De Novo Peptide Sequencing

our pipeline take the unidentified medoid spectra of MassIVE dataset MSV000088598, run Casanovo on it, filter the predictions, splits them per dataset, removes human peptides and assigns the rest to taxa with Unipept.

Based on the foreign peptides we found we also built modular contaminant database that can be added to standard peptide identification pipelines (see [contaminant library](#contaminant-library)).

| Step | Spectra or peptides |
|------|---------------------|
| medoid spectra in MSV000088598 | 44,697,225 |
| after removing ANN-SoLo annotated spectra | 39,413,436 |
| casanovo predictions (charge 1 to 4) | 35,461,875 |
| after score and length filtering | 2,069,180 |
| after removing human peptides | 814,117 |

all results cover 216 public human proteomics datasets.

## repository layout

| Folder | Content |
|--------|---------|
| `codes/` | main pipeline scripts (steps 1 to 22 below) |
| `text_mining_pipeline/` | metadata extraction from the papers |
| `papers_text/` | text of the papers used as input for text mining |
| `text_mining_results/` | extracted metadata per dataset |
| `human_match/` | BLAST hits against the human proteome, per dataset |
| `filtered_tsv(No_Human)/` | peptides left after removing the human ones |
| `unipept_results/` | taxonomic assignments |
| `labelled_results/` | all datasets with a label per peptide (output of step 17) |
| `match_results/` | peptides mapped to the proteins of the label's proteome (step 18) |
| `proteomes/` | UniProt proteomes downloaded by step 18 (not in the repo) |
| `figures/` | combined figures and the single figures they are made from |
| `terminus/` | N- and C-terminal residue analysis |
| `contaminant_library/` | modular contaminant FASTA library built from proteins found in our study |

## pipeline (Codes/)

run the scripts in this order -> each script has its input and output paths as constant at top of the file so edit those before running.

1. **[filter_mgf.py](https://github.com/fatemehmirzade/De_Novo_Peptide_Sequencing/blob/main/Codes/filter_mgf.py)**
   remove the spectra that ANN-SoLo already identified & read the `spectra_ref` index of every PSM in the mzTab and stream the MGF, keeping only the spectra with no PSM.
   input: `cluster_ident_2.mgf`, `cluster_ident_n.mgf` and the matching mzTab files output: `cluster_unannotated_2.mgf`, `cluster_unannotated_n.mgf`
   
3. **[run_casanovo.sh](https://github.com/fatemehmirzade/De_Novo_Peptide_Sequencing/blob/main/Codes/Run_casanovo.sh)**
   slurm script that runs Casanovo 5.1.2 on both unannotated MGF files with default settings (`casanovo sequence <file>.mgf --model casanovo_v5_0_0.ckpt`) -> Output: one mzTab per MGF.

4. **[convert_mztab_tsv.py](https://github.com/fatemehmirzade/De_Novo_Peptide_Sequencing/blob/main/Codes/convert_mztab_tsv.py)**
   convert the PSM section of each Casanovo mzTab into a TSV file.

5. **[filter_by_casanovo_score.py](https://github.com/fatemehmirzade/De_Novo_Peptide_Sequencing/blob/main/Codes/filter_by_casanovo_score.py)** keep a PSM if the Casanovo score is at least 0.6 or between -0.4 and 0.0.

6. **[remove_modifications.py](https://github.com/fatemehmirzade/De_Novo_Peptide_Sequencing/blob/main/Codes/remove_modifications.py)** remove modifications from the sequences, so `LFM[Oxidation]GK` become `LFMGK`.

7. **[filter_by_length.py](https://github.com/fatemehmirzade/De_Novo_Peptide_Sequencing/blob/main/Codes/filter_by_length.py)** keeps peptide of 10 residue or more -> shorter peptides match too many unrelated proteins.

8. **[split_datasets.py](https://github.com/fatemehmirzade/De_Novo_Peptide_Sequencing/blob/main/Codes/split_datasets.py)** split PSMs per MassIVE dataset -> MSV ID is read from the spectrum title in the MGF, Output: `<MSV ID>.tsv` and `<MSV ID>_matched.mgf`.

9. **[merge_datasets.py](https://github.com/fatemehmirzade/De_Novo_Peptide_Sequencing/blob/main/Codes/merge_datasets.py)** merge the results of the two cluster size groups (`_2` and `_n`) for each dataset step 7 output have to be placed in the `cluster_ident_2_unannotated_data` and `cluster_ident_n_unannotated_data` folders first.

10. **[extract_sequence.py](https://github.com/fatemehmirzade/De_Novo_Peptide_Sequencing/blob/main/Codes/extract_sequence.py)** write a sequence only TSV (input for Unipept) and a FASTA file (input for BLAST) per dataset.

11. **[tsv_to_fasta.py](https://github.com/fatemehmirzade/De_Novo_Peptide_Sequencing/blob/main/Codes/tsv_to_fasta.py)** converts a sequence TSV to FASTA.

12. **[run_blast.sh](https://github.com/fatemehmirzade/De_Novo_Peptide_Sequencing/blob/main/Codes/run_blast.sh)** BLAST of the step 10 FASTA files against the human proteome (`blastp-short`, 100% query coverage, at least 90% identity) -> `mask_database.sh` builds the BLAST database from the human proteome with I and L merged, `mask_queries.py` merges I and L in the query FASTAs, `blast_foreign_peptides.slurm` is the slurm version (edit the account name). Output: `Human_match/<MSV ID>_human_matches.txt`.

13. **[terminus_plot.py](https://github.com/fatemehmirzade/De_Novo_Peptide_Sequencing/blob/main/Codes/terminus_plot.py)** plots the first and last residue of all peptides, as a quality check (Supplementary Figure S1) -> in the paper, K and R make up 91.72% of the C termini, as expected for trypsin.

14. **[filter_homo_by_sequences.py](https://github.com/fatemehmirzade/De_Novo_Peptide_Sequencing/blob/main/Codes/filter_homo_by_sequences.py)** remove the peptides that matched a human protein, leaving the foreign peptides & it needs `Human_match/<MSV ID>_human_matches.txt` which comes from a BLAST run of the step 9 FASTA files against human proteome (`blastp-short`, 100% query coverage, at least 90% identity).

15. **[Unipept_taxon.sh](https://github.com/fatemehmirzade/De_Novo_Peptide_Sequencing/blob/main/Codes/Unipept_taxon.sh)** slurm script running `unipept pept2lca --equate --all` on each dataset -> it give the lowest common ancestor, its rank and the full lineage for every peptide

16. **[label_peptides.py](https://github.com/fatemehmirzade/De_Novo_Peptide_Sequencing/blob/main/Codes/label_peptides.py)** combine the Unipept output of all datasets and give every peptide a label (taxon or contaminant group), with I and L treated as equal -> output `all_datasets_labelled.csv`.

17. **[map_peptides.py](https://github.com/fatemehmirzade/De_Novo_Peptide_Sequencing/blob/main/Codes/map_peptides.py)** map the peptides of one label to the proteins of the given proteomes -> output `<label>_custom_match.csv`. `run_match_all.py` runs every label of `proteomes.tsv`.

18. **[plot_taxonomy_heatmap.py](https://github.com/fatemehmirzade/De_Novo_Peptide_Sequencing/blob/main/Codes/plot_taxonomy_heatmap.py)** taxonomy figures: waffle and clustered heatmap of the percentage of unique peptides per dataset. Related: `plot_taxa_waffle.py` (waffle) and `sankey_per_dataset.py` (helper of the sankey figure). `pubstyle.py` holds the shared figure style (colour-blind-safe palette, fonts, export).

19. **[peptide_dotplots_batch.py](https://github.com/fatemehmirzade/De_Novo_Peptide_Sequencing/blob/main/Codes/peptide_dotplots_batch.py)** dot plots (protein x dataset, dot size = number of peptides) for every label. `single_protein_barplot.py` and `carnivora_cat_dog_barplot.py` draw the bar plots of single proteins (protein A, streptavidin, lysyl endopeptidase, cat versus dog).

20. **[fig_waffle_heatmap.py](https://github.com/fatemehmirzade/De_Novo_Peptide_Sequencing/blob/main/Codes/fig_waffle_heatmap.py)** combined figures: `fig_waffle_heatmap.py`, `fig_dotplots_barplots.py`, `fig_lysc_carnivora_dotplots.py`, `fig_sankeys.py` and `fig_heatmap_supplementary.py`. They are in `Figures/` together with the single figures they are made from.

21. **[candidate_proteins.py](https://github.com/fatemehmirzade/De_Novo_Peptide_Sequencing/blob/main/Codes/candidate_proteins.py)** list the candidate contaminant proteins (at least 3 peptides in at least 2 datasets) per label -> these are curated by hand into one csv per contaminant group.

22. **[fetch_uniprot_fasta.py](https://github.com/fatemehmirzade/De_Novo_Peptide_Sequencing/blob/main/Codes/fetch_uniprot_fasta.py)** download the FASTA of every protein in a curated csv (Swiss-Prot preferred), `run_fetch_uniprot_fasta_batch.py` runs it for all csv files. `build_optimal_library.py` merges the groups into the final library and `label_fasta.py` writes the `Cont_` headers with the `CONTAM_CAT=` and `CONTAM_REASON=` tags.

## text mining (Text_mining_pipeline/)

extract metadata from the papers of the 216 datasets, using DocETL agents& it is used to check whether the taxonomic results agree with what the papers report.

1. **[prepare_data.py](https://github.com/fatemehmirzade/De_Novo_Peptide_Sequencing/blob/main/Text_mining_pipeline/prepare_data.py)** read the paper text, splits it into sections (abstract, methods, supplementary and others) -> clean it and write `papers_dataset.json`.

2. **DocETL** one YAML per metadata category & each one run a map operation over the papers and extracts a set of fields:
   
   example for running -> docetl run 01_biological_info.yaml
   
   - `01_biological_info.yaml`: organism, strain, age, sex, organism part, specimen, treatment
   - `02_ms_instruments.yaml`: instrument, acquisition method, fragmentation, mass tolerances
   - `03_sample_prep.yaml`: labeling, enzyme, sample preparation
   - `04_separation.yaml`: chromatography and separation
   - `05_data_analysis.yaml`: search engine, database, analysis parameters
   - `06_clinical_experimental.yaml`: clinical and experimental design
   - `07_factor_values.yaml`: experimental factors

4. **[merge_and_generate_ann.py](https://github.com/fatemehmirzade/De_Novo_Peptide_Sequencing/blob/main/Text_mining_pipeline/merge_and_generate_ann.py)** merge the seven outputs per paper and writes the final annotation table.

input text goes in `Papers_text/` & output goes in `Text_mining_results/`.

## contaminant library

Widely used contaminant databases such as cRAP miss many of the foreign peptides we found, especially immunoprecipitation reagents, Mesomycoplasma and yeast. To close these gaps we built a modular contaminant library from the proteins found in this study. Human proteins are not included. 

The library is in `contaminant_library/`:

| Folder | Content |
|--------|---------|
| `Cell culture/` | FBS proteins, Matrigel (mouse extracellular matrix) components |
| `Immunoprecipitation/` | mouse, rabbit and bovine antibodies, protein A, streptavidin, NeutrAvidin |
| `Enzymes/` | digestion enzymes and other enzymes (LysC, SspA, Serratia nuclease) |
| `Environmental_contamination/` | Mesomycoplasma, yeast, Streptococcus, pet dander, lab environment proteins |
| `Other/` | other bovine, chicken, rabbit, rodent and Poaceae proteins |
| `All/` | `Complete_contaminant_list.fasta`, all modules combined |
| `contaminant_labels.tsv` | category, reason and source file for every accession (for reference) |

**how to use it**

add `All/Complete_contaminant_list.fasta` to your search database to use the full library or
pick only the modules that fit your protocol, e.g. the Mesomycoplasma file for cell culture data or the mouse antibody files only if you did immunoprecipitation.

The headers use the `Cont_` accession prefix and carry `CONTAM_CAT=` and `CONTAM_REASON=` tags, so contaminant hits are easy to recognize and filter after the search. The library can be extended with custom sequences specific to your protocol.

## data

input spectra and previous annotations: MassIVE `MSV000088598` (doi:10.25345/C52K34, `ftp://massive-ftp.ucsd.edu/v04/MSV000088598/`) and files are `cluster_ident_2.mgf` and `cluster_ident_n.mgf` and the ANN-SoLo results are `cluster_ident_2.mztab` and `cluster_ident_n.mztab`-> together about 168 GB.

Casanovo output for the 39,413,436 unidentified medoid spectra, plus supplementary tables and files: Zenodo, doi:10.5281/zenodo.22305568.

## requirements

- python 3.10 or newer. `pandas`, `matplotlib` and `seaborn` for steps 8 and 11, the other python scripts use the standard library only
- Casanovo 5.1.2 with the `casanovo_v5_0_0.ckpt` model and a GPU
- unipept CLI (needs Node.js)
- BLAST+ for the human filtering step
- steps 16 to 22: python packages in `Codes/requirements.txt` (`pandas`, `numpy`, `matplotlib`, `scipy`, `plotly`, `requests` and others), internet access for UniProt
- docETL and API key for the text mining pipeline
