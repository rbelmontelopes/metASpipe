# Objectives of this pipeline

This pipeline aims to perform gene predictions / annotation on metagenomic assemblies, spliting the contigs/scaffolds into different classes with Tiara (Eukaryiota, Archaea, Bacteria, Prokarya, and Plastid), predict Eukaryotic genes with MiniProt (to account for genes with introns) and the remaining classes with pyrodigal, generate databases of non-redundant proteins for each diferent classes with MMseqs, annotate the non-redundant proteins with EggNog-mapper v.3 and Eggnog v.7 database, propagate the annotations back to the samples, estabilish which genes are part of the core/acessory parts of the metagenomes of the different classes, and perform enrichment tests for the different classes of annotations from the eggnog output.


# Installation

The main dependencies are nextflow (https://www.nextflow.io/) and one of the several conda/mamba distributions (I have been using Miniforge). The easiest way is simple clone the git repository, but is also possible to download everything manually.
```bash
git clone https://github.com/rbelmontelopes/metASpipe.git
```

Additionally the following softwares will be installed in dedicated conda environments:
```bash
- blast/dustmasker
- eggnog mapper v.3 / eggnog db v. 7 
- gffread
- miniprot
- mmseqs2
- pyrodigal
- tiara
```

# Usage

- As everything needed can be indicated in the params.yml file, the shorted command to run the analysis is:

```bash
nextflow run metASpipe.nf -params-file params.yml 
```

## Parameters file

- The params.yml file control all the input parameters. The metagenome assemblies need to be passed in '.csv' file including a sample id (*sample_id* column), the path to the assembly file (*genome* column), and additional columns of categorical or continuous metadata to aggregate the functional profiles. The categorical columns should be passed for the *metadata_cols* parameter, while the continuous columns could be passed for the *continuous_cols* parameter. In the absence of continuous metadata, pass *continuous_cols: null*.

- A protein db file is needed to run miniprot, and should be indicated in the params.yml file. The helper script `download_uniprot_nonvertebrates.sh` can download a subset of eukaryotic sequences from UniProt that not include vertebrate sequences, but is possible to use different protein databases for this step.

- If you already has the EggNog v.7 database for MMSeqs2 you can indicate the path to the directory, if no *eggnog_db_dir* is indicated the pipeline will download the database automatically.

- The number of cpus is separated for some of the different processes, as the first steps (tiara, dustmasker, gene predictions) are fearsible to be run parallel, with *cpus* controlling the number of threads for all these processes. 

- The MMSeqs2 process needs the outputs of these previous processes for all samples to generate the databases of non-redundant proteins so it can benefit for a larger number of processors (*mmseqs_cpus*). is possible to adjust the parameters for MMSeqs identity (*mmseqs_min_seq_id*) and coverage (*mmseqs_cov*). 

- The eggnog mapper process is the one that is more memory intensive, so it is possible to adjust the number of concurrent processes with *eggnog_max_forks* (it will use around 40Gb RAM by fork, and show peaks of more than 60Gb RAM), as well as the number of CPUs used with *eggnog_cpus*.

- The parameters for core/shell genes, minimum group size to be included in the comparisons, minimal number of samples to run correlations, minimum GO graph level for enrichment analysis, FDR cuttoff, and minimum fold enrichment can all be changed in the params.yml file.


# Expected results

- The directory with the results is structured as following:

```bash
.
├── clustered_proteins
├── eggnog
├── sample_1
...
├── sample_X
├── functional_summaries
├── pangenome_enrichment
├── pangenome_plots_and_filtered
└── propagated_annotations
```

- The **clustered_proteins** folder will have the results of the MMSeqs clustering for all the different classes analyzed (Eukaryiota, Archaea, Bacteria, Prokarya, and Plastid) in different folders, including a fasta file with the non-redundant proteins and ".tsv" files indicating which proteins of each sample had been clustered.

- The **eggnog** folder will have the results of the eggnog annotations for the different classes analyzed (Eukaryiota, Archaea, Bacteria, Prokarya, and Plastid) in different folders (only the non-redundant proteins are directly annotated).

- The folders with the sample id's will have the results of tiara, dustmasker, and gene predictions by sample.

- The **functional_summaries** folder (also separated by classes) will have '.tsv' files with counts of genes by the categorical columns (grouped_matrices folder) and by sample (sample_matrices folder) for the diffent kinds of annotations, and also a overview '.tsv' file.

- In the **pangenome_enrichment** folder (also separated by classes), the *pangenome_tiers.tsv* files will have the occurence of the non-redundant proteins and their categorization as core or shell genes at global and sample levels, while hte *pangenome_summary.tsv* files will have the totals of core/shell genes globally and by sample. The subfolder *enrichment* holds the enrichment test results for each of the different kinds of annotations.

- In the **pangenome_plots_and_filtered** folder have the enrichment results filtered by FDR cutoff and fold enrichment values indicated in the *params.yml* file as well as simple plots of the enriched terms for the KEGG pathways, GO, and COG terms.

- The **propagated_annotations** folder (also separated by classes) holds a *gene_sharing_matrix.tsv* file that indicates how many genes were assigned to the non-reduntant gene clusters per sample, and subsets of the eggnog annotations for each sample, progagated using the non-reduntant gene clusters annotations.

## Caveats

- By default will occur the clustering of ultra-conserved housekeeping proteins such as histones (H3/H4), ubiquitin, actinin/tubulin, camodulin, and some core ribosomal proteins with identity larger than 99%. This should not affect the functional annotations as those ultra-conserved proteins have the same molecular functions, and the propagation of annotations keep the locus tags of the predicted genes per sample, allowing to track the number of gene copies in each sample.

# Funding

This pipeline was developed for the CRYPTOMARS project (Selbmann et al. 2025), with funding from the Italian Space Agency (Agenzia Spaziale Italiana) (2023-12-U.0).

# References

Cantalapiedra CP, Hernández-Plaza A, Letunic I, Bork P, Huerta-Cepas J. eggNOG-mapper v2: Functional Annotation, Orthology Assignments, and Domain Prediction at the Metagenomic Scale. Mol Biol Evol. 2021 Dec 9;38(12):5825-5829. doi: 10.1093/molbev/msab293. PMID: 34597405; PMCID: PMC8662613.

Larralde M.. Pyrodigal: Python bindings and interface to Prodigal, an efficient method for gene prediction in prokaryotes. Journal of Open Source Software 2022, 7(72), 4296, https://doi.org/10.21105/joss.04296

Hernández-Plaza A, Deng Z, Robledo-Yagüe F, Szklarczyk D, von Mering C, Bork P, Huerta-Cepas J. eggNOG v7: phylogeny-based orthology predictions and functional annotations. Nucleic Acids Res. 2026 Jan 6;54(D1):D402-D408. doi: 10.1093/nar/gkaf1249. PMID: 41359032; PMCID: PMC12807745.

Hyatt D, Chen GL, Locascio PF, Land ML, Larimer FW, Hauser LJ. Prodigal: prokaryotic gene recognition and translation initiation site identification. BMC Bioinformatics. 2010 Mar 8;11:119. doi: 10.1186/1471-2105-11-119. PMID: 20211023; PMCID: PMC2848648.

Karlicki M, Antonowicz S, Karnkowska A. Tiara: deep learning-based classification system for eukaryotic sequences. Bioinformatics. 2022 Jan 3;38(2):344-350. doi: 10.1093/bioinformatics/btab672. PMID: 34570171; PMCID: PMC8722755.

Li H. Protein-to-genome alignment with miniprot. Bioinformatics. 2023 Jan 1;39(1):btad014. doi: 10.1093/bioinformatics/btad014. PMID: 36648328; PMCID: PMC9869432.

Morgulis A, Gertz EM, Schäffer AA, Agarwala R. A fast and symmetric DUST implementation to mask low-complexity DNA sequences. J Comput Biol. 2006 Jun;13(5):1028-40. doi: 10.1089/cmb.2006.13.1028. PMID: 16796549.

Pertea G, Pertea M. GFF Utilities: GffRead and GffCompare. F1000Res. 2020 Apr 28;9:ISCB Comm J-304. doi: 10.12688/f1000research.23297.2. PMID: 32489650; PMCID: PMC7222033.

Selbmann L, Del Franco C, Stoppiello GA, Ripa C, Belmonte Lopes R, Donati C, Franceschi P, Garcia-Aloy M, Cemmi A, Di Sarcina I, Bazzano G, Ronsivalle C, Nenzi P, Murra D, Bollanti, Vicenti MA, Piccinini M, Baqué, Pedone M, Pezzilli S. The CRYPTOMARS project: a multi-omic approach for studying Antarctic cryptoendolithic communities as Martian-analog life-forms. International Journal of Astrobiology. 2025;24:e17. doi:10.1017/S1473550425100104

Steinegger M, Söding J. MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets. Nat Biotechnol. 2017 Nov;35(11):1026-1028. doi: 10.1038/nbt.3988. Epub 2017 Oct 16. PMID: 29035372.
