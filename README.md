# Objectives of this pipeline

This pipeline aims to perform gene predictions / annotation on metagenomic assemblies, spliting the contigs/scaffolds into different classes with Tiara (Eukaryiota, Archaea, Bacteria, Prokarya, and Plastid), predict Eukaryotic genes with MiniProt (to account for genes with introns) and the remaining classes with pyrodigal, generate databases of non-redundant proteins for each diferent classes with MMseqs, annotate the non-redundant proteins with EggNog v.3, propagate the annotations back to the samples, estabilish which genes are part of the core/acessory parts of the metagenomes of the different classes, and perform enrichment tests for the different classes of annotations from the eggnog output.


# Installation

The main dependencies are nextflow (https://www.nextflow.io/) and one of the several conda/mamba distributions (I have been using Miniforge). The easiest way is simple clone the git repository, but is also possible to download everything manually.
```bash
git clone https://github.com/rbelmontelopes/metASpipe.git
```

Additionally the following softwares will be installed in dedicated conda environments:
```bash
-blast/dustmasker
-eggnog / eggnog mapper v.3
-gffread
-miniprot
-pyrodigal
-tiara
```

## Parameters file

- The params.yml file control all the input parameters. The metagenome assemblies need to be passed in '.csv' file including a sample id (*sample_id* column), the path to the assembly file (*genome* column), and additional columns of categorical or continuous metadata to aggregate the functional profiles. The categorical columns should be passed for the *metadata_cols* parameter, while the continuous columns could be passed for the *continuous_cols* parameter.

- A protein db file is needed to run miniprot, and should be indicated in the params.yml file. The helper script *download_uniprot_nonvertebrates.sh* can download a subset of eukaryotic sequences from UniProt that not include vertebrate sequences, but is possible to use diferent protein databases for this step.

- If you already has the EggNog v.3 database for MMSeq you can indicate the path to the directory, if no *eggnog_db_dir* is indicated the pipeline will download the database automatically.

- The number of cpus is separated for some of the different processes, as the first steps (tiara, dustmasker, gene predictions) are fearsible to be run parallel, with *cpus* controlling the number of threads for all these processes. 

- The MMSeq process needs the outputs of these previous processes for all samples to generate the databases of non-redundant proteins so it can benefit for a larger number of processors (*mmseqs_cpus*). is possible to adjust the parameters for MMSeqs identity (*mmseqs_min_seq_id*) and coverage (*mmseqs_cov*). 

- The eggnog mapper process is the one that is more memory intensive, so it is possible to adjust the number of concurrent processes with *eggnog_max_forks*, as well as the number of CPUs used with *eggnog_cpus*

- The parameters for core/shell genes, minimum group size to be included in the comparisons, minimal number of samples to run correlations, minimum GO graph level for enrichment analysis, FDR cuttoff, and minimum fold enrichment can all be changed in the params.yml file.


# Usage

- As everything needed can be indicated in the params.yml file, the shorted command to run the analysis is:

```bash
nextflow run metASpipe.nf -params-file params.yml 
```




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
└── propagated_annotations
```

- The **clustered_proteins** folder will have the results of the MMSeqs clustering for all the different classes analyzed (Eukaryiota, Archaea, Bacteria, Prokarya, and Plastid) in different folders, including a fasta file with the non-redundant proteins and ".tsv" files indicating which proteins of each sample had been clustered.

- The **eggnog** folder will have the results of the eggnog annotations for the different classes analyzed (Eukaryiota, Archaea, Bacteria, Prokarya, and Plastid) in different folders (only the non-redundant proteins are directly annotated).

- The folders with the sample id's will have the results of tiara, dustmasker, and gene predictions by sample.

- The **functional_summaries** folder (also separated by classes) will have '.tsv' files with counts of genes by the categorical columns (grouped_matrices folder) and by sample (sample_matrices folder) for the diffent kinds of annotations, and also a overview '.tsv' file.

- In the **pangenome_enrichment** folder (also separated by classes), the *pangenome_tiers.tsv* files will have the occurence of the non-redundant proteins and their categorization as core or shell genes at global and sample levels, while hte *pangenome_summary.tsv* files will have the totals of core/shell genes globally and by sample. The subfolder *enrichment* holds the enrichment test results for each of the different kinds of annotations.

- The **propagated_annotations** folder (also separated by classes) holds a *gene_sharing_matrix.tsv* file that indicates how many genes were assigned to the non-reduntant gene clusters per sample, and subsets of the eggnog annotations for each sample, progagated using the non-reduntant gene clusters annotations.



## Limitations

- To be done


