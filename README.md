# Objectives of this pipeline

This pipeline aims to perform gene predictions / annotation on metagenomic assemblies, spliting the contigs/scaffolds into different classes with Tiara (Eukaryiota, Archaea, Bacteria, Prokarya, and Plastid), predict Eukaryotic genes with MiniProt (to account for genes with introns) and the remaining classes with pyrodigal, generate databases of non-redundant proteins for each diferent classes with MMseqs, annotate the non-redundant proteins with EggNog v.3, propagate the annotations back to the samples, estabilish which genes are part of the core/acessory parts of the metagenomes of the different classes, and perform enrichment tests for the different classes of annotations from the eggnog output.


# Installation

The main dependencies are nextflow (https://www.nextflow.io/) and one of the several conda/mamba distributions (I have been using Miniforge). The easiest way is simple clone the git repository, but is also possible to download everything manually.
```bash
git clone https://github.com/rbelmontelopes/metASpipe.git
```

## Parameters and limitations

- To be done


# Usage

- To be done
```bash
nextflow run metASpipe.nf -params-file params.yml 
```


# Expected results

- To be done


