#!/usr/bin/bash

################ setting up the session 

source activate iqtree2_env

#note this script was written with the intent of working with julia version 1.10.0 and above if you haven't imported the module/intalled please do so

#script location
pipeline=<path_to>/SNP_filtering_pipeline.jl


################ lauching the julia script that controls the pipeline

julia --threads 19 ${pipeline} -i <path_to>/example_metadata_table.tsv -S <path_to>/multivcfanalyzer/snpTable.tsv -m <path_to>/multivcfanalyzer/snpAlignment.fasta -t GTR+F+ASC+R2 -o <path_to>/filtering_pipeline
