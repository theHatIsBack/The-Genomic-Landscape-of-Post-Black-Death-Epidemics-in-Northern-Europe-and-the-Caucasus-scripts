#!/bin/bash

#setting up the session 
#defining variables
tree=/RAID/data/Yersinia_Pestis/filtering_pipeline/SNP_filtering_pipeline_output/final_output/pathphynder_paper_2025/required/input_tree.nwk
ref=/RAID/data/Yersinia_Pestis/refrence/GCF_000009065.1_ASM906v1_genomic_no_plasmids_test.fna

#defining programs
source activate pathPhynder

###### pathPhynder best path method ######

#Prepare data - this will output a bed file for calling variants and tables for pylogenetic placement
pathPhynder -s prepare \
	-i ${tree} \
	-p phynder_output_prepare \
	-f ./branches.snp \
	-r ${ref} \
	-q 30 \
	-c 0.9 

#runing pathfinder
pathPhynder -s all \
	-i ${tree} \
	-p tree_data/phynder_output_prepare \
	-l /RAID/data/Yersinia_Pestis/filtering_pipeline/SNP_filtering_pipeline_output/final_output/pathphynder_paper_2025/required/bamfiles.txt \
	-r ${ref} \
	-q 30 \
	-c 0.9 

