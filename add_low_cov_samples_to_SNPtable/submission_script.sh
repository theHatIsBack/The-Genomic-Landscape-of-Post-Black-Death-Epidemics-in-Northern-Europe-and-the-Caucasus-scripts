#!/usr/bin/bash

################ setting up the session 

source activate iqtree2_env

#note this script was written with the intent of working with julia version 1.10.0 and above if you haven't imported the module/intalled please do so


################ lauching the julia script that controls the pipeline

julia --threads 40 /RAID/ugi/home/ucbtcrf/GitHub/y_pestis_project/add_low_cov_samples_to_SNPtable/add_low_cov_samples_to_SNPtable.jl --input_table "/RAID/ugi/home/ucbtcrf/GitHub/y_pestis_project/add_low_cov_samples_to_SNPtable/input.tsv" -o "/RAID/data/Yersinia_Pestis/filtering_pipeline/SNP_filtering_pipeline_output/final_output/low_cov_snps" -p "/RAID/ugi/home/ucbtcrf/GitHub/y_pestis_project/hot_region_analysis/regions2exclude_with-non-core_morelli-exclude_ref-errors_outsideMcMasterIntersect_Valtuena2022.gff" -r "/RAID/data/Yersinia_Pestis/refrence/GCF_000009065.1_ASM906v1_genomic_no_plasmids.fna" -S "/RAID/data/Yersinia_Pestis/filtering_pipeline/SNP_filtering_pipeline_output/final_output/filt_multiVCFAnalyzer_table/filtered_snp_table_no_homoplasys.tsv"

