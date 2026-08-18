#!/usr/bin/bash 

#this version of the pipeline is based on ash's 'UDG pestis capture mapping to CO92' profile 

nextflow=/RAID/programs/nextflow 
source activate java_17
export _JAVA_OPTIONS=""

####start###
baseDir=/RAID/data/Yersinia_Pestis

#checking we have the most upto date version
${nextflow} pull nf-core/eager

#changing into the results directory
cd ${baseDir}/this_study/eager_output/UDG

#running the pipeline
CAPSULE_JVM_ARGS="-Xms4G -Xmx200G" NXF_VER=22.10.0 ${nextflow} run nf-core/eager -r 2.4.7 \
-c /RAID/ugi/home/ucbtcrf/GitHub/y_pestis_project/eager_runs/pestis.config \
-profile docker \
--min_adap_overlap 3 \
--fasta ${baseDir}/refrence/GCF_000009065.1_ASM906v1_genomic_no_plasmids.fna \
--input ${baseDir}/this_study/eager_input/full_UDG.tsv \
--preserve5p \
--complexity_filter_poly_g \
--mapper bwaaln \
--bwaalnn 0.1 \
--bwaalnl 32 \
--run_bam_filtering true \
--bam_mapping_quality_threshold 37 \
--bam_unmapped_type discard \
--dedupper markduplicates
