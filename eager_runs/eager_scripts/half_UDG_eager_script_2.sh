#!/usr/bin/bash 

#this version of the pipeline is based on ash's email describing her workflow 
nextflow=/RAID/programs/nextflow
source activate java_17
export _JAVA_OPTIONS=""

####start###
baseDir=/RAID/data/Yersinia_Pestis

#checking we have the most upto date version
${nextflow} pull nf-core/eager

#changing into the results directory
cd ${baseDir}/HR_analysis/HR_pipeline_output/mapping/eager_output/halfUDG/public_data/2nd_run_strict_mapping

#running the pipeline
CAPSULE_JVM_ARGS="-Xms4G -Xmx200G" NXF_VER=22.10.0 ${nextflow} run nf-core/eager -r 2.4.7 \
-c /RAID/ugi/home/ucbtcrf/GitHub/y_pestis_project/eager_runs/pestis.config \
-profile docker \
--min_adap_overlap 3 \
--fasta ${baseDir}/HR_analysis/HR_pipeline_output/ancestral_seq/tree/flt_snp_tree/great_polytomy_ref.fasta \
--input ${baseDir}/HR_analysis/HR_pipeline_output/mapping/eager_input/public_data/half_UDG_2.tsv \
--skip_adapterremoval \
--run_post_ar_trimming \
--post_ar_trim_front 1 \
--post_ar_trim_tail 1 \
--mapper bwaaln \
--bwaalnn 0.1 \
--bwaalnl 32 \
--run_bam_filtering true \
--bam_mapping_quality_threshold 37 \
--bam_unmapped_type discard
