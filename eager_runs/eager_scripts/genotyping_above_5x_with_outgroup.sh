#!/usr/bin/bash

#this version of the pipeline is for genotyping of the y. pestis bams

nextflow=/RAID/programs/nextflow
source activate java_17
export _JAVA_OPTIONS=""

####start###
baseDir=/RAID/data/Yersinia_Pestis

#checking we have the most upto date version
${nextflow} pull nf-core/eager

#changing into the results directory
cd ${baseDir}/genotyping/test_run

#running the pipeline
CAPSULE_JVM_ARGS="-Xms4G -Xmx200G" NXF_VER=22.10.0 ${nextflow} run nf-core/eager -r 2.4.7 \
-c /RAID/ugi/home/ucbtcrf/GitHub/y_pestis_project/eager_runs/pestis.config \
-profile docker \
-resume \
--fasta ${baseDir}/HR_analysis/HR_pipeline_output/ancestral_seq/tree/flt_snp_tree/great_polytomy_ref.fasta \
--input /RAID/ugi/home/ucbtcrf/GitHub/y_pestis_project/eager_runs/eager_input_files/pestis_genotyping_test.tsv \
--anno_file /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/ancestral_seq/tree/flt_snp_tree/adding_annotations/great_polytomy_ref.gtf \
--skip_fastqc \
--skip_adapterremoval \
--skip_preseq \
--skip_deduplication \
--skip_damage_calculation \
--run_genotyping \
--genotyping_tool ug \
--gatk_ug_out_mode EMIT_ALL_SITES \
--run_multivcfanalyzer \
--reference_gff_exclude "/RAID/ugi/home/ucbtcrf/GitHub/y_pestis_project/eager_runs/regions_to_exclude/regions2exclude_with-non-core_morelli-exclude_ref-errors_outsideMcMasterIntersect_Valtuena2022.gff" \
--min_genotype_quality 30 \
--min_base_coverage 3 \
--min_allele_freq_hom 0.9 
#--run_bcftools_stats \
#--run_bedtools_coverage

