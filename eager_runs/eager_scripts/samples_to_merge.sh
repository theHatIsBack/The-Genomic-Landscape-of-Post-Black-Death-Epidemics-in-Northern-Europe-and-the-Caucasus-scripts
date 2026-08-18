#!/usr/bin/bash

####start###
baseDir=/RAID/data/Yersinia_Pestis

#changing into the results directory
cd ${baseDir}/HR_analysis/HR_pipeline_output/mapping/bams/merged_bams

#merging all of the bams 
echo "				----------------------------------- merging bams -----------------------------------"

samtools merge -o CB010_merged.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/CB010_udgfull_libmerged_rmdup_UDG.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/CB010_rmdup_rmdup_mixed.bam 
samtools merge -o CB044_merged.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/CB044_udgfull_libmerged_rmdup_UDG.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/CB044_rmdup_rmdup_mixed.bam 
samtools merge -o CB045_merged.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/CB045_rmdup_rmdup_mixed.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/CB045U_YP_46_rmdup_UDG.bam 
samtools merge -o CB048_merged.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/CB048U_YP_54_rmdup_UDG.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/CB048_rmdup_rmdup_mixed.bam 
samtools merge -o CB073_merged.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/CB073_rmdup_rmdup_mixed.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/CB073U_YP_73_rmdup_UDG.bam 
samtools merge -o EIN1788_merged.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/EIN1788U_YP_61_rmdup_UDG.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/EIN1788_rmdup_rmdup_mixed.bam 
samtools merge -o EIN2082_merged.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/EIN2082_rmdup_rmdup_mixed.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/EIN2082U_YP_39_rmdup_UDG.bam 
samtools merge -o EIN2680_merged.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/EIN2680U_YP_59_rmdup_UDG.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/EIN2680_rmdup_rmdup_mixed.bam 
samtools merge -o EIN2927_merged.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/EIN2927_rmdup_rmdup_mixed.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/EIN2927U_YP_63_rmdup_UDG.bam 
samtools merge -o LUN099_merged.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN099_rmdup_rmdup_mixed.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN099U_YP_48_rmdup_UDG.bam 
samtools merge -o LUN105_merged.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN105U_YP_45_rmdup_UDG.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN105_rmdup_rmdup_mixed.bam 
samtools merge -o LUN106_merged.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN106_rmdup_rmdup_mixed.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN106U_YP_reseq_70_rmdup_UDG.bam 
samtools merge -o LUN112_merged.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN112_rmdup_rmdup_mixed.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN112U_YP_74_rmdup_UDG.bam 
samtools merge -o LUN124_merged.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN124_rmdup_rmdup_mixed.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN124U_YP_67_rmdup_UDG.bam 
samtools merge -o LUN132_merged.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN132_rmdup_rmdup_mixed.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN132U_YP_49_rmdup_UDG.bam 
samtools merge -o LUN194_merged.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN194U_YP_51_rmdup_UDG.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN194_rmdup_rmdup_mixed.bam 
samtools merge -o LUN214_merged.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN214U_YP_72_rmdup_UDG.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN214_rmdup_rmdup_mixed.bam 
samtools merge -o LUN252_merged.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN252U_YP_40_rmdup_UDG.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN252_rmdup_rmdup_mixed.bam 
samtools merge -o LUN361_merged.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN361_rmdup_rmdup_mixed.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN361U_YP_65_rmdup_UDG.bam 
samtools merge -o LUN363_merged.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN363_rmdup_rmdup_mixed.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN363U_YP_55_rmdup_UDG.bam 
samtools merge -o LUN369_merged.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN369U_YP_47_rmdup_UDG.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN369_rmdup_rmdup_mixed.bam 
samtools merge -o LUN371_merged.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN371_rmdup_rmdup_mixed.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN371U_YP_50_rmdup_UDG.bam 
samtools merge -o LUN409_merged.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN409U_YP_42_rmdup_UDG.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN409_rmdup_rmdup_mixed.bam 
samtools merge -o LUN430_merged.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN430_rmdup_rmdup_mixed.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN430U_YP_53_rmdup_UDG.bam 
samtools merge -o LUN436_merged.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN436_rmdup_rmdup_mixed.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN436U_YP_38_rmdup_UDG.bam 
samtools merge -o LUN442_merged.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN442_rmdup_rmdup_mixed.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LUN442U_YP_64_rmdup_UDG.bam 
samtools merge -o SK110_merged.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/SK110_udgfull_libmerged_rmdup_UDG.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/SK110_rmdup_rmdup_mixed.bam 
samtools merge -o SK20_merged.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/SK20Ash_U_YP_41_rmdup_UDG.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/SK20_rmdup_rmdup_mixed.bam 
samtools merge -o SK25_merged.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/SK25U_YP_60_rmdup_UDG.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/SK25_rmdup_rmdup_mixed.bam 
samtools merge -o SK79_merged.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/SK79U_YP_52_rmdup_UDG.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/SK79_rmdup_rmdup_mixed.bam 
samtools merge -o wf737_merged.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/wf737_rmdup_rmdup_mixed.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/wf737U_YP_57_rmdup_UDG.bam 
samtools merge -o SK111_merged.bam  /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/SK11Ash_U_YP_71_rmdup_UDG.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/SK111_rmdup_nonUDG.bam 
samtools merge -o KRA004_merged.bam  /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/KRA004_libmerged.trimmed_rmdup_rmdup_mixed.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/KRA004_rmdup_UDG.bam 
samtools merge -o KRA028_merged.bam  /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/KRA028_udghalf_libmerged_rmdup_rmdup_halfUDG.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/KRA028.trimmed_rmdup_rmdup_mixed.bam 
samtools merge -o BSK001_merged.bam  /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/ERR9355397_rmdup_rmdup_mixed.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/BSK001_rmdup_halfUDG.bam 
samtools merge -o LAR11_merged.bam  /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LAR11_udghalf_libmerged_rmdup_rmdup_halfUDG.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LAR11_udgfull_libmerged_rmdup_UDG.bam 
samtools merge -o LAR8_merged.bam  /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LAR8_udghalf_libmerged_rmdup_rmdup_halfUDG.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/LAR8_udgfull_libmerged_rmdup_UDG.bam 
samtools merge -o MAJ75_MAJ46_MAJ38_merged.bam  /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/MAJ46_udghalf_libmerged_rmdup_rmdup_halfUDG.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/MAJ38_udghalf_libmerged_rmdup_rmdup_halfUDG.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/MAJ75_udghalf_libmerged_rmdup_rmdup_halfUDG.bam
samtools merge -o SQ8723_SQ8833_SQ8962_merged.bam  /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/SQ8723_udghalf_libmerged_rmdup_rmdup_halfUDG.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/SQ8833_udghalf_libmerged_rmdup_rmdup_halfUDG.bam /RAID/data/Yersinia_Pestis/HR_analysis/HR_pipeline_output/mapping/bams/SQ8962_udghalf_libmerged_rmdup_rmdup_halfUDG.bam

echo " "
echo "				----------------------------------- deduplicating bams -----------------------------------"

for file in ./*bam; do   
	base=$(basename "$file" .bam);   
	java -jar /RAID/programs/picard.jar MarkDuplicates I=${file} O="${base}.rmdup.bam" M="${base}.rmdup.metrics.txt"; 

done

echo " "
echo "				----------------------------------- finished -----------------------------------"



