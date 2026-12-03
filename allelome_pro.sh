#!/bin/bash

# additional software requirements:
# bedtools>=2.20.1
# samtools>=0.1.19 
# R>=3.1.0
# perl>=5.20.0

while getopts "c:" option; do
case "$option" in
c) configfile=$OPTARG;;
[?]) echo "Unrecognized option";;
esac
done

#include config file
if [ ! -s $configfile ]; then
	echo "Config file not found or no annotation file given."
	exit 0
fi

#default values:
minreads=1
ratio=0.7
fdr_param=1
sorted=1

params=("pipe_location" "outputdir" "annotation" "for_c1" "for_c2" "rev_c1" "rev_c2" "sorted" "snp_file" "strains" "ratio" "fdr_param" "minreads" "main_title" "y_axis")

for param in "${params[@]}" 
do
	param_line=`grep -v "\#" ${configfile} | grep "$param"`
	eval "$param_line"
done

# check config files if all the parameters are set
if [ ! -s $annotation ]; then
	echo "Config file error: Annotation file not found or no annotation file given."
	exit 0
fi
if [ ! -s $for_c1 ] || [ ! -s $for_c2 ] || [ ! -s $rev_c1 ] || [ ! -s $rev_c2 ]; then
	echo "Config file error: Not enough bam files specified or bam files not found."
	exit 0
fi
if [ ! -d $outputdir ]; then
	echo "Config file error: Output directory ${outputdir} not found or no output directory given."
	exit 0
fi
if [ ! -s $snp_file ]; then
	echo "Config file error: SNP file not found or not set."
	exit 0
fi
if [  -z $strains ]; then
	echo "Config file error: No strain names given."
	exit 0
fi

# output parameters for control reasons
echo "pipeline location: $pipe_location"
echo "outputdir: $outputdir"
echo "annotation: $annotation"
echo "snp_file: $snp_file"
echo "strains: $strains"
echo "forward cross, replicate 1: $for_c1"
echo "forward cross, replicate 2: $for_c2"
echo "reverse cross, replicate 1: $rev_c1"
echo "reverse cross, replicate 2: $rev_c2"
echo "bamfile sorted: $sorted"
echo "allelic_ratio: $ratio"
echo "fdr_param: $fdr_param"
echo "minreads: $minreads"
echo "Plot_titel: $main_title"
echo "Plot_y_axis: $y_axis"

#get sample names from the filenames of the cross bam files
fc1=`basename "$for_c1" .bam`
fc2=`basename "$for_c2" .bam`
rc1=`basename "$rev_c1" .bam`
rc2=`basename "$rev_c2" .bam`

#define job directory
annotation_name=`basename $annotation`
jobdir="${outputdir}/"`date +%Y_%m_%d`"_"$fc1"_"$fc2"_"$rc1"_"$rc2"_"$annotation_name"_"$minreads"_"$fdr_param

#define and create directories used throughout the script
#crossdirs are temporary (will be deleted once no longer used), contain the sorted bam files and the pileup files (initial, joined with SNP list and after treating spliced reads / indels)
#recipdirs and mockdirs contain the joined pileup files as well as the results of the comparisons between the respective crosses

debug_dir=$jobdir"/debug"
annot=$debug_dir"/annotation"
tmpdir=$jobdir"/sorted_bam_files"
fc1_dir=$debug_dir"/fc1_"$fc1
fc2_dir=$debug_dir"/fc2_"$fc2
rc1_dir=$debug_dir"/rc1_"$rc1
rc2_dir=$debug_dir"/rc2_"$rc2
BAM_trim_fc1_dir=$fc1_dir"/BAM_trim"
BAM_trim_fc2_dir=$fc2_dir"/BAM_trim"
BAM_trim_rc1_dir=$rc1_dir"/BAM_trim"
BAM_trim_rc2_dir=$rc2_dir"/BAM_trim"

BAM_trim_log_fc1=$BAM_trim_fc1_dir"/trim.log"
BAM_trim_log_fc2=$BAM_trim_fc2_dir"/trim.log"
BAM_trim_log_rc1=$BAM_trim_rc1_dir"/trim.log"
BAM_trim_log_rc2=$BAM_trim_rc2_dir"/trim.log"

BED_dir=$jobdir"/BED_files"

mkdir -p $debug_dir
mkdir -p $fc1_dir $fc2_dir $rc1_dir $rc2_dir
mkdir -p $BAM_trim_fc1_dir $BAM_trim_fc2_dir $BAM_trim_rc1_dir $BAM_trim_rc2_dir
mkdir -p $annot
mkdir -p $BED_dir

#sort bam files (uses samtools)
if [ $sorted = 0 ]; then
	echo "sorting bam files"
	mkdir -p $tmpdir
	samtools sort -m 6G $for_c1 $tmpdir"/"$fc1"_sorted"
	samtools sort -m 6G $for_c2 $tmpdir"/"$fc2"_sorted"
	samtools sort -m 6G $rev_c1 $tmpdir"/"$rc1"_sorted"
	samtools sort -m 6G $rev_c2 $tmpdir"/"$rc2"_sorted"
	for_c1_sorted=$tmpdir"/"$fc1"_sorted.bam"
	for_c2_sorted=$tmpdir"/"$fc2"_sorted.bam"
	rev_c1_sorted=$tmpdir"/"$rc1"_sorted.bam"
	rev_c2_sorted=$tmpdir"/"$rc2"_sorted.bam"
else
	for_c1_sorted=$for_c1
	for_c2_sorted=$for_c2
	rev_c1_sorted=$rev_c1
	rev_c2_sorted=$rev_c2
fi

snps_in_annot_list=$annot"/snps_overlapping_annotation_list.txt"
snps_in_annot_forjoin=$annot"/snps_overlapping_annotation_forjoin.txt"
annotation_overlapping_snps=$annot"/annotation_overlapping_snps.txt"
annotation_sorted=$annot"/annotation_sorted.bed"
info=$jobdir"/info.txt"

# sort annotation (for intersect -sorted)
sort -k1,1 -k2,2n $annotation > $annotation_sorted

#merge annotation with SNP list here
#annotation and SNP file must be a bed6 file
echo "Intersecting SNP file with annotation file to yield a list of the SNPs used for this analysis including information which genes contain this SNP"
intersectBed -wa -wb -sorted -a $snp_file -b $annotation_sorted | awk -v OFS="\t" '{split($4,snpdata,""); gsub("chr","",$1); print $1"&"$2,snpdata[1],snpdata[2],$10}' | sort -k 1b,1 -k 4,4 | uniq > $snps_in_annot_forjoin

awk -v OFS="\t" -v list=$snps_in_annot_list -v annot_overlap=$annotation_overlapping_snps '{split($1,pos,"&"); print "chr"pos[1],pos[2] > list; print "chr"pos[1]"\t"$4"\tOK" > annot_overlap; print "chr"pos[1]"\t"pos[2]"\t"pos[2]+1"\t"$2$3"\t0";}' $snps_in_annot_forjoin | sort -k 1,1 -k2,2n | uniq >$annot"/snps_overlapping_annotation.bed"

echo "start read trimming for sample 1"
bash $pipe_location"/scripts/bamtrim.sh" $for_c1_sorted $fc1_dir $pipe_location $jobdir $annot"/snps_overlapping_annotation.bed" $snps_in_annot_list 2> $BAM_trim_log_fc1 &
echo "start read trimming for sample 2"
bash $pipe_location"/scripts/bamtrim.sh" $for_c2_sorted $fc2_dir $pipe_location $jobdir $annot"/snps_overlapping_annotation.bed" $snps_in_annot_list 2> $BAM_trim_log_fc2 &
echo "start read trimming for sample 3"
bash $pipe_location"/scripts/bamtrim.sh" $rev_c1_sorted $rc1_dir $pipe_location $jobdir $annot"/snps_overlapping_annotation.bed" $snps_in_annot_list 2> $BAM_trim_log_rc1 &
echo "start read trimming for sample 4"
bash $pipe_location"/scripts/bamtrim.sh" $rev_c2_sorted $rc2_dir $pipe_location $jobdir $annot"/snps_overlapping_annotation.bed" $snps_in_annot_list 2> $BAM_trim_log_rc2 &

fail=0

for job in `jobs -p`
do
	wait $job || let "fail+=1"
done

if [ "$fail" != "0" ]; then
	echo "$fail trimming jobs failed! Exiting..."
	exit 1
fi

echo -e "Read counts:" > $info
echo -e "Total reads in forward cross replicate 1:\t"`samtools view -c $for_c1_sorted` >> $info
echo -e "Total reads in forward cross replicate 2:\t"`samtools view -c $for_c2_sorted` >> $info 
echo -e "Total reads in reverse cross replicate 1:\t"`samtools view -c $rev_c1_sorted` >> $info 
echo -e "Total reads in reverse cross replicate 2:\t"`samtools view -c $rev_c2_sorted` >> $info 
echo -e "Number of reads overlapping at least one SNP in forward cross replicate 1:\t"`samtools view -c $BAM_trim_fc1_dir"/trimmed_s.bam"` >> $info 
echo -e "Number of reads overlapping at least one SNP in forward cross replicate 2:\t"`samtools view -c $BAM_trim_fc2_dir"/trimmed_s.bam"` >> $info 
echo -e "Number of reads overlapping at least one SNP in reverse cross replicate 1:\t"`samtools view -c $BAM_trim_rc1_dir"/trimmed_s.bam"` >> $info 
echo -e "Number of reads overlapping at least one SNP in reverse cross replicate 2:\t"`samtools view -c $BAM_trim_rc2_dir"/trimmed_s.bam"` >> $info

#Create the pileup file: deletion of ^ $ ~ ! and replace chr X/Y chr 20/21, filter by minread threshold set by user, sort the file
echo "creating and formatting the pileup files for each cross"
samtools mpileup -d 50000 -l $snps_in_annot_list $BAM_trim_fc1_dir"/trimmed_s.bam" | awk -v OFS="\t" -v reads=$minreads '$4 >= reads {gsub("chr","",$1); gsub("[\\^|\\$|\\~|\"|!|S|I|D|H|P]","",$5); print $1"&"$2,$4,$5,$6}' | sort -k 1b,1 > $fc1_dir"/"$fc1".pileup"
samtools mpileup -d 50000 -l $snps_in_annot_list $BAM_trim_fc2_dir"/trimmed_s.bam" | awk -v OFS="\t" -v reads=$minreads '$4 >= reads {gsub("chr","",$1); gsub("[\\^|\\$|\\~|\"|!|S|I|D|H|P]","",$5); print $1"&"$2,$4,$5,$6}' | sort -k 1b,1 > $fc2_dir"/"$fc2".pileup"
samtools mpileup -d 50000 -l $snps_in_annot_list $BAM_trim_rc1_dir"/trimmed_s.bam" | awk -v OFS="\t" -v reads=$minreads '$4 >= reads {gsub("chr","",$1); gsub("[\\^|\\$|\\~|\"|!|S|I|D|H|P]","",$5); print $1"&"$2,$4,$5,$6}' | sort -k 1b,1 > $rc1_dir"/"$rc1".pileup"
samtools mpileup -d 50000 -l $snps_in_annot_list $BAM_trim_rc2_dir"/trimmed_s.bam" | awk -v OFS="\t" -v reads=$minreads '$4 >= reads {gsub("chr","",$1); gsub("[\\^|\\$|\\~|\"|!|S|I|D|H|P]","",$5); print $1"&"$2,$4,$5,$6}' | sort -k 1b,1 > $rc2_dir"/"$rc2".pileup"

echo "joining the pileup files with the data from the SNP list"
# output columns: chr_pos SNP_var_Cast SNP_var_FvB SNP_version read_count read_bases read_quality annotation
## corrected output columns since SNP_version is no longer in the snps_in_annot_forjoin file (no 2.5 column) edit: CD_160714
join -1 1 -2 1 -o 1.1,2.2,2.3,2.4,1.2,1.3,1.4 $fc1_dir"/"$fc1".pileup" $snps_in_annot_forjoin > $fc1_dir"/"$fc1"_SNP.pileup"
join -1 1 -2 1 -o 1.1,2.2,2.3,2.4,1.2,1.3,1.4 $fc2_dir"/"$fc2".pileup" $snps_in_annot_forjoin > $fc2_dir"/"$fc2"_SNP.pileup"
join -1 1 -2 1 -o 1.1,2.2,2.3,2.4,1.2,1.3,1.4 $rc1_dir"/"$rc1".pileup" $snps_in_annot_forjoin > $rc1_dir"/"$rc1"_SNP.pileup"
join -1 1 -2 1 -o 1.1,2.2,2.3,2.4,1.2,1.3,1.4 $rc2_dir"/"$rc2".pileup" $snps_in_annot_forjoin > $rc2_dir"/"$rc2"_SNP.pileup"

# Handling and removing the < > symbols in the pileup file. Only present in paired end sequencing...
# This symbol appers when a genome position is between the two pairs but without coverage
echo "handling spliced reads and insertions/deletions"
perl $pipe_location"/scripts/pileup_filter.pl" $fc1_dir"/"$fc1"_SNP.pileup" | awk -v OFS="\t" -v reads=$minreads '$2 >= reads' | sort -k 1b,1 > $fc1_dir"/"$fc1"_SNP.pileup_filtered.txt"
perl $pipe_location"/scripts/pileup_filter.pl" $fc2_dir"/"$fc2"_SNP.pileup" | awk -v OFS="\t" -v reads=$minreads '$2 >= reads' | sort -k 1b,1 > $fc2_dir"/"$fc2"_SNP.pileup_filtered.txt"
perl $pipe_location"/scripts/pileup_filter.pl" $rc1_dir"/"$rc1"_SNP.pileup" | awk -v OFS="\t" -v reads=$minreads '$2 >= reads' | sort -k 1b,1 > $rc1_dir"/"$rc1"_SNP.pileup_filtered.txt"
perl $pipe_location"/scripts/pileup_filter.pl" $rc2_dir"/"$rc2"_SNP.pileup" | awk -v OFS="\t" -v reads=$minreads '$2 >= reads' | sort -k 1b,1 > $rc2_dir"/"$rc2"_SNP.pileup_filtered.txt"

# Merge all the modified pileup files of the 4 crosses to one file
echo "Merge all the pileup files from the 4 crosses to one file"
join -1 1 -2 1 -o 0,1.2,1.3,1.4,2.2,2.3,2.4 -a 1 -a 2 -e NA $fc1_dir"/"$fc1"_SNP.pileup_filtered.txt" $fc2_dir"/"$fc2"_SNP.pileup_filtered.txt" > $debug_dir"/"$fc1"_"$fc2"_merged.txt"
join -1 1 -2 1 -o 0,1.2,1.3,1.4,1.5,1.6,1.7,2.2,2.3,2.4 -a 1 -a 2 -e NA $debug_dir"/"$fc1"_"$fc2"_merged.txt" $rc1_dir"/"$rc1"_SNP.pileup_filtered.txt" > $debug_dir"/"$fc1"_"$fc2"_"$rc1"_merged.txt"
join -1 1 -2 1 -o 0,1.2,1.3,1.4,1.5,1.6,1.7,1.8,1.9,1.10,2.2,2.3,2.4 -a 1 -a 2 -e NA $debug_dir"/"$fc1"_"$fc2"_"$rc1"_merged.txt" $rc2_dir"/"$rc2"_SNP.pileup_filtered.txt" | awk -v OFS="\t" '{gsub("&","\t",$1); print}' > $debug_dir"/"$fc1"_"$fc2"_"$rc1"_"$rc2"_merged.txt"

# do the comparisons between the crosses using the engine.txt perl script
# this script basically counts the reads over each SNP in each cross
echo "Counting the reads over each SNP for each strain in all four crosses"
echo -e "\nSNP history:" >> $info
perl $pipe_location"/scripts/read_count.pl" $debug_dir"/"$fc1"_"$fc2"_"$rc1"_"$rc2"_merged.txt" $strains $info > $debug_dir"/read_count_per_SNP.txt"

#########################################################################################################################################################################################################
# SNP history during the analysis
## resolved bug where final SNP number was 1 too high since the header of read_count_per_SNP.txt was also counted
## also changed the output to using echo and wc -l instead of awk, since it's slightly more readable   edit: CD_170714
echo -e "Total SNP number:\t"`cat $snp_file | wc -l` >> $info
echo -e "SNP number overlapping with the annotation file:\t"`cat $snps_in_annot_forjoin | wc -l` >> $info

echo -e "SNP number of forward cross replicate 1 covered by a minimum of $minreads reads or junctions:\t"`cat $fc1_dir"/"$fc1".pileup" | wc -l` >> $info
echo -e "SNP number of forward cross replicate 2 covered by a minimum of $minreads reads or junctions:\t"`cat $fc2_dir"/"$fc2".pileup" | wc -l` >> $info
echo -e "SNP number of reverse cross replicate 1 covered by a minimum of $minreads reads or junctions:\t"`cat $rc1_dir"/"$rc1".pileup" | wc -l` >> $info
echo -e "SNP number of reverse cross replicate 2 covered by a minimum of $minreads reads or junctions:\t"`cat $rc2_dir"/"$rc2".pileup" | wc -l` >> $info

echo -e "SNP number of forward cross replicate 1 covered by a minimum of $minreads reads (splice junctions hits removed):\t"`cat $fc1_dir"/"$fc1"_SNP.pileup_filtered.txt" |  cut -f1,2 -d"&" | sort | uniq | wc -l` >> $info
echo -e "SNP number of forward cross replicate 2 covered by a minimum of $minreads reads (splice junctions hits removed):\t"`cat $fc2_dir"/"$fc2"_SNP.pileup_filtered.txt" |  cut -f1,2 -d"&" | sort | uniq | wc -l` >> $info
echo -e "SNP number of reverse cross replicate 1 covered by a minimum of $minreads reads (splice junctions hits removed):\t"`cat $rc1_dir"/"$rc1"_SNP.pileup_filtered.txt" |  cut -f1,2 -d"&" | sort | uniq | wc -l` >> $info
echo -e "SNP number of reverse cross replicate 2 covered by a minimum of $minreads reads (splice junctions hits removed):\t"`cat $rc2_dir"/"$rc2"_SNP.pileup_filtered.txt" |  cut -f1,2 -d"&" | sort | uniq | wc -l` >> $info

echo -e "SNP number after merging forward cross replicate 1 & forward cross replicate 2 (full join):\t"`cat $debug_dir"/"$fc1"_"$fc2"_merged.txt" | cut -f1,2 -d"&" | sort | uniq | wc -l` >> $info
echo -e "SNP number after merging forward cross replicate 1, forward cross replicate 2 & reverse cross replicate 1 (full join):\t"`cat $debug_dir"/"$fc1"_"$fc2"_"$rc1"_merged.txt" | cut -f1,2 -d"&" | sort | uniq | wc -l` >> $info
echo -e "SNP number after merging forward cross replicate 1, forward cross replicate 2, reverse cross replicate 1 & reverse cross replicate 2 (full join):\t"`cat $debug_dir"/"$fc1"_"$fc2"_"$rc1"_"$rc2"_merged.txt" | cut -f1,2 | sort | uniq | wc -l` >> $info

echo -e "Final SNP number after counting the SNPs for each strain (removing wrong SNPs):\t"`tail -n +2 $debug_dir"/read_count_per_SNP.txt" | cut -f1,2 | sort | uniq | wc -l` >> $info
#########################################################################################################################################################################################################
echo "R script which score the candidates and categorises them as imprinted, strain biased and biallelic based on the FDR and the ratio set in the config file"
Rscript $pipe_location"/scripts/score.R" $jobdir $annotation $annotation_overlapping_snps $debug_dir"/read_count_per_SNP.txt" $ratio $fdr_param $strains "$main_title" "$y_axis"

echo -e "\nCutoffs:" >> $info

cat $debug_dir"/cutoffs.txt" >> $info
rm $debug_dir"/cutoffs.txt"

echo "Generate Bedfiles for the UCSC browser"
sh $pipe_location"/scripts/bed_creator.sh" $jobdir"/"$main_title"_locus_full.txt" $BED_dir/$main_title"_locus.bed" $main_title"_"$y_axis"_locus" $strains "pack" 
sh $pipe_location"/scripts/bed_creator_SNP.sh" $jobdir"/debug/SNP_table_all.txt" $BED_dir/$main_title"_SNP.bed" $main_title"_"$y_axis"_SNP" $strains "dense"

echo "Run finished"
