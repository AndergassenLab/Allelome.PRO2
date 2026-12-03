#!/bin/bash

# additional software requirements:
# bedtools>=2.20.1
# samtools>=0.1.19 

bam=$1
crossdir=$2
pipeline_location=$3
job_dir=$4
snps_overlapping_annotation=$5
snps_in_annot_list=$6
scripts_dir=$pipeline_location"/scripts"
debug_dir=$job_dir"/debug"
annot=$debug_dir"/annotation"
BAM_trim_dir=$crossdir"/BAM_trim"

echo "----parameter information----" 1>&2
echo "$bam" 1>&2
echo "$crossdir" 1>&2
echo "$pipeline_location" 1>&2
echo "$job_dir" 1>&2
echo "$snps_overlapping_annotation" 1>&2
echo "$snps_in_annot_list" 1>&2
echo "$debug_dir" 1>&2
echo "$annot" 1>&2
echo "$BAM_trim_dir" 1>&2
echo "$scripts_dir" 1>&2
echo "----------------------------" 1>&2

echo "intersect SNPs overlapping annotation with reads overlapping SNPs" 1>&2
## CD edit 140930: workaround to ensure that the snp bedfile is sorted the same way as the bam file; bam sort order is determined by the bam header
samtools view -H $bam | grep SN: | awk -v OFS="\t" '{split($2,n,":"); split($3,s,":"); print n[2],s[2]}' > $BAM_trim_dir/"chr_order_in_bam_header.txt"
cat $snps_overlapping_annotation | cut -f1 | uniq > $BAM_trim_dir/"chr_in_snpfile.txt"
## CD edit: remove this file in case it existed before - fixes trimming error during multiple pipeline runs with the same settings (on the same day)
rm -f $BAM_trim_dir/"snps_overlapping_annotation_resorted.bed"
while read line
do
	chr=`echo -e "$line" | cut -f1`
	in_snpfile=`awk -v c=$chr '$1==c' $BAM_trim_dir/"chr_in_snpfile.txt" | wc -l`
	if [ $in_snpfile != "0" ]; then
		awk -v OFS="\t" -v c=$chr '$1==c' $snps_overlapping_annotation >> $BAM_trim_dir/"snps_overlapping_annotation_resorted.bed"
	fi
done < $BAM_trim_dir/"chr_order_in_bam_header.txt"

time intersectBed -abam $bam -b $BAM_trim_dir/"snps_overlapping_annotation_resorted.bed" -split -sorted -g $BAM_trim_dir/"chr_order_in_bam_header.txt" > $BAM_trim_dir"/overlap_reads_vs_snps.bam"
## use name_strand_chr_pos as unique identifier
time samtools view $BAM_trim_dir"/overlap_reads_vs_snps.bam" | perl -nae 'if ($F[1] & 0x10) {$strand = "minus" } else {$strand = "plus"}; $_ =~ s/$F[0]/${F[0]}_${strand}_${F[2]}_${F[3]}/; print $_;' | LANG=C sort -T $BAM_trim_dir > $BAM_trim_dir"/overlap_reads_vs_snps_for_join.sam"

echo "create bedfile for reads overlapping snps" 1>&2
time bedtools bamtobed -bed12 -splitD -i $BAM_trim_dir"/overlap_reads_vs_snps.bam" | awk -v OFS="\t" '{gsub(/\/[12]/,"",$4); print $0}' > $BAM_trim_dir"/overlap_reads_vs_snps.bed"

echo "intersect reads overlapping SNPs with SNPs overlapping annotation (for bed files)" 1>&2
time intersectBed -split -sorted -g $BAM_trim_dir/"chr_order_in_bam_header.txt" -a  $BAM_trim_dir"/overlap_reads_vs_snps.bed" -b $BAM_trim_dir/"snps_overlapping_annotation_resorted.bed" -wb -wa | awk -v OFS="\t" '{if($6=="+"){strand="plus";}else{strand="minus";} print $4"_"strand"_"$1"_"$2+1,$1,$2,$3,$6,$14,$16}' | LANG=C sort -k1 -T $BAM_trim_dir > $BAM_trim_dir"/overlap_data_reads_and_snps.txt"

echo "divide reads overlapping SNPs in annotation into reads covering one SNP and reads covering multiple SNPs" 1>&2
time awk -v OFS=" " -v mult=$BAM_trim_dir"/mult_reads_single_line.txt" -v uniq=$BAM_trim_dir"/read_name.uniq" '{if($1==prev){snp=snp " " $7; pos=pos " " $6; info=$2" "$3" "$4" "$5; count++;} else { if (prev){ if(count>1){ print prev,count,info,snp,pos > mult; } else{ print prev > uniq;}} prev=$1; snp=$7; pos=$6; count=1;}} END {if (prev){ if(count>1){ print prev,count,info,snp,pos > mult;} else{ print prev > uniq;}}}' $BAM_trim_dir"/overlap_data_reads_and_snps.txt" 

echo "create uniq.sam file by joining" 1>&2
samtools view -H $bam > $BAM_trim_dir"/uniq.sam"
time LANG=C join -1 1 -2 1 $BAM_trim_dir"/overlap_reads_vs_snps_for_join.sam" $BAM_trim_dir"/read_name.uniq"  | awk -v OFS="\t" '{$1=$1};{print$0}' >> $BAM_trim_dir"/uniq.sam"

echo "join file containing information about the multiple SNPs a read overlaps with the original sam file." 1>&2
time cut -f1-11 $BAM_trim_dir"/overlap_reads_vs_snps_for_join.sam" | LANG=C join -1 1 -2 1 - $BAM_trim_dir"/mult_reads_single_line.txt" | awk -v OFS="\t" '{$1=$1};{print$0}' > $BAM_trim_dir"/mult_reads_single_line_with_sam_data.txt"

echo "create mult.sam using the perl script bamtrim.pl" 1>&2
samtools view -H $bam > $BAM_trim_dir"/mult.sam"
time cat "${BAM_trim_dir}/mult_reads_single_line_with_sam_data.txt" | perl $scripts_dir"/bamtrim.pl" >> $BAM_trim_dir"/mult.sam"

echo "convert uniq.sam/mult.sam into .bam files" 1>&2
time samtools view -Sb $BAM_trim_dir"/uniq.sam" > $BAM_trim_dir"/uniq.bam"
time samtools view -Sb $BAM_trim_dir"/mult.sam" > $BAM_trim_dir"/mult.bam"

echo "create trimmed.bam by merging mult.bam and uniq.bam" 1>&2
time samtools merge -f $BAM_trim_dir"/trimmed.bam" $BAM_trim_dir"/mult.bam" $BAM_trim_dir"/uniq.bam"

echo "sort trimmed.bam" 1>&2
time samtools sort $BAM_trim_dir"/trimmed.bam" $BAM_trim_dir"/trimmed_s"

rm $BAM_trim_dir"/trimmed.bam"
