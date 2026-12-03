#!/bin/bash

if [ -s $1 ]; then
	echo "track name="$3" description="$3" visibility="$5" itemRgb="On",db="mm10"" > $2
	s1=`echo $4 | cut -d \; -f1`
	s2=`echo $4 | cut -d \; -f2`

	# $13 -> $43 = tag; $4 -> $2 = name; 
	# $10 -> $40 = I_ratio; $7 -> $17 = total_reads_min; $12 -> $42 = S_ratio; 
	
	# $1,$2,$3 = chr,start,end (of the SNP); $5 = strand (= .); 
	
	awk -v OFS="\t" -v s1=$s1 -v s2=$s2 'NR>1{ v1=$3; v2=$4; r_v1_f=$5+$7; r_v1_r=$9+$11; r_v2_f=$6+$8; r_v2_r=$10+$12; r_info=v1"|"r_v1_f"|"r_v1_r"||"v2"|"r_v2_f"|"r_v2_r;\
	if($43 == "MAT"){name=$2"_i"$40"_r"$17"_"r_info; color="255,0,0";}\
	else if($43 == "PAT"){name=$2"_i"$40"_r"$17"_"r_info; color="0,0,255";}\
	else if($43 == "BAE"){name=$2"_i"$40"_s"$42"_r"$17"_"r_info; color="45,108,10";}\
	else if($43 == s1){name=$2"_s"$42"_r"$17"_"r_info; color="169,120,49";}\
	else if($43 == s2){name=$2"_s"$42"_r"$17"_"r_info; color="47,187,212";}\
	else if($43 == "NI"){ color="80,80,80"; if($17 == 0){name=$2; color="200,200,200";} else if($17>=10){name=$2"_i"$40"_s"$42"_r"$17"_"r_info;} else {name=$2"_r"$17"_"r_info}}\
	else { name=$2; color="0,0,0";}\
	print $1,$2,$2+1,name,0,".",$2,$2+1,color}' $1 | sort -k1,1 -k2,2n >> $2
else
	echo "#################################################################################################"
	echo -e "Error:\t"`basename $1`" not found\n\tcheck info.txt to see if SNPs and/or loci were available for the analysis."
	echo "#################################################################################################"
fi