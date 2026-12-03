#!/bin/bash

if [ -s $1 ]; then
	echo "track name="$3" description="$3" visibility="$5" itemRgb="On",db="mm10"" > $2
	s1=`echo $4 | cut -d \; -f1`
	s2=`echo $4 | cut -d \; -f2`

	awk -v OFS="\t" -v s1=$s1 -v s2=$s2 'NR>1{ if($13 == "MAT"){name=$4"_i"$10"_r"$7; color="255,0,0";}\
	else if($13 == "PAT"){name=$4"_i"$10"_r"$7; color="0,0,255";}\
	else if($13 == "BAE"){name=$4"_i"$10"_s"$12"_r"$7; color="45,108,10";}\
	else if($13 == s1){name=$4"_s"$12"_r"$7; color="169,120,49";}\
	else if($13 == s2){name=$4"_s"$12"_r"$7; color="47,187,212";}\
	else if($13 == "NI"){ color="80,80,80"; if($7 == "NA"){name=$4;} else if($7>=10){name=$4"_i"$10"_s"$12"_r"$7;} else {name=$4"_r"$7}}\
	else { name=$4; color="0,0,0";}\
	print $1,$2,$3,name,0,$5,$2,$2,color}' $1 | sort -k1,1 -k2,2n >> $2
else
	echo "#################################################################################################"
	echo -e "Error:\t"`basename $1`" not found\n\tcheck info.txt to see if SNPs were available for the analysis."
	echo "#################################################################################################"
fi