# Allelome.PRO2 

<img width="500" height="100" alt="image" src="https://github.com/user-attachments/assets/07c0ca3b-37f2-4697-b004-e8221f5a5ee8" />

<br />

<br />

Allelome.PRO is a fully automated bioinformatics pipeline to detect allele-specific expression and histone marks. Based on heterozygous SNPs, Allelome.PRO assigns sequencing reads to the alleles and classifies NGS data into bi- or monoallelically expressed. By accepting different input data such as RNA-,ChIP-,ATAC-, or single-cell-sequencing data, the tool offers a wide range of applications. 

Allelome.PRO2 is an updated version of the previously published pipeline. Unlike its predecessor, Allelome.PRO2 does not discriminate between ASE loci arising from imprinted or genetic factors. This update streamlines the identification of ASE at the individual level, improving its applicability to diverse biological samples, including human datasets where forward and reverse crosses cannot be obtained. Please find a detailed overview of all updates in the patch notes.

### Citations
Allelome.PRO \
*Andergassen D., Dotter C.P., Kulinski T.M., Guenzl P.M., Bammer P.C., Barlow D.P., Pauler F.M., and Hudson Q.J. (2015). Allelome.PRO, a pipeline to define allele-specific genomic features from high-throughput sequencing data. Nucleic Acids Res. 43.*
<br /> \
Allelome.PRO2 / Allelome.LINK \
*Hasenbein T., Hoelzl S., Engelhardt S., Andergassen D. (2025). Allele-specific genomics decodes gene targets and mechanisms of the non-coding genome (BioRxiv)*


# 1. Installation
To run Allelome.PRO2 / Allelome.LINK no installation is required. The source code is provided as [GitHub repository](https://github.com/AndergassenLab/Allelome.LINK/). Simply download and unzip the repository, and you can start the pipeline via the terminal.

## 1.1 Dependencies 
Software:
```bash
bedtools (≥ version 2.20.1)
SAMtools (≥ version 0.1.19)
R (≥ version 3.1.0)
Perl (≥ version 5.20.0)
fetchChromSizes (≥ version 377)
bedToBigBed (≥ version 377)
```
R packages: 
```bash
plyr; gtools; optparse
# If not installed, Allelome.PRO / Allelome.LINK will try to install them in the default R library path
```

# 2. Run Allelome.PRO2
To run Allelome.PRO2, you need to prepare your input files as described below (3.1). As soon as you have your sample BAM, the annotation, and SNP file, you can start the pipeline from the command line by typing:

Usage:
```bash
bash Allelome.PROv2.0.sh -i <input_bam> -a <annotation_file> -s <SNP_file> -o <output_directory> [options]
```

Please make sure that Allelome.PROv2.0.sh is in your PATH, or specify the absolute path of the script. For all input files, we suggest giving full paths and locations. Besides the required input flags, you have additional options, as stated in the table below.

<br />

## 2.1 Input files
Three different files are required as input for Allelome.PRO2:
* Aligned sample file (BAM format)
* Annotation file (BED6 format)
* SNP file (BED6 format)

### 2.1.1 Sample file:
The sample file is a BAM file that stores the aligned NGS-reads from either RNA-, ChIP-, ATAC-, or scRNA-sequencing in binary format. The file can be sorted by coordinates or unsorted. If unsorted Allelome.PRO2 can sort the BAM file for you. For Allelome.PRO2, no further pre-processing of the BAM file is needed. 

### 2.1.2 Annotation file:
The annotation file is a six-column text file containing the position information of your loci of interest in BED6 format
(see UCSC format description for more details). The helperscript createAnnotation.sh can be used to generate your own annotation file.
*Table 1* Overview of the BED6 annotation file format
| Column  | Description   | 
| ------- | ------------- | 
| 1   | Chromosome(eg. chr1) | 
| 2   | Start Position  | 
| 3   | End Position | 
| 4   | Name (e.g. gene name)| 
| 5   | Score (not used here)| 
| 6   | Strand (e.g. +,- or . for not defined)| 

### 2.1.3 SNP file:
The SNP file is also a six-column text file in BED6 format (see Table 2). However, the difference to the annotation file
is that the *name* column consists of two letters representing the two SNPs present at a certain loci. The SNP file is used to determine which SNP is located on which allele. Therefore, the order of the two-letter SNPs is important since the first base indicates the variant at allele 1, while the second base is present at allele 2. The way the SNP file is created defines which allele is "1" and "2". 
SNP positions have to be based on the same reference genome that the BAM file was aligned to (e.g. mm10). One source for mouse SNP data is the FTP site of the Sanger Institute (e.g. https://ftp.ebi.ac.uk/pub/databases/mousegenomes/REL-1505-SNPs_Indels/ ). If Allelome.PRO2 is used for hybrid F1 mice samples, the helperscript createSNPfile.sh can be used to generate the SNP file via:
```bash
sh create_SNPfile_v5.sh mgp.v5.merged.snps_all.dbSNP142.vcf
```
Please note that Allelome.PRO2 requires a SNP file specific to each sample, depending on the genetic background. In cases where samples are genetically distinct, such as human individuals, a unique SNP file must be provided per sample, reflecting that individual's specific set of heterozygous variants. In these cases, SNP files must be generated from scratch, typically from a VCF-file including the called and phased genetic variants, followed by filtering to retain only high-confidence heterozygous SNPs. This filtering is not performed automatically by the pipeline and should be done as part of the user's preprocessing steps. An example for filtering a VCF file to retain only heterozygous variants and converting it into a BED file compatible with Allelome.PRO2 is provided below:

```bash
######------ filter for heterozygous SNPs ------###### 
bcftools view $sample".recode.vcf" -g het -Ov -o $sample".recode_het.vcf" 


######------ generate bed file ------###### 
bcftools query -f '%CHROM\t%POS\t[%REF]\t[%ALT]\t[%GT]\n' $sample".recode_het.vcf" > $sample"_het.bed"
# convert binary notation to alleles
awk '{ split($5, alleles, "|");  if (alleles[1] == "0") allele1 = $3; else allele1 = $4; if (alleles[2] == "0") allele2 = $3; else allele2 = $4; allele_str = allele1 allele2; print $1 "\t" $2-1 "\t" $2 "\t" allele_str "\t0\t.";}' $sample"_het.bed" > $sample"_SNPfile.bed"
# keep SNPs only (no indels, deletions)
awk 'length($4) == 2' $sample"_SNPfile.bed" > $sample"_SNPfile_fil.bed"
# total SNPs
cat $sample"_SNPfile_fil.bed" | wc -l


######------ shift SNP position ------###### 
# make start and end for SNP identical to actual SNP position
awk '{$2 = $3; OFS="\t"; print}' $sample"_SNPfile_fil.bed" > $sample"_SNPfile_fil_shift.bed" 
```

<br />

## 2.2 Input flags for Allelome.PRO2:
*Table 2.* Overview of the Allelome.PRO2 options.
| Required      | Description   | 
| ------------- | ------------- | 
| -i            | * input sample file (bam format) | 
| -a            | * annotation file (BED6 format)  | 
| -s            | * SNP file (BED6 format)| 
| -o            | * output directory| 
| **Optional:**   |                  | 
| -so           | * specify if bam file is sorted (1 sorted (default); 0 unsorted)| 
| -r            | * min. number of reads to cover a SNP to be included (default 1)| 
| -t            | * min. number of total reads to cover a locus to be included (default 20)| 
| **Misc:**      |                  |
| -h            | * display this help message |

<br />

## 3.3 Output files
Allelome.PRO2 generates a results directory with different files, including the allelic bias of your sequencing reads, as well as files for debugging and visualization. The main output files are the **locus_table.txt** file with information on the allelic status of each loci in the annotation and the **<name>.bed** file to visualize your results in a genome browser. Please find detailed information about all output files in Table 3.

*Table 3.*
| Name      | Description   | 
| ------------- | ------------- | 
| locus_table.txt |  Information about the allelic ratio of all informative loci | 
| read_count_per_SNP.txt | Information about the number of reads covering the individual SNPs | 
| <name>.log    | Log file with information about your Allelome.PRO2 run | 
| **./BED_files:**  |                  | 
| <name>.bed    | BED6-file containing all loci, color-coded according to their allelic ratio| 
| <name>.bb     | Big bed file of <name>.bed | 
| **/debug**      | Folder containing files created during the run for debugging |
| <name>_SNP.pileup    |  | 
| <name>.pileup     |  | 
| trimmed_s.bam     |  | 
| **/debug/annotation**      | Folder containing files created during the run for debugging |
| annotation_overlapping_snps.txt    |  | 
| annotation_sorted.bed  |  | 
| snps_overlapping_annotation_forjoin.txt  |  | 
| snps_overlapping_annotation_list.txt  |  | 
| snps_overlapping_annotation.bed  |  | 

<br />
<br />
<img width="250" alt="logo 2" src="https://github.com/AndergassenLab/Allelome.LINK/assets/146940261/e02b66ad-6bc4-410e-81ef-5d83b355b98b" align="right">
