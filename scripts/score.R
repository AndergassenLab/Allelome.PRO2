if(!require(plyr)){
	install.packages("plyr", repos="http://cran.rstudio.com/")
}
if(!require(gplots)){
  install.packages("gplots", repos="http://cran.rstudio.com/")
}
library(plyr)
library(gplots)

path <- commandArgs(TRUE)
print("----- Start scoring script -----")
print(path)

job_path=path[1]
annotation_path=path[2]
annotation_overlapping_snps_path=path[3]
read_count_path=path[4]
imprinting_ratio=as.numeric(path[5])
fdr=as.numeric(path[6])
strains=path[7]
main_title=path[8]
y_title=path[9]

strains=unlist(strsplit(strains,split=";"))
s1=strains[1]
s2=strains[2]

########### functions ############

calc.biall.reads <- function(thresh){
  score=0
  i=0
  while(score<thresh) {
    x=i*imprinting_ratio
    y=i*(1-imprinting_ratio)
    score=calc.impr.score(c(x,y))
    i=i+1
  }
  return(i)
}

calc.fdr <- function(data,debugfile){
#data columns: "chr", "name", "I_score", "S_score", "for_c1_locus_impr_score", "for_c2_locus_impr_score", "rev_c1_locus_impr_score", "rev_c2_locus_impr_score", "for_c1_locus_strain_score", "for_c2_locus_strain_score", "rev_c1_locus_strain_score", "rev_c2_locus_strain_score"
	
	data<-data[data[,1]!="chrX" & data[,1]!="chrY",]
	data[,5]<-data[,5]*-1
	data[,7]<-data[,7]*-1
	data[,9]<-data[,9]*-1
	data[,11]<-data[,11]*-1
	data$I_score_mock <- abs(apply(data[,5:8],1,calc.score))
	data$S_score_mock <- abs(apply(data[,9:12],1,calc.score))
	
	data$score_sum <- rowSums(abs(data[,c(3,4)]))
	data$score_sum_mock <- rowSums(data[,c("I_score_mock","S_score_mock")])
	fdrate=NULL
	value=NULL
	i=0
	r=m=nrow(data)
	while(m>0 || r>0) {
		r=nrow(data[data$score_sum >= i,])
    m=nrow(data[data$score_sum_mock >= i,])              
    value=m/r*100
    fdrate=rbind(fdrate,c(i,r,m,value))
    i=i+.1
  }
  colnames(fdrate)=c("threshold","reciprocal","mock","FDR")
  write.table(data[,c(1,2,5:14)], file=debugfile, quote=FALSE, sep = "\t", col.names = TRUE, row.names =FALSE)
 	return(fdrate)
}

calc.impr.score <- function(x) {
  if (all(x==0) || any(is.na(x)))
    return(0)
  if (sum(x) < 10)
    return(0)
  impr.score <- log10(pbinom(min(matrix(x,ncol=2)), x[1]+x[2], 0.5, lower.tail=TRUE, log = FALSE))
  ifelse(x[1] > x[2], -impr.score,impr.score)
}

calc.score <- function(x){
  if (all(sign(x) == 1) || all(sign(x) == -1)) return(sign(x[1])*min(abs(x))) else return(0)
}

print("Loading data")
read_count <- read.delim(read_count_path,sep="\t",header=TRUE,stringsAsFactors=FALSE)
annotation_overlapping_snps <- read.delim(annotation_overlapping_snps_path,header=FALSE,stringsAsFactors=FALSE)
annotation <- read.delim(annotation_path,header=FALSE,stringsAsFactors=FALSE)

annotation_overlapping_snps<-unique(annotation_overlapping_snps)

read_count$SNP_pos<-as.integer(read_count$SNP_pos)
annotation=unique(annotation)
colnames(annotation)=c("chr","start","end","name","bedscore","strand")
colnames(annotation_overlapping_snps)=c("chr","name","OK")

#This function makes the longest possible transcript (locus) out of all the isoforms of a gene (grouped by chr, strand, name)
annotation=ddply(annotation, c("chr","strand","name"), function(x){
  return(cbind(min(x[,"start"])[1],max(x[,"end"])[1]))
})
colnames(annotation)=c("chr","strand","name","start","end")
annotation$start<-as.integer(annotation$start)
annotation$end<-as.integer(annotation$end)

# create the data_matrix data frame which contains the read count results merged with the annotation
# for this the annotation was intersected with the SNP list at the beginning of the pipeline to allow a simple merging to be done here
# one problem that occured was that the combination of chr and annotated name was not sufficiently unique in some cases, 
# therefore a filtering step was introduced where lines where the SNP isn't located in the annotated region (and therefore falsely matched to this annotation) get removed
data_matrix <- merge(read_count,annotation,by=c("chr","name"))
data_matrix <- unique(data_matrix)
data_matrix <- data_matrix[,c(1:2,14:16,3:5,6:13)]
data_matrix <- data_matrix[(data_matrix$SNP_pos <= data_matrix$end && data_matrix$SNP_pos >= data_matrix$start),]
data_m <- data_matrix[order(data_matrix$chr,data_matrix$SNP_pos),]

rm(read_count,data_matrix)
gc()

#sum up total reads over each SNP for each cross
data_m$for_c1_total_reads <- data_m[,9] + data_m[,10]
data_m$for_c2_total_reads <- data_m[,11] + data_m[,12]
data_m$rev_c1_total_reads <- data_m[,13] + data_m[,14]
data_m$rev_c2_total_reads <- data_m[,15] + data_m[,16]
data_m$total_reads_min <- apply(data_m[,17:20],1,min)

#Calculating number of covered SNPs for each Gene in each cross
print("Calculating number of covered SNPs for each Gene in each cross")
data_m=merge(data_m,ddply(data_m, c("chr","start","end","name"), function(x) {
  data.frame(cov_SNP_for_c1=colSums(!is.na(x[9])),cov_SNP_for_c2=colSums(!is.na(x[11])),cov_SNP_rev_c1=colSums(!is.na(x[13])),cov_SNP_rev_c2=colSums(!is.na(x[15])))
}),all.x = FALSE)

data_m$cov_SNP_min <- round(apply(data_m[,22:25],1,min))
#Replacing NA with 0
data_m[is.na(data_m)] <- 0

#Summing up all the reads over a SNP within a gene
print("Summing up all the reads over a SNP within a gene")
data_m=merge(data_m,(ddply(data_m, c("chr","start","end","name"),function(x) data.frame(for_c1_s1_sum_reads=sum(x[9],na.rm=T),
                                                                                        for_c1_s2_sum_reads=sum(x[10],na.rm=T),
                                                                                        for_c2_s1_sum_reads=sum(x[11],na.rm=T),
                                                                                        for_c2_s2_sum_reads=sum(x[12],na.rm=T),
                                                                                        rev_c1_s1_sum_reads=sum(x[13],na.rm=T),
                                                                                        rev_c1_s2_sum_reads=sum(x[14],na.rm=T),
                                                                                        rev_c2_s1_sum_reads=sum(x[15],na.rm=T),
                                                                                        rev_c2_s2_sum_reads=sum(x[16],na.rm=T)))),by =c("chr","start","end","name"),all.x = FALSE)
# Ordering Dataset by Chr and start of the genes
data_m <- data_m[order(data_m$chr,data_m$SNP_pos), ]
########################################################################################################################################################################################
#SNPs
SNP_table_pre_filter=data_m[,c(1:21)]
#Locus
locus_table_pre_filter=data_m[,c(1:5,26:34,22:25)]
locus_table_pre_filter=unique(locus_table_pre_filter)
locus_table_pre_filter$for_c1_total_reads <- locus_table_pre_filter$for_c1_s1_sum_reads + locus_table_pre_filter$for_c1_s2_sum_reads
locus_table_pre_filter$for_c2_total_reads <- locus_table_pre_filter$for_c2_s1_sum_reads + locus_table_pre_filter$for_c2_s2_sum_reads
locus_table_pre_filter$rev_c1_total_reads <- locus_table_pre_filter$rev_c1_s1_sum_reads + locus_table_pre_filter$rev_c1_s2_sum_reads
locus_table_pre_filter$rev_c2_total_reads <- locus_table_pre_filter$rev_c2_s1_sum_reads + locus_table_pre_filter$rev_c2_s2_sum_reads
locus_table_pre_filter$total_reads_min <- apply(locus_table_pre_filter[,19:22],1,min)

#SNPs: Read per SNP per milion divided by the number of all reads over SNPs in the biological replicate
#Genes: Read per SNP (summed up over a locus) per milion divided by the number of all reads over SNPs in the biolocical replicate
print("Calculating the RPSM (Read per SNP per milion total covered SNP Reads)")
for_c1=sum(data_m[,"for_c1_total_reads"])/1000000
for_c2=sum(data_m[,"for_c2_total_reads"])/1000000
rev_c1=sum(data_m[,"rev_c1_total_reads"])/1000000
rev_c2=sum(data_m[,"rev_c2_total_reads"])/1000000
rm(data_m)
gc()

locus_table_pre_filter$for_c1_RPSM <- round(as.numeric(locus_table_pre_filter$for_c1_total_reads)/as.numeric(locus_table_pre_filter$cov_SNP_for_c1)/for_c1,2)
locus_table_pre_filter$for_c2_RPSM <- round(as.numeric(locus_table_pre_filter$for_c2_total_reads)/as.numeric(locus_table_pre_filter$cov_SNP_for_c2)/for_c2,2)
locus_table_pre_filter$rev_c1_RPSM <- round(as.numeric(locus_table_pre_filter$rev_c1_total_reads)/as.numeric(locus_table_pre_filter$cov_SNP_rev_c1)/rev_c1,2)
locus_table_pre_filter$rev_c2_RPSM <- round(as.numeric(locus_table_pre_filter$rev_c2_total_reads)/as.numeric(locus_table_pre_filter$cov_SNP_rev_c2)/rev_c2,2)
SNP_table_pre_filter$for_c1_RPSM <- round(as.numeric(SNP_table_pre_filter$for_c1_total_reads)/for_c1,2)
SNP_table_pre_filter$for_c2_RPSM <- round(as.numeric(SNP_table_pre_filter$for_c2_total_reads)/for_c2,2)
SNP_table_pre_filter$rev_c1_RPSM <- round(as.numeric(SNP_table_pre_filter$rev_c1_total_reads)/rev_c1,2)
SNP_table_pre_filter$rev_c2_RPSM <- round(as.numeric(SNP_table_pre_filter$rev_c2_total_reads)/rev_c2,2)

locus_table_pre_filter$RPSM_min <- round(apply(locus_table_pre_filter[,24:27],1,min),2)
SNP_table_pre_filter$RPSM_min <- round(apply(SNP_table_pre_filter[,22:25],1,min),2)


#Removing all the Loci where the read number is at least 10 in all four crosses
locus_table=locus_table_pre_filter[locus_table_pre_filter$total_reads_min>=10,]
SNP_table=SNP_table_pre_filter[SNP_table_pre_filter$total_reads_min>=10,]

# Ordering Dataset by Chr and start of the genes
locus_table <- locus_table[order(locus_table$chr,locus_table$start), ]
SNP_table <- SNP_table[order(SNP_table$chr,SNP_table$start), ]
#############################################Calculating the SNP/locus imprinted/strain score##################################################

# SNPs: Calculation of the forward and reverse SNP imprinted score. 
print("Calculation of the imprinting SNP score")
SNP_table$for_c1_SNP_impr_score <- round(apply(SNP_table[,c(9:10)],1,calc.impr.score),3)
SNP_table$for_c2_SNP_impr_score <- round(apply(SNP_table[,c(11:12)],1,calc.impr.score),3)
SNP_table$rev_c1_SNP_impr_score <- round(apply(SNP_table[,c(14:13)],1,calc.impr.score),3)
SNP_table$rev_c2_SNP_impr_score <- round(apply(SNP_table[,c(16:15)],1,calc.impr.score),3)

# SNPs: Replacing +/-infinitive with the highest/lowest finite value
max_value=range(abs(c(SNP_table$for_c1_SNP_impr_score,SNP_table$for_c2_SNP_impr_score,SNP_table$rev_c1_SNP_impr_score,SNP_table$rev_c2_SNP_impr_score)),finite=T)[2]
SNP_table$for_c1_SNP_impr_score[SNP_table$for_c1_SNP_impr_score == "Inf"] <- SNP_table$for_c2_SNP_impr_score[SNP_table$for_c2_SNP_impr_score == "Inf"] <- SNP_table$rev_c1_SNP_impr_score[SNP_table$rev_c1_SNP_impr_score == "Inf"] <- SNP_table$rev_c2_SNP_impr_score[SNP_table$rev_c2_SNP_impr_score == "Inf"] <- max_value
SNP_table$for_c1_SNP_impr_score[SNP_table$for_c1_SNP_impr_score == "-Inf"] <- SNP_table$for_c2_SNP_impr_score[SNP_table$for_c2_SNP_impr_score == "-Inf"] <- SNP_table$rev_c1_SNP_impr_score[SNP_table$rev_c1_SNP_impr_score == "-Inf"] <- SNP_table$rev_c2_SNP_impr_score[SNP_table$rev_c2_SNP_impr_score == "-Inf"] <- -max_value

# SNPs: set SNP strain scores
SNP_table$for_c1_SNP_strain_score <- SNP_table$for_c1_SNP_impr_score
SNP_table$for_c2_SNP_strain_score <- SNP_table$for_c2_SNP_impr_score
SNP_table$rev_c1_SNP_strain_score <- SNP_table$rev_c1_SNP_impr_score*-1
SNP_table$rev_c2_SNP_strain_score <- SNP_table$rev_c2_SNP_impr_score*-1

# Loci: Calculate Imprinting Score
print("Calculating the the Imprinted score and strain score")
locus_table$for_c1_locus_impr_score <- round(apply(locus_table[,c("for_c1_s1_sum_reads","for_c1_s2_sum_reads")],1,calc.impr.score),3)
locus_table$for_c2_locus_impr_score <- round(apply(locus_table[,c("for_c2_s1_sum_reads","for_c2_s2_sum_reads")],1,calc.impr.score),3)
locus_table$rev_c1_locus_impr_score <- round(apply(locus_table[,c("rev_c1_s2_sum_reads","rev_c1_s1_sum_reads")],1,calc.impr.score),3)
locus_table$rev_c2_locus_impr_score <- round(apply(locus_table[,c("rev_c2_s2_sum_reads","rev_c2_s1_sum_reads")],1,calc.impr.score),3)

# Loci: Replacing +/-infinitive with the highest/lowest finite value
max_value=range(abs(c(locus_table$for_c1_locus_impr_score,locus_table$for_c2_locus_impr_score,locus_table$rev_c1_locus_impr_score,locus_table$rev_c2_locus_impr_score)),finite=T)[2]
locus_table$for_c1_locus_impr_score[locus_table$for_c1_locus_impr_score == "Inf"] <- locus_table$for_c2_locus_impr_score[locus_table$for_c2_locus_impr_score == "Inf"] <- locus_table$rev_c1_locus_impr_score[locus_table$rev_c1_locus_impr_score == "Inf"] <- locus_table$rev_c2_locus_impr_score[locus_table$rev_c2_locus_impr_score == "Inf"] <- max_value
locus_table$for_c1_locus_impr_score[locus_table$for_c1_locus_impr_score == "-Inf"] <- locus_table$for_c2_locus_impr_score[locus_table$for_c2_locus_impr_score == "-Inf"] <- locus_table$rev_c1_locus_impr_score[locus_table$rev_c1_locus_impr_score == "-Inf"] <- locus_table$rev_c2_locus_impr_score[locus_table$rev_c2_locus_impr_score == "-Inf"] <- -max_value

# Loci: set locus strain scores
locus_table$for_c1_locus_strain_score <- locus_table$for_c1_locus_impr_score
locus_table$for_c2_locus_strain_score <- locus_table$for_c2_locus_impr_score
locus_table$rev_c1_locus_strain_score <- locus_table$rev_c1_locus_impr_score*-1
locus_table$rev_c2_locus_strain_score <- locus_table$rev_c2_locus_impr_score*-1
#############################################Calculating the SNP/gene imprinted/strain ratio##################################################
#SNPs
# this function calculates the ratio of maternal/total_reads for each transcript in each cross
print("Calculating the maternal/total reads ratio for each transcript & cross")
SNP_table$for_c1_I_ratio <- round(apply(SNP_table[,9:10],1,function(x) {return(x[1]/sum(x[1],x[2]))}),2)
SNP_table$for_c2_I_ratio <- round(apply(SNP_table[,11:12],1,function(x) {return(x[1]/sum(x[1],x[2]))}),2)
SNP_table$rev_c1_I_ratio <- round(apply(SNP_table[,14:13],1,function(x) {return(x[1]/sum(x[1],x[2]))}),2)
SNP_table$rev_c2_I_ratio <- round(apply(SNP_table[,16:15],1,function(x) {return(x[1]/sum(x[1],x[2]))}),2)

#this function calculates the ratio of strain1/total_reads for each transcript in each cross
print("Calculating the strain1/total reads ratio for each transcript & cross")
SNP_table$for_c1_S_ratio <- SNP_table$for_c1_I_ratio
SNP_table$for_c2_S_ratio <- SNP_table$for_c2_I_ratio
SNP_table$rev_c1_S_ratio <- 1-SNP_table$rev_c1_I_ratio
SNP_table$rev_c2_S_ratio <- 1-SNP_table$rev_c2_I_ratio

#Genes
# this function calculates the ratio of maternal/total_reads for each transcript in each cross
print("Calculating the maternal/total reads ratio for each transcript & cross")
locus_table$for_c1_I_ratio <- round(apply(locus_table[,c("for_c1_s1_sum_reads","for_c1_total_reads")],1,function(x) {return(x["for_c1_s1_sum_reads"]/x["for_c1_total_reads"])}),2)
locus_table$for_c2_I_ratio <- round(apply(locus_table[,c("for_c2_s1_sum_reads","for_c2_total_reads")],1,function(x) {return(x["for_c2_s1_sum_reads"]/x["for_c2_total_reads"])}),2)
locus_table$rev_c1_I_ratio <- round(apply(locus_table[,c("rev_c1_s2_sum_reads","rev_c1_total_reads")],1,function(x) {return(x["rev_c1_s2_sum_reads"]/x["rev_c1_total_reads"])}),2)
locus_table$rev_c2_I_ratio <- round(apply(locus_table[,c("rev_c2_s2_sum_reads","rev_c2_total_reads")],1,function(x) {return(x["rev_c2_s2_sum_reads"]/x["rev_c2_total_reads"])}),2)

# this function calculates the ratio of strain/total_reads for each transcript in each cross
print("Calculating the strain1/total reads ratio for each transcript & cross")
locus_table$for_c1_S_ratio <- locus_table$for_c1_I_ratio
locus_table$for_c2_S_ratio <- locus_table$for_c2_I_ratio
locus_table$rev_c1_S_ratio <- 1-locus_table$rev_c1_I_ratio
locus_table$rev_c2_S_ratio <- 1-locus_table$rev_c2_I_ratio

#Calculating the Imprinting score (I_score) by choosing the smallest score and median of the ratio from the 4 biological replicates.
#SNPs
SNP_table$I_score <- apply(SNP_table[,c("for_c1_SNP_impr_score","for_c2_SNP_impr_score","rev_c1_SNP_impr_score","rev_c2_SNP_impr_score")],1,calc.score)
SNP_table$I_ratio <- apply(SNP_table[,c("for_c1_I_ratio","for_c2_I_ratio","rev_c1_I_ratio","rev_c2_I_ratio")],1,median)
SNP_table$S_score <- apply(SNP_table[,c("for_c1_SNP_strain_score","for_c2_SNP_strain_score","rev_c1_SNP_strain_score","rev_c2_SNP_strain_score")],1,calc.score)
SNP_table$S_ratio <- apply(SNP_table[,c("for_c1_S_ratio","for_c2_S_ratio","rev_c1_S_ratio","rev_c2_S_ratio")],1,median)

#Genes
locus_table$I_score <- apply(locus_table[,c("for_c1_locus_impr_score","for_c2_locus_impr_score","rev_c1_locus_impr_score","rev_c2_locus_impr_score")],1,calc.score)
locus_table$I_ratio <- apply(locus_table[,c("for_c1_I_ratio","for_c2_I_ratio","rev_c1_I_ratio","rev_c2_I_ratio")],1,median)
locus_table$S_score <- apply(locus_table[,c("for_c1_locus_strain_score","for_c2_locus_strain_score","rev_c1_locus_strain_score","rev_c2_locus_strain_score")],1,calc.score)
locus_table$S_ratio <- apply(locus_table[,c("for_c1_S_ratio","for_c2_S_ratio","rev_c1_S_ratio","rev_c2_S_ratio")],1,median)

####################################### False discovery rate cutoff calculation ############################################
#SNPs
print("Calculating the FDR for the SNPs")
if(nrow(SNP_table)>0){
  SNP_fdr_table<-calc.fdr(SNP_table[,c("chr","SNP_pos","I_score","S_score","for_c1_SNP_impr_score","for_c2_SNP_impr_score","rev_c1_SNP_impr_score","rev_c2_SNP_impr_score","for_c1_SNP_strain_score","for_c2_SNP_strain_score","rev_c1_SNP_strain_score","rev_c2_SNP_strain_score")],paste(job_path,"/debug/SNP_mock.txt",sep=""))
  SNP_thresh=SNP_fdr_table[SNP_fdr_table[,"FDR"]<fdr,"threshold"][1]  
  noSNP=F
} else {
  noSNP=T
  SNP_thresh="no_SNP_to_evaluate"
}

#Loci
print("Calculating the FDR for the loci")
if(nrow(locus_table)>0){
  locus_fdr_table=calc.fdr(locus_table[,c("chr","name","I_score","S_score","for_c1_locus_impr_score","for_c2_locus_impr_score","rev_c1_locus_impr_score","rev_c2_locus_impr_score","for_c1_locus_strain_score","for_c2_locus_strain_score","rev_c1_locus_strain_score","rev_c2_locus_strain_score")],paste(job_path,"/debug/locus_mock.txt",sep=""))
  locus_thresh=locus_fdr_table[locus_fdr_table[,"FDR"]<fdr,"threshold"][1]
  noLocus=F
} else {
  noLocus=T
  locus_thresh="no_locus_to_evaluate"
  locus_reads_for_biall="no_locus_to_evaluate"
}

####################################### Categorising results ############################################
print("Categorising results into MAT,PAT,BAE,strain1 bias,strain2 bias,NI,NS")
if(!noSNP){
  #SNPs
  tmp<-SNP_table[,c("chr","SNP_pos","SNP_pos","SNP_pos")]
  tmp$strand="."
  tmp$cov_SNP_min=1
  colnames(tmp)=c("chr","start","end","name","strand","cov_SNP_min")
  tmp$end=as.integer(tmp$end+1)
  tmp=cbind(tmp,SNP_table[,c("total_reads_min","RPSM_min","I_score","I_ratio","S_score","S_ratio")])
  tmp=unique(tmp)
  #Calulate miniumum of reads needed for the defined ratio to be over the cutoff calculated with mock comparison
  reads=calc.biall.reads(SNP_thresh)
  #tagging biallelic genes
  tmp$tag[tmp[,"total_reads_min"]>=reads] <- "BAE"
  #tagging imprinted genes
  tmp$tag[abs(tmp[,"I_score"])>=SNP_thresh & tmp[,"I_ratio"]>=imprinting_ratio]<-"MAT"
  tmp$tag[abs(tmp[,"I_score"])>=SNP_thresh & tmp[,"I_ratio"]<=1-imprinting_ratio]<-"PAT"
  #tagging strain biased genes
  tmp$tag[abs(tmp[,"S_score"])>=SNP_thresh & tmp[,"S_ratio"]>=imprinting_ratio]<-s1
  tmp$tag[abs(tmp[,"S_score"])>=SNP_thresh & tmp[,"S_ratio"]<=1-imprinting_ratio]<-s2
  SNP_final_table=SNP_table_pre_filter[,c("chr","SNP_pos","SNP_pos","SNP_pos","total_reads_min","RPSM_min")]
  SNP_final_table$strand="."
  SNP_final_table$cov_SNP_min=1
  SNP_final_table<-SNP_final_table[,c(1:4,7:8,5:6)]
  colnames(SNP_final_table)=c("chr","start","end","name","strand","cov_SNP_min","total_reads_min","RPSM_min")
  SNP_final_table$end=as.integer(SNP_final_table$end+1)
  SNP_final_table=unique(SNP_final_table)
  SNP_final_table<-merge(SNP_final_table,tmp,all.x=T)
  SNP_final_table$tag[is.na(SNP_final_table$tag)] <- "NI"
  #Order final SNP table
  SNP_final_table <- SNP_final_table[order(SNP_final_table$chr,SNP_final_table$start),]
  SNP_table <- unique(merge(SNP_table_pre_filter[,-c(2:5)],SNP_table[,c(1,6,27:46)],all.x=T))
  SNP_table <- merge(SNP_table,SNP_final_table[,c("chr","start","tag")],by.x=c("chr","SNP_pos"),by.y=c("chr","start"),all.x=T)
}

if(!noLocus){
  #Genes
  tmp<-locus_table[,c("chr","start","end","name","strand","cov_SNP_min","total_reads_min","RPSM_min","I_score","I_ratio","S_score","S_ratio")]
  #Calulate miniumum of reads needed for the defined ratio to be over the cutoff calculated with mock comparison
  locus_reads_for_biall=calc.biall.reads(locus_thresh)
  #tagging biallelic genes
  tmp$tag[tmp[,"total_reads_min"]>=locus_reads_for_biall] <- "BAE"
  # tagging imprinted genes
  tmp$tag[abs(tmp[,"I_score"])>=locus_thresh & tmp[,"I_ratio"]>=imprinting_ratio]<-"MAT"
  tmp$tag[abs(tmp[,"I_score"])>=locus_thresh & tmp[,"I_ratio"]<=1-imprinting_ratio]<-"PAT"
  # tagging strain biased loci
  tmp$tag[abs(tmp[,"S_score"])>=locus_thresh & tmp[,"S_ratio"]>=imprinting_ratio]<-s1
  tmp$tag[abs(tmp[,"S_score"])>=locus_thresh & tmp[,"S_ratio"]<=1-imprinting_ratio]<-s2
  
  merged_annotation<-merge(annotation,annotation_overlapping_snps,all.x=T)
  locus_final_table<-merge(merge(locus_table_pre_filter[,c("chr","start","end","name","strand","cov_SNP_min","total_reads_min","RPSM_min")],tmp,all.x=T),merged_annotation,all.y=T)
  locus_final_table$cov_SNP_min[is.na(locus_final_table$cov_SNP_min)]<-0
  locus_final_table$total_reads_min[is.na(locus_final_table$total_reads_min)]<-0
  locus_final_table$RPSM_min[is.na(locus_final_table$RPSM_min)]<-0
  locus_final_table$tag[is.na(locus_final_table$OK)] <- "NS"
  locus_final_table$tag[is.na(locus_final_table$tag)] <- "NI"
  locus_final_table<-locus_final_table[,c("chr","start","end","name","strand","cov_SNP_min","total_reads_min","RPSM_min","I_score","I_ratio","S_score","S_ratio","tag")]
  #Order final locus table
  locus_final_table <- locus_final_table[order(locus_final_table$chr,locus_final_table$start),]
  
  IG<-locus_final_table[locus_final_table$tag=="MAT" | locus_final_table$tag=="PAT",c("chr","start","end","name","strand","cov_SNP_min","RPSM_min","I_score","I_ratio","tag")]
  SG<-locus_final_table[locus_final_table$tag==s1 | locus_final_table$tag==s2,c("chr","start","end","name","strand","cov_SNP_min","RPSM_min","S_score","S_ratio","tag")]
  BG<-locus_final_table[locus_final_table$tag=="BAE",]
  I_table_SF<-locus_table[abs(locus_table$I_score)>=locus_thresh,]
  S_table_SF<-locus_table[abs(locus_table$S_score)>=locus_thresh,]
  
  ####################################### Graphical Output ############################################
  print("Generating graphical output")
  
  IG_M=IG[IG[,"I_score"]>0,]
  IG_P=IG[IG[,"I_score"]<0,]
  SG_s1=SG[SG[,"S_score"]>0,]
  SG_s2=SG[SG[,"S_score"]<0,]
  IG_plot=IG[IG[,"chr"]!="chrX" & IG[,"chr"]!="chrY",]
  
  bar_data_wX<-c(nrow(locus_final_table[locus_final_table$tag=="MAT",]),
                 nrow(locus_final_table[locus_final_table$tag=="PAT",]),
                 nrow(locus_final_table[locus_final_table$tag==s1,]),
                 nrow(locus_final_table[locus_final_table$tag==s2,]),
                 nrow(locus_final_table[locus_final_table$tag=="BAE",]),
                 nrow(locus_final_table[locus_final_table$tag=="NI",]),
                 nrow(locus_final_table[locus_final_table$tag=="NS",]))
  
  bar_data_nX<-c(nrow(locus_final_table[locus_final_table$tag=="MAT" & locus_final_table$chr != "chrX",]),
                 nrow(locus_final_table[locus_final_table$tag=="PAT" & locus_final_table$chr != "chrX",]),
                 nrow(locus_final_table[locus_final_table$tag==s1 & locus_final_table$chr != "chrX",]),
                 nrow(locus_final_table[locus_final_table$tag==s2 & locus_final_table$chr != "chrX",]))
  
  bar_data_wX[bar_data_wX==0]<-NA
  bar_data_nX[bar_data_nX==0]<-NA
  
  #Barplot all categories
  
  pdf(file=paste(job_path,"/",main_title,".pdf",sep=""), paper="a4r")
  l=c("MAT","PAT",s1,s2,"BAE","NI","NS")
  
  c_wX=c(rgb(255, 190, 190, names = NULL, maxColorValue = 255), # MAT X
         rgb(167, 194, 255, names = NULL, maxColorValue = 255),    # PAT X
         rgb(192,171,141, names = NULL, maxColorValue = 255),   # strain 1 X
         rgb(153,226,239, names = NULL, maxColorValue = 255),  # strain 2 X
         rgb(45, 108, 10, names = NULL, maxColorValue = 255),   # BAE
         rgb(80, 80, 80, names = NULL, maxColorValue = 255),   # NI
         rgb(0, 0, 0, names = NULL, maxColorValue = 255)       # NS
  )
  c_nX=c(rgb(255, 0, 0, names = NULL, maxColorValue = 255),    # MAT
         rgb(0, 0, 255, names = NULL, maxColorValue = 255),    # PAT
         rgb(169,120,49, names = NULL, maxColorValue = 255),   # strain 1
         rgb(47,187,212, names = NULL, maxColorValue = 255)  # strain 2
  ) 
  
  par(mar=c(5, 4, 5, 4) + 0.1, cex=1.2)
  
  if(max(bar_data_wX,na.rm=T)>1000 && max(bar_data_wX,na.rm=T)/min(bar_data_wX,na.rm=T)>50){
    x=barplot(bar_data_wX,col=c_wX,log="y",names.arg=l,ylab=y_title,main=main_title,cex.names=1,ylim=c(0.9,max(bar_data_wX,na.rm=T)*2),axes=F)
    bar_data_wX[is.na(bar_data_wX)]<-0
    max_10=nchar(max(bar_data_wX)*2)
    axis(side=2,at=c(0.9,10^c(0:max_10)),labels=c(NA,10^c(0:max_10)))
    bar_data_pos<-bar_data_wX
    bar_data_pos[bar_data_pos==0]<-0.9
    text(x,bar_data_pos*1.5,labels=bar_data_wX)
    noX_rect_x<-x[c(1,2,3,4)]
    rect(noX_rect_x-0.5,0.1,noX_rect_x+0.5,bar_data_nX,col=c_nX)
  } else{
    bar_data_wX[is.na(bar_data_wX)]<-0
    x=barplot(bar_data_wX,col=c_wX,names.arg=l,ylab=y_title,main=main_title,cex.names=1,ylim=c(0,max(bar_data_wX,na.rm=T)*1.5))
    text(x,bar_data_wX+max(bar_data_wX,na.rm=T)*1.5/25,labels=bar_data_wX)
    noX_rect_x<-x[c(1,2,3,4)]
    rect(noX_rect_x-0.5,0,noX_rect_x+0.5,bar_data_nX,col=c_nX)
  }
  
  #Barplot imprinted genes
  
  if(nrow(IG_plot)>0){
    row.names(IG_plot)=paste(IG_plot[,"chr"],IG_plot[,"name"],IG_plot[,"start"], sep="_")
    IG_plot$chr=as.numeric(gsub("chr","",IG_plot[,"chr"]))
    IG_plot <- IG_plot[order(IG_plot$chr,IG_plot$start),]
    IG_plot$a_ratio=1-IG_plot$I_ratio
    IG_plot=IG_plot[,c("I_ratio","a_ratio")]
    l=row.names(IG_plot)
    par(mar =  c(10, 4, 4, 2) + 0.1, cex=1.2)
    barplot(t(IG_plot),las=2,col=c("red","blue"),ylab="M/P ratio",cex.names=0.5)
  }
  
  ###### Plot score cutoff calculation ######
  #Genes
  par(mar=c(5, 4, 5, 4) + 0.1, cex=1.2)
  plot(locus_fdr_table[,c(1,2)],type="l",axes=T,xlab="", ylab="", col = "black", xlim=c(0,10), main="allelic locus score cutoff calculation")
  lines(locus_fdr_table[,c(1,3)],col = "red")
  par(new=T)
  plot(locus_fdr_table[,c(1,4)],type="l",axes=F, lty=2 ,xlab="", ylab="", col = "black",xlim=c(0,10))
  axis(4, line=0)
  mtext(2,text="monoallelic loci",line=2.5)
  mtext(1,text="score -log(p)",line=2.5)
  mtext(4,text="false discovery rate %",line=2)
  abline(v=locus_thresh, col = "black")
  text(locus_thresh,50, paste("FDR ",fdr,"% eq. cutoff >",locus_thresh), adj=c(-.1,-.1))
  legend("topright",legend=c("Reciprocal","Mock","FDR"), col=c("black","red","black"),lty=c(1,1,2),lwd=c(1,1,1))
  
  if(!noSNP){
    #SNPs
    par(mar=c(5, 4, 5, 4) + 0.1, cex=1.2)
    plot(SNP_fdr_table[,c(1,2)],type="l",axes=T,xlab="", ylab="", col = "black",xlim=c(0,10),main="allelic SNP score cutoff calculation")
    lines(SNP_fdr_table[,c(1,3)],col = "red")
    par(new=T)
    plot(SNP_fdr_table[,c(1,4)],type="l",axes=F, lty=2 ,xlab="", ylab="", col = "black",xlim=c(0,10))
    axis(4, line=0)
    mtext(2,text="monoallelic SNPs",line=2.5)
    mtext(1,text="score -log(p)",line=2.5)
    mtext(4,text="false discovery rate %",line=2)
    abline(v=SNP_thresh, col = "black")
    text(SNP_thresh,50, paste("FDR ",fdr,"% eq. cutoff >",SNP_thresh), adj=c(-.1,-.1))
    legend("topright",legend=c("Reciprocal","Mock","FDR"), col=c("black","red","black"),lty=c(1,1,2),lwd=c(1,1,1))
    
  }
  
  ###### Plot allelic ratio distribution ######
  brk <- seq(0.5,1,0.0025)
  par(mfrow=c(2,1))
  if(nrow(I_table_SF)){
    I_ratio_data_noX<-I_table_SF[I_table_SF$chr!="chrX",c("chr","name","RPSM_min","I_ratio")]
    I_ratio_data_noX$I_ratio_positive <- apply(I_ratio_data_noX,1,function(x){if(as.numeric(x["I_ratio"])<0.5) {return(1-as.numeric(x["I_ratio"]))} else {return(as.numeric(x["I_ratio"]))}})
    IG_hist_noX <- hist(I_ratio_data_noX$I_ratio_positive,breaks=brk,plot=F)
    if(nrow(I_table_SF)>1){
      IG_dens_noX <- density(I_ratio_data_noX$I_ratio_positive)
    }
    par(mar=c(3, 3.5, 0, 4.5)+0.5,cex.axis=0.7,cex.main=1)
    if(nrow(S_table_SF)>0){
      plot(IG_hist_noX,xlim=c(0.5,1),ylim=c(0,max(IG_hist_noX$counts)),col="grey",xlab="", ylab="",main="",border=F,axes=F)
      axis(2, line=0)
    } else{
      plot(IG_hist_noX,xlim=c(0.5,1),ylim=c(0,max(IG_hist_noX$counts)),col="grey",xlab="", ylab="",main="",border=F)
      axis(2, line=0)
      mtext(1,text="Allelic ratio",line=2.5)
    }
    par(new=T)
    if(nrow(I_table_SF)>1){
      plot(IG_dens_noX,xlim=c(0.5,1),axes=F,xlab="", ylab="",main="",lty=2)
      axis(4, line=0)
      mtext(4,text="Density",line=2.5)
      legend("topleft",legend=c("Loci","Density"), col=c("grey","black"),lty=c(1,2),lwd=c(3,1.5),bty="n",cex=0.7,title ="Imprinted loci",title.adj = 0.65)
    }
    else{
      legend("topleft",legend=c("Loci"), col=c("grey"),lty=c(1),lwd=c(3),bty="n",cex=0.7,title ="Imprinted loci",title.adj = 0.65)
    }
    mtext(2,text="Frequency",line=2.5)
  }
  
  if(nrow(S_table_SF)){
    S_ratio_data<-S_table_SF[,c("chr","name","RPSM_min","S_ratio")]
    S_ratio_data$S_ratio_positive <- apply(S_ratio_data,1,function(x){if(as.numeric(x["S_ratio"])<0.5) {return(1-as.numeric(x["S_ratio"]))} else {return(as.numeric(x["S_ratio"]))}})
    SG_hist <- hist(S_ratio_data$S_ratio_positive,breaks=brk,plot=F)
    SG_hist_chrX <- hist(S_ratio_data$S_ratio_positive[S_ratio_data$chr=="chrX"],breaks=brk,plot=F)
    if(nrow(S_table_SF)>1){
      SG_dens <- density(S_ratio_data$S_ratio_positive)
    }
    par(mar=c(3, 3.5, 0, 4.5)+0.5,cex.axis=0.7,cex.main=1)
    plot(SG_hist,xlim=c(0.5,1),col="grey",border=F,xlab="", ylab="",main="")
    par(new=T)
    lines(SG_hist_chrX,col="black",border=F)
    par(new=T)
    if(nrow(S_table_SF)>1){
      plot(SG_dens,xlim=c(0.5,1),axes=F,xlab="", ylab="",main="",col="black")
      axis(4, line=0)
      mtext(4,text="Density",line=2.5)
      legend("topright",legend=c("Loci","ChrX","Density Loci"), col=c("grey","black","black"),lty=c(1,1,1),lwd=c(3,3,1.5),bty="n",cex=0.7,title ="Strain bias",title.adj = 0.65)
    }
    else{
      legend("topright",legend=c("Loci","ChrX"), col=c("grey","black"),lty=c(1,1),lwd=c(3,3),bty="n",cex=0.7,title ="Strain bias",title.adj = 0.65)
    }
    mtext(2,text="Frequency",line=2.5)
    mtext(1,text="Allelic ratio",line=2.5)
  }
  dev.off()
}

#######################################Write ouput table############################################
print("Write output and debug tables")

if(!noSNP){
  #full SNP table
  write.table(SNP_final_table, file= paste(job_path,"/",main_title,"_SNP_full.txt",sep=""), quote=FALSE, sep = "\t", col.names = TRUE, row.names =FALSE)
  #debug: SNP_table
  write.table(SNP_table, file= paste(job_path,"/debug/SNP_table_all.txt",sep=""), quote=FALSE, sep = "\t", col.names = TRUE, row.names =FALSE)
}

if(!noLocus){
  #full locus table
  write.table(locus_final_table, file= paste(job_path,"/",main_title,"_locus_full.txt",sep=""), quote=FALSE, sep = "\t", col.names = TRUE, row.names =FALSE)
  
  #Imprinted and Strain bias tables filtered by ratio
  write.table(IG, file= paste(job_path,"/",main_title,"_IG.txt",sep=""), quote=FALSE, sep = "\t", col.names = TRUE, row.names =FALSE)
  write.table(SG, file= paste(job_path,"/",main_title,"_SG.txt",sep=""), quote=FALSE, sep = "\t", col.names = TRUE, row.names =FALSE)
  
  #debug: locus table
  write.table(locus_table, file= paste(job_path,"/debug/locus_table_all.txt",sep=""), quote=FALSE, sep = "\t", col.names = TRUE, row.names =FALSE)

  #debug: Imprinted locus table over the score cutoff
  write.table(I_table_SF, file= paste(job_path,"/debug/locus_table_IG.txt",sep=""), quote=FALSE, sep = "\t", col.names = TRUE, row.names =FALSE)
  
  #debug: Strain bias table over the score cutoff
  write.table(S_table_SF, file= paste(job_path,"/debug/locus_table_SG.txt",sep=""), quote=FALSE, sep = "\t", col.names = TRUE, row.names =FALSE)
  
  #debug: Biallelic table
  write.table(BG, file= paste(job_path,"/debug/locus_table_BAE.txt",sep=""), quote=FALSE, sep = "\t", col.names = TRUE, row.names =FALSE)
}

#cutoffs
cutoffs<-data.frame(cutoff=c("FDR score cutoff for loci:","FDR score cutoff for SNPs:","Minimum amount of reads needed for a locus to be called biallelic:"),
                    value=c(locus_thresh,SNP_thresh,locus_reads_for_biall))
write.table(cutoffs, file= paste(job_path,"/debug/cutoffs.txt",sep=""), quote=FALSE, sep = "\t", col.names = FALSE, row.names =FALSE)
print("Score script finished")