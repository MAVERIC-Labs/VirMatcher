### Libraries ##################################################################
library(data.table)
library(dplyr)
library(stringr)
library(seqinr)
library(here)
### Directories ################################################################
proj_dir <- here()
setwd(proj_dir)

CRISPR_dir <- proj_dir
Prophage_dir <- proj_dir
tRNA_dir <- proj_dir
WIsH_dir <- proj_dir

### Grabbing results from CRISPR ########################################
CRISPR_DT <- data.table(name = character(),
                     score = numeric(),
                     pvalue = numeric())

CRISPR_DT <- fread(input = "CRISPR_Host_spacers_vs_Viruses.bln")
colnames(CRISPR_DT) <- c("qseqid", "sseqid", "pident", "length", "qlen", 
                          "slen", "qstart", "qend", "sstart",
                          "send", "evalue", "bitscore")

CRISPR_DT$mismatch <- CRISPR_DT$qlen - CRISPR_DT$length
CRISPR_DT <- CRISPR_DT[CRISPR_DT$pident == 100 & CRISPR_DT$mismatch <= 1]
CRISPR_DT <- CRISPR_DT[order(mismatch),]
CRISPR_DT <- unique(CRISPR_DT, by=c("qseqid","sseqid"))
################ 
CRISPR_DT$qseqid <- str_replace(CRISPR_DT$qseqid, "_Contig_.{1,}_CRISPR_.{1,}_spacer_.{1,}$", "")
#CRISPR_DT$sseqid <- str_replace(CRISPR_DT$sseqid, "Virus:", "")
CRISPR_DT2 <- select(CRISPR_DT, qseqid, sseqid, mismatch)
CRISPR_DT2 <- CRISPR_DT2[CRISPR_DT2$mismatch == 1]
CRISPR_DT <- select(CRISPR_DT, qseqid, sseqid)
CRISPR_DT <- CRISPR_DT %>% dplyr::count(qseqid, sseqid)
colnames(CRISPR_DT) <- c("Host", "Virus", "Number_of_CRISPR_matches")
colnames(CRISPR_DT2) <- c("Host", "Virus", "Max_number_of_mismatches")
CRISPR_DT <- data.table(CRISPR_DT)
# CRISPR_DT <- merge(CRISPR_DT, Vir_pop)  # some contigs cannot be found in the Vir_pop table!
# CRISPR_DT <- merge(CRISPR_DT, Vir_pop, all.x = T)  # missing_CRISPR <- CRISPR_DT[is.na(CRISPR_DT$Viral_population)]; missing_CRISPR <- select(missing_CRISPR, Virus); missing_CRISPR <- unique(missing_CRISPR, by= "Virus"); fwrite(x = missing_CRISPR, file = paste0(proj_dir, "/missing_CRISPR.tsv"), sep = "\t")
CRISPR_DT <- CRISPR_DT[order(-Number_of_CRISPR_matches),]
# CRISPR_DT$Virus <- NULL
CRISPR_DT <- unique(CRISPR_DT, by=c("Virus", "Host"))
CRISPR_DT2 <- unique(CRISPR_DT2, by=c("Virus", "Host"))
CRISPR_DT <- merge(x = as.data.frame(CRISPR_DT), y = as.data.frame(CRISPR_DT2), by = c("Virus", "Host"), all.x = T, all.y = T)
CRISPR_DT <- data.table(CRISPR_DT)
CRISPR_DT$Number_of_CRISPR_matches[is.na(CRISPR_DT$Number_of_CRISPR_matches)] <- 1
CRISPR_DT$CRISPR_score[CRISPR_DT$Number_of_CRISPR_matches >= 1] <- CRISPR_DT$Number_of_CRISPR_matches + 2
CRISPR_DT$CRISPR_score[CRISPR_DT$Max_number_of_mismatches == 1] <- 2
CRISPR_DT$CRISPR_score[CRISPR_DT$Number_of_CRISPR_matches > 1] <- CRISPR_DT$Number_of_CRISPR_matches[CRISPR_DT$Number_of_CRISPR_matches > 1] + 2

#CRISPR_DT <- CRISPR_DT[,c(2,1,3,5,4)]
final_DT <- CRISPR_DT
fwrite(x = final_DT, file = paste0(proj_dir, "/final_DT.tsv"), sep = "\t")
#rm(CRISPR_DT)

### Grabbing results from Prophage blast ###############################################
Prophage_DT <- data.table(name = character(),
                        score = numeric(),
                        pvalue = numeric())

Prophage_DT <- fread(input = "Prophageblast_Viruses_vs_Hosts.bln")
colnames(Prophage_DT) <- c("qseqid", "sseqid", "pident", "length", "qlen", 
                         "slen", "qstart", "qend", "sstart",
                         "send", "evalue", "bitscore")
Prophage_DT <- unique(Prophage_DT, by=c("qseqid","sseqid"))
################ 
Prophage_DT$phage_coverage <-  Prophage_DT$length / Prophage_DT$qlen
Prophage_DT$host_coverage <-  Prophage_DT$length / Prophage_DT$slen
Prophage_DT$sseqid <- str_replace(Prophage_DT$sseqid, "_Contig_.{1,}$", "")
# Prophage_DT$qseqid <- str_replace(Prophage_DT$qseqid, "Virus:", "")
Prophage_DT <- Prophage_DT[Prophage_DT$pident >= 90 & Prophage_DT$phage_coverage >= 0.3 & Prophage_DT$host_coverage <= 0.7 & Prophage_DT$length >= 2500]
Prophage_DT <- select(Prophage_DT, qseqid, sseqid, pident, phage_coverage)
colnames(Prophage_DT) <- c("Virus", "Host", "Percent_ID", "Viral_coverage")
Prophage_DT <- data.table(Prophage_DT)

Prophage_DT <- unique(Prophage_DT, by=c("Virus", "Host"))
# Prophage_DT <- Prophage_DT[,c(4,1,2,3)]
Prophage_DT$Prophage_score <- 1
Prophage_DT$Prophage_score[Prophage_DT$Viral_coverage >= 0.5] <- 2
Prophage_DT$Prophage_score[Prophage_DT$Viral_coverage >= 0.75] <- 3
Prophage_DT$Prophage_score[Prophage_DT$Viral_coverage >= 0.9 & Prophage_DT$Percent_ID >= 98] <- 4

# join the two DTs
final_DT <- merge(x = as.data.frame(final_DT), y = as.data.frame(Prophage_DT), by = c("Virus", "Host"), all.x = T, all.y = T)
final_DT <- data.table(final_DT)
fwrite(x = final_DT, file = paste0(proj_dir, "/final_DT2.tsv"), sep = "\t")
#rm(Prophage_DT)

### Grabbing results from tRNA matches ###############################################

tRNA_DT <- data.table(name = character(),
                          score = numeric(),
                          pvalue = numeric())

tRNA_DT <- fread(input = "VIRUSES_tRNAs_vs_host_tRNAs_Promiscuous_removed.bln")
colnames(tRNA_DT) <- c("qseqid", "sseqid", "pident", "length", "qlen", 
                           "slen", "qcovs", "qstart", "qend", "sstart",
                           "send", "evalue", "bitscore")

tRNA_DT$qmismatch <- tRNA_DT$qlen - tRNA_DT$length
tRNA_DT$smismatch <- tRNA_DT$slen - tRNA_DT$length
tRNA_DT <- tRNA_DT[tRNA_DT$pident == 100 & tRNA_DT$qmismatch == 0 & tRNA_DT$smismatch <= 2]
tRNA_DT <- tRNA_DT[order(smismatch),]
tRNA_DT <- unique(tRNA_DT, by=c("qseqid","sseqid"))
################ 
#tRNA_DT$phage_coverage <-  tRNA_DT$length / tRNA_DT$qlen
tRNA_DT$sseqid <- str_replace(tRNA_DT$sseqid, "_Contig_.{1,}.trna.{1,}$", "")
tRNA_DT$qseqid <- str_replace(tRNA_DT$qseqid, ".trna.{1,}$", "")
# tRNA_DT$qseqid <- str_replace(tRNA_DT$qseqid, "Virus:", "")
tRNA_DT <- tRNA_DT[tRNA_DT$pident >= 100 & tRNA_DT$qmismatch == 0]
#tRNA_DT$host_coverage <-  tRNA_DT$length / tRNA_DT$slen
tRNA_DT <- select(tRNA_DT, qseqid, sseqid, smismatch)
#colnames(tRNA_DT) <- c("Virus", "Host", "Host_coverage")
colnames(tRNA_DT) <- c("Virus", "Host", "Host_terminal_mismatches")
tRNA_DT <- data.table(tRNA_DT)

tRNA_DT <- unique(tRNA_DT, by=c("Virus", "Host"))

tRNA_DT$tRNA_score[tRNA_DT$Host_terminal_mismatches == 0 ] <- 3
tRNA_DT$tRNA_score[tRNA_DT$Host_terminal_mismatches == 1 ] <- 2
tRNA_DT$tRNA_score[tRNA_DT$Host_terminal_mismatches == 2 ] <- 1

# join the two DTs
final_DT <- merge(x = as.data.frame(final_DT), y = as.data.frame(tRNA_DT), by = c("Virus", "Host"), all.x = T, all.y = T)
final_DT <- data.table(final_DT)
fwrite(x = final_DT, file = paste0(proj_dir, "/final_DT3.tsv"), sep = "\t")
#rm(tRNA_DT)

### Grabbing results from WIsH ###############################################
WIsH_DT <- data.table(name = character(),
                          score = numeric(),
                          LogLikelihood = numeric(),
                          pvalue = numeric())

WIsH_DT <- fread(input = "Prediction_pval_lt0.05.list")
colnames(WIsH_DT) <- c("Virus", "Host", "LogLikelihood","WIsH_pval")
WIsH_DT <- WIsH_DT[base:::order(WIsH_pval),]
WIsH_DT$LogLikelihood <- NULL

################ 
WIsH_DT <- WIsH_DT[WIsH_DT$WIsH_pval < 0.05]
WIsH_DT <- data.table(WIsH_DT)

WIsH_DT$WIsH_score <- 0.5
WIsH_DT$WIsH_pval<- as.numeric(WIsH_DT$WIsH_pval)
WIsH_DT$WIsH_score[WIsH_DT$WIsH_pval < 0.01] <- 1
WIsH_DT$WIsH_score[WIsH_DT$WIsH_pval < 0.001] <- 1.5
WIsH_DT$WIsH_score[WIsH_DT$WIsH_pval < 0.000001] <- 2
WIsH_DT$WIsH_score[WIsH_DT$WIsH_pval < 0.00000000001] <- 2.5
WIsH_DT$WIsH_score[WIsH_DT$WIsH_pval == 0] <- 3

WIsH_DT <- unique(WIsH_DT, by=c("Virus"))

# join the two DTs
final_DT <- merge(x = as.data.frame(final_DT), y = as.data.frame(WIsH_DT), by = c("Virus", "Host"), all.x = T, all.y = T)
final_DT <- data.table(final_DT)
fwrite(x = final_DT, file = paste0(proj_dir, "/final_DT4.tsv"), sep = "\t")
#rm(WIsH_DT)

### Summing the scores ###############################################
final_DT[, Final_score := rowSums(.SD, na.rm = TRUE), .SDcols = grep("_score", names(final_DT))] 

final_DT$Max_number_of_mismatches[final_DT$Number_of_CRISPR_matches > 0 & is.na(final_DT$Max_number_of_mismatches)] <- 0
final_DT$tRNA_match <- ""
final_DT$tRNA_match[final_DT$tRNA_score > 0] <- "Yes"
final_DT <- final_DT[,c(1:8,14,9:13)]

colnames(final_DT) <- c("Viral population", "Predicted host", "Number of CRISPR matches",
                        "Max number of end mismatches detected in any CRISPR spacer", "CRISPR score", 
                           "Prophage blast percent identity", "Prophage blast viral contig coverage",
                           "Prophage blast score", "tRNA match","Max number of end mismatches detected in host tRNA", 
                           "Non-promiscuous tRNA match score",
                           "WIsH p-value", "WIsH score", "Final score")

fwrite(x = final_DT, file = paste0(proj_dir, "/final_DT5.tsv"), sep = "\t")
