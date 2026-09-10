
###############################################
#### this scripts were used to process data of manucript
#### Effect of Earthworm Digestion on Abundance, Composition and Diversity of Bacterial Pathogens in Sewage Sludge from Wastewater Treatment Plants 
#### https://www.mdpi.com/2076-2607/13/11/2507
#### adjust it to your dataset, i.e. metadata
#### custom functions usually are at the end of the file

################################################
################################################
##########  data processing R  #################
################################################
################################################

library(tidyverse)
library(phyloseq)
library(microeco)
library(patchwork)
library(rstatix)
library(ggtext)
library(ggsci)
library(ggh4x)

set.seed(100)

theme_set(theme_bw()+theme(panel.grid.major = element_blank(),panel.grid.minor=element_blank(),
plot.title = element_text(color="black", size=16),axis.title.x = element_text(color="black", size=16),
axis.title.y = element_text(color="black", size=16),
axis.text = element_text(colour = "black", size = 14)))


load("data_ITS.RData")

#########################################################
#########################################################
################### datasets ############################
#########################################################
#########################################################


fungi <-readRDS(file.choose(data_ITS(1).RData))
### phyloseq_ITS.rds 
### students may check phyloseq_ITS250.rds (using only forward reads) and compare with phyloseq_ITS.rds
### This is phyloseq_ITS.rds 

sample_data(fungi)$time<-sample_data(fungi)$Age_of_sample
sample_data(fungi)$time<-gsub("3_months","3",sample_data(fungi)$time)
sample_data(fungi)$time<-gsub("13_months","13",sample_data(fungi)$time)
sample_data(fungi)$time<-gsub("initial_sludge","0",sample_data(fungi)$time)

# Remove the 3-month vermicompost (V3) group from all downstream analyses
fungi <- subset_samples(fungi, !(sample_type == "Vermicompost" & time == "3"))
fungi <- prune_samples(sample_sums(fungi) > 0, fungi)
fungi <- prune_taxa(taxa_sums(fungi) > 0, fungi)

#fungiRAREF<-rarefy_even_depth(fungi) 

# make sure all variable are OK
sample_data(fungi)

head(otu_table(fungi))
head(sample_data(fungi))
head(tax_table(fungi))
head(refseq(fungi))


############################################################################################
############################################################################################
######################### rarefaction curves ############################################### 
############################################################################################
############################################################################################

sample_data(fungi)$treatment<-paste(sample_data(fungi)$sample_type, sample_data(fungi)$Age_of_sample,sep=" ")
ggrare(fungi, step = 1000, color = "treatment", se = FALSE)+ylab("ASV richness")+xlab("Sequences")

#### Supplementary_Figure1.pdf

###########################################################################
###########################################################################
############# taxonomic composition of bacterial communities ##############
###########################################################################
###########################################################################


tmp <- data.frame(tax_table(fungi))%>%mutate_all(~ ifelse(. == "unclassified", "__", .))

for(i in 1:nrow(tmp)){
  if(any(grepl("__$", tmp[i, ]))){
    matchall <- grep("__$", tmp[i, ])
    tmp[i, matchall] <- paste0(tmp[i, matchall], "unclassified ", gsub(".__", "", tmp[i, matchall[1] - 1]))
  }
}
tmp <- tmp%>%mutate_all(~ gsub("__unclassified", "unclas.", .))
# then reassign tmp to the raw table
tax_table(fungi) <- as.matrix(tmp)


rm(tmp)

relabund_fungi<-composicion_function(fungi,20) ### 20 is the number of phyla, genera to plot

relabund_fungi$phyla+ggtitle("Most abundant fungal phyla")
##### top 20 most abundant fungal phyla

relabund_fungi$genera+ggtitle("Most abundant fungal genera")
##### top 20 most abundant fungal genera


#high res

f3 <- relabund_fungi$phyla +
  ggtitle("Top 20 Most Abundant Fungal Phyla") +
  scale_x_discrete(labels = function(x) gsub("_", " ", x)) +
  theme_bw() +
  theme(
    plot.title = element_text(size = 14, hjust = 0.5),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 11)
  )


f4 <- relabund_fungi$genera +
  ggtitle("Top 20 Most Abundant Fungal Genera") +
  scale_x_discrete(labels = function(x) gsub("_", " ", x)) +
  theme_bw() +
  theme(
    plot.title = element_text(size = 14, hjust = 0.5),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 11)
  )

combined_plot_fungi <- plot_grid(
  f3 +
    ggtitle("A. Top 20 Most Abundant Fungal Phyla"),
  
  f4 +
    ggtitle("B. Top 20 Most Abundant Fungal Genera"),
  
  ncol = 2,
  align = "h"
)

ggsave(
  "Figure4_Fungal_Phyla_Genera.tiff",
  plot = combined_plot_fungi,
  width = 14,
  height = 8,
  units = "in",
  dpi = 600,
  compression = "lzw"
)

# option 1
table1<-psmelt(transform_sample_counts(tax_glom(fungi,"Phylum"), function(x) x*100 / sum(x)))

table1<-table1%>%group_by(sample_type,Age_of_sample,Phylum)%>%summarize(mean=mean(Abundance),n=n(),sd=sd(Abundance),SE=sd/sqrt(n))%>%
mutate(relabund=paste0(round(mean,digits=3), " ± ", round(SE,digits=3)))%>%
dplyr::select(sample_type,Age_of_sample,Phylum,relabund)
table1$sample_type<-gsub("Vermicompost","vermicompost",table1$sample_type)
table1<-table1%>%pivot_wider(names_from = sample_type, values_from = relabund)

require(openxlsx)

table1X <- createWorkbook()
addWorksheet(table1X, "Table1")
writeData(table1X, sheet = "Table1", as_tibble(table1))

saveWorkbook(table1X, "Table1_ITS_8_12.xlsx", overwrite = TRUE)

# option 2 - phyla
table1<-psmelt(transform_sample_counts(tax_glom(fungi,"Phylum"), function(x) x*100 / sum(x)))

table1 <- table1 %>%
  group_by(sample_type, Age_of_sample, Phylum) %>%
  summarize(
    mean = mean(Abundance),
    n = n(),
    sd = sd(Abundance),
    SE = sd / sqrt(n),
    .groups = "drop"
  ) %>%
  mutate(relabund = paste0(round(mean, digits = 3), " ± ", round(SE, digits = 3)))

table1$sample_type <- gsub("Vermicompost", "vermicompost", table1$sample_type)
table1$sample_type <- gsub("sewage_sludge", "sewage sludge", table1$sample_type)

table1 <- table1 %>%
  mutate(condition = paste(sample_type, Age_of_sample)) %>%
  dplyr::select(Phylum, condition, relabund) %>%
  pivot_wider(names_from = condition, values_from = relabund)

print(table1)
require(openxlsx)
table1X <- createWorkbook()
addWorksheet(table1X, "Table1")
writeData(table1X, sheet = "Table1", as_tibble(table1))
saveWorkbook(table1X, "Table1_2_ITS_8_12.xlsx", overwrite = TRUE)

# option 2 - genus
table1<-psmelt(transform_sample_counts(tax_glom(fungi,"Genus"), function(x) x*100 / sum(x)))

table1 <- table1 %>%
  group_by(sample_type, Age_of_sample, Genus) %>%
  summarize(
    mean = mean(Abundance),
    n = n(),
    sd = sd(Abundance),
    SE = sd / sqrt(n),
    .groups = "drop"
  ) %>%
  mutate(relabund = paste0(round(mean, digits = 3), " ± ", round(SE, digits = 3)))

table1$sample_type <- gsub("Vermicompost", "vermicompost", table1$sample_type)
table1$sample_type <- gsub("sewage_sludge", "sewage sludge", table1$sample_type)

table1 <- table1 %>%
  mutate(condition = paste(sample_type, Age_of_sample)) %>%
  dplyr::select(Genus, condition, relabund) %>%
  pivot_wider(names_from = condition, values_from = relabund)

print(table1)
require(openxlsx)
table1X <- createWorkbook()
addWorksheet(table1X, "Table1")
writeData(table1X, sheet = "Table1", as_tibble(table1))
saveWorkbook(table1X, "Table1_3_ITS_8_12.xlsx", overwrite = TRUE)


#########################################################
#########################################################
############# UPSET PLOT as NICE VENN DIAGRAM ###########
#########################################################
#########################################################

# rarefy data for plots 
fungiRAREF<-rarefy_even_depth(fungi, sample.size = min(sample_sums(fungi)),replace=FALSE, rngseed=T)
fungiRAREF
min(sample_sums(otu_table(fungiRAREF)))

sample_data(fungiRAREF)$sample_type<-gsub("sewage_sludge","sludge",sample_data(fungiRAREF)$sample_type)
sample_data(fungiRAREF)$sample_type<-gsub("Vermicompost","vermicompost",sample_data(fungiRAREF)$sample_type)
sample_data(fungiRAREF)$sample_type<-factor(sample_data(fungiRAREF)$sample_type,levels=c("sludge","vermicompost"))
sample_data(fungiRAREF)$time<-sample_data(fungiRAREF)$Age_of_sample
sample_data(fungiRAREF)$time<-gsub("3_months","3",sample_data(fungiRAREF)$time)
sample_data(fungiRAREF)$time<-gsub("13_months","13",sample_data(fungiRAREF)$time)
sample_data(fungiRAREF)$time<-gsub("initial_sludge","0",sample_data(fungiRAREF)$time)
sample_data(fungiRAREF)$time<-factor(sample_data(fungiRAREF)$time,levels=c(0,13))

tmp<-data.frame(sample_data(fungiRAREF))
tmp <- tmp %>%
  mutate(group = interaction(time, sample_type, sep = "_"))
sample_data(fungiRAREF)<-tmp
rm(tmp)

my_comparisons <- list(
  c("13_sludge", "0_sludge"),
  c("13_vermicompost", "0_sludge"),
  c("13_sludge", "13_vermicompost")
)

groups_of_interest <- c(
  "0_sludge",
  "13_vermicompost",
  "13_sludge"
)

ps <- fungiRAREF

# Extract OTU table
otu <- otu_table(ps)

# Convert to presence/absence
otu_pa <- otu
otu_pa@.Data <- (otu_pa@.Data > 0) * 1

# Rebuild phyloseq object
ps_pa <- phyloseq(
  otu_pa,
  sample_data(ps),
  tax_table(ps)  # include only if it exists
)

otu <- as.data.frame(otu_table(ps_pa))

# Add group information
meta <- data.frame(sample_data(ps_pa))
otu$group <- meta$group

taxa_cols <- setdiff(colnames(otu), "group")

taxa_list <- otu %>%
  dplyr::filter(group %in% groups_of_interest) %>%
  group_by(group) %>%
  summarise(
    taxa = list(
      taxa_cols[colSums(across(all_of(taxa_cols))) > 0]
    ),
    .groups = "drop"
  )

taxa_list <- setNames(taxa_list$taxa, taxa_list$group)

require(UpSetR)
upset(
  fromList(taxa_list),
  sets = groups_of_interest,
  keep.order = TRUE,             # Keeps your specific group order
  
  # Improve the Set Size visibility
  show.numbers = "yes",          # Adds the exact count on top of the bars
  number.angles = 0,             # Keeps labels horizontal for readability
  
  # Visual formatting
  main.bar.color = "#4C72B0",
  sets.bar.color = "#55A868",
  matrix.color = "#C44E52",
  
  # Scaling
  point.size = 4.5,
  line.size = 1.6,
  text.scale = c(1.5, 1.5, 1.2, 1.2, 1.5, 1.2) # c(intersection size title, intersection size tick labels, set size title, set size tick labels, set names, numbers above bars)
)

rm(taxa_list,taxa_cols,otu,meta,ps_pa,otu_pa,
groups_of_interest,my_comparisons)



#########################################################
#########################################################
############### prevalence filtering ####################
#########################################################
#########################################################

prevalence_funcion(fungi,0.05) ## lost 63% ASVs that comprise ~0.46% sequences
prevalence_funcion(fungi,0.1) ## lost 79% ASVs that comprise ~1.57% sequences

fungi_filt<-prevalence_funcion(fungi,0.05) ## here I choose 0.05 you can choose other filtering levels
fungi_filt<-fungi_filt$physeq




###########################################################################
###########################################################################
##################### differential abundance tests ########################
###########################################################################
###########################################################################



########## la figura del deseq2 como la del paper shotgun patogenos

filt_filos<-tax_glom(fungi_filt,"Phylum")
filt_generos<-tax_glom(fungi_filt,"Genus") 

#### filtered_dataset
library(DESeq2)

#################################### 
deseq_filt_ASVs<-funcionDeseq2(fungi_filt)
deseq_filt_phyla<-funcionDeseq2(filt_filos)
deseq_filt_genera<-funcionDeseq2(filt_generos)


unloadNamespace("DESeq2")

####################################################
####################################################
############### supplementary tables ###############
####################################################
####################################################
require(openxlsx)

Supplementary_Tables <- createWorkbook()

addWorksheet(Supplementary_Tables, "Supplementary_Table1")
addWorksheet(Supplementary_Tables, "Supplementary_Table2")
addWorksheet(Supplementary_Tables, "Supplementary_Table3")
writeData(Supplementary_Tables, sheet = "Supplementary_Table1", as_tibble(deseq_filt_phyla$results))
writeData(Supplementary_Tables, sheet = "Supplementary_Table2", as_tibble(deseq_filt_genera$results))
writeData(Supplementary_Tables, sheet = "Supplementary_Table3", as_tibble(deseq_filt_ASVs$results))

saveWorkbook(Supplementary_Tables, "Supplementary_Tables_ITS_8_12.xlsx", overwrite = TRUE)

# plots - ignore next lines until alpha & beta-dive of fungal communities

gut.deseq2.plotDESC<-deseq_filt_ASVs$results%>%group_by(term)%>%arrange(log2FoldChange)%>%
filter(log2FoldChange < 0 & padjustOK < 0.05)%>% slice_head(n = 6)
gut.deseq2.plotINC<-deseq_filt_ASVs$results%>%group_by(term)%>%arrange(desc(log2FoldChange))%>%
filter(log2FoldChange > 0 & padjustOK < 0.05)%>% slice_head(n = 6)

gut.deseq2.plot<-bind_rows(gut.deseq2.plotDESC,gut.deseq2.plotINC)

gut.deseq2.plot <- gut.deseq2.plot %>%
  mutate(across(
    c(Class, Order, Family, Genus, Species), 
    ~ str_replace(., "^unclas\\..*", "unclassified")
  ))
  
##### add a variable "status" from tax_reportOK 
##### baseMean—The average of the normalized count values,
##### dividing by size factors,
##### taken over all samples
##### https://pmc.ncbi.nlm.nih.gov/articles/PMC11292143/pdf/wrae131.pdf use of baseMean in DESeq2
##### to add only HBPs with category established
##### larger points indicate larger differences between control and earthworm casts.

gut.deseq2.plot$tax<-ifelse(gut.deseq2.plot$Species != "unclassified",paste(gut.deseq2.plot$Genus,gut.deseq2.plot$Species, sep=" "),
ifelse(gut.deseq2.plot$Genus != "unclassified",gut.deseq2.plot$Genus,ifelse(gut.deseq2.plot$Family != "unclassified", gut.deseq2.plot$Family,
ifelse(gut.deseq2.plot$Order != "unclassified", gut.deseq2.plot$Order,ifelse(gut.deseq2.plot$Class != "unclassified",gut.deseq2.plot$Class,gut.deseq2.plot$Phylum)))))
gut.deseq2.plot$species_label<-paste(gut.deseq2.plot$Phylum,gut.deseq2.plot$tax,gut.deseq2.plot$ASV, sep=" ")

phyla_check <- deseq_filt_phyla$fullresults

phyla_check$comparison <- rep(
  c(
    "V13 vs S13",
    "V13 vs S0",
    "S13 vs S0"
  ),
  each = nrow(phyla_check) / 3
)

# Make sure this is ITS
unique(phyla_check$Kingdom)

phyla_check %>%
  dplyr::filter(
    !is.na(padj),
    padj < 0.05
  ) %>%
  dplyr::count(comparison)

gutdeseqplot <- ggplot(gut.deseq2.plot, aes(y = species_label, x = log2FoldChange, color = term, size = baseMean)) +
  geom_point() +
  scale_color_manual(values = pal_jco("default")(length(unique(gut.deseq2.plot$term))))  +
  scale_size_continuous(range = c(5, 10)) +
  xlab("Log2 fold change") +
  ylab("Fungal ASVs most affected by vermicomposting") +
  theme(
    axis.text.y = element_text(size = 12),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 10)
  ) +
  labs(size = "Abundance (baseMean)", color = "Vermicomposting process")

print(gutdeseqplot)  


gut.deseq2.plotDESC1<-deseq_filt_genera$results%>%group_by(term)%>%arrange(log2FoldChange)%>%
filter(log2FoldChange < 0 & padjustOK < 0.05)%>% slice_head(n = 6)
gut.deseq2.plotINC1<-deseq_filt_genera$results%>%group_by(term)%>%arrange(desc(log2FoldChange))%>%
filter(log2FoldChange > 0 & padjustOK < 0.05)%>% slice_head(n = 6)

gut.deseq2.plot1<-bind_rows(gut.deseq2.plotDESC1,gut.deseq2.plotINC1)
dim(gut.deseq2.plot1)

##### add a variable "status" from tax_reportOK 
##### baseMean—The average of the normalized count values,
##### dividing by size factors,
##### taken over all samples
##### https://pmc.ncbi.nlm.nih.gov/articles/PMC11292143/pdf/wrae131.pdf use of baseMean in DESeq2
##### to add only HBPs with category established
##### larger points indicate larger differences between control and earthworm casts.

gut.deseq2.plot1$tax<-ifelse(gut.deseq2.plot1$Genus != "unclassified",gut.deseq2.plot1$Genus,
ifelse(gut.deseq2.plot1$Family != "unclassified",gut.deseq2.plot1$Family,ifelse(gut.deseq2.plot1$Order != "unclassified", gut.deseq2.plot1$Order,
ifelse(gut.deseq2.plot1$Class != "unclassified", gut.deseq2.plot1$Class,ifelse(gut.deseq2.plot1$Phylum != "unclassified",gut.deseq2.plot1$Phylum,gut.deseq2.plot1$Phylum)))))
gut.deseq2.plot1$species_label<-paste(gut.deseq2.plot1$Phylum,gut.deseq2.plot1$tax,sep=" ")


gutdeseqplot1 <- ggplot(gut.deseq2.plot1, aes(y = species_label, x = log2FoldChange, color = term, size = baseMean)) +
  geom_point() +
  scale_color_manual(values = pal_jco("default")(length(unique(gut.deseq2.plot1$term))))  +
  scale_size_continuous(range = c(5, 10)) +
  xlab("Log2 fold change") +
  ylab("Fungal genera most affected by vermicomposting") +
  theme(
    axis.text.y = element_text(size = 12),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 10)
  ) +
  labs(size = "Abundance (baseMean)", color = "Vermicomposting process")

print(gutdeseqplot1)  #### colorear y trabajar en Corel

gutdeseqplot+gutdeseqplot1+plot_annotation(tag_levels = 'A')


###########################################################################
###########################################################################
############## alpha & beta-dive of fungal communities #################
###########################################################################
###########################################################################

########################## alpha diversity

alphadiv <- estimate_alfadiv_parallel(fungi, b = 100, medidas = c("Observed", "InvSimpson", "Shannon"), ncores = 5)

alphadiv$sample_type<-gsub("sewage_sludge","sludge",alphadiv$sample_type)
alphadiv$sample_type<-gsub("Vermicompost","vermicompost",alphadiv$sample_type)
alphadiv$sample_type<-factor(alphadiv$sample_type,levels=c("sludge","vermicompost"))
alphadiv$time<-factor(alphadiv$time,levels=c(0,13))

alphadiv$comb <- factor(
  with(alphadiv, paste(sample_type,time, sep = "_")),
  levels = c("sludge_0","sludge_13","vermicompost_13"))

# bar plots

ggplot(alphadiv,aes(x=interaction(sample_type,time), y=Observed,color=interaction(sample_type,time),
fill=interaction(sample_type,time))) +
stat_summary(fun = mean, geom = "bar",position = position_dodge2(width = 0.9,preserve="single")) + 
stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2,position = position_dodge(width = 0.9))+
ylab("Observed fungal richness")+
guides(x = legendry::guide_axis_nested())+
theme(legend.position = "none",axis.title.x=element_blank())

ggplot(alphadiv,aes(x=interaction(sample_type,time), y=InvSimpson,color=interaction(sample_type,time),
fill=interaction(sample_type,time))) +
stat_summary(fun = mean, geom = "bar",position = position_dodge2(width = 0.9,preserve="single")) + 
stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2,position = position_dodge(width = 0.9))+
ylab("Fungal diversity (inverse Simpson index)")+
guides(x = legendry::guide_axis_nested())+
theme(legend.position = "none",axis.title.x=element_blank())

# box plots

alphadiv$plot1 <- factor(
  alphadiv$comb,
  levels = c("sludge_0", "sludge_13", "vermicompost_13"),
  labels = c("S0", "S13", "V13")
)

myTheme <- list(
  geom_boxplot(aes(fill = plot1),
               outlier.colour = "black",
               outlier.size = 1, 
               alpha = 0.7),
  geom_jitter(aes(color = plot1),
              size = 1,
              shape = 1,
              width = 0.2),
  theme(
    axis.text.x = element_text(angle = 0, vjust = 0.5, hjust = 0.5),
    legend.position = "none"
  )
)

observed <- ggplot(alphadiv, aes(x = plot1, y = Observed)) +
  labs(title = "OTU Richness", x = "", y = "Observed ASVs") +
  myTheme

shan <- ggplot(alphadiv, aes(x = plot1, y = Shannon)) +
  labs(title = "Shannon", x = "", y = "Shannon Index") +
  myTheme

invsimp <- ggplot(alphadiv, aes(x = plot1, y = InvSimpson)) +
  labs(title = "Inverse Simpson", x = "", y = "InvSimpson Index") +
  myTheme


library(cowplot)
plot_grid(observed, shan, invsimp, ncol = 3, nrow = 1)

# table of alpha-diversity

table1 <- alphadiv %>%
  dplyr::select(sample_type, Age_of_sample, Observed, Shannon, InvSimpson) %>%
  pivot_longer(cols = c(Observed, Shannon, InvSimpson), 
               names_to = "Metric", 
               values_to = "Value") %>%
  group_by(sample_type, Age_of_sample, Metric) %>%
  summarize(
    mean = mean(Value, na.rm = TRUE),
    n = n(),
    sd = sd(Value, na.rm = TRUE),
    SE = sd / sqrt(n),
    .groups = "drop"
  ) %>%
  mutate(relabund = paste0(round(mean, digits = 3), " ± ", round(SE, digits = 3)))

table1$sample_type <- gsub("Vermicompost", "vermicompost", table1$sample_type)
table1$sample_type <- gsub("sludge", "sewage sludge", table1$sample_type)

table1 <- table1 %>%
  mutate(condition = paste(sample_type, Age_of_sample)) %>%
  dplyr::select(Metric, condition, relabund) %>%
  pivot_wider(names_from = condition, values_from = relabund)

print(table1)
table1X <- createWorkbook()
addWorksheet(table1X, "Table1")
writeData(table1X, sheet = "Table1", as_tibble(table1))
saveWorkbook(table1X, "Table1_AlphaDiversity_4_8.xlsx", overwrite = TRUE)




####################


library(ggplot2)
library(cowplot)

# group labels
alphadiv$plot1 <- factor(
  alphadiv$comb,
  levels = c("sludge_0", "sludge_13", "vermicompost_13"),
  labels = c("S0", "S13", "V13")
)

alpha_letters <- data.frame(
  plot1 = factor(c("S0", "S13", "V13"),
                 levels = c("S0", "S13", "V13")),
  Observed_letter = c(NA, NA, NA),
  Shannon_letter  = c(NA, NA, NA)
)

alphadiv_lj <- left_join(alphadiv, alpha_letters, by = "plot1")

pcoa_theme <- theme_bw() +
  theme(
    plot.title = element_text(size = 14, hjust = 0.5),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10)
)

#high res

observed <- ggplot(alphadiv_lj, aes(x = plot1, y = Observed)) +
  labs(title = "A. Richness",
       x = "",
       y = "Observed ASVs") +
  myTheme +
  scale_x_discrete(labels = function(x) gsub("_", " ", x))

shan <- ggplot(alphadiv_lj, aes(x = plot1, y = Shannon)) +
  labs(title = "B. Diversity",
       x = "",
       y = "Shannon Index") +
  myTheme +
  scale_x_discrete(labels = function(x) gsub("_", " ", x))

bray_pcoa_fungi <- ggplot(
  bray_fungD,
  aes(x = Axis.1, y = Axis.2,
      color = time,
      shape = sample_type)
) +
  geom_point(size = 4) +
  xlab(paste0("PCoA 1 (",
              round(100 * bray_fung$values$Relative_eig[1], 2),
              "%)")) +
  ylab(paste0("PCoA 2 (",
              round(100 * bray_fung$values$Relative_eig[2], 2),
              "%)")) +
  scale_shape_manual(values = c(16, 17)) +
  ggtitle("C. Bray-Curtis") +
  theme_bw() +
  theme(
    plot.title = element_text(size = 14, hjust = 0.5),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
  )

jaccard_pcoa_fungi <- ggplot(
  jacc_fungD,
  aes(x = Axis.1, y = Axis.2,
      color = time,
      shape = sample_type)
) +
  geom_point(size = 4) +
  xlab(paste0("PCoA 1 (",
              round(100 * jacc_fung$values$Relative_eig[1], 2),
              "%)")) +
  ylab(paste0("PCoA 2 (",
              round(100 * jacc_fung$values$Relative_eig[2], 2),
              "%)")) +
  scale_shape_manual(values = c(16, 17)) +
  ggtitle("D. Jaccard") +
  theme_bw() +
  theme(
    plot.title = element_text(size = 14, hjust = 0.5),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
  )

fungi_panel <- plot_grid(
  observed,
  shan,
  bray_pcoa_fungi,
  jaccard_pcoa_fungi,
  ncol = 2,
  align = "hv"
)

ggsave(
  "Figure5_Fungal_Alpha_Beta_Diversity.tiff",
  plot = fungi_panel,
  width = 10,
  height = 8,
  units = "in",
  dpi = 600,
  compression = "lzw"
)

fungi_panel

####################### STATISTICS
## due to unbalanced design use univariate test
knitr::kable(bind_rows(
alphadiv%>%levene_test(Observed ~ comb),
alphadiv%>%levene_test(InvSimpson ~ comb))%>%
mutate(variable=c("Observed","InvSimpson")),
caption = "Levene test for  Homogeneity of Variances")

knitr::kable(bind_rows(
rempsyc::nice_assumptions(lm(Observed ~ comb,alphadiv)),
rempsyc::nice_assumptions(lm(InvSimpson ~ comb,alphadiv))),
caption = "Other model assumptions")


#### given fails on ANOVA assumptions use non-parametric test

knitr::kable(bind_rows(
data.frame(alphadiv%>%kruskal_test(Observed~comb)),
data.frame(alphadiv%>%kruskal_test(InvSimpson~comb)))%>%
mutate(variable=c("Observed","InvSimpson"))%>%
relocate(variable),caption = "Kruskal-Wallis test alpha diversity fungi")


########## post hoc comparisons just compost vs vermicompost within each variety
# Define the indices
indices_fungi <- c("Observed", "InvSimpson")

alphadiv <- alphadiv %>%
  mutate(group = interaction(time, sample_type, sep = "_"))

# 2. Define your specific pairs of interest
# Ensure these match your actual group levels exactly
my_comparisons <- list(
  c("13_sludge", "0_sludge"),
  c("13_vermicompost", "0_sludge"),
  c("13_sludge", "13_vermicompost")
)

posthoc_results_fungi <- indices_fungi %>%
  map_df(~{
    alphadiv %>%
      wilcox_test(as.formula(paste(.x, "~ group")), 
                  comparisons = my_comparisons,
                  p.adjust.method = "fdr") %>% # Using FDR for multiple testing
      mutate(variable = .x)
  }) %>%
  relocate(variable, group1, group2, p, p.adj)
  
knitr::kable(posthoc_results_fungi, caption = "Within-Grape Post-hoc Comparisons (Wilcoxon test)")

# combine box plots and stats
my_comparisons <- list( 
  c("sludge_0", "sludge_13"), 
  c("sludge_0", "vermicompost_13"), 
  c("sludge_13", "vermicompost_13")
)

#Observed Richness
compare_means(formula = Observed ~ comb, data = alphadiv, method = "wilcox.test", exact = FALSE)
obs_plot <- ggplot(alphadiv, aes(factor(comb), Observed)) +
  geom_boxplot(aes(fill = factor(comb)), outlier.colour = "black", outlier.size = 0.5) + 
  geom_jitter(size = 0.5, shape = 1, width = 0.2) +
  panel_border(colour = "black", size = 0.5) + 
  ggtitle("Observed Richness") + labs(y = "ASV Count", x = "") +
  stat_compare_means(comparisons = my_comparisons, label = "p.signif", exact = FALSE) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))

# Shannon Diversity
compare_means(formula = Shannon ~ comb, data = alphadiv, method = "wilcox.test", exact = FALSE)
shan_plot <- ggplot(alphadiv, aes(factor(comb), Shannon)) +
  geom_boxplot(aes(fill = factor(comb)), outlier.colour = "black", outlier.size = 0.5) + 
  geom_jitter(size = 0.5, shape = 1, width = 0.2) +
  panel_border(colour = "black", size = 0.5) + 
  ggtitle("Shannon Diversity") + labs(y = "Index Score", x = "") +
  stat_compare_means(comparisons = my_comparisons, label = "p.signif", exact = FALSE) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))

#Inverse Simpson
compare_means(formula = InvSimpson ~ comb, data = alphadiv, method = "wilcox.test", exact = FALSE)
inv_plot <- ggplot(alphadiv, aes(factor(comb), InvSimpson)) +
  geom_boxplot(aes(fill = factor(comb)), outlier.colour = "black", outlier.size = 0.5) + 
  geom_jitter(size = 0.5, shape = 1, width = 0.2) +
  panel_border(colour = "black", size = 0.5) + 
  ggtitle("InvSimpson Diversity") + labs(y = "Index Score", x = "") +
  stat_compare_means(comparisons = my_comparisons, label = "p.signif", exact = FALSE) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))

plot_grid(obs_plot, shan_plot, inv_plot, ncol = 3, nrow = 1, align = "hv")


########################## beta diversity
### transformations VST

filt_VST<-vst_trans(fungi_filt)
filt_VST<-vst_trans(fungi) ### can compare filtered dataset with full dataset

meta<-data.frame(sample_data(filt_VST))
meta$sample<-row.names(meta)
meta$sample_type<-gsub("sewage_sludge","sludge",meta$sample_type)
meta$sample_type<-gsub("Vermicompost","vermicompost",meta$sample_type)

bray_fung<-ordinate(filt_VST,method="PCoA", "bray")
bray_fungD<-data.frame(bray_fung$vectors)%>%mutate(sample=row.names(bray_fung$vectors))
bray_fungD<-left_join(bray_fungD,meta)
bray_fungD$sample_type<-factor(bray_fungD$sample_type,levels=c("sludge","vermicompost"))
bray_fungD$time<-factor(bray_fungD$time,levels=c(0,13))

jacc_fung<-ordinate(filt_VST,method="PCoA", "jaccard", binary=TRUE)
jacc_fungD<-data.frame(jacc_fung$vectors)%>%mutate(sample=row.names(jacc_fung$vectors))
jacc_fungD<-left_join(jacc_fungD,meta)
jacc_fungD$sample_type<-factor(jacc_fungD$sample_type,levels=c("sludge","vermicompost"))
jacc_fungD$time<-factor(jacc_fungD$time,levels=c(0,13))


wrap_plots(
ggplot(bray_fungD, aes(x=Axis.1,y=Axis.2,color=time,fill=time,shape=sample_type))+geom_point(size=5)+
ylab(paste("PCoA 2 (",round(100*bray_fung$values$Relative_eig[2],digits=2),"%)"))+
xlab(paste("PCoA 1 (",round(100*bray_fung$values$Relative_eig[1],digits=2),"%)"))+
scale_shape_manual(values=c(21,22))+ ggtitle("PCoA Bray-Curtis fungi")+
theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank()),

ggplot(jacc_fungD, aes(x=Axis.1,y=Axis.2,color=time,fill=time,shape=sample_type))+geom_point(size=5)+
ylab(paste("PCoA 2 (",round(100*jacc_fung$values$Relative_eig[2],digits=2),"%)"))+
xlab(paste("PCoA 1 (",round(100*jacc_fung$values$Relative_eig[1],digits=2),"%)"))+
scale_shape_manual(values=c(21,22))+ ggtitle("PCoA Jaccard fungi")+
theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank()),ncol=2)+
plot_annotation(tag_levels = 'A', tag_suffix = ')')


### dispersion checks

d_bray <- phyloseq::distance(filt_VST, method = "bray")
bd_bray <- vegan::betadisper(d_bray,sample_data(filt_VST)$comb)
anova(bd_bray)
TukeyHSD(bd_bray)
vegan::permutest(bd_bray, permutations = 999)

d_jac <- phyloseq::distance(filt_VST, method = "jaccard", binary= TRUE)
bd_jac <- vegan::betadisper(d_jac,sample_data(filt_VST)$comb)
anova(bd_jac)
TukeyHSD(bd_jac)

vegan::permutest(bd_jac, permutations = 999)


#adonis tests

knitr::kable(bind_rows(data.frame(vegan::adonis2(phyloseq::distance(filt_VST,method="bray")~sample_data(filt_VST)$comb)%>%
mutate(distance="Bray-Curtis")),
data.frame(vegan::adonis2(phyloseq::distance(filt_VST,method="jaccard",binary="TRUE")~sample_data(filt_VST)$comb)%>%
mutate(distance="Jaccard")))%>%
na.omit()%>%remove_rownames()%>%
relocate(distance))


pairwise_adonis2 <- function(dist_matrix, grouping, p.adjust.method = "fdr") {
  library(vegan)
  library(dplyr)
  
  groups <- unique(grouping)
  pairs <- combn(groups, 2, simplify = FALSE)
  
  results <- lapply(pairs, function(pair) {
    idx <- grouping %in% pair
    sub_dist <- as.dist(as.matrix(dist_matrix)[idx, idx])
    sub_group <- droplevels(grouping[idx])
    
    ad <- adonis2(sub_dist ~ sub_group)
    data.frame(
      Group1 = pair[1],
      Group2 = pair[2],
      F.Model = ad$F[1],
      R2 = ad$R2[1],
      p.value = ad$`Pr(>F)`[1]
    )
  })
  
  results_df <- bind_rows(results)
  results_df$p.adjusted <- p.adjust(results_df$p.value, method = p.adjust.method)
  return(results_df)
}

#### pairwise comparisons
knitr::kable(pairwise_adonis2(phyloseq::distance(filt_VST,method="bray"), factor(sample_data(filt_VST)$comb)))

knitr::kable(pairwise_adonis2(phyloseq::distance(filt_VST,method="jaccard",binary="TRUE"), factor(sample_data(filt_VST)$comb)))


#########################################################################
#########################################################################
###################  funguildR  ##############################
#########################################################################
#########################################################################
library(FUNGuildR)

funguild_func<-function(a,...){
tax_hongos<-data.frame(tax_table(a))
tax_hongos<-tax_hongos%>%mutate(Species=ifelse(Species=="unclassified",Species,paste(Genus,Species,sep=" ")))
tax_hongos<-tax_hongos%>%mutate(Taxonomy=paste(Kingdom,Phylum,Class,Order,Family,Genus,Species,sep=";"))
tax_hongos$OTU<-rownames(tax_hongos)
tax_hongos<-tax_hongos%>%dplyr::select(OTU,Taxonomy)
funguild<-funguild_assign(tax_hongos,db=fung_db)
funguild$trophicMode<-gsub("Saprotroph","Saprotroph",funguild$trophicMode)
return(funguild=funguild)}

fung_db<-get_funguild_db()



fungi_FUNGUILD<-funguild_func(fungi)

Supplementary_Table_Fungi<-fungi_FUNGUILD%>%drop_na(guild)%>%filter(confidenceRanking %in% c("Probable","Highly Probable"))%>%
dplyr::select(OTU,Taxonomy,taxon,trophicMode,guild,confidenceRanking)%>%dplyr::rename(ASV=OTU)%>%mutate(database="FUNGuild")

Supplementary_Table_Fungi$trophicMode<-gsub(" Saprotroph","Saprotroph",Supplementary_Table_Fungi$trophicMode)
Supplementary_Table_Fungi$guild<-gsub("\\|", "",Supplementary_Table_Fungi$guild)


guild<-Supplementary_Table_Fungi%>%drop_na(guild)%>%filter(confidenceRanking %in% c("Probable","Highly Probable"))%>%dplyr::select(ASV)
guild<-as.vector(guild$ASV)

paths<-Supplementary_Table_Fungi%>%drop_na(guild)%>%filter(trophicMode %in% c("Pathotroph-Saprotroph-Symbiotroph",
"Pathotroph-Symbiotroph","Pathotroph-Saprotroph","Pathotroph"))%>%
filter(confidenceRanking %in% c("Probable","Highly Probable"))%>%dplyr::select(ASV)
paths<-as.vector(paths$ASV)

length(paths)/length(guild)*100 ### 46% of guilds have a trophic mode

length(guild)/ntaxa(fungi)*100 ### only ~20% ASVs have guild 
sum(sample_sums(prune_taxa(guild,fungi)))/sum(sample_sums(fungi))*100 ### these ASV with guild comprise only 13% of sequences 

rm(paths,guild)

###########################################################################
###########################################################################
############### guild composition of fungal communities ###################
###########################################################################
###########################################################################

################################################
################## fungal pathogens from  https://www.mdpi.com/2076-0817/14/5/409
################################################
patho_genera<-c("Acremonium","Aspergillus","Blastomyces","Candida","Coccidioides","Cryptococcus","Fusarium","Histoplasma",
"Madurella","Paracoccidioides","Scedosporium","Pneumocystis","Mucormycetes","Afipia","Ceratocystis","Cladophialophora",
"Cladosporium","Cuniculitrema","Fonsecaea","Lacazia","Mucor","Mycosphaerella","Ochroconis","Olpidium","Paecilomyces",
"Penicillium","Phyllosticta","Phymatotrichopsis","Puccinia","Rhodotorula","Sporothrix","Synchytrium","Trichosporon","Ustilago","Mucor","Rhizomucor","Rhizopus","Lichtheimia","Circinella","Talaromyces")
patho_order<-"Mucorales"

patho_species<-c("Aspergillus fumigatus","Aspergillus carbonarius", "Candida auris","Candida albicans","Candida tropicalis",
"Candida parapsilosis","Cryptococcus gattii","Cryptococcus neoformans","Curvularia lunata","Exophiala mesophila",
"Falciformispora senegalensis","Lomentospora prolificans","Nakaseomyces glabrata","Pichia kudriavzeveii",
"Pneumocystis jirovecii","Talaromyces marneffei","Zopfia rosatii","Candida krusei","Candida glabrata",
"Cystobasidium slooffiae","Cystobasidium lysinophilum","Cystobasidium pinicola","Chalciporus piperatus",
"Malassezia globosa","Malassezia restricta")

pathogens_species<-fungi
taxaF_species<-data.frame(tax_table(pathogens_species))
taxaF_species <- taxaF_species%>%mutate(pathos=paste(Genus, Species,sep=" "))%>%
mutate(pathos=ifelse(pathos == "unclassified unclassified","unclassified",pathos))

pathspecies<-taxaF_species%>%filter(pathos %in% patho_species) ## pick pathogen species
pathspecies<-unique(pathspecies$pathos)

dim(taxaF_species) ### 8 ASVs are pathogen species
### pick all pathogenic species, genera and order Mucorales
taxaF_species<-taxaF_species%>%filter(pathos %in% patho_species | 
         Genus %in% patho_genera | 
         Order == "Mucorales")
tax_table(pathogens_species)<-as.matrix(taxaF_species)

pathogens_species
# phyloseq-class experiment-level object
# otu_table()   OTU Table:         [ 174 taxa and 40 samples ]
# sample_data() Sample Data:       [ 40 samples by 4 sample variables ]
# tax_table()   Taxonomy Table:    [ 174 taxa by 8 taxonomic ranks ]
# refseq()      DNAStringSet:      [ 174 reference sequences ]

patho_deseq<-funcionDeseq2(pathogens_species)

require(openxlsx)

Supplementary_Table_HPB <- createWorkbook()

addWorksheet(Supplementary_Table_HPB, "Supplementary_Table_HPBs")
writeData(Supplementary_Table_HPB, sheet = "Supplementary_Table_HPBs", as_tibble(patho_deseq$fullresults))
saveWorkbook(Supplementary_Table_HPB, "Supplementary_Table_HPBs__ITS_8_12.xlsx", overwrite = TRUE)

###### Visualization and figures 


taxaF_species <- data.frame(tax_table(pathogens_species)) %>%
  mutate(
    pathos = paste(Genus, Species, sep = " "),
    pathos = ifelse(pathos == "unclassified unclassified", "unclassified", pathos)
  )
tax_table(pathogens_species) <- as.matrix(taxaF_species)
pathogens_glom <- tax_glom(pathogens_species, "pathos")
pathogens_glom_melted <- psmelt(pathogens_glom)
pathogens_glom_melted_toplot <- pathogens_glom_melted %>%
  group_by(pathos, sample_type, time) %>%
  summarise(Abundance = mean(Abundance), .groups = "drop")

# Clean labels
pathogens_glom_melted_toplot$sample_type <- gsub("sewage_sludge", "sludge", pathogens_glom_melted_toplot$sample_type)
pathogens_glom_melted_toplot$sample_type <- gsub("Vermicompost", "vermicompost", pathogens_glom_melted_toplot$sample_type)
pathogens_glom_melted_toplot$sample_type <- factor(pathogens_glom_melted_toplot$sample_type, levels = c("sludge", "vermicompost"))
pathogens_glom_melted_toplot$time <- factor(pathogens_glom_melted_toplot$time, levels = c(0, 13))
pathogens_glom_melted_toplot <- pathogens_glom_melted_toplot %>%
  mutate(Abundance2 = ifelse(Abundance == 0, NA, Abundance))
#high res

fungal_pathogen_heatmap <- ggplot(
  pathogens_glom_melted_toplot,
  aes(
    x = gsub("_", " ", sample_type),
    y = pathos,
    fill = log1p(Abundance2)
  )
) +
  geom_tile(color = "white", linewidth = 0.2) +
  scale_fill_viridis_c(
    option = "C",
    name = "log(Abundance + 1)",
    na.value = "grey90"
  ) +
  facet_nested(
    ~ sample_type + time,
    space = "free_x",
    scales = "free_x",
    labeller = labeller(
      sample_type = function(x) gsub("_", " ", x)
    )
  ) +
  labs(
    title = "Human Fungal Pathogens",
    x = NULL,
    y = "Human Fungal Pathogens"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 14, hjust = 0.5),
    axis.title.x = element_blank(),
    axis.title.y = element_text(size = 12),
    axis.text.y = element_text(size = 10),
    axis.text.x = element_text(size = 10, angle = 45, hjust = 1),
    strip.background = element_rect(fill = "gray90", color = "black"),
    strip.text = element_text(size = 10),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    panel.grid = element_blank()
  )

fungal_pathogen_heatmap

ggsave(
  "Figure6_Human_Fungal_Pathogens_Heatmap.tiff",
  plot = fungal_pathogen_heatmap,
  width = 10,
  height = 8,
  units = "in",
  dpi = 600,
  compression = "lzw"
)

# ignore plots below

gut.deseq2.plotDESC2<-patho_deseq$results%>%group_by(term)%>%arrange(log2FoldChange)%>%
filter(log2FoldChange < 0 & padjustOK < 0.05)%>% slice_head(n = 6)
gut.deseq2.plotINC2<-patho_deseq$results%>%group_by(term)%>%arrange(desc(log2FoldChange))%>%
filter(log2FoldChange > 0 & padjustOK < 0.05)%>% slice_head(n = 6)

gut.deseq2.plot2<-bind_rows(gut.deseq2.plotDESC2,gut.deseq2.plotINC2)


##### baseMean—The average of the normalized count values,
##### dividing by size factors,
##### taken over all samples
##### https://pmc.ncbi.nlm.nih.gov/articles/PMC11292143/pdf/wrae131.pdf use of baseMean in DESeq2
##### larger points indicate larger differences between control and earthworm casts.

gut.deseq2.plot2$tax<-ifelse(gut.deseq2.plot2$Species != "unclassified",paste(gut.deseq2.plot2$Genus,gut.deseq2.plot2$Species, sep=" "),
ifelse(gut.deseq2.plot2$Genus != "unclassified",gut.deseq2.plot2$Genus,ifelse(gut.deseq2.plot2$Family != "unclassified", gut.deseq2.plot2$Family,
ifelse(gut.deseq2.plot2$Order != "unclassified", gut.deseq2.plot2$Order,ifelse(gut.deseq2.plot2$Class != "unclassified",gut.deseq2.plot2$Class,gut.deseq2.plot2$Phylum)))))
gut.deseq2.plot2$species_label<-paste(gut.deseq2.plot2$Phylum,gut.deseq2.plot2$tax,gut.deseq2.plot2$ASV, sep=" ")


gutdeseqplot2 <- ggplot(gut.deseq2.plot2, aes(y = species_label, x = log2FoldChange, color = term, size = baseMean)) +
  geom_point() +
  scale_color_manual(values = pal_jco("default")(length(unique(gut.deseq2.plot2$term))))  +
  scale_size_continuous(range = c(5, 10)) +
  xlab("Log2 fold change") +
  ylab("Bacterial genera most affected by vermicomposting") +
  theme(
    axis.text.y = element_text(size = 12),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 10)
  ) +
  labs(size = "Abundance (baseMean)", color = "Vermicomposting process")

print(gutdeseqplot2)


### to compare with other articles
levelsAna<-c("Animal Pathogen-Plant Pathogen-Undefined Saprotroph","Plant Saprotroph-Wood Saprotroph",
"Dung Saprotroph-Plant Saprotroph-Wood Saprotroph","Animal Pathogen-Undefined Saprotroph",
"Fungal Parasite","Dung Saprotroph-Plant Parasite-Soil Saprotroph-Undefined Saprotroph-Wood Saprotroph")

levelsMore<-c("Animal Pathogen-Plant Pathogen-Undefined Saprotroph","Plant Saprotroph-Wood Saprotroph",
"Dung Saprotroph-Plant Saprotroph-Wood Saprotroph","Animal Pathogen-Undefined Saprotroph",
"Fungal Parasite","Dung Saprotroph-Plant Parasite-Soil Saprotroph-Undefined Saprotroph-Wood Saprotroph",
"Undefined Saprotroph", "Endophyte", "Plant Pathogen-Plant Saprotroph", "Dung Saprotroph-Soil Saprotroph","Litter Saprotroph-Soil Saprotroph-Wood Saprotroph")


guild<-Supplementary_Table_Fungi%>%drop_na(guild)%>%filter(confidenceRanking %in% c("Probable","Highly Probable"))%>%
dplyr::select(ASV,trophicMode,guild)
guild$guild<-gsub("\\|", "",guild$guild)

guilds<-guild%>%na.omit()%>%dplyr::select(ASV)
guilds<-as.vector(guilds$ASV)

fung_all<-prune_taxa(guilds,fungi)
taxa<-data.frame(tax_table(fung_all))%>%mutate(ASV=row.names(.))
taxa<-left_join(taxa,guild)
row.names(taxa)<-taxa$ASV
taxa$ASV<-NULL
tax_table(fung_all)<-as.matrix(taxa)

sample_data(fung_all)$sample_type<-gsub("sewage_sludge","sludge",sample_data(fung_all)$sample_type)
sample_data(fung_all)$sample_type<-gsub("Vermicompost","vermicompost",sample_data(fung_all)$sample_type)
sample_data(fung_all)$sample_type<-factor(sample_data(fung_all)$sample_type,levels=c("sludge","vermicompost"))
sample_data(fung_all)$time<-sample_data(fung_all)$Age_of_sample
sample_data(fung_all)$time<-gsub("3_months","3",sample_data(fung_all)$time)
sample_data(fung_all)$time<-gsub("13_months","13",sample_data(fung_all)$time)
sample_data(fung_all)$time<-gsub("initial_sludge","0",sample_data(fung_all)$time)
sample_data(fung_all)$time<-factor(sample_data(fung_all)$time,levels=c(0,13))

fung_all_trophic<-psmelt(tax_glom(fung_all,"trophicMode"))%>%group_by(sample_type,time,trophicMode)%>%summarize(total=mean(Abundance))
fung_all_trophic$trat<-paste(fung_all_trophic$sample_type,fung_all_trophic$time,sep=" ")
fung_all_trophic<-fung_all_trophic%>%ungroup()%>%dplyr::select(trophicMode,total,trat)

fung_all_guild<-psmelt(tax_glom(fung_all,"guild"))%>%group_by(sample_type,time,guild)%>%summarize(total=mean(Abundance))
fung_all_guild$trat<-paste(fung_all_guild$sample_type,fung_all_guild$time,sep=" ")
fung_all_guild<-fung_all_guild%>%ungroup()%>%dplyr::select(guild,total,trat)
fung_all_guild_Ana<-fung_all_guild%>%ungroup()%>%filter(guild %in% levelsAna)%>%dplyr::select(guild,total,trat)

fung_all_guild_More<-fung_all_guild%>%ungroup()%>%filter(guild %in% levelsMore)%>%dplyr::select(guild,total,trat)

for_heatmapTRO<-data.frame(pivot_wider(fung_all_trophic, names_from = c(trat), values_from = total))
### tengo que ordenar las columnas y meter los row.names
row.names(for_heatmapTRO)<-for_heatmapTRO$trophicMode
rownames(for_heatmapTRO) <- str_replace_all(rownames(for_heatmapTRO), "-", "\n")
####################################################################################
##################### voy por aqui
orden_bien <- c("sludge.0","sludge.13","vermicompost.13")

para_matrizTRO <- for_heatmapTRO[ , orden_bien]

library(ComplexHeatmap)
ha = HeatmapAnnotation(
    sample_type = c("sewage sludge", "sewage sludge", "vermicompost"), 
    time = c("0", "13", "13"),
    col = list(
        sample_type = c("sewage sludge" = "#F8766D", "vermicompost" = "#FF61CC"),
        time = c("0" = "grey", "13" = "blue")))
	
Heatmap(para_matrizTRO,
na_col = "black", rect_gp = gpar(col = "white", lwd = 1),
column_split = c("sewage sludge","sewage sludge","vermicompost"),
cluster_rows=FALSE,cluster_columns=FALSE,top_annotation=ha,
row_names_side = "left",
row_names_gp = gpar(fontsize = 13, fontface = "italic"),
show_column_names = FALSE)


for_heatmap<-data.frame(pivot_wider(fung_all_guild_More, names_from = c(trat), values_from = total))
### tengo que ordenar las columnas y meter los row.names
row.names(for_heatmap)<-for_heatmap$guild
rownames(for_heatmap) <- str_replace_all(rownames(for_heatmap), "-", "\n")

para_matriz <- for_heatmap[ , orden_bien]

Heatmap(para_matriz,
na_col = "black", rect_gp = gpar(col = "white", lwd = 1),
column_split = c("sewage sludge","sewage sludge","vermicompost"),
cluster_rows=FALSE,cluster_columns=FALSE,top_annotation=ha,
row_names_side = "left",
row_names_gp = gpar(fontsize = 13, fontface = "italic"),
show_column_names = FALSE)


#####################################
############### STATS ###############
#####################################

fung_all_trophicsSTAT<-psmelt(fung_all)

print(arrange(fung_all_trophicsSTAT%>%group_by(guild)%>%summarize(total=sum(Abundance)),desc(total)),n=70)


##########################
###### trophicModes ######

fung_all_trophicsSTAT$comb<-paste(fung_all_trophicsSTAT$sample_type,fung_all_trophicsSTAT$time,sep="_")

knitr::kable(fung_all_trophicsSTAT %>%
  group_by(trophicMode) %>% levene_test(Abundance ~ comb))


knitr::kable(fung_all_trophicsSTAT %>%
  group_by(trophicMode) %>%
  group_map(~ {
    model <- lm(Abundance ~ comb, data = .x)
    rempsyc::nice_assumptions(model) %>%
      mutate(trophicMode = .y$trophicMode) # Keep track of which trophicMode is which
  }) %>%
  bind_rows() %>%
  relocate(trophicMode)   ) 

knitr::kable(fung_all_trophicsSTAT %>%
  group_by(trophicMode) %>%
  kruskal_test(Abundance ~ comb) %>%
  adjust_pvalue(method = "BH"))


####################
###### guilds ######
####################


knitr::kable(fung_all_trophicsSTAT %>%
  group_by(guild) %>% levene_test(Abundance ~ group))


knitr::kable(fung_all_trophicsSTAT %>%
  group_by(guild) %>%
  group_map(~ {
    model <- lm(Abundance ~ group, data = .x)
    rempsyc::nice_assumptions(model) %>%
      mutate(guild = .y$guild) # Keep track of which guild is which
  }) %>%
  bind_rows() %>%
  relocate(guild)) 

knitr::kable(fung_all_trophicsSTAT %>%
  group_by(guild) %>%
  kruskal_test(Abundance ~ group) %>%
  adjust_pvalue(method = "BH"))

knitr::kable(fung_all_trophicsSTAT %>%
  group_by(guild) %>%
  do({

    tryCatch(
      {
        res <- wilcox_test(., Abundance ~ comb, comparisons = my_comparisons_fungi)
        res
      },
      error = function(e) return(data.frame()) 
    )
  }) %>%
  ungroup() %>%
  adjust_pvalue(method = "BH") %>%
  add_significance())

result <- fung_all_trophicsSTAT %>%
  group_by(guild) %>%
  group_modify(~ {
    tryCatch(
      wilcox_test(.x, Abundance ~ comb, comparisons = my_comparisons_fungi),
      error = function(e) data.frame()
    )
  }) %>%
  ungroup() %>%
  adjust_pvalue(method = "BH") %>%
  add_significance()

write.csv(result, "fungal_wilcox_results_FBp.csv", row.names = FALSE)

########################## instead heatmap use barplots
### for trophicModes
ggplot(fung_all_trophicsSTAT, aes(x = interaction(sample_type, time), y = Abundance, 
                                 color = interaction(sample_type, time),
                                 fill = interaction(sample_type, time))) +
  stat_summary(fun = mean, geom = "bar", position = position_dodge2(width = 0.9, preserve = "single")) + 
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2, position = position_dodge(width = 0.9)) +
  # This creates the sub-plots for each trophicMode
  facet_wrap(~trophicMode, scales = "free_y") + 
  ylab("Observed fungal richness") +
  guides(x = legendry::guide_axis_nested()) +
  theme_bw() + # Adding a clean theme for better visibility with facets
  theme(legend.position = "none", axis.title.x = element_blank())
  

fung_all_trophicsSTAT %>%
  distinct(trophicMode) %>%
  arrange(trophicMode)

fung_all_trophicsSTAT %>%
  filter(grepl("Pathotroph-Saprotroph-Symbiotroph", trophicMode)) %>%
  distinct(trophicMode) %>%
  mutate(
    nchar_val = nchar(trophicMode)
  )

fung_all_trophicsSTAT <- fung_all_trophicsSTAT %>%
  mutate(
    trophicMode = str_trim(trophicMode),
    trophicMode = str_squish(trophicMode),
    trophicMode = str_replace_all(trophicMode, "–|—", "-"),
    trophicMode = str_replace_all(trophicMode, "[[:cntrl:]]", ""),
    trophicMode = if_else(
      str_detect(trophicMode, "^Pathotroph-Saprotroph-Symbiotroph$"),
      "Pathotroph-Saprotroph-Symbiotroph",
      trophicMode
    )
  )

### for guilds
plot_list <- fung_all_trophicsSTAT %>%
  group_split(guild) %>%
  map(~{
    # Grab the name for the title
    current_mode <- unique(.x$guild)
    
    ggplot(.x, aes(x = interaction(sample_type, time), y = Abundance, 
                   color = interaction(sample_type, time),
                   fill = interaction(sample_type, time))) +
      stat_summary(fun = mean, geom = "bar", position = position_dodge2(width = 0.9, preserve = "single")) + 
      stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2, position = position_dodge(width = 0.9)) +
      labs(title = current_mode, y = "Observed fungal richness") +
      guides(x = legendry::guide_axis_nested()) +
      theme(legend.position = "none", axis.title.x = element_blank())
  })

fung_all_trophicsSTAT_clean <- fung_all_trophicsSTAT %>%
  mutate(
    trophicMode = str_trim(trophicMode),
    trophicMode = str_squish(trophicMode),
    trophicMode = str_replace_all(trophicMode, "–|—", "-"),
    trophicMode = str_replace_all(trophicMode, "[\r\n\t]", ""),
    trophicMode = case_when(
      str_detect(trophicMode, "Pathotroph.*Saprotroph.*Symbiotroph") ~
        "Pathotroph-Saprotroph-Symbiotroph",
      TRUE ~ trophicMode
    ))
  

letter_pos <- fung_all_trophicsSTAT_clean %>%
  group_by(trophicMode, comb) %>%
  summarise(y_pos = mean(Abundance, na.rm = TRUE) + 
              sd(Abundance, na.rm = TRUE) / sqrt(n()) * 1.5,
            .groups = "drop") %>%
  mutate(
    plot1 = recode(
      as.character(comb),
      "sludge_0" = "S0",
      "sludge_13" = "S13",
      "vermicompost_13" = "V13"
    )
  ) %>%
  left_join(trophic_letters, by = c("trophicMode", "plot1"))

trophmodes <- ggplot(fung_all_trophicsSTAT_clean,
       aes(x = comb, y = Abundance, color = comb, fill = comb)) +
  stat_summary(fun = mean, geom = "bar",
               position = position_dodge2(width = 0.9, preserve = "single")) + 
  stat_summary(fun.data = mean_se, geom = "errorbar",
               width = 0.2,
               position = position_dodge(width = 0.9)) +
  facet_wrap(~ trophicMode, scales = "free_y") +
  ylab("Observed fungal richness") +
  guides(x = legendry::guide_axis_nested()) +
  theme_bw() +
  theme(legend.position = "none", axis.title.x = element_blank())

ggsave(
  "Figure8_Trophic_Modes.tiff",
  plot = trophmodes,
  width = 12,
  height = 8,
  units = "in",
  dpi = 600,
  compression = "lzw"
)

# Access plots using plot_list[[1]], plot_list[[2]], etc.
 plot_list[[65]]
 plot_list[[55]]
 plot_list[[44]]
 plot_list[[4]]
 plot_list[[5]]
 plot_list[[3]]

#########################################################################
#########################################################################
###################  composicion_function  ##############################
#########################################################################
#########################################################################


composicion_function<-function(physeq,taxabar,...){

metadata<-data.frame(sample_data(physeq))
metadata$comb<-paste(metadata$sample_type,metadata$time,sep="_")
mt<- microtable$new(otu_table = data.frame(t(otu_table(physeq))), sample_table = metadata,
tax_table = data.frame(tax_table(physeq)))


tmp<-mt$merge_samples("comb")
tmp$sample_table <- tmp$sample_table %>%
  separate(SampleID, 
           into = c("type", "age"), 
           sep = "_(?=[0-9]+$)", 
           remove = FALSE)
tmp$sample_table$type<-gsub("Vermicompost","vermicompost",tmp$sample_table$type)		   
tmp$sample_table$type<-factor(tmp$sample_table$type,levels=c("sewage_sludge","vermicompost"))
tmp$sample_table$age<-factor(tmp$sample_table$age,levels=c(0,13))
bacPHYL <- trans_abund$new(dataset = tmp, taxrank = "Phylum", ntaxa = taxabar)
top20_bacteriaPHYLUM<-bacPHYL$plot_bar(others_color = "grey70", facet = c("type","age"), xtext_keep = FALSE, strip_text=14,legend_text_italic = TRUE)+
theme(legend.text=element_text(size=13),legend.title=element_text(size=14))+guides(fill = guide_legend(ncol = 1))

bacGEN <- trans_abund$new(dataset = tmp, taxrank = "Genus", ntaxa = taxabar)
top20_bacteriaGENUS<-bacGEN$plot_bar(others_color = "grey70", facet = c("type","age"), xtext_keep = FALSE, strip_text=14,legend_text_italic = TRUE)+
theme(legend.text=element_text(size=13),legend.title=element_text(size=14))+guides(fill = guide_legend(ncol = 1))


return(list(genera=top20_bacteriaGENUS,phyla=top20_bacteriaPHYLUM))}
	

#########################################################################
#########################################################################
####################  prevalence_funcion  ###############################
#########################################################################
#########################################################################


prevalence_funcion<-function(physeq,threhold){ # physeq es physeq y threshold el nivel de prevalencia
prevdf = apply(X = otu_table(physeq),MARGIN = ifelse(taxa_are_rows(physeq), yes = 1, no = 2), FUN = function(x){sum(x > 0)})
# Add taxonomy and total read counts to this data.frame
prevdf = data.frame(Prevalence = prevdf,TotalAbundance = taxa_sums(physeq),tax_table(physeq))					


# Subset to the remaining phyla
prevdf1 = subset(prevdf, Phylum %in% get_taxa_unique(physeq, "Phylum"))
prefilt<-ggplot(prevdf1, aes(TotalAbundance, Prevalence / nsamples(physeq),color=Phylum)) +
  # Include a guess for parameter
  geom_hline(yintercept = threhold, alpha = 0.5, linetype = 2) + geom_point(size = 2, alpha = 0.7) +
  scale_x_log10() +  xlab("Total Abundance pre-filtering") + ylab("Prevalence [Frac. Samples]") +
  facet_wrap(~Phylum) + theme(legend.position="none")+ggtitle("Prevalence prefiltering")

#### guardo como pre_filteredASVs.pdf

prevalenceThreshold = threhold * nsamples(physeq)  ### me quedo con este
prevalenceThreshold

keepTaxa = rownames(prevdf1)[(prevdf1$Prevalence >= prevalenceThreshold)]
datos_filtered = prune_taxa(keepTaxa, physeq)

prevdf2 = apply(X = otu_table(datos_filtered),MARGIN = ifelse(taxa_are_rows(datos_filtered), yes = 1, no = 2), FUN = function(x){sum(x > 0)})
# Add taxonomy and total read counts to this data.frame
prevdf2 = data.frame(Prevalence = prevdf2,TotalAbundance = taxa_sums(datos_filtered),tax_table(datos_filtered))					
# Subset to the remaining phyla
prevdf21 = subset(prevdf2, Phylum %in% get_taxa_unique(datos_filtered, "Phylum"))
postfilt<-ggplot(prevdf21, aes(TotalAbundance, Prevalence / nsamples(datos_filtered),color=Phylum)) +
  # Include a guess for parameter
  geom_hline(yintercept = 0.05, alpha = 0.5, linetype = 2) + geom_point(size = 2, alpha = 0.7) +
  scale_x_log10() +  xlab("Total Abundance post-filtering") + ylab("Prevalence [Frac. Samples]") +
  facet_wrap(~Phylum) + theme(legend.position="none")

(sum(sample_sums(physeq))-sum(sample_sums(datos_filtered)))/sum(sample_sums(physeq))*100 ### 17.65% porcentaje de secuencias que se pierden
lost<-ntaxa(physeq)-ntaxa(datos_filtered) ### 4890 numero de ASVs que se pierden
lostpercent<-(ntaxa(physeq)-ntaxa(datos_filtered))/ntaxa(physeq)*100 ## 78.65% porcentaje ASVs que se pierden
seqspercent<-(sum(sample_sums(physeq))-sum(sample_sums(datos_filtered)))/sum(sample_sums(physeq))*100
return(list(ASVslost=lost,ASVslostpercent<-lostpercent,seqslostperc=seqspercent,prefilt=prefilt,postfilt=postfilt,physeq=datos_filtered))}

#########################################################################
#########################################################################
#########################  DESeq2  ######################################
#########################################################################
#########################################################################


funcionDeseq2<-function(a,...){  ### si "a" es una lista con objetos phyloseq hacemos lapply(lista, function(x)funcionDeseq2(x)) o un objeto phyloseq
alpha<-0.05
gm_mean = function(x, na.rm=TRUE){
  exp(sum(log(x[x > 0]), na.rm=na.rm) / length(x))
}

sample_data(a)$sample_type<-gsub("sewage_sludge","sludge",sample_data(a)$sample_type)
sample_data(a)$sample_type<-gsub("Vermicompost","vermicompost",sample_data(a)$sample_type)
sample_data(a)$comb<-paste0(sample_data(a)$sample_type,sample_data(a)$time)
sample_data(a)$comb<-factor(sample_data(a)$comb,
                           levels=c("sludge0","sludge13","vermicompost13"))

if(anyNA(sample_data(a)$comb)){
  stop("Unexpected values in comb. Check sample_type and time after removing V3.")
}

reactoresDES_X<-phyloseq_to_deseq2(a,~comb)
geoMeans_reactoresDES_X<-apply(counts(reactoresDES_X), 1, gm_mean)
reactoresDES_X = estimateSizeFactors(reactoresDES_X,type = "poscount", geoMeans = geoMeans_reactoresDES_X)
reactoresDES_X<-DESeq(reactoresDES_X, test="Wald", fitType="parametric",parallel=F) ### en linux parallel=T

###  13 months vermicomposte vs 13 months sewage sluge
ver13mon_vs_sludge13mon<-results(reactoresDES_X,cooksCutoff = FALSE, contrast=c("comb","vermicompost13","sludge13")) ### positive logfold change indicate increase in vermicompost 13 months over sewage sludge 13
ver13mon_vs_sludge13mon<-data.frame(as(ver13mon_vs_sludge13mon, "data.frame"), as(tax_table(a)[rownames(ver13mon_vs_sludge13mon), ], "matrix"))
ver13mon_vs_sludge13mon$term<-rep("13 months vermicomposte vs 13 months sewage sluge",length(rownames(ver13mon_vs_sludge13mon)))
ver13mon_vs_sludge13mon$ASV<-row.names(ver13mon_vs_sludge13mon)

###  Fresh sewage sludge vs 13 months vermicompost
ini_vs_ver13mon<-results(reactoresDES_X,cooksCutoff = FALSE, contrast=c("comb","vermicompost13","sludge0")) ### positive logfold change indicate increase in sludge 13 months over initial sewage sludge
ini_vs_ver13mon<-data.frame(as(ini_vs_ver13mon, "data.frame"), as(tax_table(a)[rownames(ini_vs_ver13mon), ], "matrix"))
ini_vs_ver13mon$term<-rep("Fresh sewage sludge vs 13 months sewage sludge",length(rownames(ini_vs_ver13mon)))
ini_vs_ver13mon$ASV<-row.names(ini_vs_ver13mon)

###  Fresh sewage sludge vs 13 months sewage sludge
ini_vs_slud13mon<-results(reactoresDES_X,cooksCutoff = FALSE, contrast=c("comb","sludge13","sludge0")) ### positive logfold change indicate increase in sludge 13 months over initial sewage sludge
ini_vs_slud13mon<-data.frame(as(ini_vs_slud13mon, "data.frame"), as(tax_table(a)[rownames(ini_vs_slud13mon), ], "matrix"))
ini_vs_slud13mon$term<-rep("Fresh sewage sludge vs 13 months sewage sludge",length(rownames(ini_vs_slud13mon)))
ini_vs_slud13mon$ASV<-row.names(ini_vs_slud13mon)


lrt_ASV<-data.frame(rbind(ver13mon_vs_sludge13mon,
ini_vs_ver13mon,ini_vs_slud13mon))
#### results_table
lrt_ASV$padjustOK<-p.adjust(lrt_ASV$pvalue,method="BH")
lrt_ASVSIGNF<-lrt_ASV[which(lrt_ASV$padjustOK < alpha), ]
lrt_ASVSIGNF$term<-factor(lrt_ASVSIGNF$term)
return(list(results=lrt_ASVSIGNF,fullresults=lrt_ASV))}


############################################
############################################
############################################ funciones alfa-div
############################################
############################################

estimate_alfadiv_parallel <- function(physeq, b, medidas, ncores = 2) {
  require(picante)
  require(parallel)

  # Create cluster
  cl <- makeCluster(ncores)

  # Export needed objects/functions to workers
  clusterExport(cl, varlist = c("physeq", "medidas", "diversity_function"), envir = environment())

  # Load necessary packages on workers
  clusterEvalQ(cl, {
    library(phyloseq)
    library(picante)
  })

  # Define a wrapper to run one iteration
  worker_fun <- function(i) {
    ps_rarefied <- rarefy_even_depth(physeq, verbose = FALSE)
    diversity_function(ps_rarefied, measures = medidas)
  }

  # Run in parallel
  results_list <- parLapply(cl, 1:b, worker_fun)

  # Stop cluster
  stopCluster(cl)

  # Combine and compute average per measure
  datos <- do.call("cbind", results_list)

  diversity <- sapply(medidas, function(x) {
    cols <- grep(paste0("^", x), colnames(datos))
    rowMeans(datos[, cols, drop = FALSE])
  })

  # Combine with metadata
  diversity <- cbind(as(sample_data(physeq), "data.frame"), diversity)

  return(diversity)
}

estimate_alfadiv<-function(physeq,b,medidas,...){ ## a es un physeq  b el numero de repeticiones y medidas las que quiero meter c("Observed", "InvSimpson", "Shannon", "Chao1","FaithPD")
require(picante)
a<-replicate(diversity_function(rarefy_even_depth(physeq),measures=medidas),n=b)
datos<-do.call("cbind",a);colnames(datos)<-rep(rownames(a),b)
diversity<-sapply(medidas, function(x) rowMeans(datos[,colnames(datos) == x]))
diversity<-cbind(sample_data(physeq),diversity)
return(diversity=diversity)}

diversity_function<-function (physeq, split = TRUE, measures = NULL) 
{
    if (!any(otu_table(physeq) == 1)) {
        warning("The data you have provided does not have\n", 
            "any singletons. This is highly suspicious. Results of richness\n", 
            "estimates (for example) are probably unreliable, or wrong, if you have already\n", 
            "trimmed low-abundance taxa from the data.\n", 
            "\n", "We recommended that you find the un-trimmed data and retry.")
    }
    if (!split) {
        OTU <- taxa_sums(physeq)
    }
    else if (split) {
        OTU <- as(otu_table(physeq), "matrix")
        if (taxa_are_rows(physeq)) {
            OTU <- t(OTU)
        }
    }
    renamevec = c("Observed", "Chao1", "ACE", 
        "Shannon", "Simpson", "InvSimpson", 
        "Fisher")
    names(renamevec) <- c("S.obs", "S.chao1", "S.ACE", 
        "shannon", "simpson", "invsimpson", 
        "fisher")
    if (is.null(measures)) {
        measures = as.character(renamevec)
    }
    if (any(measures %in% names(renamevec))) {
        measures[measures %in% names(renamevec)] <- renamevec[names(renamevec) %in% 
            measures]
    }
    if (!any(measures %in% renamevec)) {
        stop("None of the `measures` you provided are supported. Try default `NULL` instead.")
    }
    outlist = vector("list")
    estimRmeas = c("Chao1", "Observed", "ACE")
    if (any(estimRmeas %in% measures)) {
        outlist <- c(outlist, list(t(data.frame(estimateR(OTU)))))
    }
    if ("Shannon" %in% measures) {
        outlist <- c(outlist, list(shannon = diversity(OTU, index = "shannon")))
    }
    if ("Simpson" %in% measures) {
        outlist <- c(outlist, list(simpson = diversity(OTU, index = "simpson")))
    }
    if ("InvSimpson" %in% measures) {
        outlist <- c(outlist, list(invsimpson = diversity(OTU, 
            index = "invsimpson")))
    }
  if( "FaithPD" %in% measures){
  outlist <- c(outlist, list(FaithPD = t(picante::pd(samp = OTU, tree = phy_tree(physeq), include.root = T))[1,] ))
  }
    if ("Fisher" %in% measures) {
        fisher = tryCatch(fisher.alpha(OTU, se = TRUE), warning = function(w) {
            warning("phyloseq::estimate_richness: Warning in fisher.alpha(). See `?fisher.fit` or ?`fisher.alpha`. Treat fisher results with caution")
            suppressWarnings(fisher.alpha(OTU, se = TRUE)[, c("alpha", 
                "se")])
        })
        if (!is.null(dim(fisher))) {
            colnames(fisher)[1:2] <- c("Fisher", "se.fisher")
            outlist <- c(outlist, list(fisher))
        }
        else {
            outlist <- c(outlist, Fisher = list(fisher))
        }
    }
    out = do.call("cbind", outlist)
    namechange = intersect(colnames(out), names(renamevec))
    colnames(out)[colnames(out) %in% namechange] <- renamevec[namechange]
    colkeep = sapply(paste0("(se\\.){0,}", measures), grep, 
        colnames(out), ignore.case = TRUE)
    out = out[, sort(unique(unlist(colkeep))), drop = FALSE]
    out <- as.data.frame(out)
    return(out)
}


#########################################################################
#########################################################################
#######################  VST transfor  ##################################
#########################################################################
#########################################################################

vst_trans<-function(a,...){  ### si "a" es una lista con objetos phyloseq hacemos lapply(lista, function(x)funcionDeseq2(x)) o un objeto phyloseq
alpha<-0.05
require(DESeq2)
gm_mean = function(x, na.rm=TRUE){
  exp(sum(log(x[x > 0]), na.rm=na.rm) / length(x))
}

sample_data(a)$comb<-paste0(sample_data(a)$sample_type,sample_data(a)$Age_of_sample)

reactoresDES_X<-phyloseq_to_deseq2(a,~comb)
geoMeans_reactoresDES_X<-apply(counts(reactoresDES_X), 1, gm_mean)
reactoresDES_X = estimateSizeFactors(reactoresDES_X,type = "poscount", geoMeans = geoMeans_reactoresDES_X)
reactoresDES_X<-DESeq(reactoresDES_X, test="Wald", fitType="parametric",parallel=F) ### en linux parallel=T
#### VST transformation para beta_diversity
reactoresDES_X_vsd<-varianceStabilizingTransformation(reactoresDES_X)
physeq_vsdREAC<-a ### por si lo hiciera
reactoresDES_X_vsd.vstMat <- assay(reactoresDES_X_vsd) # Extract transformed OTU table
otu_table(physeq_vsdREAC) <- otu_table(reactoresDES_X_vsd.vstMat, taxa_are_rows = T) # Put transformed OTU table back into Phyloseq object
physeq_vsdREAC<-transform_sample_counts(physeq_vsdREAC,function(x) x<-ifelse(x<0,0,x)) ### remove negative values for distance calculations
return(physeq=physeq_vsdREAC)}


############################################
############################################
############################################ funcion curva rarefaccion
############################################
############################################

ggrare <- function(physeq, step = 10, label = NULL, color = NULL, plot = TRUE, parallel = FALSE, se = TRUE) {
    ## Args:
    ## - physeq: phyloseq class object, from which abundance data are extracted
    ## - step: Step size for sample size in rarefaction curves
    ## - label: Default `NULL`. Character string. The name of the variable
    ##          to map to text labels on the plot. Similar to color option
    ##          but for plotting text.
    ## - color: (Optional). Default \91NULL\92. Character string. The name of the
    ##          variable to map to colors in the plot. This can be a sample
    ##          variable (among the set returned by
    ##          \91sample_variables(physeq)\92 ) or taxonomic rank (among the set
    ##          returned by \91rank_names(physeq)\92).
    ##
    ##          Finally, The color scheme is chosen automatically by
    ##          \91link{ggplot}\92, but it can be modified afterward with an
    ##          additional layer using \91scale_color_manual\92.
    ## - color: Default `NULL`. Character string. The name of the variable
    ##          to map to text labels on the plot. Similar to color option
    ##          but for plotting text.
    ## - plot:  Logical, should the graphic be plotted.
    ## - parallel: should rarefaction be parallelized (using parallel framework)
    ## - se:    Default TRUE. Logical. Should standard errors be computed. 
    ## require vegan
    x <- as(otu_table(physeq), "matrix")
    if (taxa_are_rows(physeq)) { x <- t(x) }
	require(vegan)
    ## This script is adapted from vegan `rarecurve` function
    tot <- rowSums(x)
    S <- rowSums(x > 0)
    nr <- nrow(x)

    rarefun <- function(i) {
        cat(paste("rarefying sample", rownames(x)[i]), sep = "\n")
        n <- seq(1, tot[i], by = step)
        if (n[length(n)] != tot[i]) {
            n <- c(n, tot[i])
        }
        y <- rarefy(x[i, ,drop = FALSE], n, se = se)
        if (nrow(y) != 1) {
	    rownames(y) <- c(".S", ".se")
            return(data.frame(t(y), Size = n, Sample = rownames(x)[i]))
        } else {
            return(data.frame(.S = y[1, ], Size = n, Sample = rownames(x)[i]))
        }
    }
    if (parallel) {
        out <- mclapply(seq_len(nr), rarefun, mc.preschedule = FALSE)
    } else {
        out <- lapply(seq_len(nr), rarefun)
    }
    df <- do.call(rbind, out)
    
    ## Get sample data 
    if (!is.null(sample_data(physeq, FALSE))) {
        sdf <- as(sample_data(physeq), "data.frame")
        sdf$Sample <- rownames(sdf)
        data <- merge(df, sdf, by = "Sample")
        labels <- data.frame(x = tot, y = S, Sample = rownames(x))
        labels <- merge(labels, sdf, by = "Sample")
    }
    
    ## Add, any custom-supplied plot-mapped variables
    if( length(color) > 1 ){
        data$color <- color
        names(data)[names(data)=="color"] <- deparse(substitute(color))
        color <- deparse(substitute(color))
    }
    if( length(label) > 1 ){
        labels$label <- label
        names(labels)[names(labels)=="label"] <- deparse(substitute(label))
        label <- deparse(substitute(label))
    }
    
    p <- ggplot(data = data, aes_string(x = "Size", y = ".S", group = "Sample", color = color))
    p <- p + labs(x = "Sample Size", y = "Species Richness")
    if (!is.null(label)) {
        p <- p + geom_text(data = labels, aes_string(x = "x", y = "y", label = label, color = color),
                           size = 4, hjust = 0)
    }
    p <- p + geom_line()
    if (se) { ## add standard error if available
        p <- p + geom_ribbon(aes_string(ymin = ".S - .se", ymax = ".S + .se", color = NULL, fill = color), alpha = 0.2)
    }
    if (plot) {
        plot(p)
    }
    invisible(p)
}

