################################################
################################################
##########  data processing R  #################
################################################
################################################


################# data processing R ####################

library(tidyverse)
library(phyloseq)
library(microeco)
library(patchwork)
library(rstatix)
library(ggtext)
library(ggsci)
library(ggh4x)
library(ape)
library(nlme)
library(parallel)
library(picante)

set.seed(100)

theme_set(theme_bw()+theme(panel.grid.major = element_blank(),panel.grid.minor=element_blank(),
                           plot.title = element_text(color="black", size=16),axis.title.x = element_text(color="black", size=16),
                           axis.title.y = element_text(color="black", size=16),
                           axis.text = element_text(colour = "black", size = 14)))



# check files and functions 
# this already loads all the funcrtions 
ls()

#########################################################
#########################################################
################### datasets ############################
#########################################################
#########################################################

#Save bacterias as RDS file 
#saveRDS(bacterias, "phyloseq_16S.rds")

### modify dataset
sample_data(bacterias)$time<-sample_data(bacterias)$Age_of_sample
sample_data(bacterias)$time<-gsub("3_months","3",sample_data(bacterias)$time)
sample_data(bacterias)$time<-gsub("13_months","13",sample_data(bacterias)$time)
sample_data(bacterias)$time<-gsub("initial_sludge","0",sample_data(bacterias)$time)

# Reviewer-requested exclusion: remove the 3-month vermicompost (V3) group
bacterias <- prune_samples(
  !(sample_data(bacterias)$sample_type == "Vermicompost" &
      sample_data(bacterias)$time == "3"),
  bacterias
)
bacterias <- prune_taxa(taxa_sums(bacterias) > 0, bacterias)

# make sure all variable are OK
sample_data(bacterias)

head(otu_table(bacterias))
head(sample_data(bacterias))
head(tax_table(bacterias))
head(refseq(bacterias))

min(taxa_sums(bacterias))
# 2 : no singletons (ASVs with only 1 sequence)

############################################################################################
############################################################################################
######################### rarefaction curves ############################################### 
############################################################################################
############################################################################################

sample_data(bacterias)$treatment<-paste(sample_data(bacterias)$sample_type, sample_data(bacterias)$Age_of_sample,sep=" ")
ggrare(bacterias, step = 1000, color = "treatment", se = FALSE)+ylab("ASV richness")+xlab("Sequences")

#### Supplementary_Figure.pdf


###########################################################################
###########################################################################
############# taxonomic composition of bacterial communities ##############
###########################################################################
###########################################################################


## Bar plots of abundances

tmp <- data.frame(tax_table(bacterias))%>%mutate_all(~ ifelse(. == "unclassified", "__", .))

for(i in 1:nrow(tmp)){
  if(any(grepl("__$", tmp[i, ]))){
    matchall <- grep("__$", tmp[i, ])
    tmp[i, matchall] <- paste0(tmp[i, matchall], "unclassified ", gsub(".__", "", tmp[i, matchall[1] - 1]))
  }
}
tmp <- tmp%>%mutate_all(~ gsub("__unclassified", "unclas.", .))
# then reassign tmp to the raw table
tax_table(bacterias) <- as.matrix(tmp)


rm(tmp)

relabund_bacterias<-composicion_function(bacterias,20) ### 20 is the number of phyla, genera to plot

relabund_bacterias$phyla+ggtitle("Most abundant bacterial phyla")
##### top 20 most abundant bacterial phyla

relabund_bacterias$genera+ggtitle("Most abundant bacterial genera")
##### top 20 most abundant bacterial genera

#high res

f1 <- relabund_bacterias$phyla +
  ggtitle("Top 20 Most Abundant Bacterial Phyla") +
  scale_x_discrete(labels = function(x) gsub("_", " ", x)) +
  theme_bw() +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 11)
  )

f2 <- relabund_bacterias$genera +
  ggtitle("Top 20 Most Abundant Bacterial Genera") +
  scale_x_discrete(labels = function(x) gsub("_", " ", x)) +
  theme_bw() +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10),
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 11)
  )


combined_plot_f1 <- plot_grid(
  relabund_bacterias$phyla +
    ggtitle("A. Top 20 Most Abundant Bacterial Phyla"),
  
  relabund_bacterias$genera +
    ggtitle("B. Top 20 Most Abundant Bacterial Genera"),
  
  ncol = 2,
  align = "h"
)

ggsave(
  "Figure1_Phyla_Genera.tiff",
  plot = combined_plot,
  width = 14,
  height = 8,
  units = "in",
  dpi = 600,
  compression = "lzw"
)



# create taxon tables

# option 1 - phyla
table1<-psmelt(transform_sample_counts(tax_glom(bacterias,"Phylum"), function(x) x*100 / sum(x)))

table1<-table1%>%group_by(sample_type,Age_of_sample,Phylum)%>%summarize(mean=mean(Abundance),n=n(),sd=sd(Abundance),SE=sd/sqrt(n))%>%
  mutate(relabund=paste0(round(mean,digits=3), " ± ", round(SE,digits=3)))%>%
  dplyr::select(sample_type,Age_of_sample,Phylum,relabund)
table1$sample_type<-gsub("Vermicompost","vermicompost",table1$sample_type)
table1<-table1%>%pivot_wider(names_from = sample_type, values_from = relabund)

require(openxlsx)

table1X <- createWorkbook()
addWorksheet(table1X, "Table1")
writeData(table1X, sheet = "Table1", as_tibble(table1))
saveWorkbook(table1X, "Table1_16s_8_12.xlsx", overwrite = TRUE)

# option 2 - phyla
table1<-psmelt(transform_sample_counts(tax_glom(bacterias,"Phylum"), function(x) x*100 / sum(x)))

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
saveWorkbook(table1X, "Table1v2_16S_8_12.xlsx", overwrite = TRUE)

# option 2 - genus
table1<-psmelt(transform_sample_counts(tax_glom(bacterias,"Genus"), function(x) x*100 / sum(x)))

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
saveWorkbook(table1X, "Table1_v3_16s_8_12.xlsx", overwrite = TRUE)


#########################################################
#########################################################
############# UPSET PLOT as NICE VENN DIAGRAM ###########
#########################################################
#########################################################

  
  # rarefy data for plots - this data is already in RDAta file
  # bacteriasRAREF1<-rarefy_even_depth(bacterias, sample.size = min(sample_sums(bacterias)),replace=FALSE, rngseed=T)
  # bacteriasRAREF1 
  # min(sample_sums(otu_table(bacteriasRAREF1)))
  min(sample_sums(otu_table(bacteriasRAREF))) #25198
  
  sample_data(bacteriasRAREF)$sample_type<-gsub("sewage_sludge","sludge",sample_data(bacteriasRAREF)$sample_type)
  sample_data(bacteriasRAREF)$sample_type<-gsub("Vermicompost","vermicompost",sample_data(bacteriasRAREF)$sample_type)
  sample_data(bacteriasRAREF)$sample_type<-factor(sample_data(bacteriasRAREF)$sample_type,levels=c("sludge","vermicompost"))
  sample_data(bacteriasRAREF)$time<-sample_data(bacteriasRAREF)$Age_of_sample
  sample_data(bacteriasRAREF)$time<-gsub("3_months","3",sample_data(bacteriasRAREF)$time)
  sample_data(bacteriasRAREF)$time<-gsub("13_months","13",sample_data(bacteriasRAREF)$time)
  sample_data(bacteriasRAREF)$time<-gsub("initial_sludge","0",sample_data(bacteriasRAREF)$time)
  
  # Apply the same V3 exclusion to the pre-rarefied object
  bacteriasRAREF <- prune_samples(
    !(sample_data(bacteriasRAREF)$sample_type == "vermicompost" &
        sample_data(bacteriasRAREF)$time == "3"),
    bacteriasRAREF
  )
  bacteriasRAREF <- prune_taxa(taxa_sums(bacteriasRAREF) > 0, bacteriasRAREF)
  sample_data(bacteriasRAREF)$time<-factor(sample_data(bacteriasRAREF)$time,levels=c(0,3,13))
  
  tmp<-data.frame(sample_data(bacteriasRAREF))
  tmp <- tmp %>%
    mutate(group = interaction(time, sample_type, sep = "_"))
  sample_data(bacteriasRAREF)<-tmp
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
  
  ps <- bacteriasRAREF
  
  # Extract OTU table
  otu <- otu_table(ps)
  
  # Convert to presence/absence
  otu_pa <- otu
  otu_pa.Data <- (otu_pa@.Data > 0) * 1
  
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
    filter(group %in% groups_of_interest) %>%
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
  

##### just to clarify
##### 1. Set Size = The "Grand Total"
##### 
##### The green bar for 13_vermicompost represents the total number of unique taxa found
##### in that group, regardless of whether they appear in other groups or not.
##### 
##### In our plot, this value is ~2,800. This means there are 2,800 taxa present in 13_vermicompost in total.
##### 
##### 2. Intersection Size = Specific "Buckets"
##### 
##### The blue vertical bars represent specific intersections (combinations).
##### 
##### Look at the first blue bar (1,514). If you look down at the red dots,
##### you will see a single dot for 13_vermicompost.
##### 
##### This number (1,514) represents the exclusive taxa—those found only in 13_vermicompost and in no other group.
rm(taxa_list,taxa_cols,otu,meta,ps_pa,otu_pa,
   groups_of_interest,my_comparisons)


###########################################################################
###########################################################################
##################### differential abundance tests ########################
###########################################################################
###########################################################################

prevalence_funcion(bacterias,0.05) ## lost 47% ASVs that comprise ~0.86% sequences
prevalence_funcion(bacterias,0.1) ## lost 63% ASVs that comprise ~1.95% sequences

bacterias_filt<-prevalence_funcion(bacterias,0.1) ## here I choose 0.1 you can choose other filtering levels
bacterias_filt<-bacterias_filt$physeq

filt_filos<-tax_glom(bacterias_filt,"Phylum")
filt_generos<-tax_glom(bacterias_filt,"Genus")

library(DESeq2)

#################################### MODIFY funcionDeseq2 ACCRODING TO EXP DESING

#  run funcionDeseq2 for ASVs, phyla and genera
deseq_filt_ASVs<-funcionDeseq2(bacterias_filt)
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

saveWorkbook(Supplementary_Tables, "Supplementary_Tables_16s_8_12.xlsx", overwrite = TRUE)

# plots - ignore next lines until HBP section
{
gut.deseq2.plotDESC<-deseq_filt_ASVs$results%>%group_by(term)%>%arrange(log2FoldChange)%>%
  filter(log2FoldChange < 0 & padjustOK < 0.05)%>% slice_head(n = 6)
gut.deseq2.plotINC<-deseq_filt_ASVs$results%>%group_by(term)%>%arrange(desc(log2FoldChange))%>%
  filter(log2FoldChange > 0 & padjustOK < 0.05)%>% slice_head(n = 6)

gut.deseq2.plot<-bind_rows(gut.deseq2.plotDESC,gut.deseq2.plotINC)

gut.deseq2.plot <- gut.deseq2.plot %>%
  mutate(across(
    c(Class, Order, Family, Genus, Species, Species.1), 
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

gutdeseqplot <- ggplot(gut.deseq2.plot, aes(y = species_label, x = log2FoldChange, color = term, size = baseMean)) +
  geom_point() +
  scale_color_manual(values = pal_jco("default")(length(unique(gut.deseq2.plot$term))))  +
  scale_size_continuous(range = c(5, 10)) +
  xlab("Log2 fold change") +
  ylab("Bacterial ASVs most affected by vermicomposting") +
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
dim(gut.deseq2.plot1) #48 17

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
  ylab("Bacterial genera most affected by vermicomposting") +
  theme(
    axis.text.y = element_text(size = 12),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 10)
  ) +
  labs(size = "Abundance (baseMean)", color = "Vermicomposting process")

print(gutdeseqplot1)  #### colorear y trabajar en Corel

gutdeseqplot+gutdeseqplot1+plot_annotation(tag_levels = 'A')
}


#########################################################
#########################################################
############ HUMAN BACTERIAL PATHOGENs ##################
#########################################################
#########################################################

### prepare a taxonomy with genus and species to cross with pathogen list

taxa<-data.frame(tax_table(bacterias))
taxa <- taxa %>%
  mutate(across(
    c(Class, Order, Family, Genus, Species, Species.1), 
    ~ str_replace(., "^unclas\\..*", "unclassified")
  ))


taxa <- taxa%>%mutate(HBPs=paste(Genus, Species.1,sep=" "))%>%
  mutate(HBPs=ifelse(HBPs == "unclassified unclassified","unclassified",HBPs))

tax_table(bacterias)<-as.matrix(taxa)

### tax_reportOK<-readRDS(file.choose()) ### tax_reportOK.rds 
### tax_reportOK is already in data_16S.RData

## do an intersect with tax_table(bacterias)[,9] and tax_reportOK$preferred_name
## comment HBPs that are established/putative and they relabunds 
## and whether they pass the prevalence filtering step to enter in DESeq2

length(intersect(tax_table(bacterias)[,9],tax_reportOK$preferred_name))
#### 29 HBPs
HBPs_taxa<-intersect(tax_table(bacterias)[,9],tax_reportOK$preferred_name)
HBPs <- subset_taxa(bacterias, HBPs %in% HBPs_taxa)

HBPs_glom<-tax_glom(HBPs,"HBPs")

HBPs_glom_melted<-psmelt(HBPs_glom)

# funcionDeseq2 of HBP
library(DESeq2)
HBPs_deseq<-funcionDeseq2(HBPs) ### using ASVs
HBPs_glom_deseq<-funcionDeseq2(HBPs_glom) ### using HBP taxonomy, i.e. colapsing ASV into each HBP which is more intuitive

unloadNamespace("DESeq2")

require(openxlsx)

Supplementary_Table_HPB <- createWorkbook()

addWorksheet(Supplementary_Table_HPB, "Supplementary_Table_HPBs")
addWorksheet(Supplementary_Table_HPB, "Supplementary_Table_HPBs2")

writeData(Supplementary_Table_HPB, sheet = "Supplementary_Table_HPBs", as_tibble(HBPs_deseq$fullresults))
writeData(Supplementary_Table_HPB, sheet = "Supplementary_Table_HPBs2", as_tibble(HBPs_glom_deseq$fullresults))

saveWorkbook(Supplementary_Table_HPB, "Supplementary_Table_HPBs_16s_4_2.xlsx", overwrite = TRUE)

# FIGURE HBPs WITHOUT ASVs

HBPs_glom_melted<-HBPs_glom_melted %>%
  left_join(
    tax_reportOK %>% dplyr::select(preferred_name, status),
    by = c("HBPs" = "preferred_name")
  )


HBPs_glom_melted<-HBPs_glom_melted%>%mutate(toplot=paste(Phylum,HBPs,sep=" "))

HBPs_glom_melted_toplot<-HBPs_glom_melted%>%group_by(toplot,sample_type,time)%>%summarize(Abundance=mean(Abundance))

HBPs_glom_melted_toplot$sample_type<-gsub("sewage_sludge","sludge",HBPs_glom_melted_toplot$sample_type)
HBPs_glom_melted_toplot$sample_type<-gsub("Vermicompost","vermicompost",HBPs_glom_melted_toplot$sample_type)
HBPs_glom_melted_toplot$sample_type<-factor(HBPs_glom_melted_toplot$sample_type,levels=c("sludge","vermicompost"))
HBPs_glom_melted_toplot$time<-factor(HBPs_glom_melted_toplot$time,levels=c(0,3,13))

HBPs_glom_melted_toplot <- HBPs_glom_melted_toplot %>%
  mutate(Abundance2 = ifelse(Abundance == 0, NA, Abundance))

hbpheatmap <- ggplot(HBPs_glom_melted_toplot, aes(x = sample_type, y = toplot, fill = log1p(Abundance2))) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(
    option = "C",
    name = "log(Abundance + 1)",
    limits = c(0, 5.5),
    oob = scales::squish,
    na.value = "grey90"
  ) +
  facet_nested(~ sample_type + time, space = "free_x", scales = "free_x") +
  xlab(NULL) +
  ylab("Human bacterial pathogens") +
  theme_minimal() +
  theme(
    axis.text.y = ggtext::element_markdown(size = 12),  # <- enables bold in labels
    strip.background = element_rect(fill = "gray90", color = "black"),
    strip.text = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 10)
  )

ggsave(
  "Figure3_Human_Bacterial_Pathogens_Heatmap.tiff",
  plot = hbpheatmap,
  width = 10,
  height = 7,
  units = "in",
  dpi = 600,
  compression = "lzw"
)

# FIGURE HBPs WITH ASVs

HBPs_data<-psmelt(HBPs)
HBPs_data<-HBPs_data %>%
  left_join(
    tax_reportOK %>% dplyr::select(preferred_name, status),
    by = c("HBPs" = "preferred_name")
  )		

HBPs_data<-HBPs_data%>%mutate(toplot=paste(Phylum,HBPs,OTU,sep=" "))

HBPs_data_toplot<-HBPs_data%>%group_by(toplot,sample_type,time)%>%summarize(Abundance=mean(Abundance))
HBPs_data_toplot$sample_type<-gsub("sewage_sludge","sludge",HBPs_data_toplot$sample_type)
HBPs_data_toplot$sample_type<-gsub("Vermicompost","vermicompost",HBPs_data_toplot$sample_type)
HBPs_data_toplot$sample_type<-factor(HBPs_data_toplot$sample_type,levels=c("sludge","vermicompost"))
HBPs_data_toplot$time<-factor(HBPs_data_toplot$time,levels=c(0,3,13))
HBPs_data_toplot <- HBPs_data_toplot %>%
  mutate(Abundance2 = ifelse(Abundance == 0, NA, Abundance))

ggplot(HBPs_data_toplot, aes(x = sample_type, y = toplot, fill = log1p(Abundance2))) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(
    option = "C",
    name = "log(Abundance + 1)",
    limits = c(0, 5.5),
    oob = scales::squish,
    na.value = "grey90"
  ) +
  facet_nested(~ sample_type + time, space = "free_x", scales = "free_x") +
  xlab("Vermicomposting process") +
  ylab("Human bacterial pathogens") +
  theme_minimal() +
  theme(
    axis.text.y = ggtext::element_markdown(size = 12),  # <- enables bold in labels
    strip.background = element_rect(fill = "gray90", color = "black"),
    strip.text = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 10)
  )


###########################################################################
###########################################################################
############## alpha & beta-dive of bacterial communities #################
###########################################################################
###########################################################################

########################## alpha diversity
#if (!requireNamespace("remotes", quietly=TRUE))
#  install.packages("remotes")
#remotes::install_github("yiluheihei/microbiomeMarker")

library(microbiomeMarker)

alphadiv <- estimate_alfadiv_parallel(bacterias, b = 100, medidas = c("Observed", "InvSimpson", "Shannon", "FaithPD"), ncores = 5)

alphadiv$sample_type<-gsub("sewage_sludge","sludge",alphadiv$sample_type)
alphadiv$sample_type<-gsub("Vermicompost","vermicompost",alphadiv$sample_type)
alphadiv$sample_type<-factor(alphadiv$sample_type,levels=c("sludge","vermicompost"))
alphadiv$time<-factor(alphadiv$time,levels=c(0,3,13))

alphadiv$comb <- factor(
  with(alphadiv, paste(sample_type,time, sep = "_")),
  levels = c("sludge_0","sludge_13","vermicompost_13"))

# bar plots

ggplot(alphadiv,aes(x=interaction(sample_type,time), y=Observed,color=interaction(sample_type,time),
                    fill=interaction(sample_type,time))) +
  stat_summary(fun = mean, geom = "bar",position = position_dodge2(width = 0.9,preserve="single")) + 
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2,position = position_dodge(width = 0.9))+
  ylab("Observed bacterial richness")+
  guides(x = legendry::guide_axis_nested())+
  theme(legend.position = "none",axis.title.x=element_blank())

ggplot(alphadiv,aes(x=interaction(sample_type,time), y=InvSimpson,color=interaction(sample_type,time),
                    fill=interaction(sample_type,time))) +
  stat_summary(fun = mean, geom = "bar",position = position_dodge2(width = 0.9,preserve="single")) + 
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2,position = position_dodge(width = 0.9))+
  ylab("Bacterial diversity (inverse Simpson index)")+
  guides(x = legendry::guide_axis_nested())+
  theme(legend.position = "none",axis.title.x=element_blank())

ggplot(alphadiv,aes(x=interaction(sample_type,time), y=FaithPD,color=interaction(sample_type,time),
                    fill=interaction(sample_type,time))) +
  stat_summary(fun = mean, geom = "bar",position = position_dodge2(width = 0.9,preserve="single")) + 
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2,position = position_dodge(width = 0.9))+
  ylab("Bacterial phylogenetic diversity (Faith index)")+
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
  panel_border(colour = "black", size = 0.75),
  theme(
    axis.text.x = element_text(angle = 0, vjust = 0.5, hjust = 0.5),
    legend.position = "none"
  )
)


#high res

observed <- ggplot(alphadiv, aes(x = plot1, y = Observed)) +
  labs(title = "A. OTU Richness",
       x = "",
       y = "Observed ASVs") +
  myTheme

shan <- ggplot(alphadiv, aes(x = plot1, y = Shannon)) +
  labs(title = "B. Shannon Diversity",
       x = "",
       y = "Shannon Index") +
  myTheme

invsimp <- ggplot(alphadiv, aes(x = plot1, y = InvSimpson)) +
  labs(title = "C. Inverse Simpson Diversity",
       x = "",
       y = "Inverse Simpson Index") +
  myTheme

faith <- ggplot(alphadiv, aes(x = plot1, y = FaithPD)) +
  labs(title = "D. Phylogenetic Diversity",
       x = "",
       y = "Faith's PD") +
  myTheme

alpha_div_plot <- plot_grid(
  observed, shan,
  invsimp, faith,
  ncol = 2,
  align = "hv"
)

ggsave(
  "Figure2_AlphaDiversity.tiff",
  plot = alpha_div_plot,
  width = 10,
  height = 8,
  units = "in",
  dpi = 600,
  compression = "lzw"
)

alpha_div_plot

# table of alpha-diversity

table1 <- alphadiv %>%
  dplyr::select(sample_type, Age_of_sample, Observed, Shannon, InvSimpson, FaithPD) %>%
  pivot_longer(cols = c(Observed, Shannon, InvSimpson, FaithPD), 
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
saveWorkbook(table1X, "Table1_AlphaDiversity_16s_4_2.xlsx", overwrite = TRUE)

# STATISTICS alpha-diversity

## due to unbalanced design use univariate test
knitr::kable(bind_rows(
  alphadiv%>%levene_test(Observed ~ comb),
  alphadiv%>%levene_test(InvSimpson ~ comb),
  alphadiv%>%levene_test(FaithPD ~ comb))%>%
    mutate(variable=c("Observed","InvSimpson","FaithPD")),
  caption = "Levene test for  Homogeneity of Variances")

knitr::kable(bind_rows(
  rempsyc::nice_assumptions(lm(Observed ~ comb,alphadiv)),
  rempsyc::nice_assumptions(lm(InvSimpson ~ comb,alphadiv)),
  rempsyc::nice_assumptions(lm(FaithPD ~ comb,alphadiv))),
  caption = "Other model assumptions")


#### given fails on ANOVA assumptions use non-parametric test

knitr::kable(bind_rows(
  data.frame(alphadiv%>%kruskal_test(Observed~comb)),
  data.frame(alphadiv%>%kruskal_test(InvSimpson~comb)),
  data.frame(alphadiv%>%kruskal_test(FaithPD~comb)))%>%
    mutate(variable=c("Observed","InvSimpson","FaithPD"))%>%
    relocate(variable),caption = "Kruskal-Wallis test alpha diversity bacteria")

########## post hoc comparisons just compost vs vermicompost within each variety
# Define the indices
indices_bacteria <- c("Observed", "InvSimpson","FaithPD")

alphadiv <- alphadiv %>%
  mutate(group = interaction(time, sample_type, sep = "_"))

# 2. Define your specific pairs of interest
# Ensure these match your actual group levels exactly
my_comparisons <- list(
  c("13_sludge", "0_sludge"),
  c("13_vermicompost", "0_sludge"),
  c("13_sludge", "13_vermicompost")
)

posthoc_results_bacteria <- indices_bacteria %>%
  map_df(~{
    alphadiv %>%
      wilcox_test(as.formula(paste(.x, "~ group")), 
                  comparisons = my_comparisons,
                  p.adjust.method = "fdr") %>% # Using FDR for multiple testing
      mutate(variable = .x)
  }) %>%
  relocate(variable, group1, group2, p, p.adj)

knitr::kable(posthoc_results_bacteria, caption = "Within-Grape Post-hoc Comparisons (Wilcoxon test)")

# combine box plots and stats

my_comparisons <- list( 
  c("sludge_0", "sludge_13"), 
  c("sludge_0", "vermicompost_13"), 
  c("sludge_13", "vermicompost_13")
)
short_labels <- c("S0", "S13", "V13")

#Observed Richness
obs_plot <- ggplot(alphadiv, aes(factor(comb), Observed)) +
  geom_boxplot(aes(fill = factor(comb)), outlier.colour = "black", outlier.size = 0.5) + 
  geom_jitter(size = 0.5, shape = 1, width = 0.2) +
  panel_border(colour = "black", size = 0.5) + 
  scale_x_discrete(labels = short_labels) + # Add labels here
  ggtitle("Observed Richness") + labs(y = "ASV Count", x = "") +
  stat_compare_means(comparisons = my_comparisons, label = "p.signif", exact = FALSE) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))

#Shannon Diversity
shan_plot <- ggplot(alphadiv, aes(factor(comb), Shannon)) +
  geom_boxplot(aes(fill = factor(comb)), outlier.colour = "black", outlier.size = 0.5) + 
  geom_jitter(size = 0.5, shape = 1, width = 0.2) +
  panel_border(colour = "black", size = 0.5) + 
  scale_x_discrete(labels = short_labels) + # Add labels here
  ggtitle("Shannon Diversity") + labs(y = "Index Score", x = "") +
  stat_compare_means(comparisons = my_comparisons, label = "p.signif", exact = FALSE) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))

#Inverse Simpson
inv_plot <- ggplot(alphadiv, aes(factor(comb), InvSimpson)) +
  geom_boxplot(aes(fill = factor(comb)), outlier.colour = "black", outlier.size = 0.5) + 
  geom_jitter(size = 0.5, shape = 1, width = 0.2) +
  panel_border(colour = "black", size = 0.5) + 
  scale_x_discrete(labels = short_labels) + # Add labels here
  ggtitle("InvSimpson Diversity") + labs(y = "Index Score", x = "") +
  stat_compare_means(comparisons = my_comparisons, label = "p.signif", exact = FALSE) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))

#Faith's Phylogenetic Diversity
faith_plot <- ggplot(alphadiv, aes(factor(comb), FaithPD)) +
  geom_boxplot(aes(fill = factor(comb)), outlier.colour = "black", outlier.size = 0.5) + 
  geom_jitter(size = 0.5, shape = 1, width = 0.2) +
  panel_border(colour = "black", size = 0.5) + 
  scale_x_discrete(labels = short_labels) + # Add labels here
  ggtitle("Phylogenetic Diversity") + labs(y = "Faith's PD", x = "") +
  stat_compare_means(comparisons = my_comparisons, label = "p.signif", exact = FALSE) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))

#Combine all plots
plot_grid(obs_plot, shan_plot, inv_plot, faith_plot, ncol = 2, nrow = 2, align = "hv")

########################## beta diversity
  ### transformations VST
  
  filt_VST<-vst_trans(bacterias_filt)
  filt_VST<-vst_trans(bacterias) ### you can compare filtered dataset with full dataset
  
  meta<-data.frame(sample_data(filt_VST))
  meta$sample<-row.names(meta)
  meta$sample_type<-gsub("sewage_sludge","sludge",meta$sample_type)
  meta$sample_type<-gsub("Vermicompost","vermicompost",meta$sample_type)
  
  bray_bact<-ordinate(filt_VST,method="PCoA", "bray")
  bray_bactD<-data.frame(bray_bact$vectors)%>%mutate(sample=row.names(bray_bact$vectors))
  bray_bactD<-left_join(bray_bactD,meta)
  bray_bactD$sample_type<-factor(bray_bactD$sample_type,levels=c("sludge","vermicompost"))
  bray_bactD$time<-factor(bray_bactD$time,levels=c(0,3,13))
  
  jacc_bact<-ordinate(filt_VST,method="PCoA", "jaccard", binary=TRUE)
  jacc_bactD<-data.frame(jacc_bact$vectors)%>%mutate(sample=row.names(jacc_bact$vectors))
  jacc_bactD<-left_join(jacc_bactD,meta)
  jacc_bactD$sample_type<-factor(jacc_bactD$sample_type,levels=c("sludge","vermicompost"))
  jacc_bactD$time<-factor(jacc_bactD$time,levels=c(0,3,13))
  
  unifrac_bact<-ordinate(filt_VST,method="PCoA", "unifrac")
  unifrac_bactD<-data.frame(unifrac_bact$vectors)%>%mutate(sample=row.names(unifrac_bact$vectors))
  unifrac_bactD<-left_join(unifrac_bactD,meta)
  unifrac_bactD$sample_type<-factor(unifrac_bactD$sample_type,levels=c("sludge","vermicompost"))
  unifrac_bactD$time<-factor(unifrac_bactD$time,levels=c(0,3,13))
  
  wunifrac_bact<-ordinate(filt_VST,method="PCoA", "wunifrac")
  wunifrac_bactD<-data.frame(wunifrac_bact$vectors)%>%mutate(sample=row.names(wunifrac_bact$vectors))
  wunifrac_bactD<-left_join(wunifrac_bactD,meta)
  wunifrac_bactD$sample_type<-factor(wunifrac_bactD$sample_type,levels=c("sludge","vermicompost"))
  wunifrac_bactD$time<-factor(wunifrac_bactD$time,levels=c(0,3,13))
  
  
  
  wrap_plots(
    ggplot(bray_bactD, aes(x=Axis.1,y=Axis.2,color=time,fill=time,shape=sample_type))+geom_point(size=5)+
      ylab(paste("PCoA 2 (",round(100*bray_bact$values$Relative_eig[2],digits=2),"%)"))+
      xlab(paste("PCoA 1 (",round(100*bray_bact$values$Relative_eig[1],digits=2),"%)"))+
      scale_shape_manual(values=c(21,22))+ ggtitle("PCoA Bray-Curtis bacteria")+
      theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank()),
    
    ggplot(jacc_bactD, aes(x=Axis.1,y=Axis.2,color=time,fill=time,shape=sample_type))+geom_point(size=5)+
      ylab(paste("PCoA 2 (",round(100*jacc_bact$values$Relative_eig[2],digits=2),"%)"))+
      xlab(paste("PCoA 1 (",round(100*jacc_bact$values$Relative_eig[1],digits=2),"%)"))+
      scale_shape_manual(values=c(21,22))+ ggtitle("PCoA Jaccard bacteria")+
      theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank()),
    
    ggplot(unifrac_bactD, aes(x=Axis.1,y=Axis.2,color=time,fill=time,shape=sample_type))+geom_point(size=5)+
      ylab(paste("PCoA 2 (",round(100*unifrac_bact$values$Relative_eig[2],digits=2),"%)"))+
      xlab(paste("PCoA 1 (",round(100*unifrac_bact$values$Relative_eig[1],digits=2),"%)"))+
      scale_shape_manual(values=c(21,22))+ ggtitle("PCoA unweighted UniFrac bacteria")+
      theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank()),
    
    ggplot(wunifrac_bactD, aes(x=Axis.1,y=Axis.2,color=time,fill=time,shape=sample_type))+geom_point(size=5)+
      ylab(paste("PCoA 2 (",round(100*wunifrac_bact$values$Relative_eig[2],digits=2),"%)"))+
      xlab(paste("PCoA 1 (",round(100*wunifrac_bact$values$Relative_eig[1],digits=2),"%)"))+
      scale_shape_manual(values=c(21,22))+ ggtitle("PCoA weighted UniFrac bacteria")+
      theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank()),ncol=2)+ plot_annotation(tag_levels = 'A', tag_suffix = ')')
  
 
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
  
  
  d_uni <- phyloseq::distance(filt_VST, method = "unifrac")
  bd_uni <- vegan::betadisper(d_uni,sample_data(filt_VST)$comb)
  anova(bd_uni)
  TukeyHSD(bd_uni)
  vegan::permutest(bd_uni, permutations = 999)
  
  
  d_wuni <- phyloseq::distance(filt_VST, method = "wunifrac")
  bd_wuni <- vegan::betadisper(d_wuni,sample_data(filt_VST)$comb)
  anova(bd_wuni)
  TukeyHSD(bd_wuni)
  vegan::permutest(bd_wuni, permutations = 999)
  
  
   # adonis tests 
  
  knitr::kable(bind_rows(data.frame(vegan::adonis2(phyloseq::distance(filt_VST,method="bray")~sample_data(filt_VST)$comb)%>%
                                      mutate(distance="Bray-Curtis")),
                         data.frame(vegan::adonis2(phyloseq::distance(filt_VST,method="jaccard",binary="TRUE")~sample_data(filt_VST)$comb)%>%
                                      mutate(distance="Jaccard")),
                         data.frame(vegan::adonis2(phyloseq::distance(filt_VST,method="unifrac")~sample_data(filt_VST)$comb)%>%
                                      mutate(distance="unweighted UniFrac")),
                         data.frame(vegan::adonis2(phyloseq::distance(filt_VST,method="unifrac")~sample_data(filt_VST)$comb)%>%
                                      mutate(distance="weighted UniFrac")))%>%
                 na.omit()%>%remove_rownames()%>%
                 relocate(distance))
  
  
  # make unique 16S alpha object
  alpha_bact <- alphadiv %>%
    mutate(
      comb = factor(
        comb,
        levels = c("sludge_0", "sludge_13", "vermicompost_13")
      ),
      plot1 = factor(
        comb,
        levels = c("sludge_0", "sludge_13", "vermicompost_13"),
        labels = c("S0", "S13", "V13")
      )
    )
  
  bact_theme <- list(
    geom_boxplot(aes(fill = plot1),
                 outlier.colour = "black",
                 outlier.size = 1,
                 alpha = 0.7),
    geom_jitter(aes(color = plot1),
                size = 1,
                shape = 1,
                width = 0.2),
    theme_bw(),
    theme(
      axis.text.x = element_text(angle = 0),
      legend.position = "none",
      axis.title.x = element_blank()
    )
  )
  
  
  #high res
  

  bact_observed <- ggplot(alpha_bact, aes(x = plot1, y = Observed)) +
    labs(title = "A. Richness",
         x = "",
         y = "Observed ASVs") +
    bact_theme +
    scale_x_discrete(labels = function(x) gsub("_", " ", x))
  
  bact_shannon <- ggplot(alpha_bact, aes(x = plot1, y = Shannon)) +
    labs(title = "B. Diversity",
         x = "",
         y = "Shannon Index") +
    bact_theme +
    scale_x_discrete(labels = function(x) gsub("_", " ", x))
  
  bray_pcoa_bact <- ggplot(
    bray_bactD,
    aes(x = Axis.1, y = Axis.2,
        color = time,
        shape = sample_type)
  ) +
    geom_point(size = 4) +
    xlab(paste0("PCoA 1 (",
                round(100 * bray_bact$values$Relative_eig[1], 2),
                "%)")) +
    ylab(paste0("PCoA 2 (",
                round(100 * bray_bact$values$Relative_eig[2], 2),
                "%)")) +
    scale_shape_manual(values = c(16, 17)) +
    ggtitle("C. Bray-Curtis") +
    theme_bw() 
  
  jaccard_pcoa_bact <- ggplot(
    jacc_bactD,
    aes(x = Axis.1, y = Axis.2,
        color = time,
        shape = sample_type)
  ) +
    geom_point(size = 4) +
    xlab(paste0("PCoA 1 (",
                round(100 * jacc_bact$values$Relative_eig[1], 2),
                "%)")) +
    ylab(paste0("PCoA 2 (",
                round(100 * jacc_bact$values$Relative_eig[2], 2),
                "%)")) +
    scale_shape_manual(values = c(16, 17)) +
    ggtitle("D. Jaccard") +
    theme_bw() 
  
  bact_panel <- plot_grid(
    bact_observed,
    bact_shannon,
    bray_pcoa_bact,
    jaccard_pcoa_bact,
    ncol = 2,
    align = "hv"
  )
  
  ggsave(
    "Figure4_Bacterial_Alpha_Beta_Diversity.tiff",
    plot = bact_panel,
    width = 10,
    height = 8,
    units = "in",
    dpi = 600,
    compression = "lzw"
  )

  
  # adonis pairwise
  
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
  
  knitr::kable(pairwise_adonis2(phyloseq::distance(filt_VST,method="unifrac"), factor(sample_data(filt_VST)$comb)))
  
  knitr::kable(pairwise_adonis2(phyloseq::distance(filt_VST,method="wunifrac"), factor(sample_data(filt_VST)$comb)))
  
  
  #############################################################################
  #############################################################################
  ################### picrust2 ################################################
  #############################################################################
  #############################################################################
  ##### this was already done to run picrust2
  ##### otus<-data.frame(cbind(seqs=taxa_names(bacteriasRAREF),t(otu_table(bacteriasRAREF))))
  ##### write.table(otus, "bacterias.txt",quote=F,sep="\t",row.names=FALSE)
  ##### Biostrings::writeXStringSet(refseq(bacteriasRAREF),"bacterias.fasta",format="fasta",width=max(Biostrings::width(refseq(bacteriasRAREF))))
  
  ##### rm(otus)
  
  ##### picrust2_pipeline.py -s bacterias.fasta -i bacterias.txt -o picrust2_output -p 20 --verbose --per_sequence_contrib
  ##### picrust2_pipeline.py -s bacterias.fasta -i bacterias.txt -o picrust2_outputCONTRI -p 20 --verbose --per_sequence_contrib --stratified
  
  
  #### control for picrust2 running efficiency
  ### this file is already in data_16S.RData
  ### NSTI<-data.frame(data.table::fread(file.choose()))  ### weighted_nsti.tsv.gz
  mean(NSTI$weighted_NSTI)  
  ### 0.04813548 - That is an excellent result for a PICRUSt2 analysis. A mean Weighted NSTI (Nearest Sequenced Taxon Index) of 0.048 indicates high confidence in your functional predictions.
  sd(NSTI$weighted_NSTI)/sqrt(length(NSTI$weighted_NSTI)) 
  ## 0.001036548 - The Standard Error (SE) of 0.001 indicates that your functional predictions are not just accurate on average, but are also highly consistent across all your samples.
  
  
  ### this file is already in data_16S.RData
  ### picrust2<-data.frame(data.table::fread(file.choose()))  ### pred_metagenome_unstrat.tsv.gz in folder picrust2_output
  
  picrust2$function.<-gsub("ko:","",picrust2$function.)
  picrust2a<-picrust2%>%dplyr::rename(kos = 1)
  rownames(picrust2a)<-picrust2a$kos
  picrust2a$kos<-NULL
  colnames(picrust2a)
  
  kos2 <- pivot_longer(picrust2, cols= VCM176:"VCM235", names_to = "sample", values_to="abundance")
  
  library(KEGGREST)
  
  
  pathwaysX <- keggList("pathway")
  pathwaysX<-data.frame(pathwaysX)
  pathwaysX$path<-rownames(pathwaysX)
  rownames(pathwaysX)<-NULL
  pathwaysX$path <-gsub("map", "ko", pathwaysX$path)
  
  ################### pick some pathways used by us in other manuscripts formely
  ########## please explore data for more relevant pathways, KOs.....
  aa<-length(keggLink("ko", "ko01230"))
  aminoacids<-data.frame(pathway=rep("Biosynthesis of amino acids",length(aa)),function.=keggLink("ko", "ko01230"))
  aminoacids$function.<-gsub("ko:","",aminoacids$function.)
  
  bis<-length(keggLink("ko", "ko00363"))
  Bispheno_degr<-data.frame(pathway=rep("Bisphenol degradation",length(aa)),function.=keggLink("ko", "ko00363"))
  Bispheno_degr$function.<-gsub("ko:","",Bispheno_degr$function.)
  
  Fu<-length(keggLink("ko", "ko00365"))
  Furfural_degr<-data.frame(pathway=rep("Furfural degradation",length(aa)),function.=keggLink("ko", "ko00365"))
  Furfural_degr$function.<-gsub("ko:","",Furfural_degr$function.)
  
  #############################################
  ############################################## KOs 
  ##############################################
  
  ## nitrogen cycle
  nitr_fix<-c("K02586","K02591","K02588","K00531","K00536")
  denitr_nitra_nitri<-c("K00370","K00376","K00371","K00374","K02567","K02568","K00368","K15864","K04561","K02305","K15877")
  dismi_nitra_red<-c("K00370","K00371","K00374","K02567","K02568","K00362","K00363","K03385","K15876")
  nitrification<-c("K10944","K10945","K10946","K10535","K00370","K00371")
  assi_nitra_red<-c("K00367","K10534","K00372","K00360","K00366","K17877")
  
  nitrogen <- c(nitr_fix,denitr_nitra_nitri,dismi_nitra_red,nitrification,assi_nitra_red)
  rm(nitr_fix,denitr_nitra_nitri,dismi_nitra_red,nitrification,assi_nitra_red)
  
  ## cellulose metabolism
  #cellulose_metab<-c("K00104","K00134","K00428","K00429","K00430","K00432","K00433","K01044","K01048","K01176","K01179","K01181","K01182","K01187","K01188","K01190","K01191","K01192",
  #"K01193","K01194","K01195","K01198","K01199","K01206","K01209","K01212","K01218","K01222","K01223","K01224","K01225","K01226","K01232","K01236","K02759","K02760","K02761","K03386",
  #"K03781","K03782","K03862","K03863","K03927","K03928","K05349","K05350","K05989","K07405","K07406","K07407","K11065","K12111","K12112","K12308")
  #cello_oligosaccharides<-c("K00134","K01193","K01194","K01226","K01232","K01236","K02759","K02760","K02761","K05989")
  #cellobiose<-c("K01182","K01187","K01188","K01199","K01222","K01223","K01225","K05349","K05350")
  #hemicellulose<-c("K01048","K01176","K01179","K01181","K01190","K01191","K01192","K01195","K01198","K01206","K01209","K01212","K01218","K01224","K03927","K03928")
  #lignin<-c("K00104","K00428","K00429","K00430","K00432","K00433","K03386","K03781","K03782","K03862","K03863","K11065")				
  
  #cellulose_metabolism <- c(cellulose_metab, cello_oligosaccharides, cellobiose,hemicellulose,lignin)
  
  
  #Antibiotic synthesis
  Cycloserine<-c("K19741","K19723","K19726","K19725","K19724","K19727")
  Bacilysin<-c("K19546","K19547","K19550","K19549","K19548","K13037")
  Terpentecin<-c("K19835","K19834")
  Pentalenolactone<-c("K12250","K15907","K18056","K17747","K18091","K18057","K17476")
  Penicillin<-c("K12743","K04126","K10852")
  Cephamycin_C<-c("K12743","K04126","K04127","K12744","K12745","K04128","K18062","K18063")
  Carbapenem<-c("K18317","K18316","K18315")
  Nocardicin_A<-c("K19102","K19103","K05375","K19104","K19105","K19106")
  clavulanic_acid<-c("K12673","K12674","K12675","K12676","K12677")
  tylosin<-c("K15988","K15989","K15990","K15992","K15991","K15993","K15994","K15995","K15996")
  Erythromycin<-c("K10817","K14366","K14367","K14368","K15997","K14370","K14369") 
  Oleandomycin<-c("K16007","K16008","K16009","K13320","K16010")
  Pikromycin<-c("K16000","K16001","K16002","K16003","K16004","K16005","K16006")  
  Avermectin<-c("K14371","K14372","K14373","K14374","K14375")
  Dihydrokalafungin<-c("K05556","K14626","K14627","K14628","K14629","K14630","K14631","K14632")
  tetracycline<-c("K14251","K14252","K14253","K14254","K14255","K14256","K21301")
  Chlortetracycline<-c("K14251","K14252","K14253","K14254","K14255","K14256","K21301","K14257","K21297")
  Mithramycin<-c("K15959","K15960","K15961","K15963","K15964","K15965","K15966","K15967")
  Tetracenomycin<-c("K15968","K15969","K15886","K15970","K15971")
  Rebeccamycin<-c("K14266","K19884","K19885","K19886","K19887","K19888")
  Pyrrolnitrin<-c("K14266","K19981","K14257","K19982")
  Staurosporine<-c("K20075","K20076","K20077","K20078","K20079","K20080","K20081","K20082")
  Violacein<-c("K20086","K20087","K20088","K20089","K20090")
  Validamycin_A<-c("K19969","K20431","K20432","K20433","K20434","K20435","K20436","K20437","K20438")
  Maduropeptin<-c("K21183","K21181","K21182","K21188","K16431","K21184","K21185","K21189","K21190")
  Kedarcidin_1<-c("K21221","K21222","K21223","K21224","K21225")
  Kedarcidin_2<-c("K21183","K21227","K21228","K16431","K21185")
  Calicheamicin_1<-c("K21254","K21255","K21256","K21257","K21258")
  Calicheamicin<-c("K21254","K21255","K21256","K21257","K21258","K21259","K21260","K21261","K21262","K21263")
  Pyocyanine<-c("K13063","K20261","K06998","K20260","K20262","K21103","K20940")
  Streptomycin<-c("K00844","K12407","K00845","K01835","K15778","K01858","K01092","K00010","K05957","K04339","K04340","K00973","K01710","K01790","K00067","K04341","K04342","K12570")
  
  antibioticos<-c(Cycloserine,Bacilysin,Terpentecin,Pentalenolactone,Penicillin,Cephamycin_C,Carbapenem,Nocardicin_A,
                  clavulanic_acid,tylosin,Erythromycin,Oleandomycin,Pikromycin, Avermectin,Dihydrokalafungin,tetracycline,
                  Chlortetracycline,Mithramycin,Tetracenomycin,Rebeccamycin,Pyrrolnitrin,Staurosporine,Violacein,
                  Validamycin_A,Maduropeptin,Kedarcidin_1,Kedarcidin_2,Calicheamicin_1,Calicheamicin,Pyocyanine,Streptomycin)
  rm(Cycloserine,Bacilysin,Terpentecin,Pentalenolactone,Penicillin,Cephamycin_C,Carbapenem,Nocardicin_A,
     clavulanic_acid,tylosin,Erythromycin,Oleandomycin,Pikromycin, Avermectin,Dihydrokalafungin,tetracycline,
     Chlortetracycline,Mithramycin,Tetracenomycin,Rebeccamycin,Pyrrolnitrin,Staurosporine,Violacein,
     Validamycin_A,Maduropeptin,Kedarcidin_1,Kedarcidin_2,Calicheamicin_1,Calicheamicin,Pyocyanine,Streptomycin)
  
  ## plant hormones
  giberellin<-c("K04125","K04124","K12919")  
  etileno<-c("K00789","K20772","K01762","K05933")
  acidoabsicico<-c("K15746","K15747","K09838","K14594","K09840","K09841","K09842")
  acidosalicilico<-c("K14579","K14580","K14578","K14581","K14582","K14583","K14584","K14585","K00152")
  auxina<-c("K18848","K11816","K01426","K03397","K13692","K01501","K11817","K00128","K00149","K14085")
  brasilonido<-c("K12640","K15639","K12640")
  zeatincitoquinina<-c("K10760","K10717","K00279","K13492","K13493","K13494","K00791","K13495")
  
  plant_horm<-c(giberellin,etileno,acidoabsicico,acidosalicilico,auxina,brasilonido,zeatincitoquinina)
  rm(giberellin,etileno,acidoabsicico,acidosalicilico,auxina,brasilonido,zeatincitoquinina)
  
  
  ################ antiobiotic resistence
  
  ################
  beta_Lactamase_Resistance<-unique(c("K18698","K18699","K18767","K18797","K19097","K19317","K18796","K18768","K18970",
                                      "K19316","K22346","K18795","K19218","K19217","K18794","K19318","K18971","K18793","K19319","K19320","K19321","K19322",
                                      "K18972","K21266","K18973","K19211","K18791","K18792","K18976","K19210","K19212","K18790","K19098","K19209","K19213",
                                      "K21276","K21277","K22331","K22332","K22333","K22334","K22335","K22351","K22352","K19095","K19096","K19100","K19101",
                                      "K19214","K19215","K20319","K20320","K18782","K18781","K18780","K19099","K19216"))
  tetracicline_Resistance<-unique(c("K08151","K08168","K18214","K18215","K18218","K18216","K18217","K19542","K18233","K18220","K18221"))
  Aminoglycoside_Resistance<-unique(c("K17840","K03395","K19275","K19276","K19277","K00662","K18815","K19278","K18816","K19301","K00663","K19883",
                                      "K19313","K19063","K19314","K19273","K17881","K00984","K17882","K19544","K05593","K19279","K17910","K19883","K19272","K19300","K19299",
                                      "K19274","K19543","K19315","K00897","K10673","K18817","K12570","K04343","K17880","K18844","K18845","K18846"))
  Macrolide_Lincosamide_Streptogramin_Resistance<-unique(c("K00561","K14336","K15632","K18230","K18231","K19349","K19350","K18232",
                                                           "K19541","K08217","K18833","K08160","K06880","K18235","K19545","K18236","K18234","K21251","K06979"))
  phenicol_Resistance<-unique(c("K18552","K18552","K18552","K18552","K18553","K18553","K18553","K18553","K19646","K19646","K07552",
                                "K19271","K00638","K00638","K00638","K00638","K00638","K00638","K18554","K15632"))
  Sulfonamide_Resistance<-unique(c("K18974","K18824","K18825"))
  Trimethoprim_Resistance<-unique(c("K18589","K19643","K18590","K18589","K19644","K18589","K18590","K18591","K19645"))
  Quinolone_Resistance<-unique(c("K08167","K18555"))
  Rifamycin_Resistance<-unique(c("K19062","K21288","K22579","K21267"))
  Fosfomycin_Resistance<-unique(c("K21253","K21264","K21265","K11210","K21252"))
  
  resistencias <-unique(c(beta_Lactamase_Resistance,tetracicline_Resistance,Aminoglycoside_Resistance,Macrolide_Lincosamide_Streptogramin_Resistance,phenicol_Resistance,
                          Sulfonamide_Resistance,Trimethoprim_Resistance,Quinolone_Resistance,Rifamycin_Resistance,Fosfomycin_Resistance))
  rm(beta_Lactamase_Resistance,tetracicline_Resistance,Aminoglycoside_Resistance,Macrolide_Lincosamide_Streptogramin_Resistance,phenicol_Resistance,
     Sulfonamide_Resistance,Trimethoprim_Resistance,Quinolone_Resistance,Rifamycin_Resistance,Fosfomycin_Resistance)
  
  
  nitrogeno <- data.frame(pathway=rep("Nitrogen metabolism", length((nitrogen))), function.=nitrogen)
  hormonas <- data.frame(pathway=rep("Plant hormone synthesis", length((plant_horm))), function.=plant_horm)
  resist <- data.frame(pathway=rep("Antibiotic resistance", length((resistencias))), function.=resistencias)
  antibiot <- data.frame(pathway=rep("Antibiotic synthesis", length((antibioticos))), function.=antibioticos)
  
  tabla_troncha <- rbind(aminoacids, Bispheno_degr,Furfural_degr,nitrogeno, hormonas, resist, antibiot)
  
  juntis <- inner_join(kos2, tabla_troncha, join_by(function.))
  
  juntis <- left_join(juntis,meta) ## meta comes from beta diversity analysis
  juntisDEF <- juntis %>% dplyr::select(abundance,pathway,sample_type,time)
  juntisDEF$sample_type<-factor(juntisDEF$sample_type,levels=c("sludge","vermicompost"))
  juntisDEF$time<-factor(juntisDEF$time,levels=c(0,3,13))
  
  
  juntisDEF$comb <- factor(
    with(juntisDEF, paste(sample_type,time, sep = "_")),
    levels = c("sludge_0","sludge_13","vermicompost_13"))
  
  # Join KO abundances with selected functional categories
  juntis <- inner_join(
    kos2,
    tabla_troncha,
    join_by(function.)
  )
  
  # Add metadata explicitly by sample ID
  juntis <- left_join(
    juntis,
    meta,
    by = "sample"
  )
  

  #plots - V3 is excluded
  juntisDEF <- juntis %>%
    dplyr::select(
      abundance,
      pathway,
      sample_type,
      time
    ) %>%
    dplyr::filter(
      !is.na(sample_type),
      !is.na(time),
      !(sample_type == "vermicompost" & time == 3)
    ) %>%
    dplyr::mutate(
      sample_type = factor(
        sample_type,
        levels = c(
          "sludge",
          "vermicompost"
        )
      ),
      time = factor(
        as.character(time),
        levels = c(
          "0",
          "13"
        )
      ),
      comb = interaction(
        sample_type,
        time,
        sep = "_",
        drop = TRUE
      )
    ) %>%
    droplevels()

  ggplot(
    juntisDEF,
    aes(
      x = comb,
      y = abundance,
      color = comb,
      fill = comb
    )
  ) +
    stat_summary(
      fun = mean,
      geom = "bar",
      position = position_dodge2(
        width = 0.9,
        preserve = "single"
      )
    ) +
    stat_summary(
      fun.data = mean_se,
      geom = "errorbar",
      width = 0.2,
      position = position_dodge(
        width = 0.9
      )
    ) +
    ylab("Gene abundance (counts)") +
    guides(
      x = legendry::guide_axis_nested()
    ) +
    theme(
      legend.position = "none",
      axis.title.x = element_blank()
    ) +
    facet_wrap(
      ~ pathway,
      scales = "free"
    )
  
  letters_df <- juntisDEF %>%
    group_by(
      pathway,
      comb
    ) %>%
    summarise(
      y = max(
        abundance,
        na.rm = TRUE
      ) * 1.10,
      .groups = "drop"
    )

  
  #high res
  
  juntisDEF_plot1 <- juntisDEF %>%
    mutate(
      sample_type = gsub("_", " ", sample_type),
      group = interaction(sample_type, time),
      group = factor(
        group,
        levels = c(
          "sludge.0",
          "sludge.13",
          "vermicompost.3",
          "vermicompost.13"
        )
      )
    ) %>%
    filter(
      !pathway %in% c(
        "Plant hormone synthesis",
        "Bisphenol degradation"
      )
    )
  
  gene_pathway_barplot <- ggplot(juntisDEF_plot1, aes(
    x = group,
    y = abundance,
    color = group,
    fill = group
  )) +
    stat_summary(
      fun = mean,
      geom = "bar",
      position = position_dodge2(width = 0.9, preserve = "single")
    ) +
    stat_summary(
      fun.data = mean_se,
      geom = "errorbar",
      width = 0.2,
      position = position_dodge(width = 0.9)
    ) +
    labs(
      x = NULL,
      y = "Gene abundance (counts)"
    ) +
    guides(x = legendry::guide_axis_nested()) +
    facet_wrap(~ pathway, scales = "free_y") +
    theme_bw() +
    theme(
      legend.position = "none",
      axis.title.x = element_blank(),
      axis.title.y = element_text(size = 12),
      axis.text.y = element_text(size = 10),
      strip.background = element_rect(fill = "white", color = "black"),
      strip.text = element_text(size = 10),
      plot.title = element_text(size = 14, hjust = 0.5)
    )
  
  gene_pathway_barplot
  
  ggsave(
    "Figure7_Gene_Abundance_Pathways.tiff",
    plot = gene_pathway_barplot,
    width = 12,
    height = 8,
    units = "in",
    dpi = 600,
    compression = "lzw"
  )
  

  
  ####################### STATISTICS
  ## due to unbalanced design use univariate test
  # Levene Test for each pathway
  levene_results <- juntisDEF %>%
    group_by(pathway) %>%
    levene_test(abundance ~ comb)
  
  # Nice Assumptions (rempsyc) loop
  # We use map to handle the lm objects within each group
  assumptions_results <- juntisDEF %>%
    split(.$pathway) %>% 
    map_dfr(~{
      model <- lm(abundance ~ comb, data = .x)
      rempsyc::nice_assumptions(model) %>%
        mutate(pathway = unique(.x$pathway))
    }) %>%
    relocate(pathway)
  
  knitr::kable(levene_results, caption = "Levene Test per Pathway")
  
  knitr::kable(assumptions_results, caption = "Model Assumptions per Pathway")
  
  
  #### given fails on ANOVA assumptions use non-parametric test
  
  pathway_kruskal <- juntisDEF %>%
    group_by(pathway) %>%
    group_modify(~ {
      # Run Kruskal test for abundance in this specific pathway
      res <- .x %>% kruskal_test(abundance ~ comb)
      return(res)
    })
  
  knitr::kable(pathway_kruskal, caption = "Kruskal-Wallis results per Pathway")
  
  
  x########## post hoc comparisons just compost vs vermicompost within each variety
  # Define the indices
  indices_paths <- unique(juntisDEF$pathway)
  
  juntisDEF <- juntisDEF %>%
    mutate(group = interaction(time, sample_type, sep = "_"))
  
  # 2. Define your specific pairs of interest
  # Ensure these match your actual group levels exactly
  my_comparisons <- list(
    c("13_sludge", "0_sludge"),
    c("13_vermicompost", "0_sludge"),
    c("13_sludge", "13_vermicompost")
  )
  
  posthoc_pathways <- juntisDEF %>%
    group_by(pathway) %>%
    group_modify(~ {
      .x %>%
        wilcox_test(abundance ~ group, 
                    comparisons = my_comparisons,
                    p.adjust.method = "fdr")
    }) %>%
    # Clean up the output
    relocate(pathway, group1, group2, p, p.adj)
  
  knitr::kable(posthoc_pathways, caption = "Within-Grape Post-hoc Comparisons (Wilcoxon test)")
  
  write.xlsx(posthoc_pathways, "Pathway_Posthoc_Comparisons_16s_4_2.xlsx", overwrite = TRUE)
  
  
  ## alpha and beta-diversity from PICRUST2
  
  picrust2_physeq<-phyloseq(otu_table(as.matrix(picrust2a),taxa_are_rows=TRUE),sample_data(sample_data(bacterias)))
  picrust2_physeq<-filter_taxa(picrust2_physeq, function(x) sum(x) > 0, TRUE) ### remove kos with 0 across all samples
  head(otu_table(picrust2_physeq))
  head(sample_data(picrust2_physeq))
  
  
  ########################## alpha diversity PICRUST2
  alphadiv_PICRUST2 <- estimate_alfadiv_parallel(picrust2_physeq, b = 100, medidas = c("Observed", "InvSimpson"), ncores = 5)
  alphadiv_PICRUST2$sample_type<-gsub("sewage_sludge","sludge",alphadiv_PICRUST2$sample_type)
  alphadiv_PICRUST2$sample_type<-gsub("Vermicompost","vermicompost",alphadiv_PICRUST2$sample_type)
  alphadiv_PICRUST2$sample_type<-factor(alphadiv_PICRUST2$sample_type,levels=c("sludge","vermicompost"))
  alphadiv_PICRUST2$time<-factor(alphadiv_PICRUST2$time,levels=c(0,3,13))
  
  alphadiv_PICRUST2$comb <- factor(
    with(alphadiv_PICRUST2, paste(sample_type,time, sep = "_")),
    levels = c("sludge_0","sludge_13","vermicompost_13"))
  
  # bar plots
  
  ggplot(alphadiv_PICRUST2,aes(x=interaction(sample_type,time), y=Observed,color=interaction(sample_type,time),
                               fill=interaction(sample_type,time))) +
    stat_summary(fun = mean, geom = "bar",position = position_dodge2(width = 0.9,preserve="single")) + 
    stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2,position = position_dodge(width = 0.9))+
    ylab("Observed bacterial richness")+
    guides(x = legendry::guide_axis_nested())+
    theme(legend.position = "none",axis.title.x=element_blank())
  
  ggplot(alphadiv_PICRUST2,aes(x=interaction(sample_type,time), y=InvSimpson,color=interaction(sample_type,time),
                               fill=interaction(sample_type,time))) +
    stat_summary(fun = mean, geom = "bar",position = position_dodge2(width = 0.9,preserve="single")) + 
    stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2,position = position_dodge(width = 0.9))+
    ylab("Bacterial diversity (inverse Simpson index)")+
    guides(x = legendry::guide_axis_nested())+
    theme(legend.position = "none",axis.title.x=element_blank())
  
  # box plots
  
  ggplot(alphadiv_PICRUST2, aes(x = interaction(sample_type, time), y = Observed, 
                                color = interaction(sample_type, time), 
                                fill = interaction(sample_type, time))) +
    # Use geom_boxplot instead of stat_summary
    geom_boxplot(alpha = 0.5, outlier.shape = NA) + 
    # Optional: add points to show individual samples
    geom_jitter(width = 0.2, alpha = 0.7) +
    ylab("Observed bacterial richness") +
    guides(x = legendry::guide_axis_nested()) +
    theme_bw() + # Adding a clean theme
    theme(legend.position = "none", axis.title.x = element_blank())
  
  ggplot(alphadiv_PICRUST2, aes(x = interaction(sample_type, time), y = InvSimpson, 
                                color = interaction(sample_type, time), 
                                fill = interaction(sample_type, time))) +
    # Use geom_boxplot instead of stat_summary
    geom_boxplot(alpha = 0.5, outlier.shape = NA) + 
    # Optional: add points to show individual samples
    geom_jitter(width = 0.2, alpha = 0.7) +
    ylab("Bacterial diversity (inverse Simpson index)") +
    guides(x = legendry::guide_axis_nested()) +
    theme_bw() +
    theme(legend.position = "none", axis.title.x = element_blank())
  
  ####################### STATISTICS
  ## due to unbalanced design use univariate test
  knitr::kable(bind_rows(
    alphadiv_PICRUST2%>%levene_test(Observed ~ comb),
    alphadiv_PICRUST2%>%levene_test(InvSimpson ~ comb))%>%
      mutate(variable=c("Observed","InvSimpson")),
    caption = "Levene test for  Homogeneity of Variances")
  
  
  knitr::kable(bind_rows(
    rempsyc::nice_assumptions(lm(Observed ~ comb,alphadiv_PICRUST2)),
    rempsyc::nice_assumptions(lm(InvSimpson ~ comb,alphadiv_PICRUST2))),
    caption = "Other model assumptions")
  
  #### given fails on ANOVA assumptions use non-parametric test
  
  knitr::kable(bind_rows(
    data.frame(alphadiv_PICRUST2%>%kruskal_test(Observed~comb)),
    data.frame(alphadiv_PICRUST2%>%kruskal_test(InvSimpson~comb)))%>%
      mutate(variable=c("Observed","InvSimpson"))%>%
      relocate(variable),caption = "Kruskal-Wallis test alpha diversity picrust2")
  
  
  ########## post hoc comparisons just compost vs vermicompost within each variety
  # Define the indices
  indices_bacteria_picrust <- c("Observed", "InvSimpson")
  
  alphadiv_PICRUST2 <- alphadiv_PICRUST2 %>%
    mutate(group = interaction(time, sample_type, sep = "_"))
  
  # 2. Define your specific pairs of interest
  # Ensure these match your actual group levels exactly
  my_comparisons <- list(
    c("13_sludge", "0_sludge"),
    c("13_vermicompost", "0_sludge"),
    c("13_sludge", "13_vermicompost")
  )
  
  posthoc_results_picrust2 <- indices_bacteria_picrust %>%
    map_df(~{
      alphadiv_PICRUST2 %>%
        wilcox_test(as.formula(paste(.x, "~ group")), 
                    comparisons = my_comparisons,
                    p.adjust.method = "fdr") %>% # Using FDR for multiple testing
        mutate(variable = .x)
    }) %>%
    relocate(variable, group1, group2, p, p.adj)
  
  
  knitr::kable(posthoc_results_picrust2, caption = "Within-Grape Post-hoc Comparisons (Wilcoxon test)")
  
  
  ########################## beta diversity PICRUST2
  
  metaP<-data.frame(sample_data(picrust2_physeq))
  metaP$sample<-row.names(metaP)
  metaP$sample_type<-gsub("sewage_sludge","sludge",metaP$sample_type)
  metaP$sample_type<-gsub("Vermicompost","vermicompost",metaP$sample_type)
  metaP$comb <- factor(
    with(metaP, paste(sample_type,time, sep = "_")),
    levels = c("sludge_0","sludge_13","vermicompost_13"))
  
  sample_data(picrust2_physeq)<-metaP
  
  bray_picrust<-ordinate(picrust2_physeq,method="PCoA", "bray")
  bray_picrustD<-data.frame(bray_bact$vectors)%>%mutate(sample=row.names(bray_bact$vectors))
  bray_picrustD<-left_join(bray_picrustD,metaP)
  bray_picrustD$sample_type<-factor(bray_picrustD$sample_type,levels=c("sludge","vermicompost"))
  bray_picrustD$time<-factor(bray_picrustD$time,levels=c(0,3,13))
  
  jacc_picrust<-ordinate(picrust2_physeq,method="PCoA", "jaccard", binary=TRUE)
  jacc_picrustD<-data.frame(jacc_picrust$vectors)%>%mutate(sample=row.names(jacc_picrust$vectors))
  jacc_picrustD<-left_join(jacc_picrustD,metaP)
  jacc_picrustD$sample_type<-factor(jacc_picrustD$sample_type,levels=c("sludge","vermicompost"))
  jacc_picrustD$time<-factor(jacc_picrustD$time,levels=c(0,3,13))
  
  wrap_plots(
    ggplot(bray_picrustD, aes(x=Axis.1,y=Axis.2,color=time,fill=time,shape=sample_type))+geom_point(size=5)+
      ylab(paste("PCoA 2 (",round(100*bray_picrust$values$Relative_eig[2],digits=2),"%)"))+
      xlab(paste("PCoA 1 (",round(100*bray_picrust$values$Relative_eig[1],digits=2),"%)"))+
      scale_shape_manual(values=c(21,22))+ ggtitle("PCoA Bray-Curtis picrust")+
      theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank()),
    
    ggplot(jacc_picrustD, aes(x=Axis.1,y=Axis.2,color=time,fill=time,shape=sample_type))+geom_point(size=5)+
      ylab(paste("PCoA 2 (",round(100*jacc_picrust$values$Relative_eig[2],digits=2),"%)"))+
      xlab(paste("PCoA 1 (",round(100*jacc_picrust$values$Relative_eig[1],digits=2),"%)"))+
      scale_shape_manual(values=c(21,22))+ ggtitle("PCoA Jaccard picrust")+
      theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank()),ncol=2)+ plot_annotation(tag_levels = 'A', tag_suffix = ')')
  
  
  knitr::kable(bind_rows(data.frame(vegan::adonis2(phyloseq::distance(picrust2_physeq,method="bray")~sample_data(picrust2_physeq)$comb)%>%
                                      mutate(distance="Bray-Curtis")),
                         data.frame(vegan::adonis2(phyloseq::distance(picrust2_physeq,method="jaccard",binary="TRUE")~sample_data(picrust2_physeq)$comb)%>%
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
  knitr::kable(pairwise_adonis2(phyloseq::distance(picrust2_physeq,method="bray"), factor(sample_data(picrust2_physeq)$comb)))
  
  knitr::kable(pairwise_adonis2(phyloseq::distance(picrust2_physeq,method="jaccard",binary="TRUE"), factor(sample_data(picrust2_physeq)$comb)))
  
  
  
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
               into = c("type", "age"x), 
               sep = "_(?=[0-9]+$)", 
               remove = FALSE)
    tmp$sample_table$type<-gsub("Vermicompost","vermicompost",tmp$sample_table$type)		   
    tmp$sample_table$type<-factor(tmp$sample_table$type,levels=c("sewage_sludge","vermicompost"))
    tmp$sample_table$age<-factor(tmp$sample_table$age,levels=c(0,3,13))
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
    
    reactoresDES_X<-phyloseq_to_deseq2(a,~comb)
    geoMeans_reactoresDES_X<-apply(counts(reactoresDES_X), 1, gm_mean)
    reactoresDES_X = estimateSizeFactors(reactoresDES_X,type = "poscount", geoMeans = geoMeans_reactoresDES_X)
    reactoresDES_X<-DESeq(reactoresDES_X, test="Wald", fitType="parametric",parallel=F) ### en linux parallel=T
    
    ###  Fresh sewage sludge vs 3 months vermicompost
    ini_vs_ver3mon<-results(reactoresDES_X,cooksCutoff = FALSE, contrast=c("comb","vermicompost3","sludge0")) ### positive logfold change indicate increase in vermicompost 3 months over initial sewage sludge
    ini_vs_ver3mon<-data.frame(as(ini_vs_ver3mon, "data.frame"), as(tax_table(a)[rownames(ini_vs_ver3mon), ], "matrix"))
    ini_vs_ver3mon$term<-rep("Fresh sewage sludge vs 3 months vermicompost",length(rownames(ini_vs_ver3mon)))
    ini_vs_ver3mon$ASV<-row.names(ini_vs_ver3mon)
    
    ###  3 months vermicomposte vs 13 months vermicompost
    ver3mon_vs_ver13mon<-results(reactoresDES_X,cooksCutoff = FALSE, contrast=c("comb","vermicompost3","vermicompost13")) ### positive logfold change indicate increase in vermicompost 3 months over vermicompost 13
    ver3mon_vs_ver13mon<-data.frame(as(ver3mon_vs_ver13mon, "data.frame"), as(tax_table(a)[rownames(ver3mon_vs_ver13mon), ], "matrix"))
    ver3mon_vs_ver13mon$term<-rep("3 months vermicompost vs 13 months vermicompost",length(rownames(ver3mon_vs_ver13mon)))
    ver3mon_vs_ver13mon$ASV<-row.names(ver3mon_vs_ver13mon)
    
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
    
    
    lrt_ASV<-data.frame(rbind(ini_vs_ver3mon,ver3mon_vs_ver13mon,ver13mon_vs_sludge13mon,
                              ini_vs_ver13mon,ini_vs_slud13mon))
    #### results_table
    lrt_ASV$padjustOK<-p.adjust(lrt_ASV$pvalue,method="BH")
    lrt_ASVSIGNF<-lrt_ASV[which(lrt_ASV$padjustOK < alpha), ]
    lrt_ASVSIGNF$term<-factor(lrt_ASVSIGNF$term)
    return(list(results=lrt_ASVSIGNF,fullresults=lrt_ASV))}
  
  funcionDeseq2 <- function(a) {
    
    sample_data(a)$comb <- paste0(
      sample_data(a)$sample_type,
      sample_data(a)$time
    )
    
    sample_data(a)$comb <- factor(
      sample_data(a)$comb,
      levels = c(
        "sludge0",
        "sludge13",
        "vermicompost13"
      )
    )
    
    reactoresDES_X <- phyloseq_to_deseq2(
      a,
      ~ comb
    )
    
    reactoresDES_X <- estimateSizeFactors(
      reactoresDES_X,
      type = "poscounts"
    )
    
    reactoresDES_X <- DESeq(reactoresDES_X)
    
    # Available coefficients can be checked with:
    # resultsNames(reactoresDES_X)
    
    # V13 versus S13
    ver13mon_vs_sludge13mon <- results(
      reactoresDES_X,
      contrast = c(
        "comb",
        "vermicompost13",
        "sludge13"
      ),
      alpha = 0.05
    )
    
    ver13mon_vs_sludge13mon <- as.data.frame(
      ver13mon_vs_sludge13mon
    ) %>%
      rownames_to_column("ASV") %>%
      mutate(term = "V13 vs S13")
    
    # V13 versus initial sludge
    ini_vs_ver13mon <- results(
      reactoresDES_X,
      contrast = c(
        "comb",
        "vermicompost13",
        "sludge0"
      ),
      alpha = 0.05
    )
    
    ini_vs_ver13mon <- as.data.frame(
      ini_vs_ver13mon
    ) %>%
      rownames_to_column("ASV") %>%
      mutate(term = "V13 vs S0")
    
    # S13 versus initial sludge
    ini_vs_slud13mon <- results(
      reactoresDES_X,
      contrast = c(
        "comb",
        "sludge13",
        "sludge0"
      ),
      alpha = 0.05
    )
    
    ini_vs_slud13mon <- as.data.frame(
      ini_vs_slud13mon
    ) %>%
      rownames_to_column("ASV") %>%
      mutate(term = "S13 vs S0")
    
    lrt_ASV <- bind_rows(
      ver13mon_vs_sludge13mon,
      ini_vs_ver13mon,
      ini_vs_slud13mon
    )
    
    lrt_ASV$padjustOK <- ifelse(
      is.na(lrt_ASV$padj),
      1,
      lrt_ASV$padj
    )
    
    taxonomy <- data.frame(
      tax_table(a)
    ) %>%
      rownames_to_column("ASV")
    
    lrt_ASV <- left_join(
      lrt_ASV,
      taxonomy,
      by = "ASV"
    )
    
    return(
      list(
        results = lrt_ASV,
        fullresults = lrt_ASV,
        dds = reactoresDES_X
      )
    )
  }
  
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
  
  Library
  /analysis_without_V3.R
  
  
  ###############################################
  #### this scripts were used to process data of manuscript
  #### Effect of Earthworm Digestion on Abundance, Composition and Diversity of 
  #### Bacterial Pathogens in Sewage Sludge from Wastewater Treatment Plants 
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
  library(ape)
  library(nlme)
  library(parallel)
  library(picante)
  
  set.seed(100)
  
  theme_set(theme_bw()+theme(panel.grid.major = element_blank(),panel.grid.minor=element_blank(),
                             plot.title = element_text(color="black", size=16),axis.title.x = element_text(color="black", size=16),
                             axis.title.y = element_text(color="black", size=16),
                             axis.text = element_text(colour = "black", size = 14)))
  
  
  
  # check files and functions 
  # this already loads all the funcrtions 
  ls()
  
  #########################################################
  #########################################################
  ################### datasets ############################
  #########################################################
  #########################################################
  
  #Save bacterias as RDS file 
  #saveRDS(bacterias, "phyloseq_16S.rds")
  
  ### modify dataset
  sample_data(bacterias)$time<-sample_data(bacterias)$Age_of_sample
  sample_data(bacterias)$time<-gsub("3_months","3",sample_data(bacterias)$time)
  sample_data(bacterias)$time<-gsub("13_months","13",sample_data(bacterias)$time)
  sample_data(bacterias)$time<-gsub("initial_sludge","0",sample_data(bacterias)$time)
  
  # Reviewer-requested exclusion: remove the 3-month vermicompost (V3) group
  bacterias <- prune_samples(
    !(sample_data(bacterias)$sample_type == "Vermicompost" &
        sample_data(bacterias)$time == "3"),
    bacterias
  )
  bacterias <- prune_taxa(taxa_sums(bacterias) > 0, bacterias)
  
  # make sure all variable are OK
  sample_data(bacterias)
  
  head(otu_table(bacterias))
  head(sample_data(bacterias))
  head(tax_table(bacterias))
  head(refseq(bacterias))
  
  min(taxa_sums(bacterias))
  # 2 : no singletons (ASVs with only 1 sequence)
  
  ############################################################################################
  ############################################################################################
  ######################### rarefaction curves ############################################### 
  ############################################################################################
  ############################################################################################
  
  sample_data(bacterias)$treatment<-paste(sample_data(bacterias)$sample_type, sample_data(bacterias)$Age_of_sample,sep=" ")
  ggrare(bacterias, step = 1000, color = "treatment", se = FALSE)+ylab("ASV richness")+xlab("Sequences")
  
  #### Supplementary_Figure.pdf
  
  
  ###########################################################################
  ###########################################################################
  ############# taxonomic composition of bacterial communities ##############
  ###########################################################################
  ###########################################################################
  
  
  ## Bar plots of abundances
  
  tmp <- data.frame(tax_table(bacterias))%>%mutate_all(~ ifelse(. == "unclassified", "__", .))
  
  for(i in 1:nrow(tmp)){
    if(any(grepl("__$", tmp[i, ]))){
      matchall <- grep("__$", tmp[i, ])
      tmp[i, matchall] <- paste0(tmp[i, matchall], "unclassified ", gsub(".__", "", tmp[i, matchall[1] - 1]))
    }
  }
  tmp <- tmp%>%mutate_all(~ gsub("__unclassified", "unclas.", .))
  # then reassign tmp to the raw table
  tax_table(bacterias) <- as.matrix(tmp)
  
  
  rm(tmp)
  
  relabund_bacterias<-composicion_function(bacterias,20) ### 20 is the number of phyla, genera to plot
  
  relabund_bacterias$phyla+ggtitle("Most abundant bacterial phyla")
  ##### top 20 most abundant bacterial phyla
  
  relabund_bacterias$genera+ggtitle("Most abundant bacterial genera")
  ##### top 20 most abundant bacterial genera
  
  #high res
  
  f1 <- relabund_bacterias$phyla +
    ggtitle("Top 20 Most Abundant Bacterial Phyla") +
    scale_x_discrete(labels = function(x) gsub("_", " ", x)) +
    theme_bw() +
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10),
      legend.text = element_text(size = 10),
      legend.title = element_text(size = 11)
    )
  
  ggsave(
    "Figure1_Top20_Bacterial_Phyla.tiff",
    plot = f1,
    width = 8,
    height = 6,
    units = "in",
    dpi = 600,
    compression = "lzw"
  )
  
  f2 <- relabund_bacterias$genera +
    ggtitle("Top 20 Most Abundant Bacterial Genera") +
    scale_x_discrete(labels = function(x) gsub("_", " ", x)) +
    theme_bw() +
    theme(
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10),
      legend.text = element_text(size = 10),
      legend.title = element_text(size = 11)
    )
  
  ggsave(
    "Figure2_Top20_Bacterial_Genera.tiff",
    plot = f2,
    width = 8,
    height = 6,
    units = "in",
    dpi = 600,
    compression = "lzw"
  )
  
  
  combined_plot_f1 <- plot_grid(
    relabund_bacterias$phyla +
      ggtitle("A. Top 20 Most Abundant Bacterial Phyla"),
    
    relabund_bacterias$genera +
      ggtitle("B. Top 20 Most Abundant Bacterial Genera"),
    
    ncol = 2,
    align = "h"
  )
  
  ggsave(
    "Figure1_Phyla_Genera.tiff",
    plot = combined_plot,
    width = 14,
    height = 8,
    units = "in",
    dpi = 600,
    compression = "lzw"
  )
  
  
  
  # create taxon tables
  
  # option 1 - phyla
  table1<-psmelt(transform_sample_counts(tax_glom(bacterias,"Phylum"), function(x) x*100 / sum(x)))
  
  table1<-table1%>%group_by(sample_type,Age_of_sample,Phylum)%>%summarize(mean=mean(Abundance),n=n(),sd=sd(Abundance),SE=sd/sqrt(n))%>%
    mutate(relabund=paste0(round(mean,digits=3), " ± ", round(SE,digits=3)))%>%
    dplyr::select(sample_type,Age_of_sample,Phylum,relabund)
  table1$sample_type<-gsub("Vermicompost","vermicompost",table1$sample_type)
  table1<-table1%>%pivot_wider(names_from = sample_type, values_from = relabund)
  
  require(openxlsx)
  
  table1X <- createWorkbook()
  addWorksheet(table1X, "Table1")
  writeData(table1X, sheet = "Table1", as_tibble(table1))
  saveWorkbook(table1X, "Table1_16s_4_2.xlsx", overwrite = TRUE)
  
  # option 2 - phyla
  table1<-psmelt(transform_sample_counts(tax_glom(bacterias,"Phylum"), function(x) x*100 / sum(x)))
  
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
  saveWorkbook(table1X, "Table1v2_16S_4_2.xlsx", overwrite = TRUE)
  
  # option 2 - genus
  table1<-psmelt(transform_sample_counts(tax_glom(bacterias,"Genus"), function(x) x*100 / sum(x)))
  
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
  saveWorkbook(table1X, "Table1_v3_16s_4_2.xlsx", overwrite = TRUE)
  
  
  #########################################################
  #########################################################
  ############# UPSET PLOT as NICE VENN DIAGRAM ###########
  #########################################################
  #########################################################
  
  {### another way of looking at how experimental treatments 
    ### share more or less bacterial ASVs
    
    # rarefy data for plots - this data is already in RDAta file
    # bacteriasRAREF1<-rarefy_even_depth(bacterias, sample.size = min(sample_sums(bacterias)),replace=FALSE, rngseed=T)
    # bacteriasRAREF1 
    # min(sample_sums(otu_table(bacteriasRAREF1)))
    min(sample_sums(otu_table(bacteriasRAREF))) #25198
    
    sample_data(bacteriasRAREF)$sample_type<-gsub("sewage_sludge","sludge",sample_data(bacteriasRAREF)$sample_type)
    sample_data(bacteriasRAREF)$sample_type<-gsub("Vermicompost","vermicompost",sample_data(bacteriasRAREF)$sample_type)
    sample_data(bacteriasRAREF)$sample_type<-factor(sample_data(bacteriasRAREF)$sample_type,levels=c("sludge","vermicompost"))
    sample_data(bacteriasRAREF)$time<-sample_data(bacteriasRAREF)$Age_of_sample
    sample_data(bacteriasRAREF)$time<-gsub("3_months","3",sample_data(bacteriasRAREF)$time)
    sample_data(bacteriasRAREF)$time<-gsub("13_months","13",sample_data(bacteriasRAREF)$time)
    sample_data(bacteriasRAREF)$time<-gsub("initial_sludge","0",sample_data(bacteriasRAREF)$time)
    
    # Apply the same V3 exclusion to the pre-rarefied object
    bacteriasRAREF <- prune_samples(
      !(sample_data(bacteriasRAREF)$sample_type == "vermicompost" &
          sample_data(bacteriasRAREF)$time == "3"),
      bacteriasRAREF
    )
    bacteriasRAREF <- prune_taxa(taxa_sums(bacteriasRAREF) > 0, bacteriasRAREF)
    sample_data(bacteriasRAREF)$time<-factor(sample_data(bacteriasRAREF)$time,levels=c(0,3,13))
    
    tmp<-data.frame(sample_data(bacteriasRAREF))
    tmp <- tmp %>%
      mutate(group = interaction(time, sample_type, sep = "_"))
    sample_data(bacteriasRAREF)<-tmp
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
    
    ps <- bacteriasRAREF
    
    # Extract OTU table
    otu <- otu_table(ps)
    
    # Convert to presence/absence
    otu_pa <- otu
    otu_pa.Data <- (otu_pa@.Data > 0) * 1
    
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
      filter(group %in% groups_of_interest) %>%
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
    
  }
  
  ##### just to clarify
  ##### 1. Set Size = The "Grand Total"
  ##### 
  ##### The green bar for 13_vermicompost represents the total number of unique taxa found
  ##### in that group, regardless of whether they appear in other groups or not.
  ##### 
  ##### In our plot, this value is ~2,800. This means there are 2,800 taxa present in 13_vermicompost in total.
  ##### 
  ##### 2. Intersection Size = Specific "Buckets"
  ##### 
  ##### The blue vertical bars represent specific intersections (combinations).
  ##### 
  ##### Look at the first blue bar (1,514). If you look down at the red dots,
  ##### you will see a single dot for 13_vermicompost.
  ##### 
  ##### This number (1,514) represents the exclusive taxa—those found only in 13_vermicompost and in no other group.
  rm(taxa_list,taxa_cols,otu,meta,ps_pa,otu_pa,
     groups_of_interest,my_comparisons)
  
  
  ###########################################################################
  ###########################################################################
  ##################### differential abundance tests ########################
  ###########################################################################
  ###########################################################################
  
  prevalence_funcion(bacterias,0.05) ## lost 47% ASVs that comprise ~0.86% sequences
  prevalence_funcion(bacterias,0.1) ## lost 63% ASVs that comprise ~1.95% sequences
  
  bacterias_filt<-prevalence_funcion(bacterias,0.1) ## here I choose 0.1 you can choose other filtering levels
  bacterias_filt<-bacterias_filt$physeq
  
  filt_filos<-tax_glom(bacterias_filt,"Phylum")
  filt_generos<-tax_glom(bacterias_filt,"Genus")
  
  library(DESeq2)
  
  #################################### MODIFY funcionDeseq2 ACCRODING TO EXP DESING
  
  #  run funcionDeseq2 for ASVs, phyla and genera
  deseq_filt_ASVs<-funcionDeseq2(bacterias_filt)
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
  
  saveWorkbook(Supplementary_Tables, "Supplementary_Tables_16s_8_12.xlsx", overwrite = TRUE)
  
  # plots - ignore next lines until HBP section
  
  gut.deseq2.plotDESC<-deseq_filt_ASVs$results%>%group_by(term)%>%arrange(log2FoldChange)%>%
    filter(log2FoldChange < 0 & padjustOK < 0.05)%>% slice_head(n = 6)
  gut.deseq2.plotINC<-deseq_filt_ASVs$results%>%group_by(term)%>%arrange(desc(log2FoldChange))%>%
    filter(log2FoldChange > 0 & padjustOK < 0.05)%>% slice_head(n = 6)
  
  gut.deseq2.plot<-bind_rows(gut.deseq2.plotDESC,gut.deseq2.plotINC)
  
  gut.deseq2.plot <- gut.deseq2.plot %>%
    mutate(across(
      c(Class, Order, Family, Genus, Species, Species.1), 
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
  
  gutdeseqplot <- ggplot(gut.deseq2.plot, aes(y = species_label, x = log2FoldChange, color = term, size = baseMean)) +
    geom_point() +
    scale_color_manual(values = pal_jco("default")(length(unique(gut.deseq2.plot$term))))  +
    scale_size_continuous(range = c(5, 10)) +
    xlab("Log2 fold change") +
    ylab("Bacterial ASVs most affected by vermicomposting") +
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
  dim(gut.deseq2.plot1) #48 17
  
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
    ylab("Bacterial genera most affected by vermicomposting") +
    theme(
      axis.text.y = element_text(size = 12),
      legend.title = element_text(size = 12),
      legend.text = element_text(size = 10)
    ) +
    labs(size = "Abundance (baseMean)", color = "Vermicomposting process")
  
  print(gutdeseqplot1)  #### colorear y trabajar en Corel
  
  gutdeseqplot+gutdeseqplot1+plot_annotation(tag_levels = 'A')
  
  
  
  #########################################################
  #########################################################
  ############ HUMAN BACTERIAL PATHOGENs ##################
  #########################################################
  #########################################################
  
  ### prepare a taxonomy with genus and species to cross with pathogen list
  
  taxa<-data.frame(tax_table(bacterias))
  taxa <- taxa %>%
    mutate(across(
      c(Class, Order, Family, Genus, Species, Species.1), 
      ~ str_replace(., "^unclas\\..*", "unclassified")
    ))
  
  
  taxa <- taxa%>%mutate(HBPs=paste(Genus, Species.1,sep=" "))%>%
    mutate(HBPs=ifelse(HBPs == "unclassified unclassified","unclassified",HBPs))
  
  tax_table(bacterias)<-as.matrix(taxa)
  
  ### tax_reportOK<-readRDS(file.choose()) ### tax_reportOK.rds 
  ### tax_reportOK is already in data_16S.RData
  
  ## do an intersect with tax_table(bacterias)[,9] and tax_reportOK$preferred_name
  ## comment HBPs that are established/putative and they relabunds 
  ## and whether they pass the prevalence filtering step to enter in DESeq2
  
  length(intersect(tax_table(bacterias)[,9],tax_reportOK$preferred_name))
  #### 29 HBPs
  HBPs_taxa<-intersect(tax_table(bacterias)[,9],tax_reportOK$preferred_name)
  HBPs <- subset_taxa(bacterias, HBPs %in% HBPs_taxa)
  
  HBPs_glom<-tax_glom(HBPs,"HBPs")
  
  HBPs_glom_melted<-psmelt(HBPs_glom)
  
  # funcionDeseq2 of HBP
  library(DESeq2)
  HBPs_deseq<-funcionDeseq2(HBPs) ### using ASVs
  HBPs_glom_deseq<-funcionDeseq2(HBPs_glom) ### using HBP taxonomy, i.e. colapsing ASV into each HBP which is more intuitive
  
  unloadNamespace("DESeq2")
  
  require(openxlsx)
  
  Supplementary_Table_HPB <- createWorkbook()
  
  addWorksheet(Supplementary_Table_HPB, "Supplementary_Table_HPBs")
  addWorksheet(Supplementary_Table_HPB, "Supplementary_Table_HPBs2")
  
  writeData(Supplementary_Table_HPB, sheet = "Supplementary_Table_HPBs", as_tibble(HBPs_deseq$fullresults))
  writeData(Supplementary_Table_HPB, sheet = "Supplementary_Table_HPBs2", as_tibble(HBPs_glom_deseq$fullresults))
  
  saveWorkbook(Supplementary_Table_HPB, "Supplementary_Table_HPBs_16s_8_12.xlsx", overwrite = TRUE)
  
  # FIGURE HBPs WITHOUT ASVs
  
  HBPs_glom_melted<-HBPs_glom_melted %>%
    left_join(
      tax_reportOK %>% dplyr::select(preferred_name, status),
      by = c("HBPs" = "preferred_name")
    )
  
  
  HBPs_glom_melted<-HBPs_glom_melted%>%mutate(toplot=paste(Phylum,HBPs,sep=" "))
  
  HBPs_glom_melted_toplot<-HBPs_glom_melted%>%group_by(toplot,sample_type,time)%>%summarize(Abundance=mean(Abundance))
  
  HBPs_glom_melted_toplot$sample_type<-gsub("sewage_sludge","sludge",HBPs_glom_melted_toplot$sample_type)
  HBPs_glom_melted_toplot$sample_type<-gsub("Vermicompost","vermicompost",HBPs_glom_melted_toplot$sample_type)
  HBPs_glom_melted_toplot$sample_type<-factor(HBPs_glom_melted_toplot$sample_type,levels=c("sludge","vermicompost"))
  HBPs_glom_melted_toplot$time<-factor(HBPs_glom_melted_toplot$time,levels=c(0,3,13))
  
  HBPs_glom_melted_toplot <- HBPs_glom_melted_toplot %>%
    mutate(Abundance2 = ifelse(Abundance == 0, NA, Abundance))
  
  hbpheatmap <- ggplot(HBPs_glom_melted_toplot, aes(x = sample_type, y = toplot, fill = log1p(Abundance2))) +
    geom_tile(color = "white") +
    scale_fill_viridis_c(
      option = "C",
      name = "log(Abundance + 1)",
      limits = c(0, 5.5),
      oob = scales::squish,
      na.value = "grey90"
    ) +
    facet_nested(~ sample_type + time, space = "free_x", scales = "free_x") +
    xlab(NULL) +
    ylab("Human bacterial pathogens") +
    theme_minimal() +
    theme(
      axis.text.y = ggtext::element_markdown(size = 12),  # <- enables bold in labels
      strip.background = element_rect(fill = "gray90", color = "black"),
      strip.text = element_text(face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.title = element_text(size = 12),
      legend.text = element_text(size = 10)
    )
  
  ggsave(
    "Figure3_Human_Bacterial_Pathogens_Heatmap.tiff",
    plot = hbpheatmap,
    width = 10,
    height = 7,
    units = "in",
    dpi = 600,
    compression = "lzw"
  )
  
  # FIGURE HBPs WITH ASVs
  
  HBPs_data<-psmelt(HBPs)
  HBPs_data<-HBPs_data %>%
    left_join(
      tax_reportOK %>% dplyr::select(preferred_name, status),
      by = c("HBPs" = "preferred_name")
    )		
  
  HBPs_data<-HBPs_data%>%mutate(toplot=paste(Phylum,HBPs,OTU,sep=" "))
  
  HBPs_data_toplot<-HBPs_data%>%group_by(toplot,sample_type,time)%>%summarize(Abundance=mean(Abundance))
  HBPs_data_toplot$sample_type<-gsub("sewage_sludge","sludge",HBPs_data_toplot$sample_type)
  HBPs_data_toplot$sample_type<-gsub("Vermicompost","vermicompost",HBPs_data_toplot$sample_type)
  HBPs_data_toplot$sample_type<-factor(HBPs_data_toplot$sample_type,levels=c("sludge","vermicompost"))
  HBPs_data_toplot$time<-factor(HBPs_data_toplot$time,levels=c(0,3,13))
  HBPs_data_toplot <- HBPs_data_toplot %>%
    mutate(Abundance2 = ifelse(Abundance == 0, NA, Abundance))
  
  ggplot(HBPs_data_toplot, aes(x = sample_type, y = toplot, fill = log1p(Abundance2))) +
    geom_tile(color = "white") +
    scale_fill_viridis_c(
      option = "C",
      name = "log(Abundance + 1)",
      limits = c(0, 5.5),
      oob = scales::squish,
      na.value = "grey90"
    ) +
    facet_nested(~ sample_type + time, space = "free_x", scales = "free_x") +
    xlab("Vermicomposting process") +
    ylab("Human bacterial pathogens") +
    theme_minimal() +
    theme(
      axis.text.y = ggtext::element_markdown(size = 12),  # <- enables bold in labels
      strip.background = element_rect(fill = "gray90", color = "black"),
      strip.text = element_text(face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.title = element_text(size = 12),
      legend.text = element_text(size = 10)
    )
  

  
  ###########################################################################
  ###########################################################################
  ############## alpha & beta-dive of bacterial communities #################
  ###########################################################################
  ###########################################################################
  
  ########################## alpha diversity
  #if (!requireNamespace("remotes", quietly=TRUE))
  #  install.packages("remotes")
  #remotes::install_github("yiluheihei/microbiomeMarker")
  
  library(microbiomeMarker)
  
  alphadiv <- estimate_alfadiv_parallel(bacterias, b = 100, medidas = c("Observed", "InvSimpson", "Shannon", "FaithPD"), ncores = 5)
  
  alphadiv$sample_type<-gsub("sewage_sludge","sludge",alphadiv$sample_type)
  alphadiv$sample_type<-gsub("Vermicompost","vermicompost",alphadiv$sample_type)
  alphadiv$sample_type<-factor(alphadiv$sample_type,levels=c("sludge","vermicompost"))
  alphadiv$time<-factor(alphadiv$time,levels=c(0,3,13))
  
  alphadiv$comb <- factor(
    with(alphadiv, paste(sample_type,time, sep = "_")),
    levels = c("sludge_0","sludge_13","vermicompost_13"))
  
  # bar plots
  
  ggplot(alphadiv,aes(x=interaction(sample_type,time), y=Observed,color=interaction(sample_type,time),
                      fill=interaction(sample_type,time))) +
    stat_summary(fun = mean, geom = "bar",position = position_dodge2(width = 0.9,preserve="single")) + 
    stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2,position = position_dodge(width = 0.9))+
    ylab("Observed bacterial richness")+
    guides(x = legendry::guide_axis_nested())+
    theme(legend.position = "none",axis.title.x=element_blank())
  
  ggplot(alphadiv,aes(x=interaction(sample_type,time), y=InvSimpson,color=interaction(sample_type,time),
                      fill=interaction(sample_type,time))) +
    stat_summary(fun = mean, geom = "bar",position = position_dodge2(width = 0.9,preserve="single")) + 
    stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2,position = position_dodge(width = 0.9))+
    ylab("Bacterial diversity (inverse Simpson index)")+
    guides(x = legendry::guide_axis_nested())+
    theme(legend.position = "none",axis.title.x=element_blank())
  
  ggplot(alphadiv,aes(x=interaction(sample_type,time), y=FaithPD,color=interaction(sample_type,time),
                      fill=interaction(sample_type,time))) +
    stat_summary(fun = mean, geom = "bar",position = position_dodge2(width = 0.9,preserve="single")) + 
    stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2,position = position_dodge(width = 0.9))+
    ylab("Bacterial phylogenetic diversity (Faith index)")+
    guides(x = legendry::guide_axis_nested())+
    theme(legend.position = "none",axis.title.x=element_blank())
  
  # box plots
  library(cowplot)
  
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
    panel_border(colour = "black", size = 0.75),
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
  
  faith <- ggplot(alphadiv, aes(x = plot1, y = FaithPD)) +
    labs(title = "Phylogenetic Diversity", x = "", y = "Faith's PD") +
    myTheme
  
  library(cowplot)
  plot_grid(observed, shan, invsimp, faith, ncol = 2, nrow = 2)
  
  
  #high res
  
  library(cowplot)
  
  observed <- ggplot(alphadiv, aes(x = plot1, y = Observed)) +
    labs(title = "A. OTU Richness",
         x = "",
         y = "Observed ASVs") +
    myTheme
  
  shan <- ggplot(alphadiv, aes(x = plot1, y = Shannon)) +
    labs(title = "B. Shannon Diversity",
         x = "",
         y = "Shannon Index") +
    myTheme
  
  invsimp <- ggplot(alphadiv, aes(x = plot1, y = InvSimpson)) +
    labs(title = "C. Inverse Simpson Diversity",
         x = "",
         y = "Inverse Simpson Index") +
    myTheme
  
  faith <- ggplot(alphadiv, aes(x = plot1, y = FaithPD)) +
    labs(title = "D. Phylogenetic Diversity",
         x = "",
         y = "Faith's PD") +
    myTheme
  
  alpha_div_plot <- plot_grid(
    observed, shan,
    invsimp, faith,
    ncol = 2,
    align = "hv"
  )
  
  ggsave(
    "Figure2_AlphaDiversity.tiff",
    plot = alpha_div_plot,
    width = 10,
    height = 8,
    units = "in",
    dpi = 600,
    compression = "lzw"
  )
  
  alpha_div_plot
  
  # table of alpha-diversity
  
  table1 <- alphadiv %>%
    dplyr::select(sample_type, Age_of_sample, Observed, Shannon, InvSimpson, FaithPD) %>%
    pivot_longer(cols = c(Observed, Shannon, InvSimpson, FaithPD), 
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
  saveWorkbook(table1X, "Table1_AlphaDiversity_16s_4_2.xlsx", overwrite = TRUE)
  
  # STATISTICS alpha-diversity
  
  ## due to unbalanced design use univariate test
  knitr::kable(bind_rows(
    alphadiv%>%levene_test(Observed ~ comb),
    alphadiv%>%levene_test(InvSimpson ~ comb),
    alphadiv%>%levene_test(FaithPD ~ comb))%>%
      mutate(variable=c("Observed","InvSimpson","FaithPD")),
    caption = "Levene test for  Homogeneity of Variances")
  
  knitr::kable(bind_rows(
    rempsyc::nice_assumptions(lm(Observed ~ comb,alphadiv)),
    rempsyc::nice_assumptions(lm(InvSimpson ~ comb,alphadiv)),
    rempsyc::nice_assumptions(lm(FaithPD ~ comb,alphadiv))),
    caption = "Other model assumptions")
  
  
  #### given fails on ANOVA assumptions use non-parametric test
  
  knitr::kable(bind_rows(
    data.frame(alphadiv%>%kruskal_test(Observed~comb)),
    data.frame(alphadiv%>%kruskal_test(InvSimpson~comb)),
    data.frame(alphadiv%>%kruskal_test(FaithPD~comb)))%>%
      mutate(variable=c("Observed","InvSimpson","FaithPD"))%>%
      relocate(variable),caption = "Kruskal-Wallis test alpha diversity bacteria")
  
  ########## post hoc comparisons just compost vs vermicompost within each variety
  # Define the indices
  indices_bacteria <- c("Observed", "InvSimpson","FaithPD")
  
  alphadiv <- alphadiv %>%
    mutate(group = interaction(time, sample_type, sep = "_"))
  
  # 2. Define your specific pairs of interest
  # Ensure these match your actual group levels exactly
  my_comparisons <- list(
    c("13_sludge", "0_sludge"),
    c("13_vermicompost", "0_sludge"),
    c("13_sludge", "13_vermicompost")
  )
  
  posthoc_results_bacteria <- indices_bacteria %>%
    map_df(~{
      alphadiv %>%
        wilcox_test(as.formula(paste(.x, "~ group")), 
                    comparisons = my_comparisons,
                    p.adjust.method = "fdr") %>% # Using FDR for multiple testing
        mutate(variable = .x)
    }) %>%
    relocate(variable, group1, group2, p, p.adj)
  
  knitr::kable(posthoc_results_bacteria, caption = "Within-Grape Post-hoc Comparisons (Wilcoxon test)")
  
  # combine box plots and stats
  
  library(ggpubr)
  
  # 1. Define comparisons
  my_comparisons <- list( 
    c("sludge_0", "sludge_13"), 
    c("sludge_0", "vermicompost_13"), 
    c("sludge_13", "vermicompost_13")
  )
  
  # Define the shorthand labels
  short_labels <- c("S0", "S13", "V13")
  
  # 2. Observed Richness
  obs_plot <- ggplot(alphadiv, aes(factor(comb), Observed)) +
    geom_boxplot(aes(fill = factor(comb)), outlier.colour = "black", outlier.size = 0.5) + 
    geom_jitter(size = 0.5, shape = 1, width = 0.2) +
    panel_border(colour = "black", size = 0.5) + 
    scale_x_discrete(labels = short_labels) + # Add labels here
    ggtitle("Observed Richness") + labs(y = "ASV Count", x = "") +
    stat_compare_means(comparisons = my_comparisons, label = "p.signif", exact = FALSE) +
    theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))
  
  # 3. Shannon Diversity
  shan_plot <- ggplot(alphadiv, aes(factor(comb), Shannon)) +
    geom_boxplot(aes(fill = factor(comb)), outlier.colour = "black", outlier.size = 0.5) + 
    geom_jitter(size = 0.5, shape = 1, width = 0.2) +
    panel_border(colour = "black", size = 0.5) + 
    scale_x_discrete(labels = short_labels) + # Add labels here
    ggtitle("Shannon Diversity") + labs(y = "Index Score", x = "") +
    stat_compare_means(comparisons = my_comparisons, label = "p.signif", exact = FALSE) +
    theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))
  
  # 4. Inverse Simpson
  inv_plot <- ggplot(alphadiv, aes(factor(comb), InvSimpson)) +
    geom_boxplot(aes(fill = factor(comb)), outlier.colour = "black", outlier.size = 0.5) + 
    geom_jitter(size = 0.5, shape = 1, width = 0.2) +
    panel_border(colour = "black", size = 0.5) + 
    scale_x_discrete(labels = short_labels) + # Add labels here
    ggtitle("InvSimpson Diversity") + labs(y = "Index Score", x = "") +
    stat_compare_means(comparisons = my_comparisons, label = "p.signif", exact = FALSE) +
    theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))
  
  # 5. Faith's Phylogenetic Diversity
  faith_plot <- ggplot(alphadiv, aes(factor(comb), FaithPD)) +
    geom_boxplot(aes(fill = factor(comb)), outlier.colour = "black", outlier.size = 0.5) + 
    geom_jitter(size = 0.5, shape = 1, width = 0.2) +
    panel_border(colour = "black", size = 0.5) + 
    scale_x_discrete(labels = short_labels) + # Add labels here
    ggtitle("Phylogenetic Diversity") + labs(y = "Faith's PD", x = "") +
    stat_compare_means(comparisons = my_comparisons, label = "p.signif", exact = FALSE) +
    theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))
  
  # 6. Combine all plots
  plot_grid(obs_plot, shan_plot, inv_plot, faith_plot, ncol = 2, nrow = 2, align = "hv")
  
][########################## beta diversity
  ### transformations VST
  
  filt_VST<-vst_trans(bacterias_filt)
  filt_VST<-vst_trans(bacterias) ### you can compare filtered dataset with full dataset
  
  meta<-data.frame(sample_data(filt_VST))
  meta$sample<-row.names(meta)
  meta$sample_type<-gsub("sewage_sludge","sludge",meta$sample_type)
  meta$sample_type<-gsub("Vermicompost","vermicompost",meta$sample_type)
  
  bray_bact<-ordinate(filt_VST,method="PCoA", "bray")
  bray_bactD<-data.frame(bray_bact$vectors)%>%mutate(sample=row.names(bray_bact$vectors))
  bray_bactD<-left_join(bray_bactD,meta)
  bray_bactD$sample_type<-factor(bray_bactD$sample_type,levels=c("sludge","vermicompost"))
  bray_bactD$time<-factor(bray_bactD$time,levels=c(0,3,13))
  
  jacc_bact<-ordinate(filt_VST,method="PCoA", "jaccard", binary=TRUE)
  jacc_bactD<-data.frame(jacc_bact$vectors)%>%mutate(sample=row.names(jacc_bact$vectors))
  jacc_bactD<-left_join(jacc_bactD,meta)
  jacc_bactD$sample_type<-factor(jacc_bactD$sample_type,levels=c("sludge","vermicompost"))
  jacc_bactD$time<-factor(jacc_bactD$time,levels=c(0,3,13))
  
  unifrac_bact<-ordinate(filt_VST,method="PCoA", "unifrac")
  unifrac_bactD<-data.frame(unifrac_bact$vectors)%>%mutate(sample=row.names(unifrac_bact$vectors))
  unifrac_bactD<-left_join(unifrac_bactD,meta)
  unifrac_bactD$sample_type<-factor(unifrac_bactD$sample_type,levels=c("sludge","vermicompost"))
  unifrac_bactD$time<-factor(unifrac_bactD$time,levels=c(0,3,13))
  
  wunifrac_bact<-ordinate(filt_VST,method="PCoA", "wunifrac")
  wunifrac_bactD<-data.frame(wunifrac_bact$vectors)%>%mutate(sample=row.names(wunifrac_bact$vectors))
  wunifrac_bactD<-left_join(wunifrac_bactD,meta)
  wunifrac_bactD$sample_type<-factor(wunifrac_bactD$sample_type,levels=c("sludge","vermicompost"))
  wunifrac_bactD$time<-factor(wunifrac_bactD$time,levels=c(0,3,13))
  
  
  
  wrap_plots(
    ggplot(bray_bactD, aes(x=Axis.1,y=Axis.2,color=time,fill=time,shape=sample_type))+geom_point(size=5)+
      ylab(paste("PCoA 2 (",round(100*bray_bact$values$Relative_eig[2],digits=2),"%)"))+
      xlab(paste("PCoA 1 (",round(100*bray_bact$values$Relative_eig[1],digits=2),"%)"))+
      scale_shape_manual(values=c(21,22))+ ggtitle("PCoA Bray-Curtis bacteria")+
      theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank()),
    
    ggplot(jacc_bactD, aes(x=Axis.1,y=Axis.2,color=time,fill=time,shape=sample_type))+geom_point(size=5)+
      ylab(paste("PCoA 2 (",round(100*jacc_bact$values$Relative_eig[2],digits=2),"%)"))+
      xlab(paste("PCoA 1 (",round(100*jacc_bact$values$Relative_eig[1],digits=2),"%)"))+
      scale_shape_manual(values=c(21,22))+ ggtitle("PCoA Jaccard bacteria")+
      theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank()),
    
    ggplot(unifrac_bactD, aes(x=Axis.1,y=Axis.2,color=time,fill=time,shape=sample_type))+geom_point(size=5)+
      ylab(paste("PCoA 2 (",round(100*unifrac_bact$values$Relative_eig[2],digits=2),"%)"))+
      xlab(paste("PCoA 1 (",round(100*unifrac_bact$values$Relative_eig[1],digits=2),"%)"))+
      scale_shape_manual(values=c(21,22))+ ggtitle("PCoA unweighted UniFrac bacteria")+
      theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank()),
    
    ggplot(wunifrac_bactD, aes(x=Axis.1,y=Axis.2,color=time,fill=time,shape=sample_type))+geom_point(size=5)+
      ylab(paste("PCoA 2 (",round(100*wunifrac_bact$values$Relative_eig[2],digits=2),"%)"))+
      xlab(paste("PCoA 1 (",round(100*wunifrac_bact$values$Relative_eig[1],digits=2),"%)"))+
      scale_shape_manual(values=c(21,22))+ ggtitle("PCoA weighted UniFrac bacteria")+
      theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank()),ncol=2)+ plot_annotation(tag_levels = 'A', tag_suffix = ')')
  
  # adonis tests 
  
  knitr::kable(bind_rows(data.frame(vegan::adonis2(phyloseq::distance(filt_VST,method="bray")~sample_data(filt_VST)$comb)%>%
                                      mutate(distance="Bray-Curtis")),
                         data.frame(vegan::adonis2(phyloseq::distance(filt_VST,method="jaccard",binary="TRUE")~sample_data(filt_VST)$comb)%>%
                                      mutate(distance="Jaccard")),
                         data.frame(vegan::adonis2(phyloseq::distance(filt_VST,method="unifrac")~sample_data(filt_VST)$comb)%>%
                                      mutate(distance="unweighted UniFrac")),
                         data.frame(vegan::adonis2(phyloseq::distance(filt_VST,method="unifrac")~sample_data(filt_VST)$comb)%>%
                                      mutate(distance="weighted UniFrac")))%>%
                 na.omit()%>%remove_rownames()%>%
                 relocate(distance))
  
  
  library(dplyr)
  library(ggplot2)
  library(cowplot)
  
  # make unique 16S alpha object
  alpha_bact <- alphadiv %>%
    mutate(
      comb = factor(
        comb,
        levels = c("sludge_0", "sludge_13", "vermicompost_13")
      ),
      plot1 = factor(
        comb,
        levels = c("sludge_0", "sludge_13", "vermicompost_13"),
        labels = c("S0", "S13", "V13")
      )
    )
  
  bact_theme <- list(
    geom_boxplot(aes(fill = plot1),
                 outlier.colour = "black",
                 outlier.size = 1,
                 alpha = 0.7),
    geom_jitter(aes(color = plot1),
                size = 1,
                shape = 1,
                width = 0.2),
    theme_bw(),
    theme(
      axis.text.x = element_text(angle = 0),
      legend.position = "none",
      axis.title.x = element_blank()
    )
  )
  
  bact_observed <- ggplot(alpha_bact, aes(x = plot1, y = Observed)) +
    labs(title = "A. Richness", y = "Observed ASVs") +
    bact_theme
  
  bact_shannon <- ggplot(alpha_bact, aes(x = plot1, y = Shannon)) +
    labs(title = "B. Diversity", y = "Shannon index") +
    bact_theme
  
  
  bray_pcoa_bact <- ggplot(
    bray_bactD,
    aes(x = Axis.1, y = Axis.2,
        color = time, fill = time,
        shape = sample_type)
  ) +
    geom_point(size = 5) +
    ylab(paste0("PCoA 2 (", round(100 * bray_bact$values$Relative_eig[2], 2), "%)")) +
    xlab(paste0("PCoA 1 (", round(100 * bray_bact$values$Relative_eig[1], 2), "%)")) +
    scale_shape_manual(values = c(21, 22)) +
    ggtitle("C. Bray-Curtis") +
    theme_bw() +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank())
  
  jaccard_pcoa_bact <- ggplot(
    jacc_bactD,
    aes(x = Axis.1, y = Axis.2,
        color = time, fill = time,
        shape = sample_type)
  ) +
    geom_point(size = 5) +
    ylab(paste0("PCoA 2 (", round(100 * jacc_bact$values$Relative_eig[2], 2), "%)")) +
    xlab(paste0("PCoA 1 (", round(100 * jacc_bact$values$Relative_eig[1], 2), "%)")) +
    scale_shape_manual(values = c(21, 22)) +
    ggtitle("D. Jaccard") +
    theme_bw() +
    theme(panel.grid.major = element_blank(),
          panel.grid.minor = element_blank())
  
  bact_panel <- plot_grid(
    bact_observed,
    bact_shannon,
    bray_pcoa_bact,
    jaccard_pcoa_bact,
    ncol = 2
  )
  
  bact_panel
  
  #high res
  
  library(cowplot)
  
  bact_observed <- ggplot(alpha_bact, aes(x = plot1, y = Observed)) +
    labs(title = "A. Richness",
         x = "",
         y = "Observed ASVs") +
    bact_theme +
    scale_x_discrete(labels = function(x) gsub("_", " ", x))
  
  bact_shannon <- ggplot(alpha_bact, aes(x = plot1, y = Shannon)) +
    labs(title = "B. Diversity",
         x = "",
         y = "Shannon Index") +
    bact_theme +
    scale_x_discrete(labels = function(x) gsub("_", " ", x))
  
  bray_pcoa_bact <- ggplot(
    bray_bactD,
    aes(x = Axis.1, y = Axis.2,
        color = time,
        shape = sample_type)
  ) +
    geom_point(size = 4) +
    xlab(paste0("PCoA 1 (",
                round(100 * bray_bact$values$Relative_eig[1], 2),
                "%)")) +
    ylab(paste0("PCoA 2 (",
                round(100 * bray_bact$values$Relative_eig[2], 2),
                "%)")) +
    scale_shape_manual(values = c(16, 17)) +
    ggtitle("C. Bray-Curtis") +
    theme_bw() 
  
  jaccard_pcoa_bact <- ggplot(
    jacc_bactD,
    aes(x = Axis.1, y = Axis.2,
        color = time,
        shape = sample_type)
  ) +
    geom_point(size = 4) +
    xlab(paste0("PCoA 1 (",
                round(100 * jacc_bact$values$Relative_eig[1], 2),
                "%)")) +
    ylab(paste0("PCoA 2 (",
                round(100 * jacc_bact$values$Relative_eig[2], 2),
                "%)")) +
    scale_shape_manual(values = c(16, 17)) +
    ggtitle("D. Jaccard") +
    theme_bw() 
  
  bact_panel <- plot_grid(
    bact_observed,
    bact_shannon,
    bray_pcoa_bact,
    jaccard_pcoa_bact,
    ncol = 2,
    align = "hv"
  )
  
  ggsave(
    "Figure4_Bacterial_Alpha_Beta_Diversity.tiff",
    plot = bact_panel,
    width = 10,
    height = 8,
    units = "in",
    dpi = 600,
    compression = "lzw"
  )
  
  bact_panel
  
  # IMPORTANT: Recalculate compact-letter displays after rerunning the
  # three-group post-hoc tests. The previous letters included V3 and are no
  # longer statistically valid. Insert the updated letters below.
  bact_letters <- data.frame(
    plot1 = factor(c("S0", "S13", "V13"),
                   levels = c("S0", "S13", "V13")),
    Observed = c(NA_character_, NA_character_, NA_character_),
    Shannon  = c(NA_character_, NA_character_, NA_character_)
  )
  
  obs_letters <- bact_letters %>%
    mutate(
      y = max(alpha_bact$Observed, na.rm = TRUE) * 1.05
    )
  
  bact_observed <- ggplot(alpha_bact,
                          aes(x = plot1, y = Observed)) +
    labs(title = "A. Richness", y = "Observed ASVs") +
    bact_theme +
    geom_text(
      data = obs_letters,
      aes(x = plot1, y = y, label = Observed),
      inherit.aes = FALSE,
      fontface = "bold",
      size = 5
    )
  shan_letters <- bact_letters %>%
    mutate(
      y = max(alpha_bact$Shannon, na.rm = TRUE) * 1.05
    )
  
  bact_shannon <- ggplot(alpha_bact,
                         aes(x = plot1, y = Shannon)) +
    labs(title = "B. Diversity", y = "Shannon index") +
    bact_theme +
    geom_text(
      data = shan_letters,
      aes(x = plot1, y = y, label = Shannon),
      inherit.aes = FALSE,
      fontface = "bold",
      size = 5
    )
  
  bact_observed <- ggplot(alpha_bact, aes(x = plot1, y = Observed)) +
    labs(title = "Richness", y = "Observed ASVs") +
    bact_theme
  
  bact_shannon <- ggplot(alpha_bact, aes(x = plot1, y = Shannon)) +
    labs(title = "Diversity", y = "Shannon index") +
    bact_theme
  
  # adonis pairwise
  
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
  
  knitr::kable(pairwise_adonis2(phyloseq::distance(filt_VST,method="unifrac"), factor(sample_data(filt_VST)$comb)))
  
  knitr::kable(pairwise_adonis2(phyloseq::distance(filt_VST,method="wunifrac"), factor(sample_data(filt_VST)$comb)))
  
  
  #############################################################################
  #############################################################################
  ################### picrust2 ################################################
  #############################################################################
  #############################################################################
  ##### this was already done to run picrust2
  ##### otus<-data.frame(cbind(seqs=taxa_names(bacteriasRAREF),t(otu_table(bacteriasRAREF))))
  ##### write.table(otus, "bacterias.txt",quote=F,sep="\t",row.names=FALSE)
  ##### Biostrings::writeXStringSet(refseq(bacteriasRAREF),"bacterias.fasta",format="fasta",width=max(Biostrings::width(refseq(bacteriasRAREF))))
  
  ##### rm(otus)
  
  ##### picrust2_pipeline.py -s bacterias.fasta -i bacterias.txt -o picrust2_output -p 20 --verbose --per_sequence_contrib
  ##### picrust2_pipeline.py -s bacterias.fasta -i bacterias.txt -o picrust2_outputCONTRI -p 20 --verbose --per_sequence_contrib --stratified
  
  
  #### control for picrust2 running efficiency
  ### this file is already in data_16S.RData
  ### NSTI<-data.frame(data.table::fread(file.choose()))  ### weighted_nsti.tsv.gz
  mean(NSTI$weighted_NSTI)  
  ### 0.04813548 - That is an excellent result for a PICRUSt2 analysis. A mean Weighted NSTI (Nearest Sequenced Taxon Index) of 0.048 indicates high confidence in your functional predictions.
  sd(NSTI$weighted_NSTI)/sqrt(length(NSTI$weighted_NSTI)) 
  ## 0.001036548 - The Standard Error (SE) of 0.001 indicates that your functional predictions are not just accurate on average, but are also highly consistent across all your samples.
  
  
  ### this file is already in data_16S.RData
  ### picrust2<-data.frame(data.table::fread(file.choose()))  ### pred_metagenome_unstrat.tsv.gz in folder picrust2_output
  
  picrust2$function.<-gsub("ko:","",picrust2$function.)
  picrust2a<-picrust2%>%dplyr::rename(kos = 1)
  rownames(picrust2a)<-picrust2a$kos
  picrust2a$kos<-NULL
  colnames(picrust2a)
  
  kos2 <- pivot_longer(picrust2, cols= VCM176:"VCM235", names_to = "sample", values_to="abundance")
  
  library(KEGGREST)
  
  
  pathwaysX <- keggList("pathway")
  pathwaysX<-data.frame(pathwaysX)
  pathwaysX$path<-rownames(pathwaysX)
  rownames(pathwaysX)<-NULL
  pathwaysX$path <-gsub("map", "ko", pathwaysX$path)
  
  ################### pick some pathways used by us in other manuscripts formely
  ########## please explore data for more relevant pathways, KOs.....
  aa<-length(keggLink("ko", "ko01230"))
  aminoacids<-data.frame(pathway=rep("Biosynthesis of amino acids",length(aa)),function.=keggLink("ko", "ko01230"))
  aminoacids$function.<-gsub("ko:","",aminoacids$function.)
  
  bis<-length(keggLink("ko", "ko00363"))
  Bispheno_degr<-data.frame(pathway=rep("Bisphenol degradation",length(aa)),function.=keggLink("ko", "ko00363"))
  Bispheno_degr$function.<-gsub("ko:","",Bispheno_degr$function.)
  
  Fu<-length(keggLink("ko", "ko00365"))
  Furfural_degr<-data.frame(pathway=rep("Furfural degradation",length(aa)),function.=keggLink("ko", "ko00365"))
  Furfural_degr$function.<-gsub("ko:","",Furfural_degr$function.)
  
  #############################################
  ############################################## KOs 
  ##############################################
  
  ## nitrogen cycle
  nitr_fix<-c("K02586","K02591","K02588","K00531","K00536")
  denitr_nitra_nitri<-c("K00370","K00376","K00371","K00374","K02567","K02568","K00368","K15864","K04561","K02305","K15877")
  dismi_nitra_red<-c("K00370","K00371","K00374","K02567","K02568","K00362","K00363","K03385","K15876")
  nitrification<-c("K10944","K10945","K10946","K10535","K00370","K00371")
  assi_nitra_red<-c("K00367","K10534","K00372","K00360","K00366","K17877")
  
  nitrogen <- c(nitr_fix,denitr_nitra_nitri,dismi_nitra_red,nitrification,assi_nitra_red)
  rm(nitr_fix,denitr_nitra_nitri,dismi_nitra_red,nitrification,assi_nitra_red)
  
  ## cellulose metabolism
  #cellulose_metab<-c("K00104","K00134","K00428","K00429","K00430","K00432","K00433","K01044","K01048","K01176","K01179","K01181","K01182","K01187","K01188","K01190","K01191","K01192",
  #"K01193","K01194","K01195","K01198","K01199","K01206","K01209","K01212","K01218","K01222","K01223","K01224","K01225","K01226","K01232","K01236","K02759","K02760","K02761","K03386",
  #"K03781","K03782","K03862","K03863","K03927","K03928","K05349","K05350","K05989","K07405","K07406","K07407","K11065","K12111","K12112","K12308")
  #cello_oligosaccharides<-c("K00134","K01193","K01194","K01226","K01232","K01236","K02759","K02760","K02761","K05989")
  #cellobiose<-c("K01182","K01187","K01188","K01199","K01222","K01223","K01225","K05349","K05350")
  #hemicellulose<-c("K01048","K01176","K01179","K01181","K01190","K01191","K01192","K01195","K01198","K01206","K01209","K01212","K01218","K01224","K03927","K03928")
  #lignin<-c("K00104","K00428","K00429","K00430","K00432","K00433","K03386","K03781","K03782","K03862","K03863","K11065")				
  
  #cellulose_metabolism <- c(cellulose_metab, cello_oligosaccharides, cellobiose,hemicellulose,lignin)
  
  
  #Antibiotic synthesis
  Cycloserine<-c("K19741","K19723","K19726","K19725","K19724","K19727")
  Bacilysin<-c("K19546","K19547","K19550","K19549","K19548","K13037")
  Terpentecin<-c("K19835","K19834")
  Pentalenolactone<-c("K12250","K15907","K18056","K17747","K18091","K18057","K17476")
  Penicillin<-c("K12743","K04126","K10852")
  Cephamycin_C<-c("K12743","K04126","K04127","K12744","K12745","K04128","K18062","K18063")
  Carbapenem<-c("K18317","K18316","K18315")
  Nocardicin_A<-c("K19102","K19103","K05375","K19104","K19105","K19106")
  clavulanic_acid<-c("K12673","K12674","K12675","K12676","K12677")
  tylosin<-c("K15988","K15989","K15990","K15992","K15991","K15993","K15994","K15995","K15996")
  Erythromycin<-c("K10817","K14366","K14367","K14368","K15997","K14370","K14369") 
  Oleandomycin<-c("K16007","K16008","K16009","K13320","K16010")
  Pikromycin<-c("K16000","K16001","K16002","K16003","K16004","K16005","K16006")  
  Avermectin<-c("K14371","K14372","K14373","K14374","K14375")
  Dihydrokalafungin<-c("K05556","K14626","K14627","K14628","K14629","K14630","K14631","K14632")
  tetracycline<-c("K14251","K14252","K14253","K14254","K14255","K14256","K21301")
  Chlortetracycline<-c("K14251","K14252","K14253","K14254","K14255","K14256","K21301","K14257","K21297")
  Mithramycin<-c("K15959","K15960","K15961","K15963","K15964","K15965","K15966","K15967")
  Tetracenomycin<-c("K15968","K15969","K15886","K15970","K15971")
  Rebeccamycin<-c("K14266","K19884","K19885","K19886","K19887","K19888")
  Pyrrolnitrin<-c("K14266","K19981","K14257","K19982")
  Staurosporine<-c("K20075","K20076","K20077","K20078","K20079","K20080","K20081","K20082")
  Violacein<-c("K20086","K20087","K20088","K20089","K20090")
  Validamycin_A<-c("K19969","K20431","K20432","K20433","K20434","K20435","K20436","K20437","K20438")
  Maduropeptin<-c("K21183","K21181","K21182","K21188","K16431","K21184","K21185","K21189","K21190")
  Kedarcidin_1<-c("K21221","K21222","K21223","K21224","K21225")
  Kedarcidin_2<-c("K21183","K21227","K21228","K16431","K21185")
  Calicheamicin_1<-c("K21254","K21255","K21256","K21257","K21258")
  Calicheamicin<-c("K21254","K21255","K21256","K21257","K21258","K21259","K21260","K21261","K21262","K21263")
  Pyocyanine<-c("K13063","K20261","K06998","K20260","K20262","K21103","K20940")
  Streptomycin<-c("K00844","K12407","K00845","K01835","K15778","K01858","K01092","K00010","K05957","K04339","K04340","K00973","K01710","K01790","K00067","K04341","K04342","K12570")
  
  antibioticos<-c(Cycloserine,Bacilysin,Terpentecin,Pentalenolactone,Penicillin,Cephamycin_C,Carbapenem,Nocardicin_A,
                  clavulanic_acid,tylosin,Erythromycin,Oleandomycin,Pikromycin, Avermectin,Dihydrokalafungin,tetracycline,
                  Chlortetracycline,Mithramycin,Tetracenomycin,Rebeccamycin,Pyrrolnitrin,Staurosporine,Violacein,
                  Validamycin_A,Maduropeptin,Kedarcidin_1,Kedarcidin_2,Calicheamicin_1,Calicheamicin,Pyocyanine,Streptomycin)
  rm(Cycloserine,Bacilysin,Terpentecin,Pentalenolactone,Penicillin,Cephamycin_C,Carbapenem,Nocardicin_A,
     clavulanic_acid,tylosin,Erythromycin,Oleandomycin,Pikromycin, Avermectin,Dihydrokalafungin,tetracycline,
     Chlortetracycline,Mithramycin,Tetracenomycin,Rebeccamycin,Pyrrolnitrin,Staurosporine,Violacein,
     Validamycin_A,Maduropeptin,Kedarcidin_1,Kedarcidin_2,Calicheamicin_1,Calicheamicin,Pyocyanine,Streptomycin)
  
  ## plant hormones
  giberellin<-c("K04125","K04124","K12919")  
  etileno<-c("K00789","K20772","K01762","K05933")
  acidoabsicico<-c("K15746","K15747","K09838","K14594","K09840","K09841","K09842")
  acidosalicilico<-c("K14579","K14580","K14578","K14581","K14582","K14583","K14584","K14585","K00152")
  auxina<-c("K18848","K11816","K01426","K03397","K13692","K01501","K11817","K00128","K00149","K14085")
  brasilonido<-c("K12640","K15639","K12640")
  zeatincitoquinina<-c("K10760","K10717","K00279","K13492","K13493","K13494","K00791","K13495")
  
  plant_horm<-c(giberellin,etileno,acidoabsicico,acidosalicilico,auxina,brasilonido,zeatincitoquinina)
  rm(giberellin,etileno,acidoabsicico,acidosalicilico,auxina,brasilonido,zeatincitoquinina)
  
  
  ################ antiobiotic resistence
  
  ################
  beta_Lactamase_Resistance<-unique(c("K18698","K18699","K18767","K18797","K19097","K19317","K18796","K18768","K18970",
                                      "K19316","K22346","K18795","K19218","K19217","K18794","K19318","K18971","K18793","K19319","K19320","K19321","K19322",
                                      "K18972","K21266","K18973","K19211","K18791","K18792","K18976","K19210","K19212","K18790","K19098","K19209","K19213",
                                      "K21276","K21277","K22331","K22332","K22333","K22334","K22335","K22351","K22352","K19095","K19096","K19100","K19101",
                                      "K19214","K19215","K20319","K20320","K18782","K18781","K18780","K19099","K19216"))
  tetracicline_Resistance<-unique(c("K08151","K08168","K18214","K18215","K18218","K18216","K18217","K19542","K18233","K18220","K18221"))
  Aminoglycoside_Resistance<-unique(c("K17840","K03395","K19275","K19276","K19277","K00662","K18815","K19278","K18816","K19301","K00663","K19883",
                                      "K19313","K19063","K19314","K19273","K17881","K00984","K17882","K19544","K05593","K19279","K17910","K19883","K19272","K19300","K19299",
                                      "K19274","K19543","K19315","K00897","K10673","K18817","K12570","K04343","K17880","K18844","K18845","K18846"))
  Macrolide_Lincosamide_Streptogramin_Resistance<-unique(c("K00561","K14336","K15632","K18230","K18231","K19349","K19350","K18232",
                                                           "K19541","K08217","K18833","K08160","K06880","K18235","K19545","K18236","K18234","K21251","K06979"))
  phenicol_Resistance<-unique(c("K18552","K18552","K18552","K18552","K18553","K18553","K18553","K18553","K19646","K19646","K07552",
                                "K19271","K00638","K00638","K00638","K00638","K00638","K00638","K18554","K15632"))
  Sulfonamide_Resistance<-unique(c("K18974","K18824","K18825"))
  Trimethoprim_Resistance<-unique(c("K18589","K19643","K18590","K18589","K19644","K18589","K18590","K18591","K19645"))
  Quinolone_Resistance<-unique(c("K08167","K18555"))
  Rifamycin_Resistance<-unique(c("K19062","K21288","K22579","K21267"))
  Fosfomycin_Resistance<-unique(c("K21253","K21264","K21265","K11210","K21252"))
  
  resistencias <-unique(c(beta_Lactamase_Resistance,tetracicline_Resistance,Aminoglycoside_Resistance,Macrolide_Lincosamide_Streptogramin_Resistance,phenicol_Resistance,
                          Sulfonamide_Resistance,Trimethoprim_Resistance,Quinolone_Resistance,Rifamycin_Resistance,Fosfomycin_Resistance))
  rm(beta_Lactamase_Resistance,tetracicline_Resistance,Aminoglycoside_Resistance,Macrolide_Lincosamide_Streptogramin_Resistance,phenicol_Resistance,
     Sulfonamide_Resistance,Trimethoprim_Resistance,Quinolone_Resistance,Rifamycin_Resistance,Fosfomycin_Resistance)
  
  
  nitrogeno <- data.frame(pathway=rep("Nitrogen metabolism", length((nitrogen))), function.=nitrogen)
  hormonas <- data.frame(pathway=rep("Plant hormone synthesis", length((plant_horm))), function.=plant_horm)
  resist <- data.frame(pathway=rep("Antibiotic resistance", length((resistencias))), function.=resistencias)
  antibiot <- data.frame(pathway=rep("Antibiotic synthesis", length((antibioticos))), function.=antibioticos)
  
  tabla_troncha <- rbind(aminoacids, Bispheno_degr,Furfural_degr,nitrogeno, hormonas, resist, antibiot)
  
  juntis <- inner_join(kos2, tabla_troncha, join_by(function.))
  
  juntis <- left_join(juntis,meta) ## meta comes from beta diversity analysis
  juntisDEF <- juntis %>% dplyr::select(abundance,pathway,sample_type,time)
  juntisDEF$sample_type<-factor(juntisDEF$sample_type,levels=c("sludge","vermicompost"))
  juntisDEF$time<-factor(juntisDEF$time,levels=c(0,3,13))
  
  
  juntisDEF$comb <- factor(
    with(juntisDEF, paste(sample_type,time, sep = "_")),
    levels = c("sludge_0","sludge_13","vermicompost_13"))
  
  # bar plots
  
  ggplot(juntisDEF,aes(x=interaction(sample_type,time), y=abundance,color=interaction(sample_type,time),
                       fill=interaction(sample_type,time))) +
    stat_summary(fun = mean, geom = "bar",position = position_dodge2(width = 0.9,preserve="single")) + 
    stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2,position = position_dodge(width = 0.9))+
    ylab("Gene abundance (counts)")+
    guides(x = legendry::guide_axis_nested())+
    theme(legend.position = "none",axis.title.x=element_blank())+facet_wrap(~pathway,scale="free")
  
  #  box plots
  
  library(dplyr)
  
  letters_df <- juntisDEF %>%
    mutate(group = interaction(sample_type, time)) %>%
    group_by(pathway, group) %>%
    summarise(
      y = max(abundance, na.rm = TRUE) * 1.10,
      .groups = "drop"
    ) %>%
    mutate(letter = c("a", "b", "b", "c")) # replace with your letters
  
  ggplot(juntisDEF, aes(x = interaction(sample_type, time), y = abundance, 
                        color = interaction(sample_type, time),
                        fill = interaction(sample_type, time))) +
    # Use geom_boxplot with alpha so the jitter points are visible
    geom_boxplot(alpha = 0.6, outlier.shape = NA) + 
    # Add jitter to show individual samples
    geom_jitter(width = 0.2, alpha = 0.5, size = 1) +
    ylab("Gene abundance (counts)") +
    guides(x = legendry::guide_axis_nested()) +
    theme_bw() +
    theme(
      legend.position = "none",
      axis.title.x = element_blank(),
      strip.background = element_rect(fill = "white") # Clean facet labels
    ) +
    facet_wrap(~pathway, scales = "free")
  
  #high res
  
  juntisDEF_plot1 <- juntisDEF %>%
    mutate(
      sample_type = gsub("_", " ", sample_type),
      group = interaction(sample_type, time),
      group = factor(
        group,
        levels = c(
          "sludge.0",
          "sludge.13",
          "vermicompost.3",
          "vermicompost.13"
        )
      )
    ) %>%
    filter(
      !pathway %in% c(
        "Plant hormone synthesis",
        "Bisphenol degradation"
      )
    )
  
  gene_pathway_barplot <- ggplot(juntisDEF_plot1, aes(
    x = group,
    y = abundance,
    color = group,
    fill = group
  )) +
    stat_summary(
      fun = mean,
      geom = "bar",
      position = position_dodge2(width = 0.9, preserve = "single")
    ) +
    stat_summary(
      fun.data = mean_se,
      geom = "errorbar",
      width = 0.2,
      position = position_dodge(width = 0.9)
    ) +
    labs(
      x = NULL,
      y = "Gene abundance (counts)"
    ) +
    guides(x = legendry::guide_axis_nested()) +
    facet_wrap(~ pathway, scales = "free_y") +
    theme_bw() +
    theme(
      legend.position = "none",
      axis.title.x = element_blank(),
      axis.title.y = element_text(size = 12),
      axis.text.y = element_text(size = 10),
      strip.background = element_rect(fill = "white", color = "black"),
      strip.text = element_text(size = 10),
      plot.title = element_text(size = 14, hjust = 0.5)
    )
  
  gene_pathway_barplot
  
  ggsave(
    "Figure7_Gene_Abundance_Pathways.tiff",
    plot = gene_pathway_barplot,
    width = 12,
    height = 8,
    units = "in",
    dpi = 600,
    compression = "lzw"
  )
  
  library(dplyr)
  library(ggplot2)
  
  # Prepare data: keep furfural, remove plant hormone + bisphenol
  juntisDEF_plot1 <- juntisDEF %>%
    mutate(
      group = interaction(sample_type, time),
      group = factor(
        group,
        levels = c(
          "sludge.0",
          "sludge.13",
          "vermicompost.3",
          "vermicompost.13"
        )
      )
    ) %>%
    filter(
      !pathway %in% c(
        "Plant hormone synthesis",
        "Bisphenol degradation"
      )
    )
  
  
  
  ggplot(juntisDEF_plot1, aes(
    x = group,
    y = abundance,
    color = group,
    fill = group
  )) +
    stat_summary(
      fun = mean,
      geom = "bar",
      position = position_dodge2(width = 0.9, preserve = "single")
    ) +
    stat_summary(
      fun.data = mean_se,
      geom = "errorbar",
      width = 0.2,
      position = position_dodge(width = 0.9)
    ) +
    ylab("Gene abundance (counts)") +
    guides(x = legendry::guide_axis_nested()) +
    theme_bw() +
    theme(
      legend.position = "none",
      axis.title.x = element_blank(),
      strip.background = element_rect(fill = "white")
    ) +
    facet_wrap(~pathway, scales = "free")
  
  
  ####################### STATISTICS
  ## due to unbalanced design use univariate test
  # Levene Test for each pathway
  levene_results <- juntisDEF %>%
    group_by(pathway) %>%
    levene_test(abundance ~ comb)
  
  # Nice Assumptions (rempsyc) loop
  # We use map to handle the lm objects within each group
  assumptions_results <- juntisDEF %>%
    split(.$pathway) %>% 
    map_dfr(~{
      model <- lm(abundance ~ comb, data = .x)
      rempsyc::nice_assumptions(model) %>%
        mutate(pathway = unique(.x$pathway))
    }) %>%
    relocate(pathway)
  
  knitr::kable(levene_results, caption = "Levene Test per Pathway")
  
  knitr::kable(assumptions_results, caption = "Model Assumptions per Pathway")
  
  
  #### given fails on ANOVA assumptions use non-parametric test
  
  pathway_kruskal <- juntisDEF %>%
    group_by(pathway) %>%
    group_modify(~ {
      # Run Kruskal test for abundance in this specific pathway
      res <- .x %>% kruskal_test(abundance ~ comb)
      return(res)
    })
  
  knitr::kable(pathway_kruskal, caption = "Kruskal-Wallis results per Pathway")
  
  
  ########## post hoc comparisons just compost vs vermicompost within each variety
  # Define the indices
  indices_paths <- unique(juntisDEF$pathway)
  
  juntisDEF <- juntisDEF %>%
    mutate(group = interaction(time, sample_type, sep = "_"))
  
  # 2. Define your specific pairs of interest
  # Ensure these match your actual group levels exactly
  my_comparisons <- list(
    c("13_sludge", "0_sludge"),
    c("13_vermicompost", "0_sludge"),
    c("13_sludge", "13_vermicompost")
  )
  
  posthoc_pathways <- juntisDEF %>%
    group_by(pathway) %>%
    group_modify(~ {
      .x %>%
        wilcox_test(abundance ~ group, 
                    comparisons = my_comparisons,
                    p.adjust.method = "fdr")
    }) %>%
    # Clean up the output
    relocate(pathway, group1, group2, p, p.adj)
  
  knitr::kable(posthoc_pathways, caption = "Within-Grape Post-hoc Comparisons (Wilcoxon test)")
  
  write.xlsx(posthoc_pathways, "Pathway_Posthoc_Comparisons_16s_4_2.xlsx", overwrite = TRUE)
  
  
  ## alpha and beta-diversity from PICRUST2
  
  picrust2_physeq<-phyloseq(otu_table(as.matrix(picrust2a),taxa_are_rows=TRUE),sample_data(sample_data(bacterias)))
  picrust2_physeq<-filter_taxa(picrust2_physeq, function(x) sum(x) > 0, TRUE) ### remove kos with 0 across all samples
  head(otu_table(picrust2_physeq))
  head(sample_data(picrust2_physeq))
  
  
  ########################## alpha diversity PICRUST2
  alphadiv_PICRUST2 <- estimate_alfadiv_parallel(picrust2_physeq, b = 100, medidas = c("Observed", "InvSimpson"), ncores = 5)
  alphadiv_PICRUST2$sample_type<-gsub("sewage_sludge","sludge",alphadiv_PICRUST2$sample_type)
  alphadiv_PICRUST2$sample_type<-gsub("Vermicompost","vermicompost",alphadiv_PICRUST2$sample_type)
  alphadiv_PICRUST2$sample_type<-factor(alphadiv_PICRUST2$sample_type,levels=c("sludge","vermicompost"))
  alphadiv_PICRUST2$time<-factor(alphadiv_PICRUST2$time,levels=c(0,3,13))
  
  alphadiv_PICRUST2$comb <- factor(
    with(alphadiv_PICRUST2, paste(sample_type,time, sep = "_")),
    levels = c("sludge_0","sludge_13","vermicompost_13"))
  
  # bar plots
  
  ggplot(alphadiv_PICRUST2,aes(x=interaction(sample_type,time), y=Observed,color=interaction(sample_type,time),
                               fill=interaction(sample_type,time))) +
    stat_summary(fun = mean, geom = "bar",position = position_dodge2(width = 0.9,preserve="single")) + 
    stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2,position = position_dodge(width = 0.9))+
    ylab("Observed bacterial richness")+
    guides(x = legendry::guide_axis_nested())+
    theme(legend.position = "none",axis.title.x=element_blank())
  
  ggplot(alphadiv_PICRUST2,aes(x=interaction(sample_type,time), y=InvSimpson,color=interaction(sample_type,time),
                               fill=interaction(sample_type,time))) +
    stat_summary(fun = mean, geom = "bar",position = position_dodge2(width = 0.9,preserve="single")) + 
    stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2,position = position_dodge(width = 0.9))+
    ylab("Bacterial diversity (inverse Simpson index)")+
    guides(x = legendry::guide_axis_nested())+
    theme(legend.position = "none",axis.title.x=element_blank())
  
  # box plots
  
  ggplot(alphadiv_PICRUST2, aes(x = interaction(sample_type, time), y = Observed, 
                                color = interaction(sample_type, time), 
                                fill = interaction(sample_type, time))) +
    # Use geom_boxplot instead of stat_summary
    geom_boxplot(alpha = 0.5, outlier.shape = NA) + 
    # Optional: add points to show individual samples
    geom_jitter(width = 0.2, alpha = 0.7) +
    ylab("Observed bacterial richness") +
    guides(x = legendry::guide_axis_nested()) +
    theme_bw() + # Adding a clean theme
    theme(legend.position = "none", axis.title.x = element_blank())
  
  ggplot(alphadiv_PICRUST2, aes(x = interaction(sample_type, time), y = InvSimpson, 
                                color = interaction(sample_type, time), 
                                fill = interaction(sample_type, time))) +
    # Use geom_boxplot instead of stat_summary
    geom_boxplot(alpha = 0.5, outlier.shape = NA) + 
    # Optional: add points to show individual samples
    geom_jitter(width = 0.2, alpha = 0.7) +
    ylab("Bacterial diversity (inverse Simpson index)") +
    guides(x = legendry::guide_axis_nested()) +
    theme_bw() +
    theme(legend.position = "none", axis.title.x = element_blank())
  
  ####################### STATISTICS
  ## due to unbalanced design use univariate test
  knitr::kable(bind_rows(
    alphadiv_PICRUST2%>%levene_test(Observed ~ comb),
    alphadiv_PICRUST2%>%levene_test(InvSimpson ~ comb))%>%
      mutate(variable=c("Observed","InvSimpson")),
    caption = "Levene test for  Homogeneity of Variances")
  
  
  knitr::kable(bind_rows(
    rempsyc::nice_assumptions(lm(Observed ~ comb,alphadiv_PICRUST2)),
    rempsyc::nice_assumptions(lm(InvSimpson ~ comb,alphadiv_PICRUST2))),
    caption = "Other model assumptions")
  
  #### given fails on ANOVA assumptions use non-parametric test
  
  knitr::kable(bind_rows(
    data.frame(alphadiv_PICRUST2%>%kruskal_test(Observed~comb)),
    data.frame(alphadiv_PICRUST2%>%kruskal_test(InvSimpson~comb)))%>%
      mutate(variable=c("Observed","InvSimpson"))%>%
      relocate(variable),caption = "Kruskal-Wallis test alpha diversity picrust2")
  
  
  ########## post hoc comparisons just compost vs vermicompost within each variety
  # Define the indices
  indices_bacteria_picrust <- c("Observed", "InvSimpson")
  
  alphadiv_PICRUST2 <- alphadiv_PICRUST2 %>%
    mutate(group = interaction(time, sample_type, sep = "_"))
  
  # 2. Define your specific pairs of interest
  # Ensure these match your actual group levels exactly
  my_comparisons <- list(
    c("13_sludge", "0_sludge"),
    c("13_vermicompost", "0_sludge"),
    c("13_sludge", "13_vermicompost")
  )
  
  posthoc_results_picrust2 <- indices_bacteria_picrust %>%
    map_df(~{
      alphadiv_PICRUST2 %>%
        wilcox_test(as.formula(paste(.x, "~ group")), 
                    comparisons = my_comparisons,
                    p.adjust.method = "fdr") %>% # Using FDR for multiple testing
        mutate(variable = .x)
    }) %>%
    relocate(variable, group1, group2, p, p.adj)
  
  
  knitr::kable(posthoc_results_picrust2, caption = "Within-Grape Post-hoc Comparisons (Wilcoxon test)")
  
  
  ########################## beta diversity PICRUST2
  
  metaP<-data.frame(sample_data(picrust2_physeq))
  metaP$sample<-row.names(metaP)
  metaP$sample_type<-gsub("sewage_sludge","sludge",metaP$sample_type)
  metaP$sample_type<-gsub("Vermicompost","vermicompost",metaP$sample_type)
  metaP$comb <- factor(
    with(metaP, paste(sample_type,time, sep = "_")),
    levels = c("sludge_0","sludge_13","vermicompost_13"))
  
  sample_data(picrust2_physeq)<-metaP
  
  bray_picrust<-ordinate(picrust2_physeq,method="PCoA", "bray")
  bray_picrustD<-data.frame(bray_bact$vectors)%>%mutate(sample=row.names(bray_bact$vectors))
  bray_picrustD<-left_join(bray_picrustD,metaP)
  bray_picrustD$sample_type<-factor(bray_picrustD$sample_type,levels=c("sludge","vermicompost"))
  bray_picrustD$time<-factor(bray_picrustD$time,levels=c(0,3,13))
  
  jacc_picrust<-ordinate(picrust2_physeq,method="PCoA", "jaccard", binary=TRUE)
  jacc_picrustD<-data.frame(jacc_picrust$vectors)%>%mutate(sample=row.names(jacc_picrust$vectors))
  jacc_picrustD<-left_join(jacc_picrustD,metaP)
  jacc_picrustD$sample_type<-factor(jacc_picrustD$sample_type,levels=c("sludge","vermicompost"))
  jacc_picrustD$time<-factor(jacc_picrustD$time,levels=c(0,3,13))
  
  wrap_plots(
    ggplot(bray_picrustD, aes(x=Axis.1,y=Axis.2,color=time,fill=time,shape=sample_type))+geom_point(size=5)+
      ylab(paste("PCoA 2 (",round(100*bray_picrust$values$Relative_eig[2],digits=2),"%)"))+
      xlab(paste("PCoA 1 (",round(100*bray_picrust$values$Relative_eig[1],digits=2),"%)"))+
      scale_shape_manual(values=c(21,22))+ ggtitle("PCoA Bray-Curtis picrust")+
      theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank()),
    
    ggplot(jacc_picrustD, aes(x=Axis.1,y=Axis.2,color=time,fill=time,shape=sample_type))+geom_point(size=5)+
      ylab(paste("PCoA 2 (",round(100*jacc_picrust$values$Relative_eig[2],digits=2),"%)"))+
      xlab(paste("PCoA 1 (",round(100*jacc_picrust$values$Relative_eig[1],digits=2),"%)"))+
      scale_shape_manual(values=c(21,22))+ ggtitle("PCoA Jaccard picrust")+
      theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank()),ncol=2)+ plot_annotation(tag_levels = 'A', tag_suffix = ')')
  
  
  knitr::kable(bind_rows(data.frame(vegan::adonis2(phyloseq::distance(picrust2_physeq,method="bray")~sample_data(picrust2_physeq)$comb)%>%
                                      mutate(distance="Bray-Curtis")),
                         data.frame(vegan::adonis2(phyloseq::distance(picrust2_physeq,method="jaccard",binary="TRUE")~sample_data(picrust2_physeq)$comb)%>%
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
  knitr::kable(pairwise_adonis2(phyloseq::distance(picrust2_physeq,method="bray"), factor(sample_data(picrust2_physeq)$comb)))
  
  knitr::kable(pairwise_adonis2(phyloseq::distance(picrust2_physeq,method="jaccard",binary="TRUE"), factor(sample_data(picrust2_physeq)$comb)))
  
  
  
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
    tmp$sample_table$age<-factor(tmp$sample_table$age,levels=c(0,3,13))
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
  
  
  funcionDeseq2 <- function(a) {
    
    # ---------------------------------------------------------
    # 1. Create grouping variable
    # ---------------------------------------------------------
    
    sample_data(a)$sample_type <- as.character(
      sample_data(a)$sample_type
    )
    
    sample_data(a)$time <- as.character(
      sample_data(a)$time
    )
    
    sample_data(a)$comb <- paste0(
      sample_data(a)$sample_type,
      sample_data(a)$time
    )
    
    sample_data(a)$comb <- factor(
      sample_data(a)$comb,
      levels = c(
        "sewage_sludge0",
        "sewage_sludge13",
        "Vermicompost13"
      )
    )
    
    # Check groups before running DESeq2
    print(
      table(
        sample_data(a)$comb,
        useNA = "ifany"
      )
    )
    
    # Stop if any unexpected group was converted to NA
    if (anyNA(sample_data(a)$comb)) {
      stop(
        "The comb variable contains NA values. Check sample_type and time."
      )
    }
    
    # ---------------------------------------------------------
    # 2. Convert phyloseq object to DESeq2 object
    # ---------------------------------------------------------
    
    reactoresDES_X <- phyloseq_to_deseq2(
      a,
      ~ comb
    )
    
    reactoresDES_X <- estimateSizeFactors(
      reactoresDES_X,
      type = "poscounts"
    )
    
    reactoresDES_X <- DESeq(
      reactoresDES_X
    )
    
    # Optional diagnostic
    print(
      resultsNames(reactoresDES_X)
    )
    
    # ---------------------------------------------------------
    # 3. V13 versus S13
    # Positive log2FoldChange means higher in V13
    # ---------------------------------------------------------
    
    ver13mon_vs_sludge13mon <- results(
      reactoresDES_X,
      contrast = c(
        "comb",
        "Vermicompost13",
        "sewage_sludge13"
      ),
      alpha = 0.05
    )
    
    ver13mon_vs_sludge13mon <- as.data.frame(
      ver13mon_vs_sludge13mon
    )
    
    ver13mon_vs_sludge13mon$ASV <- rownames(
      ver13mon_vs_sludge13mon
    )
    
    ver13mon_vs_sludge13mon$term <- "V13 vs S13"
    
    # ---------------------------------------------------------
    # 4. V13 versus initial sludge
    # Positive log2FoldChange means higher in V13
    # ---------------------------------------------------------
    
    ver13mon_vs_sludge0 <- results(
      reactoresDES_X,
      contrast = c(
        "comb",
        "Vermicompost13",
        "sewage_sludge0"
      ),
      alpha = 0.05
    )
    
    ver13mon_vs_sludge0 <- as.data.frame(
      ver13mon_vs_sludge0
    )
    
    ver13mon_vs_sludge0$ASV <- rownames(
      ver13mon_vs_sludge0
    )
    
    ver13mon_vs_sludge0$term <- "V13 vs S0"
    
    # ---------------------------------------------------------
    # 5. S13 versus initial sludge
    # Positive log2FoldChange means higher in S13
    # ---------------------------------------------------------
    
    sludge13_vs_sludge0 <- results(
      reactoresDES_X,
      contrast = c(
        "comb",
        "sewage_sludge13",
        "sewage_sludge0"
      ),
      alpha = 0.05
    )
    
    sludge13_vs_sludge0 <- as.data.frame(
      sludge13_vs_sludge0
    )
    
    sludge13_vs_sludge0$ASV <- rownames(
      sludge13_vs_sludge0
    )
    
    sludge13_vs_sludge0$term <- "S13 vs S0"
    
    # ---------------------------------------------------------
    # 6. Combine all comparisons
    # ---------------------------------------------------------
    
    lrt_ASV <- dplyr::bind_rows(
      ver13mon_vs_sludge13mon,
      ver13mon_vs_sludge0,
      sludge13_vs_sludge0
    )
    
    # Keep non-significant and NA adjusted p-values usable
    lrt_ASV$padjustOK <- ifelse(
      is.na(lrt_ASV$padj),
      1,
      lrt_ASV$padj
    )
    
    # ---------------------------------------------------------
    # 7. Add taxonomy
    # ---------------------------------------------------------
    
    taxonomy <- data.frame(
      tax_table(a)
    )
    
    taxonomy$ASV <- rownames(
      taxonomy
    )
    
    lrt_ASV <- dplyr::left_join(
      lrt_ASV,
      taxonomy,
      by = "ASV"
    )
    
    # ---------------------------------------------------------
    # 8. Return results
    # ---------------------------------------------------------
    
    return(
      list(
        results = lrt_ASV,
        fullresults = lrt_ASV,
        dds = reactoresDES_X
      )
    )
  }
  
  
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
  
  
###############################################
#### this scripts were used to process data of manuscript
#### Effect of Earthworm Digestion on Abundance, Composition and Diversity of 
#### Bacterial Pathogens in Sewage Sludge from Wastewater Treatment Plants 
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
library(ape)
library(nlme)
library(parallel)
library(picante)

set.seed(100)

theme_set(theme_bw()+theme(panel.grid.major = element_blank(),panel.grid.minor=element_blank(),
plot.title = element_text(color="black", size=16),axis.title.x = element_text(color="black", size=16),
axis.title.y = element_text(color="black", size=16),
axis.text = element_text(colour = "black", size = 14)))



# check files and functions 
# this already loads all the funcrtions 
ls()

#########################################################
#########################################################
################### datasets ############################
#########################################################
#########################################################

#Save bacterias as RDS file 
#saveRDS(bacterias, "phyloseq_16S.rds")

### modify dataset
sample_data(bacterias)$time<-sample_data(bacterias)$Age_of_sample
sample_data(bacterias)$time<-gsub("3_months","3",sample_data(bacterias)$time)
sample_data(bacterias)$time<-gsub("13_months","13",sample_data(bacterias)$time)
sample_data(bacterias)$time<-gsub("initial_sludge","0",sample_data(bacterias)$time)

# make sure all variable are OK
sample_data(bacterias)

head(otu_table(bacterias))
head(sample_data(bacterias))
head(tax_table(bacterias))
head(refseq(bacterias))

min(taxa_sums(bacterias))
# 2 : no singletons (ASVs with only 1 sequence)

############################################################################################
############################################################################################
######################### rarefaction curves ############################################### 
############################################################################################
############################################################################################

sample_data(bacterias)$treatment<-paste(sample_data(bacterias)$sample_type, sample_data(bacterias)$Age_of_sample,sep=" ")
ggrare(bacterias, step = 1000, color = "treatment", se = FALSE)+ylab("ASV richness")+xlab("Sequences")

#### Supplementary_Figure.pdf


###########################################################################
###########################################################################
############# taxonomic composition of bacterial communities ##############
###########################################################################
###########################################################################


## Bar plots of abundances

tmp <- data.frame(tax_table(bacterias))%>%mutate_all(~ ifelse(. == "unclassified", "__", .))

for(i in 1:nrow(tmp)){
  if(any(grepl("__$", tmp[i, ]))){
    matchall <- grep("__$", tmp[i, ])
    tmp[i, matchall] <- paste0(tmp[i, matchall], "unclassified ", gsub(".__", "", tmp[i, matchall[1] - 1]))
  }
}
tmp <- tmp%>%mutate_all(~ gsub("__unclassified", "unclas.", .))
# then reassign tmp to the raw table
tax_table(bacterias) <- as.matrix(tmp)


rm(tmp)

relabund_bacterias<-composicion_function(bacterias,20) ### 20 is the number of phyla, genera to plot

relabund_bacterias$phyla+ggtitle("Most abundant bacterial phyla")
##### top 20 most abundant bacterial phyla

relabund_bacterias$genera+ggtitle("Most abundant bacterial genera")
##### top 20 most abundant bacterial genera

# create taxon tables

# option 1 - phyla
table1<-psmelt(transform_sample_counts(tax_glom(bacterias,"Phylum"), function(x) x*100 / sum(x)))

table1<-table1%>%group_by(sample_type,Age_of_sample,Phylum)%>%summarize(mean=mean(Abundance),n=n(),sd=sd(Abundance),SE=sd/sqrt(n))%>%
mutate(relabund=paste0(round(mean,digits=3), " ± ", round(SE,digits=3)))%>%
dplyr::select(sample_type,Age_of_sample,Phylum,relabund)
table1$sample_type<-gsub("Vermicompost","vermicompost",table1$sample_type)
table1<-table1%>%pivot_wider(names_from = sample_type, values_from = relabund)

require(openxlsx)

table1X <- createWorkbook()
addWorksheet(table1X, "Table1")
writeData(table1X, sheet = "Table1", as_tibble(table1))
saveWorkbook(table1X, "Table1_16s_4_2.xlsx", overwrite = TRUE)

# option 2 - phyla
table1<-psmelt(transform_sample_counts(tax_glom(bacterias,"Phylum"), function(x) x*100 / sum(x)))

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
saveWorkbook(table1X, "Table1v2_16S_4_2.xlsx", overwrite = TRUE)

# option 2 - genus
table1<-psmelt(transform_sample_counts(tax_glom(bacterias,"Genus"), function(x) x*100 / sum(x)))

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
saveWorkbook(table1X, "Table1_v3_16s_4_2.xlsx", overwrite = TRUE)


#########################################################
#########################################################
############# UPSET PLOT as NICE VENN DIAGRAM ###########
#########################################################
#########################################################

{### another way of looking at how experimental treatments 
### share more or less bacterial ASVs

# rarefy data for plots - this data is already in RDAta file
# bacteriasRAREF1<-rarefy_even_depth(bacterias, sample.size = min(sample_sums(bacterias)),replace=FALSE, rngseed=T)
# bacteriasRAREF1 
# min(sample_sums(otu_table(bacteriasRAREF1)))
min(sample_sums(otu_table(bacteriasRAREF))) #25198

sample_data(bacteriasRAREF)$sample_type<-gsub("sewage_sludge","sludge",sample_data(bacteriasRAREF)$sample_type)
sample_data(bacteriasRAREF)$sample_type<-gsub("Vermicompost","vermicompost",sample_data(bacteriasRAREF)$sample_type)
sample_data(bacteriasRAREF)$sample_type<-factor(sample_data(bacteriasRAREF)$sample_type,levels=c("sludge","vermicompost"))
sample_data(bacteriasRAREF)$time<-sample_data(bacteriasRAREF)$Age_of_sample
sample_data(bacteriasRAREF)$time<-gsub("3_months","3",sample_data(bacteriasRAREF)$time)
sample_data(bacteriasRAREF)$time<-gsub("13_months","13",sample_data(bacteriasRAREF)$time)
sample_data(bacteriasRAREF)$time<-gsub("initial_sludge","0",sample_data(bacteriasRAREF)$time)
sample_data(bacteriasRAREF)$time<-factor(sample_data(bacteriasRAREF)$time,levels=c(0,3,13))

tmp<-data.frame(sample_data(bacteriasRAREF))
tmp <- tmp %>%
  mutate(group = interaction(time, sample_type, sep = "_"))
sample_data(bacteriasRAREF)<-tmp
rm(tmp)

my_comparisons <- list(
  c("13_sludge", "0_sludge"),
  c("13_vermicompost", "0_sludge"),
  c("3_vermicompost", "0_sludge"),
  c("13_sludge", "13_vermicompost"),
  c("3_vermicompost", "13_vermicompost")
)

groups_of_interest <- c(
  "0_sludge",
  "3_vermicompost",
  "13_vermicompost",
  "13_sludge"
)

ps <- bacteriasRAREF

# Extract OTU table
otu <- otu_table(ps)

# Convert to presence/absence
otu_pa <- otu
otu_pa.Data <- (otu_pa@.Data > 0) * 1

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
  filter(group %in% groups_of_interest) %>%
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

}

##### just to clarify
##### 1. Set Size = The "Grand Total"
##### 
##### The green bar for 13_vermicompost represents the total number of unique taxa found
##### in that group, regardless of whether they appear in other groups or not.
##### 
##### In our plot, this value is ~2,800. This means there are 2,800 taxa present in 13_vermicompost in total.
##### 
##### 2. Intersection Size = Specific "Buckets"
##### 
##### The blue vertical bars represent specific intersections (combinations).
##### 
##### Look at the first blue bar (1,514). If you look down at the red dots,
##### you will see a single dot for 13_vermicompost.
##### 
##### This number (1,514) represents the exclusive taxa—those found only in 13_vermicompost and in no other group.
##### as well as 143 of 3_vermicompost vs 13_vermicompost comparison indicate the number of ASVs shared between these two treatments
rm(taxa_list,taxa_cols,otu,meta,ps_pa,otu_pa,
groups_of_interest,my_comparisons)


###########################################################################
###########################################################################
##################### differential abundance tests ########################
###########################################################################
###########################################################################

prevalence_funcion(bacterias,0.05) ## lost 47% ASVs that comprise ~0.86% sequences
prevalence_funcion(bacterias,0.1) ## lost 63% ASVs that comprise ~1.95% sequences

bacterias_filt<-prevalence_funcion(bacterias,0.1) ## here I choose 0.1 you can choose other filtering levels
bacterias_filt<-bacterias_filt$physeq

filt_filos<-tax_glom(bacterias_filt,"Phylum")
filt_generos<-tax_glom(bacterias_filt,"Genus")

library(DESeq2)

#################################### MODIFY funcionDeseq2 ACCRODING TO EXP DESING

#  run funcionDeseq2 for ASVs, phyla and genera
deseq_filt_ASVs<-funcionDeseq2(bacterias_filt)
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

saveWorkbook(Supplementary_Tables, "Supplementary_Tables_16s_4_2.xlsx", overwrite = TRUE)

# plots - ignore next lines until HBP section

gut.deseq2.plotDESC<-deseq_filt_ASVs$results%>%group_by(term)%>%arrange(log2FoldChange)%>%
filter(log2FoldChange < 0 & padjustOK < 0.05)%>% slice_head(n = 6)
gut.deseq2.plotINC<-deseq_filt_ASVs$results%>%group_by(term)%>%arrange(desc(log2FoldChange))%>%
filter(log2FoldChange > 0 & padjustOK < 0.05)%>% slice_head(n = 6)

gut.deseq2.plot<-bind_rows(gut.deseq2.plotDESC,gut.deseq2.plotINC)

gut.deseq2.plot <- gut.deseq2.plot %>%
  mutate(across(
    c(Class, Order, Family, Genus, Species, Species.1), 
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

gutdeseqplot <- ggplot(gut.deseq2.plot, aes(y = species_label, x = log2FoldChange, color = term, size = baseMean)) +
  geom_point() +
  scale_color_manual(values = pal_jco("default")(length(unique(gut.deseq2.plot$term))))  +
  scale_size_continuous(range = c(5, 10)) +
  xlab("Log2 fold change") +
  ylab("Bacterial ASVs most affected by vermicomposting") +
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
dim(gut.deseq2.plot1) #48 17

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
  ylab("Bacterial genera most affected by vermicomposting") +
  theme(
    axis.text.y = element_text(size = 12),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 10)
  ) +
  labs(size = "Abundance (baseMean)", color = "Vermicomposting process")

print(gutdeseqplot1)  #### colorear y trabajar en Corel

gutdeseqplot+gutdeseqplot1+plot_annotation(tag_levels = 'A')



#########################################################
#########################################################
############ HUMAN BACTERIAL PATHOGENs ##################
#########################################################
#########################################################

### prepare a taxonomy with genus and species to cross with pathogen list

taxa<-data.frame(tax_table(bacterias))
taxa <- taxa %>%
  mutate(across(
    c(Class, Order, Family, Genus, Species, Species.1), 
    ~ str_replace(., "^unclas\\..*", "unclassified")
  ))
  

taxa <- taxa%>%mutate(HBPs=paste(Genus, Species.1,sep=" "))%>%
mutate(HBPs=ifelse(HBPs == "unclassified unclassified","unclassified",HBPs))

tax_table(bacterias)<-as.matrix(taxa)

### tax_reportOK<-readRDS(file.choose()) ### tax_reportOK.rds 
### tax_reportOK is already in data_16S.RData

## do an intersect with tax_table(bacterias)[,9] and tax_reportOK$preferred_name
## comment HBPs that are established/putative and they relabunds 
## and whether they pass the prevalence filtering step to enter in DESeq2

length(intersect(tax_table(bacterias)[,9],tax_reportOK$preferred_name))
#### 29 HBPs
HBPs_taxa<-intersect(tax_table(bacterias)[,9],tax_reportOK$preferred_name)
HBPs <- subset_taxa(bacterias, HBPs %in% HBPs_taxa)

HBPs_glom<-tax_glom(HBPs,"HBPs")

HBPs_glom_melted<-psmelt(HBPs_glom)

# funcionDeseq2 of HBP
library(DESeq2)
HBPs_deseq<-funcionDeseq2(HBPs) ### using ASVs
HBPs_glom_deseq<-funcionDeseq2(HBPs_glom) ### using HBP taxonomy, i.e. colapsing ASV into each HBP which is more intuitive

unloadNamespace("DESeq2")

require(openxlsx)

Supplementary_Table_HPB <- createWorkbook()

addWorksheet(Supplementary_Table_HPB, "Supplementary_Table_HPBs")
addWorksheet(Supplementary_Table_HPB, "Supplementary_Table_HPBs2")

writeData(Supplementary_Table_HPB, sheet = "Supplementary_Table_HPBs", as_tibble(HBPs_deseq$fullresults))
writeData(Supplementary_Table_HPB, sheet = "Supplementary_Table_HPBs2", as_tibble(HBPs_glom_deseq$fullresults))

saveWorkbook(Supplementary_Table_HPB, "Supplementary_Table_HPBs_16s_4_2.xlsx", overwrite = TRUE)

# FIGURE HBPs WITHOUT ASVs

HBPs_glom_melted<-HBPs_glom_melted %>%
  left_join(
    tax_reportOK %>% dplyr::select(preferred_name, status),
    by = c("HBPs" = "preferred_name")
  )
  

HBPs_glom_melted<-HBPs_glom_melted%>%mutate(toplot=paste(Phylum,HBPs,sep=" "))

HBPs_glom_melted_toplot<-HBPs_glom_melted%>%group_by(toplot,sample_type,time)%>%summarize(Abundance=mean(Abundance))

HBPs_glom_melted_toplot$sample_type<-gsub("sewage_sludge","sludge",HBPs_glom_melted_toplot$sample_type)
HBPs_glom_melted_toplot$sample_type<-gsub("Vermicompost","vermicompost",HBPs_glom_melted_toplot$sample_type)
HBPs_glom_melted_toplot$sample_type<-factor(HBPs_glom_melted_toplot$sample_type,levels=c("sludge","vermicompost"))
HBPs_glom_melted_toplot$time<-factor(HBPs_glom_melted_toplot$time,levels=c(0,3,13))

HBPs_glom_melted_toplot <- HBPs_glom_melted_toplot %>%
  mutate(Abundance2 = ifelse(Abundance == 0, NA, Abundance))
  
ggplot(HBPs_glom_melted_toplot, aes(x = sample_type, y = toplot, fill = log1p(Abundance2))) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(
    option = "C",
    name = "log(Abundance + 1)",
    limits = c(0, 5.5),
    oob = scales::squish,
    na.value = "grey90"
  ) +
  facet_nested(~ sample_type + time, space = "free_x", scales = "free_x") +
  xlab("Vermicomposting process") +
  ylab("Human bacterial pathogens") +
  theme_minimal() +
  theme(
    axis.text.y = ggtext::element_markdown(size = 12),  # <- enables bold in labels
    strip.background = element_rect(fill = "gray90", color = "black"),
    strip.text = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 10)
  )
  
# FIGURE HBPs WITH ASVs

HBPs_data<-psmelt(HBPs)
HBPs_data<-HBPs_data %>%
  left_join(
    tax_reportOK %>% dplyr::select(preferred_name, status),
    by = c("HBPs" = "preferred_name")
  )		

HBPs_data<-HBPs_data%>%mutate(toplot=paste(Phylum,HBPs,OTU,sep=" "))

HBPs_data_toplot<-HBPs_data%>%group_by(toplot,sample_type,time)%>%summarize(Abundance=mean(Abundance))
HBPs_data_toplot$sample_type<-gsub("sewage_sludge","sludge",HBPs_data_toplot$sample_type)
HBPs_data_toplot$sample_type<-gsub("Vermicompost","vermicompost",HBPs_data_toplot$sample_type)
HBPs_data_toplot$sample_type<-factor(HBPs_data_toplot$sample_type,levels=c("sludge","vermicompost"))
HBPs_data_toplot$time<-factor(HBPs_data_toplot$time,levels=c(0,3,13))
HBPs_data_toplot <- HBPs_data_toplot %>%
  mutate(Abundance2 = ifelse(Abundance == 0, NA, Abundance))

ggplot(HBPs_data_toplot, aes(x = sample_type, y = toplot, fill = log1p(Abundance2))) +
  geom_tile(color = "white") +
  scale_fill_viridis_c(
    option = "C",
    name = "log(Abundance + 1)",
    limits = c(0, 5.5),
    oob = scales::squish,
    na.value = "grey90"
  ) +
  facet_nested(~ sample_type + time, space = "free_x", scales = "free_x") +
  xlab("Vermicomposting process") +
  ylab("Human bacterial pathogens") +
  theme_minimal() +
  theme(
    axis.text.y = ggtext::element_markdown(size = 12),  # <- enables bold in labels
    strip.background = element_rect(fill = "gray90", color = "black"),
    strip.text = element_text(face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 10)
  )


###########################################################################
###########################################################################
############## alpha & beta-dive of bacterial communities #################
###########################################################################
###########################################################################

########################## alpha diversity
#if (!requireNamespace("remotes", quietly=TRUE))
#  install.packages("remotes")
#remotes::install_github("yiluheihei/microbiomeMarker")

library(microbiomeMarker)

alphadiv <- estimate_alfadiv_parallel(bacterias, b = 100, medidas = c("Observed", "InvSimpson", "Shannon", "FaithPD"), ncores = 5)

alphadiv$sample_type<-gsub("sewage_sludge","sludge",alphadiv$sample_type)
alphadiv$sample_type<-gsub("Vermicompost","vermicompost",alphadiv$sample_type)
alphadiv$sample_type<-factor(alphadiv$sample_type,levels=c("sludge","vermicompost"))
alphadiv$time<-factor(alphadiv$time,levels=c(0,3,13))

alphadiv$comb <- factor(
  with(alphadiv, paste(sample_type,time, sep = "_")),
  levels = c("sludge_0","sludge_13","vermicompost_3","vermicompost_13"))

# bar plots

ggplot(alphadiv,aes(x=interaction(sample_type,time), y=Observed,color=interaction(sample_type,time),
fill=interaction(sample_type,time))) +
stat_summary(fun = mean, geom = "bar",position = position_dodge2(width = 0.9,preserve="single")) + 
stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2,position = position_dodge(width = 0.9))+
ylab("Observed bacterial richness")+
guides(x = legendry::guide_axis_nested())+
theme(legend.position = "none",axis.title.x=element_blank())

ggplot(alphadiv,aes(x=interaction(sample_type,time), y=InvSimpson,color=interaction(sample_type,time),
fill=interaction(sample_type,time))) +
stat_summary(fun = mean, geom = "bar",position = position_dodge2(width = 0.9,preserve="single")) + 
stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2,position = position_dodge(width = 0.9))+
ylab("Bacterial diversity (inverse Simpson index)")+
guides(x = legendry::guide_axis_nested())+
theme(legend.position = "none",axis.title.x=element_blank())

ggplot(alphadiv,aes(x=interaction(sample_type,time), y=FaithPD,color=interaction(sample_type,time),
fill=interaction(sample_type,time))) +
stat_summary(fun = mean, geom = "bar",position = position_dodge2(width = 0.9,preserve="single")) + 
stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2,position = position_dodge(width = 0.9))+
ylab("Bacterial phylogenetic diversity (Faith index)")+
guides(x = legendry::guide_axis_nested())+
theme(legend.position = "none",axis.title.x=element_blank())

# box plots
library(cowplot)

alphadiv$plot1 <- factor(
  alphadiv$comb,
  levels = c("sludge_0", "sludge_13", "vermicompost_3", "vermicompost_13"),
  labels = c("S0", "S13", "V3", "V13")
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
  panel_border(colour = "black", size = 0.75),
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

faith <- ggplot(alphadiv, aes(x = plot1, y = FaithPD)) +
  labs(title = "Phylogenetic Diversity", x = "", y = "Faith's PD") +
  myTheme

library(cowplot)
plot_grid(observed, shan, invsimp, faith, ncol = 2, nrow = 2)

# table of alpha-diversity

table1 <- alphadiv %>%
  dplyr::select(sample_type, Age_of_sample, Observed, Shannon, InvSimpson, FaithPD) %>%
  pivot_longer(cols = c(Observed, Shannon, InvSimpson, FaithPD), 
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
saveWorkbook(table1X, "Table1_AlphaDiversity_16s_4_2.xlsx", overwrite = TRUE)

# STATISTICS alpha-diversity

## due to unbalanced design use univariate test
knitr::kable(bind_rows(
alphadiv%>%levene_test(Observed ~ comb),
alphadiv%>%levene_test(InvSimpson ~ comb),
alphadiv%>%levene_test(FaithPD ~ comb))%>%
mutate(variable=c("Observed","InvSimpson","FaithPD")),
caption = "Levene test for  Homogeneity of Variances")

knitr::kable(bind_rows(
rempsyc::nice_assumptions(lm(Observed ~ comb,alphadiv)),
rempsyc::nice_assumptions(lm(InvSimpson ~ comb,alphadiv)),
rempsyc::nice_assumptions(lm(FaithPD ~ comb,alphadiv))),
caption = "Other model assumptions")


#### given fails on ANOVA assumptions use non-parametric test

knitr::kable(bind_rows(
data.frame(alphadiv%>%kruskal_test(Observed~comb)),
data.frame(alphadiv%>%kruskal_test(InvSimpson~comb)),
data.frame(alphadiv%>%kruskal_test(FaithPD~comb)))%>%
mutate(variable=c("Observed","InvSimpson","FaithPD"))%>%
relocate(variable),caption = "Kruskal-Wallis test alpha diversity bacteria")

########## post hoc comparisons just compost vs vermicompost within each variety
# Define the indices
indices_bacteria <- c("Observed", "InvSimpson","FaithPD")

alphadiv <- alphadiv %>%
  mutate(group = interaction(time, sample_type, sep = "_"))

# 2. Define your specific pairs of interest
# Ensure these match your actual group levels exactly
my_comparisons <- list(
  c("13_sludge", "0_sludge"),
  c("13_vermicompost", "0_sludge"),
  c("3_vermicompost", "0_sludge"),
  c("13_sludge", "13_vermicompost"),
  c("3_vermicompost", "13_vermicompost")
)

posthoc_results_bacteria <- indices_bacteria %>%
  map_df(~{
    alphadiv %>%
      wilcox_test(as.formula(paste(.x, "~ group")), 
                  comparisons = my_comparisons,
                  p.adjust.method = "fdr") %>% # Using FDR for multiple testing
      mutate(variable = .x)
  }) %>%
  relocate(variable, group1, group2, p, p.adj)
  
knitr::kable(posthoc_results_bacteria, caption = "Within-Grape Post-hoc Comparisons (Wilcoxon test)")

# combine box plots and stats

library(ggpubr)

# 1. Define comparisons
my_comparisons <- list( 
  c("sludge_0", "sludge_13"), 
  c("sludge_0", "vermicompost_3"), 
  c("sludge_0", "vermicompost_13"), 
  c("sludge_13", "vermicompost_3"), 
  c("sludge_13", "vermicompost_13"),
  c("vermicompost_3", "vermicompost_13")
)

# Define the shorthand labels
short_labels <- c("S0", "S13", "V3", "V13")

# 2. Observed Richness
obs_plot <- ggplot(alphadiv, aes(factor(comb), Observed)) +
  geom_boxplot(aes(fill = factor(comb)), outlier.colour = "black", outlier.size = 0.5) + 
  geom_jitter(size = 0.5, shape = 1, width = 0.2) +
  panel_border(colour = "black", size = 0.5) + 
  scale_x_discrete(labels = short_labels) + # Add labels here
  ggtitle("Observed Richness") + labs(y = "ASV Count", x = "") +
  stat_compare_means(comparisons = my_comparisons, label = "p.signif", exact = FALSE) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))

# 3. Shannon Diversity
shan_plot <- ggplot(alphadiv, aes(factor(comb), Shannon)) +
  geom_boxplot(aes(fill = factor(comb)), outlier.colour = "black", outlier.size = 0.5) + 
  geom_jitter(size = 0.5, shape = 1, width = 0.2) +
  panel_border(colour = "black", size = 0.5) + 
  scale_x_discrete(labels = short_labels) + # Add labels here
  ggtitle("Shannon Diversity") + labs(y = "Index Score", x = "") +
  stat_compare_means(comparisons = my_comparisons, label = "p.signif", exact = FALSE) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))

# 4. Inverse Simpson
inv_plot <- ggplot(alphadiv, aes(factor(comb), InvSimpson)) +
  geom_boxplot(aes(fill = factor(comb)), outlier.colour = "black", outlier.size = 0.5) + 
  geom_jitter(size = 0.5, shape = 1, width = 0.2) +
  panel_border(colour = "black", size = 0.5) + 
  scale_x_discrete(labels = short_labels) + # Add labels here
  ggtitle("InvSimpson Diversity") + labs(y = "Index Score", x = "") +
  stat_compare_means(comparisons = my_comparisons, label = "p.signif", exact = FALSE) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))

# 5. Faith's Phylogenetic Diversity
faith_plot <- ggplot(alphadiv, aes(factor(comb), FaithPD)) +
  geom_boxplot(aes(fill = factor(comb)), outlier.colour = "black", outlier.size = 0.5) + 
  geom_jitter(size = 0.5, shape = 1, width = 0.2) +
  panel_border(colour = "black", size = 0.5) + 
  scale_x_discrete(labels = short_labels) + # Add labels here
  ggtitle("Phylogenetic Diversity") + labs(y = "Faith's PD", x = "") +
  stat_compare_means(comparisons = my_comparisons, label = "p.signif", exact = FALSE) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 45, hjust = 1))

# 6. Combine all plots
plot_grid(obs_plot, shan_plot, inv_plot, faith_plot, ncol = 2, nrow = 2, align = "hv")

########################## beta diversity
### transformations VST

filt_VST<-vst_trans(bacterias_filt)
filt_VST<-vst_trans(bacterias) ### you can compare filtered dataset with full dataset

meta<-data.frame(sample_data(filt_VST))
meta$sample<-row.names(meta)
meta$sample_type<-gsub("sewage_sludge","sludge",meta$sample_type)
meta$sample_type<-gsub("Vermicompost","vermicompost",meta$sample_type)

bray_bact<-ordinate(filt_VST,method="PCoA", "bray")
bray_bactD<-data.frame(bray_bact$vectors)%>%mutate(sample=row.names(bray_bact$vectors))
bray_bactD<-left_join(bray_bactD,meta)
bray_bactD$sample_type<-factor(bray_bactD$sample_type,levels=c("sludge","vermicompost"))
bray_bactD$time<-factor(bray_bactD$time,levels=c(0,3,13))

jacc_bact<-ordinate(filt_VST,method="PCoA", "jaccard", binary=TRUE)
jacc_bactD<-data.frame(jacc_bact$vectors)%>%mutate(sample=row.names(jacc_bact$vectors))
jacc_bactD<-left_join(jacc_bactD,meta)
jacc_bactD$sample_type<-factor(jacc_bactD$sample_type,levels=c("sludge","vermicompost"))
jacc_bactD$time<-factor(jacc_bactD$time,levels=c(0,3,13))

unifrac_bact<-ordinate(filt_VST,method="PCoA", "unifrac")
unifrac_bactD<-data.frame(unifrac_bact$vectors)%>%mutate(sample=row.names(unifrac_bact$vectors))
unifrac_bactD<-left_join(unifrac_bactD,meta)
unifrac_bactD$sample_type<-factor(unifrac_bactD$sample_type,levels=c("sludge","vermicompost"))
unifrac_bactD$time<-factor(unifrac_bactD$time,levels=c(0,3,13))

wunifrac_bact<-ordinate(filt_VST,method="PCoA", "wunifrac")
wunifrac_bactD<-data.frame(wunifrac_bact$vectors)%>%mutate(sample=row.names(wunifrac_bact$vectors))
wunifrac_bactD<-left_join(wunifrac_bactD,meta)
wunifrac_bactD$sample_type<-factor(wunifrac_bactD$sample_type,levels=c("sludge","vermicompost"))
wunifrac_bactD$time<-factor(wunifrac_bactD$time,levels=c(0,3,13))



wrap_plots(
ggplot(bray_bactD, aes(x=Axis.1,y=Axis.2,color=time,fill=time,shape=sample_type))+geom_point(size=5)+
ylab(paste("PCoA 2 (",round(100*bray_bact$values$Relative_eig[2],digits=2),"%)"))+
xlab(paste("PCoA 1 (",round(100*bray_bact$values$Relative_eig[1],digits=2),"%)"))+
scale_shape_manual(values=c(21,22))+ ggtitle("PCoA Bray-Curtis bacteria")+
theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank()),

ggplot(jacc_bactD, aes(x=Axis.1,y=Axis.2,color=time,fill=time,shape=sample_type))+geom_point(size=5)+
ylab(paste("PCoA 2 (",round(100*jacc_bact$values$Relative_eig[2],digits=2),"%)"))+
xlab(paste("PCoA 1 (",round(100*jacc_bact$values$Relative_eig[1],digits=2),"%)"))+
scale_shape_manual(values=c(21,22))+ ggtitle("PCoA Jaccard bacteria")+
theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank()),

ggplot(unifrac_bactD, aes(x=Axis.1,y=Axis.2,color=time,fill=time,shape=sample_type))+geom_point(size=5)+
ylab(paste("PCoA 2 (",round(100*unifrac_bact$values$Relative_eig[2],digits=2),"%)"))+
xlab(paste("PCoA 1 (",round(100*unifrac_bact$values$Relative_eig[1],digits=2),"%)"))+
scale_shape_manual(values=c(21,22))+ ggtitle("PCoA unweighted UniFrac bacteria")+
theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank()),

ggplot(wunifrac_bactD, aes(x=Axis.1,y=Axis.2,color=time,fill=time,shape=sample_type))+geom_point(size=5)+
ylab(paste("PCoA 2 (",round(100*wunifrac_bact$values$Relative_eig[2],digits=2),"%)"))+
xlab(paste("PCoA 1 (",round(100*wunifrac_bact$values$Relative_eig[1],digits=2),"%)"))+
scale_shape_manual(values=c(21,22))+ ggtitle("PCoA weighted UniFrac bacteria")+
theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank()),ncol=2)+ plot_annotation(tag_levels = 'A', tag_suffix = ')')

# adonis tests 

knitr::kable(bind_rows(data.frame(vegan::adonis2(phyloseq::distance(filt_VST,method="bray")~sample_data(filt_VST)$comb)%>%
mutate(distance="Bray-Curtis")),
data.frame(vegan::adonis2(phyloseq::distance(filt_VST,method="jaccard",binary="TRUE")~sample_data(filt_VST)$comb)%>%
mutate(distance="Jaccard")),
data.frame(vegan::adonis2(phyloseq::distance(filt_VST,method="unifrac")~sample_data(filt_VST)$comb)%>%
mutate(distance="unweighted UniFrac")),
data.frame(vegan::adonis2(phyloseq::distance(filt_VST,method="unifrac")~sample_data(filt_VST)$comb)%>%
mutate(distance="weighted UniFrac")))%>%
na.omit()%>%remove_rownames()%>%
relocate(distance))


library(dplyr)
library(ggplot2)
library(cowplot)

# make unique 16S alpha object
alpha_bact <- alphadiv %>%
  mutate(
    comb = factor(
      comb,
      levels = c("sludge_0", "sludge_13", "vermicompost_3", "vermicompost_13")
    ),
    plot1 = factor(
      comb,
      levels = c("sludge_0", "sludge_13", "vermicompost_3", "vermicompost_13"),
      labels = c("S0", "S13", "V3", "V13")
    )
  )

bact_theme <- list(
  geom_boxplot(aes(fill = plot1),
               outlier.colour = "black",
               outlier.size = 1,
               alpha = 0.7),
  geom_jitter(aes(color = plot1),
              size = 1,
              shape = 1,
              width = 0.2),
  theme_bw(),
  theme(
    axis.text.x = element_text(angle = 0),
    legend.position = "none",
    axis.title.x = element_blank()
  )
)

bact_observed <- ggplot(alpha_bact, aes(x = plot1, y = Observed)) +
  labs(title = "A. Richness", y = "Observed ASVs") +
  bact_theme

bact_shannon <- ggplot(alpha_bact, aes(x = plot1, y = Shannon)) +
  labs(title = "B. Diversity", y = "Shannon index") +
  bact_theme


bray_pcoa_bact <- ggplot(
  bray_bactD,
  aes(x = Axis.1, y = Axis.2,
      color = time, fill = time,
      shape = sample_type)
) +
  geom_point(size = 5) +
  ylab(paste0("PCoA 2 (", round(100 * bray_bact$values$Relative_eig[2], 2), "%)")) +
  xlab(paste0("PCoA 1 (", round(100 * bray_bact$values$Relative_eig[1], 2), "%)")) +
  scale_shape_manual(values = c(21, 22)) +
  ggtitle("C. Bray-Curtis") +
  theme_bw() +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

jaccard_pcoa_bact <- ggplot(
  jacc_bactD,
  aes(x = Axis.1, y = Axis.2,
      color = time, fill = time,
      shape = sample_type)
) +
  geom_point(size = 5) +
  ylab(paste0("PCoA 2 (", round(100 * jacc_bact$values$Relative_eig[2], 2), "%)")) +
  xlab(paste0("PCoA 1 (", round(100 * jacc_bact$values$Relative_eig[1], 2), "%)")) +
  scale_shape_manual(values = c(21, 22)) +
  ggtitle("D. Jaccard") +
  theme_bw() +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

bact_panel <- plot_grid(
  bact_observed,
  bact_shannon,
  bray_pcoa_bact,
  jaccard_pcoa_bact,
  ncol = 2
)

bact_panel

bact_letters <- data.frame(
  plot1 = factor(c("S0","S13","V3","V13"),
                 levels = c("S0","S13","V3","V13")),
  Observed = c("a","b","b","c"),
  Shannon  = c("a","b","b","c")
)

obs_letters <- bact_letters %>%
  mutate(
    y = max(alpha_bact$Observed, na.rm = TRUE) * 1.05
  )

bact_observed <- ggplot(alpha_bact,
                        aes(x = plot1, y = Observed)) +
  labs(title = "A. Richness", y = "Observed ASVs") +
  bact_theme +
  geom_text(
    data = obs_letters,
    aes(x = plot1, y = y, label = Observed),
    inherit.aes = FALSE,
    fontface = "bold",
    size = 5
  )
shan_letters <- bact_letters %>%
  mutate(
    y = max(alpha_bact$Shannon, na.rm = TRUE) * 1.05
  )

bact_shannon <- ggplot(alpha_bact,
                       aes(x = plot1, y = Shannon)) +
  labs(title = "B. Diversity", y = "Shannon index") +
  bact_theme +
  geom_text(
    data = shan_letters,
    aes(x = plot1, y = y, label = Shannon),
    inherit.aes = FALSE,
    fontface = "bold",
    size = 5
  )

bact_observed <- ggplot(alpha_bact, aes(x = plot1, y = Observed)) +
  labs(title = "Richness", y = "Observed ASVs") +
  bact_theme

bact_shannon <- ggplot(alpha_bact, aes(x = plot1, y = Shannon)) +
  labs(title = "Diversity", y = "Shannon index") +
  bact_theme

# adonis pairwise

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

knitr::kable(pairwise_adonis2(phyloseq::distance(filt_VST,method="unifrac"), factor(sample_data(filt_VST)$comb)))

knitr::kable(pairwise_adonis2(phyloseq::distance(filt_VST,method="wunifrac"), factor(sample_data(filt_VST)$comb)))


#############################################################################
#############################################################################
################### picrust2 ################################################
#############################################################################
#############################################################################
##### this was already done to run picrust2
##### otus<-data.frame(cbind(seqs=taxa_names(bacteriasRAREF),t(otu_table(bacteriasRAREF))))
##### write.table(otus, "bacterias.txt",quote=F,sep="\t",row.names=FALSE)
##### Biostrings::writeXStringSet(refseq(bacteriasRAREF),"bacterias.fasta",format="fasta",width=max(Biostrings::width(refseq(bacteriasRAREF))))

##### rm(otus)

##### picrust2_pipeline.py -s bacterias.fasta -i bacterias.txt -o picrust2_output -p 20 --verbose --per_sequence_contrib
##### picrust2_pipeline.py -s bacterias.fasta -i bacterias.txt -o picrust2_outputCONTRI -p 20 --verbose --per_sequence_contrib --stratified


#### control for picrust2 running efficiency
### this file is already in data_16S.RData
### NSTI<-data.frame(data.table::fread(file.choose()))  ### weighted_nsti.tsv.gz
mean(NSTI$weighted_NSTI)  
### 0.04813548 - That is an excellent result for a PICRUSt2 analysis. A mean Weighted NSTI (Nearest Sequenced Taxon Index) of 0.048 indicates high confidence in your functional predictions.
sd(NSTI$weighted_NSTI)/sqrt(length(NSTI$weighted_NSTI)) 
## 0.001036548 - The Standard Error (SE) of 0.001 indicates that your functional predictions are not just accurate on average, but are also highly consistent across all your samples.


### this file is already in data_16S.RData
### picrust2<-data.frame(data.table::fread(file.choose()))  ### pred_metagenome_unstrat.tsv.gz in folder picrust2_output

picrust2$function.<-gsub("ko:","",picrust2$function.)
picrust2a<-picrust2%>%dplyr::rename(kos = 1)
rownames(picrust2a)<-picrust2a$kos
picrust2a$kos<-NULL
colnames(picrust2a)

kos2 <- pivot_longer(picrust2, cols= VCM176:"VCM235", names_to = "sample", values_to="abundance")

library(KEGGREST)


pathwaysX <- keggList("pathway")
pathwaysX<-data.frame(pathwaysX)
pathwaysX$path<-rownames(pathwaysX)
rownames(pathwaysX)<-NULL
pathwaysX$path <-gsub("map", "ko", pathwaysX$path)

################### pick some pathways used by us in other manuscripts formely
########## please explore data for more relevant pathways, KOs.....
aa<-length(keggLink("ko", "ko01230"))
aminoacids<-data.frame(pathway=rep("Biosynthesis of amino acids",length(aa)),function.=keggLink("ko", "ko01230"))
aminoacids$function.<-gsub("ko:","",aminoacids$function.)

bis<-length(keggLink("ko", "ko00363"))
Bispheno_degr<-data.frame(pathway=rep("Bisphenol degradation",length(aa)),function.=keggLink("ko", "ko00363"))
Bispheno_degr$function.<-gsub("ko:","",Bispheno_degr$function.)

Fu<-length(keggLink("ko", "ko00365"))
Furfural_degr<-data.frame(pathway=rep("Furfural degradation",length(aa)),function.=keggLink("ko", "ko00365"))
Furfural_degr$function.<-gsub("ko:","",Furfural_degr$function.)

#############################################
############################################## KOs 
##############################################

## nitrogen cycle
nitr_fix<-c("K02586","K02591","K02588","K00531","K00536")
denitr_nitra_nitri<-c("K00370","K00376","K00371","K00374","K02567","K02568","K00368","K15864","K04561","K02305","K15877")
dismi_nitra_red<-c("K00370","K00371","K00374","K02567","K02568","K00362","K00363","K03385","K15876")
nitrification<-c("K10944","K10945","K10946","K10535","K00370","K00371")
assi_nitra_red<-c("K00367","K10534","K00372","K00360","K00366","K17877")

nitrogen <- c(nitr_fix,denitr_nitra_nitri,dismi_nitra_red,nitrification,assi_nitra_red)
rm(nitr_fix,denitr_nitra_nitri,dismi_nitra_red,nitrification,assi_nitra_red)

## cellulose metabolism
#cellulose_metab<-c("K00104","K00134","K00428","K00429","K00430","K00432","K00433","K01044","K01048","K01176","K01179","K01181","K01182","K01187","K01188","K01190","K01191","K01192",
#"K01193","K01194","K01195","K01198","K01199","K01206","K01209","K01212","K01218","K01222","K01223","K01224","K01225","K01226","K01232","K01236","K02759","K02760","K02761","K03386",
#"K03781","K03782","K03862","K03863","K03927","K03928","K05349","K05350","K05989","K07405","K07406","K07407","K11065","K12111","K12112","K12308")
#cello_oligosaccharides<-c("K00134","K01193","K01194","K01226","K01232","K01236","K02759","K02760","K02761","K05989")
#cellobiose<-c("K01182","K01187","K01188","K01199","K01222","K01223","K01225","K05349","K05350")
#hemicellulose<-c("K01048","K01176","K01179","K01181","K01190","K01191","K01192","K01195","K01198","K01206","K01209","K01212","K01218","K01224","K03927","K03928")
#lignin<-c("K00104","K00428","K00429","K00430","K00432","K00433","K03386","K03781","K03782","K03862","K03863","K11065")				

#cellulose_metabolism <- c(cellulose_metab, cello_oligosaccharides, cellobiose,hemicellulose,lignin)


#Antibiotic synthesis
Cycloserine<-c("K19741","K19723","K19726","K19725","K19724","K19727")
Bacilysin<-c("K19546","K19547","K19550","K19549","K19548","K13037")
Terpentecin<-c("K19835","K19834")
Pentalenolactone<-c("K12250","K15907","K18056","K17747","K18091","K18057","K17476")
Penicillin<-c("K12743","K04126","K10852")
Cephamycin_C<-c("K12743","K04126","K04127","K12744","K12745","K04128","K18062","K18063")
Carbapenem<-c("K18317","K18316","K18315")
Nocardicin_A<-c("K19102","K19103","K05375","K19104","K19105","K19106")
clavulanic_acid<-c("K12673","K12674","K12675","K12676","K12677")
tylosin<-c("K15988","K15989","K15990","K15992","K15991","K15993","K15994","K15995","K15996")
Erythromycin<-c("K10817","K14366","K14367","K14368","K15997","K14370","K14369") 
Oleandomycin<-c("K16007","K16008","K16009","K13320","K16010")
Pikromycin<-c("K16000","K16001","K16002","K16003","K16004","K16005","K16006")  
Avermectin<-c("K14371","K14372","K14373","K14374","K14375")
Dihydrokalafungin<-c("K05556","K14626","K14627","K14628","K14629","K14630","K14631","K14632")
tetracycline<-c("K14251","K14252","K14253","K14254","K14255","K14256","K21301")
Chlortetracycline<-c("K14251","K14252","K14253","K14254","K14255","K14256","K21301","K14257","K21297")
Mithramycin<-c("K15959","K15960","K15961","K15963","K15964","K15965","K15966","K15967")
Tetracenomycin<-c("K15968","K15969","K15886","K15970","K15971")
Rebeccamycin<-c("K14266","K19884","K19885","K19886","K19887","K19888")
Pyrrolnitrin<-c("K14266","K19981","K14257","K19982")
Staurosporine<-c("K20075","K20076","K20077","K20078","K20079","K20080","K20081","K20082")
Violacein<-c("K20086","K20087","K20088","K20089","K20090")
Validamycin_A<-c("K19969","K20431","K20432","K20433","K20434","K20435","K20436","K20437","K20438")
Maduropeptin<-c("K21183","K21181","K21182","K21188","K16431","K21184","K21185","K21189","K21190")
Kedarcidin_1<-c("K21221","K21222","K21223","K21224","K21225")
Kedarcidin_2<-c("K21183","K21227","K21228","K16431","K21185")
Calicheamicin_1<-c("K21254","K21255","K21256","K21257","K21258")
Calicheamicin<-c("K21254","K21255","K21256","K21257","K21258","K21259","K21260","K21261","K21262","K21263")
Pyocyanine<-c("K13063","K20261","K06998","K20260","K20262","K21103","K20940")
Streptomycin<-c("K00844","K12407","K00845","K01835","K15778","K01858","K01092","K00010","K05957","K04339","K04340","K00973","K01710","K01790","K00067","K04341","K04342","K12570")

antibioticos<-c(Cycloserine,Bacilysin,Terpentecin,Pentalenolactone,Penicillin,Cephamycin_C,Carbapenem,Nocardicin_A,
                clavulanic_acid,tylosin,Erythromycin,Oleandomycin,Pikromycin, Avermectin,Dihydrokalafungin,tetracycline,
                Chlortetracycline,Mithramycin,Tetracenomycin,Rebeccamycin,Pyrrolnitrin,Staurosporine,Violacein,
                Validamycin_A,Maduropeptin,Kedarcidin_1,Kedarcidin_2,Calicheamicin_1,Calicheamicin,Pyocyanine,Streptomycin)
rm(Cycloserine,Bacilysin,Terpentecin,Pentalenolactone,Penicillin,Cephamycin_C,Carbapenem,Nocardicin_A,
   clavulanic_acid,tylosin,Erythromycin,Oleandomycin,Pikromycin, Avermectin,Dihydrokalafungin,tetracycline,
   Chlortetracycline,Mithramycin,Tetracenomycin,Rebeccamycin,Pyrrolnitrin,Staurosporine,Violacein,
   Validamycin_A,Maduropeptin,Kedarcidin_1,Kedarcidin_2,Calicheamicin_1,Calicheamicin,Pyocyanine,Streptomycin)

## plant hormones
giberellin<-c("K04125","K04124","K12919")  
etileno<-c("K00789","K20772","K01762","K05933")
acidoabsicico<-c("K15746","K15747","K09838","K14594","K09840","K09841","K09842")
acidosalicilico<-c("K14579","K14580","K14578","K14581","K14582","K14583","K14584","K14585","K00152")
auxina<-c("K18848","K11816","K01426","K03397","K13692","K01501","K11817","K00128","K00149","K14085")
brasilonido<-c("K12640","K15639","K12640")
zeatincitoquinina<-c("K10760","K10717","K00279","K13492","K13493","K13494","K00791","K13495")

plant_horm<-c(giberellin,etileno,acidoabsicico,acidosalicilico,auxina,brasilonido,zeatincitoquinina)
rm(giberellin,etileno,acidoabsicico,acidosalicilico,auxina,brasilonido,zeatincitoquinina)


################ antiobiotic resistence

################
beta_Lactamase_Resistance<-unique(c("K18698","K18699","K18767","K18797","K19097","K19317","K18796","K18768","K18970",
                                    "K19316","K22346","K18795","K19218","K19217","K18794","K19318","K18971","K18793","K19319","K19320","K19321","K19322",
                                    "K18972","K21266","K18973","K19211","K18791","K18792","K18976","K19210","K19212","K18790","K19098","K19209","K19213",
                                    "K21276","K21277","K22331","K22332","K22333","K22334","K22335","K22351","K22352","K19095","K19096","K19100","K19101",
                                    "K19214","K19215","K20319","K20320","K18782","K18781","K18780","K19099","K19216"))
tetracicline_Resistance<-unique(c("K08151","K08168","K18214","K18215","K18218","K18216","K18217","K19542","K18233","K18220","K18221"))
Aminoglycoside_Resistance<-unique(c("K17840","K03395","K19275","K19276","K19277","K00662","K18815","K19278","K18816","K19301","K00663","K19883",
                                    "K19313","K19063","K19314","K19273","K17881","K00984","K17882","K19544","K05593","K19279","K17910","K19883","K19272","K19300","K19299",
                                    "K19274","K19543","K19315","K00897","K10673","K18817","K12570","K04343","K17880","K18844","K18845","K18846"))
Macrolide_Lincosamide_Streptogramin_Resistance<-unique(c("K00561","K14336","K15632","K18230","K18231","K19349","K19350","K18232",
                                                         "K19541","K08217","K18833","K08160","K06880","K18235","K19545","K18236","K18234","K21251","K06979"))
phenicol_Resistance<-unique(c("K18552","K18552","K18552","K18552","K18553","K18553","K18553","K18553","K19646","K19646","K07552",
                              "K19271","K00638","K00638","K00638","K00638","K00638","K00638","K18554","K15632"))
Sulfonamide_Resistance<-unique(c("K18974","K18824","K18825"))
Trimethoprim_Resistance<-unique(c("K18589","K19643","K18590","K18589","K19644","K18589","K18590","K18591","K19645"))
Quinolone_Resistance<-unique(c("K08167","K18555"))
Rifamycin_Resistance<-unique(c("K19062","K21288","K22579","K21267"))
Fosfomycin_Resistance<-unique(c("K21253","K21264","K21265","K11210","K21252"))

resistencias <-unique(c(beta_Lactamase_Resistance,tetracicline_Resistance,Aminoglycoside_Resistance,Macrolide_Lincosamide_Streptogramin_Resistance,phenicol_Resistance,
                        Sulfonamide_Resistance,Trimethoprim_Resistance,Quinolone_Resistance,Rifamycin_Resistance,Fosfomycin_Resistance))
rm(beta_Lactamase_Resistance,tetracicline_Resistance,Aminoglycoside_Resistance,Macrolide_Lincosamide_Streptogramin_Resistance,phenicol_Resistance,
   Sulfonamide_Resistance,Trimethoprim_Resistance,Quinolone_Resistance,Rifamycin_Resistance,Fosfomycin_Resistance)


nitrogeno <- data.frame(pathway=rep("Nitrogen metabolism", length((nitrogen))), function.=nitrogen)
hormonas <- data.frame(pathway=rep("Plant hormone synthesis", length((plant_horm))), function.=plant_horm)
resist <- data.frame(pathway=rep("Antibiotic resistance", length((resistencias))), function.=resistencias)
antibiot <- data.frame(pathway=rep("Antibiotic synthesis", length((antibioticos))), function.=antibioticos)

tabla_troncha <- rbind(aminoacids, Bispheno_degr,Furfural_degr,nitrogeno, hormonas, resist, antibiot)

juntis <- inner_join(kos2, tabla_troncha, join_by(function.))

juntis <- left_join(juntis,meta) ## meta comes from beta diversity analysis
juntisDEF <- juntis %>% dplyr::select(abundance,pathway,sample_type,time)
juntisDEF$sample_type<-factor(juntisDEF$sample_type,levels=c("sludge","vermicompost"))
juntisDEF$time<-factor(juntisDEF$time,levels=c(0,3,13))


juntisDEF$comb <- factor(
  with(juntisDEF, paste(sample_type,time, sep = "_")),
  levels = c("sludge_0","sludge_13","vermicompost_3","vermicompost_13"))

# bar plots

ggplot(juntisDEF,aes(x=interaction(sample_type,time), y=abundance,color=interaction(sample_type,time),
fill=interaction(sample_type,time))) +
stat_summary(fun = mean, geom = "bar",position = position_dodge2(width = 0.9,preserve="single")) + 
stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2,position = position_dodge(width = 0.9))+
ylab("Gene abundance (counts)")+
guides(x = legendry::guide_axis_nested())+
theme(legend.position = "none",axis.title.x=element_blank())+facet_wrap(~pathway,scale="free")

#  box plots

library(dplyr)

letters_df <- juntisDEF %>%
  mutate(group = interaction(sample_type, time)) %>%
  group_by(pathway, group) %>%
  summarise(
    y = max(abundance, na.rm = TRUE) * 1.10,
    .groups = "drop"
  ) %>%
  mutate(letter = c("a", "b", "b", "c")) # replace with your letters

ggplot(juntisDEF, aes(x = interaction(sample_type, time), y = abundance, 
                      color = interaction(sample_type, time),
                      fill = interaction(sample_type, time))) +
  # Use geom_boxplot with alpha so the jitter points are visible
  geom_boxplot(alpha = 0.6, outlier.shape = NA) + 
  # Add jitter to show individual samples
  geom_jitter(width = 0.2, alpha = 0.5, size = 1) +
  ylab("Gene abundance (counts)") +
  guides(x = legendry::guide_axis_nested()) +
  theme_bw() +
  theme(
    legend.position = "none",
    axis.title.x = element_blank(),
    strip.background = element_rect(fill = "white") # Clean facet labels
  ) +
  facet_wrap(~pathway, scales = "free")






library(dplyr)
library(ggplot2)

# Prepare data: keep furfural, remove plant hormone + bisphenol
juntisDEF_plot1 <- juntisDEF %>%
  mutate(
    group = interaction(sample_type, time),
    group = factor(
      group,
      levels = c(
        "sludge.0",
        "sludge.13",
        "vermicompost.3",
        "vermicompost.13"
      )
    )
  ) %>%
  filter(
    !pathway %in% c(
      "Plant hormone synthesis",
      "Bisphenol degradation"
    )
  )

# Letters above bars
letters_df <- juntisDEF_plot %>%
  group_by(pathway, group) %>%
  summarise(
    mean_abund = mean(abundance, na.rm = TRUE),
    se_abund = sd(abundance, na.rm = TRUE) / sqrt(n()),
    y = mean_abund + se_abund * 2,
    .groups = "drop"
  ) %>%
  mutate(
    letter = case_when(
      grepl("Antibiotic Resistance", pathway, ignore.case = TRUE) &
        group == "sludge.0" ~ "a",
      grepl("Antibiotic Resistance", pathway, ignore.case = TRUE) ~ "b",
      
      grepl("Antibiotic Synthesis", pathway, ignore.case = TRUE) &
        group == "sludge.0" ~ "a",
      grepl("Antibiotic Synthesis", pathway, ignore.case = TRUE) ~ "b",
      
      grepl("Biosynthesis of amino acids", pathway, ignore.case = TRUE) &
        group == "sludge.0" ~ "a",
      grepl("Biosynthesis of amino acids", pathway, ignore.case = TRUE) ~ "b",
      
      grepl("Nitrogen metabolism", pathway, ignore.case = TRUE) &
        group == "sludge.0" ~ "a",
      grepl("Nitrogen metabolism", pathway, ignore.case = TRUE) ~ "b",
      
      grepl("Furfural degradation", pathway, ignore.case = TRUE) &
        group %in% c("sludge.0", "vermicompost.13") ~ "a",
      grepl("Furfural degradation", pathway, ignore.case = TRUE) &
        group %in% c("sludge.13", "vermicompost.3") ~ "b",
      
      TRUE ~ ""
    )
  )

# Barplot with letters
ggplot(juntisDEF_plot1, aes(
  x = group,
  y = abundance,
  color = group,
  fill = group
)) +
  stat_summary(
    fun = mean,
    geom = "bar",
    position = position_dodge2(width = 0.9, preserve = "single")
  ) +
  stat_summary(
    fun.data = mean_se,
    geom = "errorbar",
    width = 0.2,
    position = position_dodge(width = 0.9)
  ) +
  ylab("Gene abundance (counts)") +
  guides(x = legendry::guide_axis_nested()) +
  theme_bw() +
  theme(
    legend.position = "none",
    axis.title.x = element_blank(),
    strip.background = element_rect(fill = "white")
  ) +
  facet_wrap(~pathway, scales = "free")


####################### STATISTICS
## due to unbalanced design use univariate test
# Levene Test for each pathway
levene_results <- juntisDEF %>%
  group_by(pathway) %>%
  levene_test(abundance ~ comb)

# Nice Assumptions (rempsyc) loop
# We use map to handle the lm objects within each group
assumptions_results <- juntisDEF %>%
  split(.$pathway) %>% 
  map_dfr(~{
    model <- lm(abundance ~ comb, data = .x)
    rempsyc::nice_assumptions(model) %>%
      mutate(pathway = unique(.x$pathway))
  }) %>%
  relocate(pathway)

knitr::kable(levene_results, caption = "Levene Test per Pathway")

knitr::kable(assumptions_results, caption = "Model Assumptions per Pathway")


#### given fails on ANOVA assumptions use non-parametric test

pathway_kruskal <- juntisDEF %>%
  group_by(pathway) %>%
  group_modify(~ {
    # Run Kruskal test for abundance in this specific pathway
    res <- .x %>% kruskal_test(abundance ~ comb)
    return(res)
  })

knitr::kable(pathway_kruskal, caption = "Kruskal-Wallis results per Pathway")


########## post hoc comparisons just compost vs vermicompost within each variety
# Define the indices
indices_paths <- unique(juntisDEF$pathway)

juntisDEF <- juntisDEF %>%
  mutate(group = interaction(time, sample_type, sep = "_"))

# 2. Define your specific pairs of interest
# Ensure these match your actual group levels exactly
my_comparisons <- list(
  c("13_sludge", "0_sludge"),
  c("13_vermicompost", "0_sludge"),
  c("3_vermicompost", "0_sludge"),
  c("13_sludge", "13_vermicompost"),
  c("3_vermicompost", "13_vermicompost")
)

posthoc_pathways <- juntisDEF %>%
  group_by(pathway) %>%
  group_modify(~ {
    .x %>%
      wilcox_test(abundance ~ group, 
                  comparisons = my_comparisons,
                  p.adjust.method = "fdr")
  }) %>%
  # Clean up the output
  relocate(pathway, group1, group2, p, p.adj)
  
knitr::kable(posthoc_pathways, caption = "Within-Grape Post-hoc Comparisons (Wilcoxon test)")

write.xlsx(posthoc_pathways, "Pathway_Posthoc_Comparisons_16s_4_2.xlsx", overwrite = TRUE)


## alpha and beta-diversity from PICRUST2

picrust2_physeq<-phyloseq(otu_table(as.matrix(picrust2a),taxa_are_rows=TRUE),sample_data(sample_data(bacterias)))
picrust2_physeq<-filter_taxa(picrust2_physeq, function(x) sum(x) > 0, TRUE) ### remove kos with 0 across all samples
head(otu_table(picrust2_physeq))
head(sample_data(picrust2_physeq))


########################## alpha diversity PICRUST2
alphadiv_PICRUST2 <- estimate_alfadiv_parallel(picrust2_physeq, b = 100, medidas = c("Observed", "InvSimpson"), ncores = 5)
alphadiv_PICRUST2$sample_type<-gsub("sewage_sludge","sludge",alphadiv_PICRUST2$sample_type)
alphadiv_PICRUST2$sample_type<-gsub("Vermicompost","vermicompost",alphadiv_PICRUST2$sample_type)
alphadiv_PICRUST2$sample_type<-factor(alphadiv_PICRUST2$sample_type,levels=c("sludge","vermicompost"))
alphadiv_PICRUST2$time<-factor(alphadiv_PICRUST2$time,levels=c(0,3,13))

alphadiv_PICRUST2$comb <- factor(
  with(alphadiv_PICRUST2, paste(sample_type,time, sep = "_")),
  levels = c("sludge_0","sludge_13","vermicompost_3","vermicompost_13"))

# bar plots

ggplot(alphadiv_PICRUST2,aes(x=interaction(sample_type,time), y=Observed,color=interaction(sample_type,time),
fill=interaction(sample_type,time))) +
stat_summary(fun = mean, geom = "bar",position = position_dodge2(width = 0.9,preserve="single")) + 
stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2,position = position_dodge(width = 0.9))+
ylab("Observed bacterial richness")+
guides(x = legendry::guide_axis_nested())+
theme(legend.position = "none",axis.title.x=element_blank())

ggplot(alphadiv_PICRUST2,aes(x=interaction(sample_type,time), y=InvSimpson,color=interaction(sample_type,time),
fill=interaction(sample_type,time))) +
stat_summary(fun = mean, geom = "bar",position = position_dodge2(width = 0.9,preserve="single")) + 
stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.2,position = position_dodge(width = 0.9))+
ylab("Bacterial diversity (inverse Simpson index)")+
guides(x = legendry::guide_axis_nested())+
theme(legend.position = "none",axis.title.x=element_blank())

# box plots

ggplot(alphadiv_PICRUST2, aes(x = interaction(sample_type, time), y = Observed, 
                              color = interaction(sample_type, time), 
                              fill = interaction(sample_type, time))) +
  # Use geom_boxplot instead of stat_summary
  geom_boxplot(alpha = 0.5, outlier.shape = NA) + 
  # Optional: add points to show individual samples
  geom_jitter(width = 0.2, alpha = 0.7) +
  ylab("Observed bacterial richness") +
  guides(x = legendry::guide_axis_nested()) +
  theme_bw() + # Adding a clean theme
  theme(legend.position = "none", axis.title.x = element_blank())

ggplot(alphadiv_PICRUST2, aes(x = interaction(sample_type, time), y = InvSimpson, 
                              color = interaction(sample_type, time), 
                              fill = interaction(sample_type, time))) +
  # Use geom_boxplot instead of stat_summary
  geom_boxplot(alpha = 0.5, outlier.shape = NA) + 
  # Optional: add points to show individual samples
  geom_jitter(width = 0.2, alpha = 0.7) +
  ylab("Bacterial diversity (inverse Simpson index)") +
  guides(x = legendry::guide_axis_nested()) +
  theme_bw() +
  theme(legend.position = "none", axis.title.x = element_blank())

####################### STATISTICS
## due to unbalanced design use univariate test
knitr::kable(bind_rows(
alphadiv_PICRUST2%>%levene_test(Observed ~ comb),
alphadiv_PICRUST2%>%levene_test(InvSimpson ~ comb))%>%
mutate(variable=c("Observed","InvSimpson")),
caption = "Levene test for  Homogeneity of Variances")


knitr::kable(bind_rows(
rempsyc::nice_assumptions(lm(Observed ~ comb,alphadiv_PICRUST2)),
rempsyc::nice_assumptions(lm(InvSimpson ~ comb,alphadiv_PICRUST2))),
caption = "Other model assumptions")

#### given fails on ANOVA assumptions use non-parametric test

knitr::kable(bind_rows(
data.frame(alphadiv_PICRUST2%>%kruskal_test(Observed~comb)),
data.frame(alphadiv_PICRUST2%>%kruskal_test(InvSimpson~comb)))%>%
mutate(variable=c("Observed","InvSimpson"))%>%
relocate(variable),caption = "Kruskal-Wallis test alpha diversity picrust2")


########## post hoc comparisons just compost vs vermicompost within each variety
# Define the indices
indices_bacteria_picrust <- c("Observed", "InvSimpson")

alphadiv_PICRUST2 <- alphadiv_PICRUST2 %>%
  mutate(group = interaction(time, sample_type, sep = "_"))

# 2. Define your specific pairs of interest
# Ensure these match your actual group levels exactly
my_comparisons <- list(
  c("13_sludge", "0_sludge"),
  c("13_vermicompost", "0_sludge"),
  c("3_vermicompost", "0_sludge"),
  c("13_sludge", "13_vermicompost"),
  c("3_vermicompost", "13_vermicompost")
)

posthoc_results_picrust2 <- indices_bacteria_picrust %>%
  map_df(~{
    alphadiv_PICRUST2 %>%
      wilcox_test(as.formula(paste(.x, "~ group")), 
                  comparisons = my_comparisons,
                  p.adjust.method = "fdr") %>% # Using FDR for multiple testing
      mutate(variable = .x)
  }) %>%
  relocate(variable, group1, group2, p, p.adj)

  
knitr::kable(posthoc_results_picrust2, caption = "Within-Grape Post-hoc Comparisons (Wilcoxon test)")


########################## beta diversity PICRUST2

metaP<-data.frame(sample_data(picrust2_physeq))
metaP$sample<-row.names(metaP)
metaP$sample_type<-gsub("sewage_sludge","sludge",metaP$sample_type)
metaP$sample_type<-gsub("Vermicompost","vermicompost",metaP$sample_type)
metaP$comb <- factor(
  with(metaP, paste(sample_type,time, sep = "_")),
  levels = c("sludge_0","sludge_13","vermicompost_3","vermicompost_13"))
 
sample_data(picrust2_physeq)<-metaP

bray_picrust<-ordinate(picrust2_physeq,method="PCoA", "bray")
bray_picrustD<-data.frame(bray_bact$vectors)%>%mutate(sample=row.names(bray_bact$vectors))
bray_picrustD<-left_join(bray_picrustD,metaP)
bray_picrustD$sample_type<-factor(bray_picrustD$sample_type,levels=c("sludge","vermicompost"))
bray_picrustD$time<-factor(bray_picrustD$time,levels=c(0,3,13))

jacc_picrust<-ordinate(picrust2_physeq,method="PCoA", "jaccard", binary=TRUE)
jacc_picrustD<-data.frame(jacc_picrust$vectors)%>%mutate(sample=row.names(jacc_picrust$vectors))
jacc_picrustD<-left_join(jacc_picrustD,metaP)
jacc_picrustD$sample_type<-factor(jacc_picrustD$sample_type,levels=c("sludge","vermicompost"))
jacc_picrustD$time<-factor(jacc_picrustD$time,levels=c(0,3,13))

wrap_plots(
ggplot(bray_picrustD, aes(x=Axis.1,y=Axis.2,color=time,fill=time,shape=sample_type))+geom_point(size=5)+
ylab(paste("PCoA 2 (",round(100*bray_picrust$values$Relative_eig[2],digits=2),"%)"))+
xlab(paste("PCoA 1 (",round(100*bray_picrust$values$Relative_eig[1],digits=2),"%)"))+
scale_shape_manual(values=c(21,22))+ ggtitle("PCoA Bray-Curtis picrust")+
theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank()),

ggplot(jacc_picrustD, aes(x=Axis.1,y=Axis.2,color=time,fill=time,shape=sample_type))+geom_point(size=5)+
ylab(paste("PCoA 2 (",round(100*jacc_picrust$values$Relative_eig[2],digits=2),"%)"))+
xlab(paste("PCoA 1 (",round(100*jacc_picrust$values$Relative_eig[1],digits=2),"%)"))+
scale_shape_manual(values=c(21,22))+ ggtitle("PCoA Jaccard picrust")+
theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank()),ncol=2)+ plot_annotation(tag_levels = 'A', tag_suffix = ')')


knitr::kable(bind_rows(data.frame(vegan::adonis2(phyloseq::distance(picrust2_physeq,method="bray")~sample_data(picrust2_physeq)$comb)%>%
mutate(distance="Bray-Curtis")),
data.frame(vegan::adonis2(phyloseq::distance(picrust2_physeq,method="jaccard",binary="TRUE")~sample_data(picrust2_physeq)$comb)%>%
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
knitr::kable(pairwise_adonis2(phyloseq::distance(picrust2_physeq,method="bray"), factor(sample_data(picrust2_physeq)$comb)))

knitr::kable(pairwise_adonis2(phyloseq::distance(picrust2_physeq,method="jaccard",binary="TRUE"), factor(sample_data(picrust2_physeq)$comb)))


	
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
tmp$sample_table$age<-factor(tmp$sample_table$age,levels=c(0,3,13))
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

reactoresDES_X<-phyloseq_to_deseq2(a,~comb)
geoMeans_reactoresDES_X<-apply(counts(reactoresDES_X), 1, gm_mean)
reactoresDES_X = estimateSizeFactors(reactoresDES_X,type = "poscount", geoMeans = geoMeans_reactoresDES_X)
reactoresDES_X<-DESeq(reactoresDES_X, test="Wald", fitType="parametric",parallel=F) ### en linux parallel=T

###  Fresh sewage sludge vs 3 months vermicompost
ini_vs_ver3mon<-results(reactoresDES_X,cooksCutoff = FALSE, contrast=c("comb","vermicompost3","sludge0")) ### positive logfold change indicate increase in vermicompost 3 months over initial sewage sludge
ini_vs_ver3mon<-data.frame(as(ini_vs_ver3mon, "data.frame"), as(tax_table(a)[rownames(ini_vs_ver3mon), ], "matrix"))
ini_vs_ver3mon$term<-rep("Fresh sewage sludge vs 3 months vermicompost",length(rownames(ini_vs_ver3mon)))
ini_vs_ver3mon$ASV<-row.names(ini_vs_ver3mon)

###  3 months vermicomposte vs 13 months vermicompost
ver3mon_vs_ver13mon<-results(reactoresDES_X,cooksCutoff = FALSE, contrast=c("comb","vermicompost3","vermicompost13")) ### positive logfold change indicate increase in vermicompost 3 months over vermicompost 13
ver3mon_vs_ver13mon<-data.frame(as(ver3mon_vs_ver13mon, "data.frame"), as(tax_table(a)[rownames(ver3mon_vs_ver13mon), ], "matrix"))
ver3mon_vs_ver13mon$term<-rep("3 months vermicompost vs 13 months vermicompost",length(rownames(ver3mon_vs_ver13mon)))
ver3mon_vs_ver13mon$ASV<-row.names(ver3mon_vs_ver13mon)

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


lrt_ASV<-data.frame(rbind(ini_vs_ver3mon,ver3mon_vs_ver13mon,ver13mon_vs_sludge13mon,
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

