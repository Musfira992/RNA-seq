# R script to manipulate gene expression data from NCBI GEO using dplyr

# check current working directory
getwd() 

# set the working directory
setwd("C:/Users/Bubu-3.14/Desktop/Bioinformatics/Data/")

# install and load the required libraries (including dplyr,tidyverse, tidyr and GEOquery)
install.packages("dplyr")
library(dplyr)
install.packages("tidyverse")
library(tidyverse)
install.packages("tidyr")
library(tidyr)
# install and load BiocManager to install GEOquery
install.packages("BiocManager")
library(BiocManager)
BiocManager::install('GEOquery')
library(GEOquery)

# read the data
gene_expression = read.csv(file = "../Data/GSE183947_fpkm.csv")

# checking dimensions of data frame
dim(gene_expression)

# get metadata using GEOquery package
gse = getGEO(GEO = 'GSE183947', GSEMatrix = TRUE) 

library(Biobase) # Biobase package, which is automatically installed with GEOquery but not always loaded
meta_data = pData(phenoData(gse[[1]])) # pData requires Biobase package to run
head((meta_data))

# creating a subset, and renaming and mutating the meta data
meta_data.modified = meta_data %>%
  select(1, 10, 11, 17) %>% # select function requires dplyr package to run
  rename(tissue = characteristics_ch1) %>%
  rename(metastasis = characteristics_ch1.1) %>%
  mutate(tissue = gsub("tissue: ", "", tissue)) %>%
  mutate(metastasis = gsub("metastasis: ", "", metastasis)) 

head(meta_data.modified)

# reshaping data from wide to long format 
expression.long = gene_expression %>%
  rename(gene = X) %>%  # gather function requires tidyr package
  gather(key = "samples", value = "FPKM", -gene) # excluding gene column

# joining data frames = meta_data.modified + expression.long 
expression.long = expression.long %>%
  left_join(., meta_data.modified, by = c("samples" = "description")) 

# exploring BRCA1 and BRCA2 data
expression.long %>%
  filter(gene =='BRCA1' | gene =='BRCA2') %>%
  group_by(gene, tissue) %>%
  summarize(mean_FPKM = mean(FPKM),
            median_FPKM = median(FPKM)) %>%
  arrange(mean_FPKM) %>% # arranging in ascending order
  arrange(-mean_FPKM) # arranging in descending order







