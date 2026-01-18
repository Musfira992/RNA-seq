# set the working directory
setwd("C:/Users/Bubu-3.14/Desktop/Bioinformatics/Data/")

# load libraries
library(ggplot2)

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

# barplot
expression.long %>%
  filter(gene == 'BRCA1') %>%
  ggplot(., aes(x = samples, y = FPKM, fill = tissue))+
  geom_col()

# density plot
expression.long %>%
  filter(gene == 'BRCA1') %>%
  ggplot(., aes(x = FPKM, fill = tissue))+
  geom_density(alpha= 0.3)

# boxplot
expression.long %>%
  filter(gene == 'BRCA1') %>%
  ggplot(., aes(x = metastasis, y = FPKM))+
  geom_boxplot()

# violin plot
expression.long %>%
  filter(gene == 'BRCA1') %>%
  ggplot(., aes(x = metastasis, y = FPKM))+
  geom_violin()

#scatter plot
expression.long %>%
  filter(gene == 'BRCA1'| gene == 'BRCA2') %>%
  spread(key = gene, value = FPKM) %>%
  ggplot(., aes(x = BRCA1, y = BRCA2, colour = tissue))+
  geom_point()+
  geom_smooth(method = 'lm', se = FALSE)

# heatmap
genes.of.interest = c('BRCA1', 'BRCA2','TP53', 'ALK', 'MYCN')
q = expression.long %>%
  filter(gene %in% genes.of.interest) %>%
  ggplot(., aes(x = samples, y = gene, fill = FPKM)) +
  geom_tile()+
  scale_fill_gradient(low = 'white', high = 'red')

# saving plot
ggsave(filename = 'Heatmap.pdf',plot = q, width = 10, height = 8)
  