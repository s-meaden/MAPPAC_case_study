####################################
    #  PLASMID DIVERSITY #
####################################

# install and load the required libraries
install.packages("tidyverse")
install.packages("vegan")
install.packages("stringi")
install.packages("ecodist")
install.packages("RColorBrewer")

library(tidyverse)
library(vegan)
library(stringi)
library(ecodist)
library(RColorBrewer)


# Diversity analyses for the plasmid community in a single patient over time:

# Read in plasmid abundance data as coverm metabat output format and filter the table:
df <- read_table("~/patient_2nd_subsampled_plasmid_coverm_metabat")

abundance_data <- df %>%
  filter( contigLen > 799) %>%
  select( -contigLen, -totalAvgDepth) %>%
  select( !contains("var")) %>%
  select( !contains( "all"))

# Convert to long format
long_df <- abundance_data %>%
  reshape2::melt( id.vars = c('contigName')) %>%
  mutate( time = as.numeric(gsub("_", "", stringi::stri_extract_first_regex( variable, "_[0-9]+_")))) %>%
  mutate( time2 = case_when( time == 12 ~ 365,
                             time == 6 ~ 180,
                             TRUE ~ as.numeric(time))) %>%
  mutate( time2 = as.numeric(time2)) %>%
  select( -time) %>%
  rename( time = time2)

# Read in genomad plasmid summary data:
summary<-read.table("/patient_2nd_contigs_plasmid_summary.tsv",
                    sep = "\t", header = T)

# filter out the sequences containing less than 1 hallmark gene
tmp<-summary %>%
  filter( n_hallmarks > 0)

# create a list of the sequence names to be included
plasmid_list<-unique(tmp$seq_name)

# filter based on plasmid list and adjust the filtering parameters
tmp<-long_df %>%
  filter( contigName %in% plasmid_list) %>%
  group_by(contigName) %>%
  summarise( max = max(value)) %>%
  filter( max >= 1) %>%
  mutate( length = as.numeric(gsub("length_", "", stringi::stri_extract_first_regex(contigName, "length_[0-9]+")))) %>%
  filter( length >= 750) %>%
  arrange( length)

plasmid_list2<-unique(tmp$contigName)

# Make final dataset by filtering on the adjusted criteria:
final_df<-long_df %>%
  filter( contigName %in% plasmid_list2) %>%
  select( -variable) %>%
  select( contigName, time, value) %>%
  mutate( time = as.factor(time))

# Convert to wide format and calculate shannon diversity index
spec_mat<-final_df %>%
  pivot_wider( names_from = contigName, values_from = value)

# Sort out matrix properties.
spec_mat<-as.matrix(spec_mat)
row.names(spec_mat)<-spec_mat[,1]
spec_mat<-spec_mat[,-1]
class(spec_mat) <- "numeric"
spec_mat[is.na(spec_mat)] <- 0

spec_mat

####### Calculate and plot alpha diversity from matrix ####### 

div_results<-as.data.frame(diversity(spec_mat, index = "shannon"))
colnames(div_results)<-"shannon"

a<-div_results %>%
  mutate( time = row.names(.), shannon = as.numeric(shannon), time = as.numeric(time)) %>%
  ggplot(., aes(time, shannon))+
  geom_point( )+
  geom_line( )+
  scale_x_sqrt()+
  theme_classic()+
  xlab("Time (Days)")+
  ylab("Shannon Index")+
  theme(text = element_text(size = 15))

a

# Make a table of plasmid diversities to be combined with microbiome diversity 
plasmid_alpha<-div_results %>%
  mutate( time = row.names(.), shannon_plasmid = as.numeric(shannon), time = as.numeric(time))

##### Plot beta diversity ####### 

# Plot Bray-Curtis clustering of species composition.
bray_curtis_dist <- vegdist(spec_mat, method = "bray")

# PCoA analysis
bray_curtis_pcoa <- pco(bray_curtis_dist)

bray_curtis_pcoa_df <- data.frame(pcoa1 = bray_curtis_pcoa$vectors[,1], 
                                  pcoa2 = bray_curtis_pcoa$vectors[,2],
                                  sample = row.names(bray_curtis_pcoa$vectors))

# Create a plot
b<-bray_curtis_pcoa_df %>%
  mutate( time = as.factor(as.numeric(sample))) %>%
  ggplot(., aes(x=pcoa1, y=pcoa2)) +
  geom_point( aes( color = time), size = 6) +
  geom_point(shape = 1,size = 6,colour = "black")+
  labs(x = "PC1",
       y = "PC2") +
  theme_classic()+
  theme(text = element_text(size = 20))+
  scale_color_brewer( palette = 4)+
  labs(color = "Days")

b

# saving the final figure
ggsave("plasmid_beta_div.tif",
       width = 4.5, height = 3.5,
       device = "tiff",
       bg='transparent',
       plot = last_plot())
