##### R CODE FOR PLOTTING MICROBIOME AND PLASMID ALPHA AND BETA DIVERSITIES #####

# install and load the required packages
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


# Script to take output of aggregated Kraken report

# Read in kraken aggregate report from subsampled data
df<-data.table::fread("~/path/to/aggregate_kraken_report.txt")

# Remove human data
drops<- c('Homo', 'Homo sapiens', 'Chordata')
ctrls<- c('ctrl_sample1', 'ctrl_sample2', 'ctrl_sample3', 'ctrl_sample4')
df<-df_raw %>%
  filter(!Sci_name %in% drops) %>%
  filter(!Sample %in% ctrls) %>%
  mutate( patient = stringi::stri_extract_first_regex( Sample, "[0-9]+")) %>%
  mutate( time = gsub("_", "", stringi::stri_extract_first_regex(Sample, "_[0-9]+"))) %>%
  mutate( days = case_when(time == 6 ~ 180,
                           time == 12 ~ 365,
                           TRUE ~ as.numeric(time)))



#### Filter at Species level, convert to matrix.

# Filter and convert to wide format
spec_mat<-df %>%
  filter( Rank == "G") %>%
  select(Sample, Count, Sci_name, -patient, -days) %>%
  mutate(Sci_name = str_trim(Sci_name), Count = str_trim(Count)) %>%
  pivot_wider( names_from = Sci_name, values_from = Count)

# Sort out matrix properties.
spec_mat<-as.matrix(spec_mat)
row.names(spec_mat)<-spec_mat[,1]
spec_mat<-spec_mat[,-1]
class(spec_mat) <- "numeric"
spec_mat[is.na(spec_mat)] <- 0


####### Plot as time series:

# Alpha diversity:
div_results<-as.data.frame(diversity(spec_mat, index = "shannon"))
colnames(div_results)<-"shannon"  

# Save diversity to a new dataframe
microbial_alpha<-div_results %>%
  mutate( Sample = row.names(.)) %>%
  mutate( Time = gsub("_", "", stri_extract_first_regex(Sample, "_[0-9]+_"))) %>%
  mutate( time = case_when( Time == 6 ~ 180,
                            Time == 12 ~ 365,
                            .default = as.numeric(Time))) %>%
  rename(shannon_microbial = shannon)

microbial_alpha <- as.data.frame(microbial_alpha)

# Join microbial diversity with plasmid diversity dataframe (plasmid_alpha from plasmid_diversity_clean.R)
alpha_joined <- microbial_alpha %>%
  select(time, shannon_microbial) %>%
  rename(Microbiome = shannon_microbial) %>%
  left_join(plasmid_alpha, by = "time") %>%
  select(-shannon)  %>%
  rename(Plasmidome = shannon_plasmid)

long_alpha <- alpha_joined %>%
  reshape2::melt( id.vars = c('time')) 

# Set colors for the plot.
mycolors <- c("Microbiome" = "#D12790",
              "Plasmidome" = "turquoise3")

# Plot microbial and plasmid alpha diversities in same plot.
long_alpha %>%
  arrange(., time) %>%
  ggplot(., aes(time, value, groups = variable, color = variable))+
  geom_line(aes())+
  geom_point()+
  scale_x_sqrt(breaks = c(0, 3, 7, 180, 365), labels = c("0", "3", "7", "180", "365")) +
  theme_classic() +
  scale_color_manual(values = mycolors)+
  xlab("Time (Days)")+
  ylab("Shannon Index")+
  theme(legend.title=element_blank())


### Beta diversity plot ###

# Plot Bray-Curtis clustering of species composition.
bray_curtis_dist <- vegdist(spec_mat, method = "bray")

# PCoA analysis
bray_curtis_pcoa <- pco(bray_curtis_dist)

bray_curtis_pcoa_df <- data.frame(pcoa1 = bray_curtis_pcoa$vectors[,1], 
                                  pcoa2 = bray_curtis_pcoa$vectors[,2],
                                  sample = row.names(bray_curtis_pcoa$vectors))

# Create a plot of microbial beta diversity
bray_curtis_pcoa_df %>%
  mutate( Time = gsub("_", "", stri_extract_first_regex(sample, "_[0-9]+_"))) %>%
  mutate( Time = case_when( Time == 6 ~ 180,
                            Time == 12 ~ 365,
                            .default = as.numeric(Time))) %>%
  mutate( Time = as.factor(Time)) %>%
  ggplot(., aes(x=pcoa1, y=pcoa2)) +
  geom_point( aes( color = Time), size = 6) +
  geom_point(shape = 1,size = 6,colour = "black")+
  labs(x = "PC1",
       y = "PC2") +
  theme_classic()+
  theme(text = element_text(size = 20), legend.text=element_text(size=18))+
  scale_color_manual(values = c("#FFF7F3", "#FCCBC7", "#F883AB", "#D12790", "#7A0177")) +
  labs(color = "Days") 

