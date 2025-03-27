
library(tidyverse)
library(vegan)
library(stringi)
library(ecodist)
library(RColorBrewer)

# Case study gut microbiome diversity analysis.

# Note use quote as single quote on line 37000 and something (silently) prevents reading of whole file.
df<-read.table("PATH_TO_KRAKEN_REPORT/aggregate_kraken_report.txt",
               sep = "\t", quote = "", header = T)

df<-df %>%
  mutate_if(is.character, str_trim)        # Remove whitespace from within columns 

tmp<-df %>%
  filter( NCBI_taxa == 7711)
unique(tmp$Sci_name)

# Filter at Phylum and convert to wide format. Remove Chordata.

spec_mat<-df %>%
  filter( Rank == "P") %>%
  filter( !Sci_name == "Chordata") %>%
  select(Sample, Count, Sci_name) %>%
  mutate(Sci_name = str_trim(Sci_name), Count = str_trim(Count)) %>%
  pivot_wider( names_from = Sci_name, values_from = Count)

# Ensure matrix properties.
spec_mat<-as.matrix(spec_mat)
row.names(spec_mat)<-spec_mat[,1]
spec_mat<-spec_mat[,-1]
class(spec_mat) <- "numeric"
spec_mat[is.na(spec_mat)] <- 0

spec_mat

###### Plot rarefaction curves:

# Start with species matrix:

S <- specnumber(spec_mat) # observed number of species (non-normalised)
(raremax <- min(rowSums(spec_mat))) # sample with smallest read count (classified read count)
Srare <- rarefy(spec_mat, raremax) # normalised (rarefied) species richness.

# Plot as accumulation curve
rare_df<-rarecurve(spec_mat, step = 200, sample = raremax, tidy = T)

# Find final points for label:

max_vals<-rare_df %>%
  mutate( Site = as.numeric(gsub("_", "", stringi::stri_extract_first_regex(Site, "_[0-9]+_")))) %>%
  mutate( Site = case_when( Site == 6 ~ 180,
                            Site == 12 ~ 365,
                            .default = as.numeric(Site))) %>%
  group_by( Site) %>%
  summarise( Species = max(Species), Sample = max(Sample))

options(scipen=999)

rare_df %>%
  mutate( Site = as.numeric(gsub("_", "", stringi::stri_extract_first_regex(Site, "_[0-9]+_")))) %>%
  mutate( Site = case_when( Site == 6 ~ 180,
                            Site == 12 ~ 365,
                            .default = as.numeric(Site))) %>%
  ggplot(., aes(Sample, Species))+
  geom_line( aes( group = Site))+
  ggrepel::geom_label_repel( data = max_vals, aes(label = Site),
                             na.rm = TRUE)+
  theme_classic()+
  theme( text = element_text(size = 15))+
  xlab("Sequences")+
  ylab("Phylum Count")
