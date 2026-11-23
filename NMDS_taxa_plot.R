
library(tidyverse)
library(vegan)
library(stringi)
library(ecodist)
library(RColorBrewer)

# Case study gut microbiome diversity analysis.

# Note use quote as single quote on line 37000 and something (silently) prevents reading of whole file.
df<-read.table("~/PATH_TO_KRAKEN_OUTPUT/aggregate_kraken_report.txt",
               sep = "\t", quote = "", header = T)

df<-df %>%
  mutate_if(is.character, str_trim)        # Remove whitespace from within columns 

# Remove Chrodata data
tmp<-df %>%
  filter( NCBI_taxa == 7711)

unique(tmp$Sci_name)

# Filter at Phylum and convert to wide format

spec_mat<-df %>%
  filter( Rank == "P") %>%
  filter( !Sci_name == "Chordata") %>%
  select(Sample, Count, Sci_name) %>%
  mutate(Sci_name = str_trim(Sci_name), Count = str_trim(Count)) %>%
  pivot_wider( names_from = Sci_name, values_from = Count)

# Sort out matrix properties (place sample ID as a rowname etc)
spec_mat<-as.matrix(spec_mat)
row.names(spec_mat)<-spec_mat[,1]
spec_mat<-spec_mat[,-1]
class(spec_mat) <- "numeric"
spec_mat[is.na(spec_mat)] <- 0

spec_mat


### NMDS where we plot species loadings:

# Follow stack overflow example:
# calculate distance for NMDS

NMDS.log<-spec_mat
set.seed(42)
sol <- metaMDS(NMDS.log)

scrs <- as.data.frame(scores(sol, display = "sites"))

set.seed(123)
vf <- envfit(sol, NMDS.log, perm = 999)

spp.scrs <- as.data.frame(scores(vf, display = "vectors"))
spp.scrs <- cbind(spp.scrs, Species = rownames(spp.scrs))

scrs %>%
  mutate( sample = row.names(.)) %>%
  mutate( Time = gsub("_", "", stri_extract_first_regex(sample, "_[0-9]+_"))) %>%
  mutate( Time = case_when( Time == 6 ~ 180,
                            Time == 12 ~ 365,
                            .default = as.numeric(Time))) %>%
  mutate( Time = as.factor(Time)) %>%
  ggplot(.) +
  geom_point(aes(x = NMDS1, y = NMDS2, color = Time), size = 3) +
  coord_fixed() + ## need aspect ratio of 1
  geom_segment(data = spp.scrs,
               aes(x = 0, xend = NMDS1, y = 0, yend = NMDS2),
               arrow = arrow(length = unit(0.25, "cm")), colour = "grey") +
  ggrepel::geom_text_repel(data = spp.scrs, aes(x = NMDS1, y = NMDS2, label = Species),
                           size = 3)+
  scale_color_brewer( type = "qual", palette = 2)+
  theme( text = element_text( size = 15))+
  theme_classic()
