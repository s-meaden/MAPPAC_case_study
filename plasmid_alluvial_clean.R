##### R CODE FOR PLOTTING PLASMIDOME AS ALLUVIAL PLOT #####

# install and load the required packages
install.packages("tidyverse")
install.packages("ggalluvial")

library(tidyverse)
library(ggalluvial)

# Plot plasmid frequencies as alluvial style figure:

# Read in the coverm metabat output file
df <- read_table("~/patient_2nd_subsampled_plasmid_coverm_metabat")

abundance_data <- df %>%
  filter( contigLen > 799) %>%
  select( -contigLen, -totalAvgDepth) %>%
  select( !contains("var")) %>%
  select( !contains( "all"))

# Convert to long format:
long_df<-abundance_data %>%
  reshape2::melt( id.vars = c('contigName')) %>%
  mutate( time = as.numeric(gsub("_", "", stringi::stri_extract_first_regex( variable, "_[0-9]+_")))) %>%
  mutate( time2 = case_when( time == 12 ~ 365,
                             time == 6 ~ 180,
                             TRUE ~ as.numeric(time))) %>%
  mutate( time2 = as.numeric(time2)) %>%
  select( -time) %>%
  rename( time = time2)

# Summary data: use this to filter out plasmids with no hallmark proteins and length <750bp

# Read in plasmid summary table from genomad
summary <- read.table("~/patient_2nd_contigs_plasmid_summary.tsv",
                    sep = "\t", header = T)

tmp<-summary %>%
  filter( n_hallmarks > 0)

plasmid_list<-unique(tmp$seq_name)

tmp<-long_df %>%
  filter( contigName %in% plasmid_list) %>%
  group_by(contigName) %>%
  summarise( max = max(value)) %>%
  filter( max >= 1) %>%
  mutate( length = as.numeric(gsub("length_", "", stringi::stri_extract_first_regex(contigName, "length_[0-9]+")))) %>%
  filter( length >= 750) %>%
  arrange( length)

plasmid_list2<-unique(tmp$contigName)

# Make final dataset:
final_df<-long_df %>%
  filter( contigName %in% plasmid_list2) %>%
  select( -variable) %>%
  select( contigName, time, value) %>%
  mutate( time = as.factor(time))

# determine number of colors (nb.cols) from specified color palette. Randomize color by sample function.
library(RColorBrewer)
nb.cols <- 336
mycolors <- colorRampPalette(brewer.pal(11, "PiYG")) (nb.cols) %>%
  sample(., 336, replace = FALSE) 

# change the last 6 colors to distinguish E. coli plasmids
mycolors[330] <- "royalblue" 
mycolors[331] <-  "royalblue4"
mycolors[332] <- "#0065B8"
mycolors[333] <- "deepskyblue1"
mycolors[334] <- "darkblue"
mycolors[335] <- "dodgerblue3" 

# Reorder the data based on contig max coverage
tmp<-long_df %>%
  filter( contigName %in% plasmid_list) %>%
  group_by(contigName) %>%
  summarise( max = max(value)) %>%
  filter( max >= 1) %>%
  mutate( length = as.numeric(gsub("length_", "", stringi::stri_extract_first_regex(contigName, "length_[0-9]+")))) %>%
  filter( length >= 750) %>%
  arrange( -max)

# New order based on contig max coverage
plasmid_list2<-unique(tmp$contigName)

# Make final dataset: Use plasmid_list2 to reorder contigs based on abundance with factor function

final_df<-long_df %>%
  filter( contigName %in% plasmid_list2) %>%
  select( -variable) %>%
  select( contigName, time, value) %>%
  mutate( time = as.factor(time)) %>%
  mutate( contigName = factor(contigName, levels = plasmid_list2)) 

# move 6 E. coli contigs to the end of the list
final_df$contigName <- fct_relevel(final_df$contigName, "NODE_1", after = 335)
final_df$contigName <- fct_relevel(final_df$contigName, "NODE_2", after = 335)
final_df$contigName <- fct_relevel(final_df$contigName, "NODE_3", after = 335)
final_df$contigName <- fct_relevel(final_df$contigName, "NODE_4", after = 335)
final_df$contigName <- fct_relevel(final_df$contigName, "NODE_5", after = 335)
final_df$contigName <- fct_relevel(final_df$contigName, "NODE_6", after = 335)

# Add a column to the dataframe that identifies these:
plot_df<-final_df %>%
  group_by(contigName)

# plot plasmid abundances as alluvial plot over time
ggplot(plot_df, aes(y = value, x = time, alluvium = contigName))+
  geom_alluvium(aes(fill = contigName, colour = contigName, group = contigName), width = 0.4, data = plot_df, curve_type = "xspline", alpha = 0.9)+
  scale_y_sqrt()+
  theme(legend.position="none") +
  scale_fill_manual(values = mycolors)+
  scale_color_manual(values = mycolors)+
  theme_classic()+
  theme(legend.position="none")+
  xlab("Time (Days)")+
  ylab("Sequence Coverage")+
  theme(text = element_text(size = 15))
