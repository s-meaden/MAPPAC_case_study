##### R CODE FOR TAXONOMY PLOTTING FROM KRAKEN AGGREGATE REPORT #####

# install and load the required packages
install.packages("dplyr")
install.packages("ggplot2")
install.packages("data.table")
install.packages("stringi")

library(dplyr)
library(ggplot2)
library(data.table)
library(stringi)

# Read in kraken2 aggregate report
df_raw<-data.table::fread("~/path/to/aggregate_kraken_report.txt")

# Remove human data
drops<- c('Homo', 'Homo sapiens', 'Chordata')

df<-df_raw %>%
  filter(!Sci_name %in% drops)


# Plot stacked barplot based on sample:
# Get top N groups. Here we get top 15.

top_10<-df %>%
  filter(Rank == "G") %>%
  group_by(Sci_name) %>%
  summarise( total_abundance = sum(Percentage)) %>%
  arrange( - total_abundance) %>%
  head( n = 15)

top_10

top_10<-unique(top_10$Sci_name)


# Set colors for the plot.
mycolors = c("#40004B", "#814190","#B25D91", "#CEB4D7", "#EFC7E6", "#C70E7B", "#F35981", "#EDF4EB", "#B7E2B1", "#5AAE61", "#12662D", "#00441B", "#439BB5", "#0267B8", "#454FA5", "midnightblue")

# Produce padding data from the rare taxa.
padding_data<-df %>%
  filter( Rank == "G") %>%
  filter( Sci_name %in% top_10) %>%
  group_by(Sample) %>%
  summarise( sum_tot = sum(Percentage)) %>%
  mutate( perc = 100 - sum_tot) %>%
  select( -sum_tot) %>%
  mutate( taxa = "Other") %>%
  rename(Percentage=perc, Sci_name = taxa)

temp_df <-df %>%
  filter( Rank == "G") %>%              # adjust as needed.
  filter( Sci_name %in% top_10) %>%
  select( Sample, Percentage, Sci_name) %>%
  bind_rows( padding_data) %>%
  mutate( time = gsub("_", "", stringi::stri_extract_first_regex(Sample, "_[0-9]+"))) %>%
  mutate( days = case_when(time == 6 ~ 180,
                           time == 12 ~ 365,
                           TRUE ~ as.numeric(time)))

# Reorder based on abundance + move Other group to the top.
temp_df$Sci_name <- fct_reorder(temp_df$Sci_name, temp_df$Percentage)
temp_df$Sci_name <- fct_relevel(temp_df$Sci_name, "Other", after = 0)

# Plot taxonomy at genus level.
ggplot(temp_df, aes(as.factor(days), Percentage, fill = Sci_name))+
  geom_bar( stat = "identity", alpha = 0.7)+
  scale_fill_manual( values = mycolors)+
  theme_classic()+
  xlab( "Sampling Time (Days)")+
  ylab(" Relative Abundance")+
  labs( fill = "Genus")+
  theme(text = element_text( size = 20))


### Plotting the microbiome taxonomy at phylum level ###

# Get top N phyla. Here we get top 5.

top_10<-df %>%
  filter(Rank == "P") %>%
  group_by(Sci_name) %>%
  summarise( total_abundance = sum(Percentage)) %>%
  arrange( - total_abundance) %>%
  head( n = 5)

top_10<-unique(top_10$Sci_name)

install.packages("stringi")

mycolors = c("#40004B", "#B25D91", "#CEB4D7","#B7E2B1",  "#5AAE61", "#00441B")


# Produce padding data
padding_data<-df %>%
  filter( Rank == "P") %>%
  filter( Sci_name %in% top_10) %>%
  group_by(Sample) %>%
  summarise( sum_tot = sum(Percentage)) %>%
  mutate( perc = 100 - sum_tot) %>%
  select( -sum_tot) %>%
  mutate( taxa = "Other") %>%
  rename(Percentage=perc, Sci_name = taxa)

temp_df<-df %>%
  filter( Rank == "P") %>%              # adjust as needed.
  filter( Sci_name %in% top_10) %>%
  select( Sample, Percentage, Sci_name) %>%
  bind_rows( padding_data) %>%
  mutate( time = gsub("_", "", stringi::stri_extract_first_regex(Sample, "_[0-9]+"))) %>%
  mutate( days = case_when(time == 6 ~ 180,
                           time == 12 ~ 365,
                           TRUE ~ as.numeric(time))) 

# Reordering based on abundance 
temp_df$Sci_name <- fct_relevel(temp_df$Sci_name, "Other", "Tenericutes", "Actinobacteria", "Firmicutes", "Proteobacteria", "Bacteroidetes")

# Plot based on phylum taxonomy.
ggplot(temp_df, aes(as.factor(days), Percentage, fill = Sci_name))+
  geom_bar( stat = "identity", alpha = 0.7)+
  scale_fill_manual( values = mycolors)+
  theme_classic()+
  #scale_fill_brewer( type = "qual", palette = 3)+
  xlab( "Sampling Time (Days)")+
  ylab(" Relative Abundance")+
  labs( fill = "Phylum")+
  theme(text = element_text( size = 20))


