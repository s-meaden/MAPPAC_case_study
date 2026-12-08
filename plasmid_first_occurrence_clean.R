##### R CODE FOR PLOTTING PLASMID FIRST OCCURRENCE #####

# install and load the required packages
install.packages("tidyverse")
install.packages("vegan")
install.packages("stringi")
install.packages("RColorBrewer")
install.packages("scales")

library(tidyverse)
library(vegan)
library(stringi)
library(RColorBrewer)
library(scales)

# Read in coverm metabat output from subsampled read mapping  and filter:
df <- read_table("~/patient_2nd_subsampled_plasmid_coverm_metabat") 

abundance_data <- df %>%
  filter( contigLen > 799) %>%
  select( -contigLen, -totalAvgDepth) %>%
  select( !contains("var")) %>%
  select( !contains("all"))

# Convert to long format:
long_df <- abundance_data %>%
  reshape2::melt( id.vars = c('contigName')) %>%
  mutate( time = as.numeric(gsub("_", "", stringi::stri_extract_first_regex( variable, "_[0-9]+_")))) %>%
  mutate( time2 = case_when( time == 12 ~ 365,
                             time == 6 ~ 180,
                             TRUE ~ as.numeric(time))) %>%
  mutate( time2 = as.numeric(time2)) %>%
  select( -time) %>%
  rename( time = time2)

# Read in the plasmid summary data from genomad and filter:
summary <- read.table("~/patient_2nd_contigs_plasmid_summary.tsv",
                    sep = "\t", header = T)

tmp1 <- summary %>%
  filter( n_hallmarks > 0)

plasmid_list <- unique(tmp1$seq_name)

# filter the plasmids based on minimum max value of 1
tmp <- long_df %>%
  filter( contigName %in% plasmid_list) %>%
  group_by(contigName) %>%
  summarise( max = max(value)) %>%
  filter( max >= 1) %>%
  mutate( length = as.numeric(gsub("length_", "", stringi::stri_extract_first_regex(contigName, "length_[0-9]+")))) %>%
  filter( length >= 750) %>%
  arrange( length)

plasmid_list2 <- unique(tmp$contigName)

# Make final plasmid dataset:
final_df<-long_df %>%
  filter( contigName %in% plasmid_list2) %>%
  select( -variable) %>%
  select( contigName, time, value) %>%
  mutate( time = as.numeric(time))


################ Plot plasmid first occurence:

# Label by first occurence:

first_occurence <- final_df %>%
  filter( value > 0) %>%
  group_by( contigName) %>%
  arrange( time) %>%
  slice_min( n = 1, order_by = time) %>%
  arrange( contigName) %>%
  mutate( first_occurence = time) %>%
  select( contigName, first_occurence)


# Prepare data for plotting:
cov2 <- final_df %>%
  left_join( first_occurence, by = "contigName") %>%
  filter( !is.na(first_occurence))
cov2$first_occurence <- as.factor(cov2$first_occurence)

my_colors <- c("0" = "paleturquoise2", "3" = "turquoise4", "7" = "steelblue3", "180" =  "dodgerblue4", "365" =  "midnightblue")

# Create a plot for plasmid contig coverage. 0.00001 is added to y value to avoid having zero values for log scale plotting.
ggplot(cov2, aes(x = time, y = value + 0.00001))+
  geom_line( aes(group = contigName, color = first_occurence, alpha = 0.4))+
  geom_point(alpha = 0.7, size = 0.1, aes())+
  scale_y_log10()+
  facet_wrap( ~first_occurence, ncol = 1)+
  theme_classic()+
  scale_color_manual(values = my_colors)+
  theme(legend.position = "none")+
  scale_x_sqrt(breaks = c(0, 3, 7, 180, 365), labels = c("0", "3", "7", "180", "365")) +
  xlab("Time (Days)")+
  ylab("Plasmid abundance")+
  theme(text = element_text(size = 12)) +
  ggtitle("First occurrence of plasmids") +
  theme(plot.title = element_text(size = 12))



# Coun the number of 1st occurrence plasmids per sampling point
plasmid_nos <- cov2 %>%
  filter( contigName %in% plasmid_list2) %>%
  filter( !is.na(first_occurence)) %>%
  group_by( contigName, first_occurence) %>%
  tally() 

test <- plasmid_nos %>%
  group_by(first_occurence)%>%
  summarise(count = n())

test %>% summarise(n = sum(count))

ggplot(test, aes(first_occurence, count, fill = first_occurence))+
  geom_bar(stat = "identity")+
  scale_fill_manual(values = my_colors)+
  xlab("Day of first occurrence")+
  ylab("Plasmid count")+
  theme_classic()+
  scale_y_continuous(breaks = seq(0, 350, by = 50))+ 
  theme(text = element_text(size = 15))+
  theme(legend.position = "none")

# Day 360 plasmids - count how many plasmids first occurred on day zero and how many have colonized
day365 <- cov2 %>%
  filter(time == 365) %>%
  filter( !is.na(first_occurence)) 

day365 <- cov2 %>%
  filter(time == 365) %>%
  filter( !is.na(first_occurence)) %>%
  filter( !value == 0.0000) 

day365 %>%
  group_by( first_occurence) %>%
  tally()

day365 %>%
  group_by( first_occurence) %>%
  tally() %>% 
  summarise(n = sum(count))

ggplot(day365, aes(contigName, value, fill = first_occurence, color = first_occurence))+
  geom_point()

# plot raw coverage of plasmids based on 1st occurrence
ggplot(cov2, aes(as.factor(time), value, fill = first_occurence))+
  geom_bar(position = "stack", stat = "identity")+
  scale_fill_manual(values = my_colors, name = "Day of plasmid \nfirst occurrence")+
  ylab("Plasmid coverage")+
  xlab("Time (Days)")+
  theme_classic()+
  scale_y_continuous(breaks = seq(0, 8000, by = 2000))+ 
  #scale_y_log10()+ 
  theme(text = element_text(size = 15))