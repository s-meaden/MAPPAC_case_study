

library(tidyverse)
library(stringi)

# Plot the changes in frequency of AMR genes throughout the time series.

# Read in plasmid summary data that contains contig names.

plasmids<-read.table("PATH_TO_GENOMAD_PLASMID_SUMMARY/patient_2nd_contigs_plasmid_summary.tsv",
                     sep = "\t", header = T)

plasmids %>%
  head()

dim(plasmids)

# Read in AMR data:

AMR<-read.table("PATH_TO_ResFinder_RESULTS/patient_2nd_ResFinder_results_tab.txt",
                sep = "\t", header = T)

AMR %>%
  head()

######## First link up with plasmid data.
# First merge the ResFinder and plasmid data.

plasmids %>%
  head()

AMR %>%
  head()

# Any sequences in the ResFinder results that aren't in the plasmid file?

plasmid_seq_names<-unique(plasmids$seq_name)    # create vector of plasmid sequence names

res_finder_contig_names<-unique(AMR$Contig)     # Do the same for ResFinder sequences.

intersect(plasmid_seq_names, res_finder_contig_names)  # These are shared (n = 5)

setdiff(res_finder_contig_names, plasmid_seq_names)   # These are in the ResFinder results but not the plasmid database.

setdiff(plasmid_seq_names, res_finder_contig_names)   # These are in the plasmid database but not the ResFinder results.


# Label the ResFinder results based on genomic context.

AMR<-AMR %>%
  mutate( context = case_when( Contig %in% intersect(plasmid_seq_names, res_finder_contig_names) ~ "plasmid",
                               Contig %in% setdiff(res_finder_contig_names, plasmid_seq_names) ~ "other"))

AMR_minimal<-AMR %>%                              # Make minimal dataset for merging with coverage data. Have to rename the Contig column as we will merge on this column.
  select( Contig, context, Resistance.gene) %>%
  rename( contigName = Contig)

# Now link up with coverage data and plot.

# Read in coverage data:

cov<-read.table("PATH_TO_COVERM_OUTPUT/patient_2nd_coverm_metabat",
                sep = "\t", header = T)

dim(cov)
head(cov)

# Remove unneeded columns.

cov<-cov %>%
  select( !contains("var")) %>%                       # remove variance column
  select( -contigLen, -totalAvgDepth)

# Convert to relative abundance per sample:

cov[-1] <-sweep(cov[-1], 2, colSums(cov[,-1]), `/`)

# Should sum to 1.

colSums(cov[-1])

# Quite a large file (>600,000 lines). Filter out the non-resistance carrying sequences.
# Filter unneccessary columns and convert to a 'long' dataframe.

coverage_df<-cov %>%
  right_join( AMR_minimal, by = "contigName") %>%     # Note right_join (not left-join) as we only want the matches from the ResFinder dataset (AMR_minimal)
  pivot_longer( !c(contigName, context, Resistance.gene), names_to = "sample", values_to = "coverage") %>%       # convert from 'wide' to 'long' format and name columns sensibly.
  mutate( sample = gsub("_mapping_result_sorted.bam", "", sample))        # trim unneccesary bits from filename


## Work on just the second pipeline output:
# Add info about sampling point

coverage_df<-coverage_df %>%
  filter( grepl("2nd_pipeline", sample)) %>%      # adjust as neccessary.
  mutate( time = gsub("_", "", stringi::stri_extract_first_regex(sample, "_[0-9]+"))) %>%   # This isn't v. clean. Use the stringi package function (needs installing) to extract second number in string. The remove preceding underscore with gsub.
  mutate( time = case_when( time == 6 ~ 180,
                            time == 12 ~ 365,
                            TRUE ~ as.numeric(time)))    # Convert months to days.


### Now add in missing data observations (contigs that have zero abundance)

coverage_df<-coverage_df %>%
  complete( coverage = 0)


### Plot results. Group by contig name.

coverage_df %>%
  mutate( contigName = gsub("_cov_[0-9]+.[0-9]+", "", contigName)) %>%
  ggplot(., aes(time, coverage))+
  geom_point( aes(color = context))+
  geom_line( aes(group = Resistance.gene, color = context))+
  facet_wrap( ~ Resistance.gene + contigName)+
  scale_x_sqrt()+
  scale_y_sqrt()+
  theme_bw()+
  scale_color_brewer( type = "qual", palette = 6)+
  xlab("Time (Days)")+
  ylab( "Relative abundance")+
  labs( color = "Genomic\nContext")+
  theme(text = element_text( size = 15),
        axis.text.x = element_text(angle = 90))


# Collapse NODE_501 into single panel:
drops<-c('mef(A)', 'msr(D)')

coverage_df %>%
  mutate( contigName = gsub("_cov_[0-9]+.[0-9]+", "", contigName)) %>%
  mutate( Resistance.gene = ifelse(Resistance.gene == "erm(G)", "erm(G) / mef(A) / msr(D)", Resistance.gene)) %>%
  filter( !Resistance.gene %in% drops) %>%
  ggplot(., aes(time, coverage))+
  geom_point( aes(color = context))+
  geom_line( aes(group = Resistance.gene, color = context))+
  facet_wrap( ~ Resistance.gene + contigName)+
  scale_x_sqrt()+
  scale_y_sqrt()+
  theme_bw()+
  scale_color_brewer( type = "qual", palette = 6)+
  xlab("Time (Days)")+
  ylab( "Relative abundance")+
  labs( color = "Genomic\nContext")+
  theme(text = element_text( size = 15),
        axis.text.x = element_text(angle = 90))