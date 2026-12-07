# clear working environment

rm(list = ls())


# load packages
library(tidyverse)
library(readxl)
library(phytools)
library(patchwork)
library(janitor)
library(treedataverse)
library(phangorn)
library(cowplot)
library(seqinr)
library(phylotools)
library(purrr)
library(dendextend)
library(zoo)
library(janitor)
library(colorspace)
library(ggalign)
library(apyramid)
library(ggtreeExtra)
library(viridis)
library(apyramid)
library(ggbeeswarm)
library(colorspace)
library(pals)
library(colorspace)
library(ltc)
library(jsonlite)
library(gtable)
library(gt)
library(ggtext)
library(UpSetR)
library(ggplotify)


cols <- c("firebrick",  "olivedrab4" , "midnightblue", "gold","coral1",
          "orange", "lightpink4","turquoise4", "royalblue1", "coral", 
          "cadetblue1", "darkolivegreen4", "deeppink", "blue","aquamarine",
          "darkmagenta", "brown", "lavender",  "blueviolet" )


# load  maximum likelihood tree
mev_tree <-  read.tree("kilifi/mev_redo.treefile")

# Plot tree rooted at the midpoint 
mev_tree <-  midpoint(mev_tree)

 # count the total number of sequences present in the tree
n_tips <- length(mev_tree$tip.label)

# Retrieve tree metadata 
mev_metadata <-  as.data.frame(mev_tree$tip.label) 

colnames(mev_metadata)[1] <- "strain"

mev_metadata <- mev_metadata %>%
  mutate(location=case_when(str_detect(strain, "KLF") ~ "Kenya", 
                            .default = "Global"))
  
origin_cols <- c("Global" = "black", "Kenya" = "firebrick4")

# Plot Ml tree containing all samples 

complete_tree <- ggtree(mev_tree, color="grey80") %<+% mev_metadata +
  theme_tree2()+
  geom_tippoint(aes(colour = location, size = location, alpha = location)) +
  scale_colour_manual(values = origin_cols) +
  scale_size_manual(values = c("Global" = 0.6, "Kenya" = 4.5), guide = "none") +
  scale_alpha_manual(values = c("Global" = 0.1, "Kenya" = 1), guide = "none") +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  labs(y = "", x = "Genetic distance", colour="Location")+
  theme(axis.text = element_text(colour = "black", size = 16), 
        legend.title = element_text(colour = "black", face = "bold", size = 18), 
        axis.title = element_text(colour = "black", face = "bold", size = 18), 
        legend.text = element_text(colour = "black", size = 16))



complete_tree


# check specific nodepoints 

# node_tree <- ggtree(mev_tree)+
#   geom_text2(aes(subset = !isTip, label = node), size = 2, hjust = 0.5)
# 
# node_tree
# ggsave("node_tree.pdf", height = 20, width = 15, )

#################################################################################
# Generate a subtree 

measles_subtree <- complete_tree %>%
  scaleClade(node = 853, 0.05) %>%
  scaleClade(node = 580, 0.05) %>%
  scaleClade(node = 527, 0.05) %>%
  scaleClade(node = 510, 0.05) %>%
  scaleClade(node = 469, 0.05) %>%
  collapse(853, 'min', fill = 'grey80', color = 'grey80') %>%
  collapse(580, 'min', fill = 'grey80', color = 'grey80') %>%
  collapse(527, 'min', fill = 'grey80', color = 'grey80') %>%
  collapse(469, 'min', fill = 'grey80', color = 'grey80') %>%
  collapse(510, 'min', fill = 'grey80', color = 'grey80') +
  theme_tree2() +
  geom_tiplab(aes(color = location), size = 3.5, offset = 0.0005, 
              show.legend=FALSE) +
  geom_tippoint(aes(colour = location, subset = location == "Kenya"),
                size = 2, show.legend = FALSE) +
  geom_text2(aes(label = label, 
                 subset = !isTip), size = 2.5, hjust = -0.1) +
  labs(y = "", x = "Genetic distance", colour="Location") +
  scale_x_continuous(expand = expansion(mult = c(0.001, 0.8)))+
  scale_color_manual(values = origin_cols) +
  theme(axis.text = element_text(colour = "black", size = 16), 
        legend.title = element_text(colour = "black", face = "bold", size = 18), 
        axis.title = element_text(colour = "black", face = "bold", size = 18), 
        legend.text = element_text(colour = "black", size = 16))



measles_subtree

measles_plot <- plot_grid(complete_tree, measles_subtree, 
          labels = c("A", "B"))
measles_plot

ggsave("plots/kilifi/measles_subtree.pdf", height = 16, width = 16, dpi = 300)

################################################################################
#generate amino acid plot 
# Amino acid plot 
nextclade <- read_tsv("kilifi/amino_acid/nextclade.tsv") %>%
  select(seqName, aaSubstitutions) %>%
  separate_rows(aaSubstitutions, sep = ",") %>%
  separate(aaSubstitutions,                          
           into = c("gene", "aa_change"), sep = ":") %>%
  mutate(ref_seq=str_extract(aa_change, "[A-Z]"), 
         alt_seq=str_extract(aa_change, "[A-Z]$"),
         position=str_extract(aa_change, "[0-9]+")) %>%
  group_by(gene, aa_change) %>%
  summarise(count=n(), .groups = "drop") %>%
  filter(count==1) %>%
  mutate(gene=case_when(gene %in% c("P", "C", "V")~ "P/C/V", 
                        .default = gene)) %>%
  select(gene, aa_change) %>%
  distinct(gene, aa_change, .keep_all = T) %>%
  mutate(ref_seq=str_extract(aa_change, "[A-Z]"), 
         alt_seq=str_extract(aa_change, "[A-Z]$"),
         position=str_extract(aa_change, "[0-9]+"))


# Create genome map 
genes <- data.frame(gene=c("N", "P/C/V", "M", "F", "H", "L"), 
                    start=c(108, 1807,3438, 5458, 7243, 9234), 
                    end=c(1685, 3330, 4445, 7110, 9195, 15785))


genome_length <- 15894


gene_cols <- cols[1:9]




final_mutations <- nextclade %>%
  full_join(genes, by="gene") %>%
  mutate(position=as.numeric(position), 
         genome_pos=start + (position -1)*3)



amino_acid_plot <- ggplot() +
  geom_segment(data = final_mutations, 
               aes(genome_pos, 0.052, xend = genome_pos, yend = 0.054), colour = "grey50")+
  geom_point(data = final_mutations, aes(genome_pos, 0.054, fill = gene),
             shape = 21, size = 2.6) +
  geom_text_repel(data = final_mutations, aes(genome_pos, 0.054, label = aa_change),
                  size = 2.5, angle = 90, direction = "x", nudge_y = 0.0015, hjust = 0.5, 
                  segment.size = 0.2, min.segment.length = 0, 
                  max.overlaps = Inf, seed = 1, fontface = "bold") +
  geom_rect(data = final_mutations, aes( xmin=start, xmax=end, ymin=0.050, ymax=0.052, 
                                         fill=gene), color="black") +
  geom_text(data = final_mutations, aes((start + end) / 2, 0.051, label = gene),
            colour = "white", fontface = "bold", size = 3.5) +
  scale_fill_manual(values = gene_cols) +
  scale_x_continuous(limits = c(0, genome_length), breaks = seq(0, 16000, 2000),
                     labels = function(x) paste0(x / 1000, " kb")) +
  labs(x="Position", y="") +
  theme_classic(base_size = 12) +
  theme(legend.position = "none",
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(), 
        axis.line.y = element_blank())  


final_plot <- plot_grid(measles_plot, amino_acid_plot, 
          labels = c("", "C"), nrow = 2, rel_heights = c(1, 0.2), 
          scale = 0.95)

final_plot

ggsave("plots/kilifi/final_plot.pdf", height = 16, width = 16, dpi = 300)

################################################################################
#  Check temporal signal before running bayesian analysis on the sampled tree 

tempest_data <- read_tsv("kilifi/tempest_data", 
                                    show_col_types = FALSE)


# Refine metadata 

tempest_metadata <-  tempest_data %>%
  separate(tip, into = c("country", "accession", "date"), sep = "/", 
           remove = F) %>%
  select(tip, country, accession, date) %>%
  mutate(location=case_when(country=="Kenya" ~ "Kenya", 
                            .default = "Global"))



# Run regression model with exported data 

model_subsampled<- lm(distance~date, data = tempest_data)

x <- summary(model_subsampled)

x$r.squared


# Extract residuals
residuals <- resid(model_subsampled)

# Subtract residuals from fitted values
adjusted_values <- fitted(model_subsampled) - residuals

# 
# 
# # Refine temporal data 
# tempest_data_subsampled<-  tempest_data_subsampled%>%
#   mutate(date=as.Date(date_decimal(date)))

# add ajusted values to dataframe
adjusted_values <- setNames(adjusted_values, "adjusted_values")
tempest_data$adjusted_values <- adjusted_values


# Change names of the columns to match 


finalized_temporal <- full_join(tempest_data, 
                                tempest_metadata, 
                                by="tip") %>%
  as.data.frame()


colnames(finalized_temporal)[1:9] <- c("strain", "date_decimal", "distance", 
                                       "residual", "adjusted_volumes", "country", 
                                       "accession", "date_collect", "location")
tempest_final_dataset <- finalized_temporal %>%
  mutate(date_collect=as.Date(date_collect), 
         location=factor(location))

root_tip_plot <- ggplot(tempest_final_dataset, aes(date_collect, distance, 
                                                color=location)) +
  geom_point()+
  geom_smooth(method = "lm", linetype="dashed", color="black") +
  theme_classic()+
  xlab("Sampling Date") + 
  ylab("Root-to-tip divergence") +
  labs(color="Location") +
  theme(axis.text = element_text(colour = "black"), 
        axis.title = element_text(colour = "black", face = "bold"), 
        legend.title = element_text(colour = "black", face = "bold")) +
  # scale_x_date(date_breaks = "12 month", date_labels = "%b\n%Y" ) +
  scale_color_manual(values = c("olivedrab", "firebrick4")) +
  annotate(geom="text", x=as.Date("2018-01-01"), 
           y=0.013, label = paste0("R² = ", round(x$r.squared, 2)))+
  theme(plot.title = element_text(colour = "black", hjust = 0.5), 
        legend.position = "bottom", 
        legend.box = "horizontal")


root_tip_plot

# load beast tree 
measles_beast <- read.beast("kilifi/beast_output/measles.mcc.tree")



# load beast_metadata file 

metadata_beast <-  read.fasta("kilifi/nextclade.aligned.fasta") %>%
  select(seq.name) %>%
  separate(seq.name, into = c("country", "accession", "date"), sep = "/", 
           remove = F) %>%
  mutate(date=as.Date(date), 
         location=case_when(country=="Kenya" ~ "Kenya", 
                            .default = "Global")) %>%
  rename(strain=seq.name) 


most_recent_sampling_date <- metadata_beast %>%
  select(date) %>%
  arrange(desc(date)) %>%
  slice(1) %>%
  pull()

options(ignore.negative.edge=TRUE)

beast_tree <- ggtree(measles_beast, as.Date = T, mrsd = most_recent_sampling_date, 
       color="grey70") %<+% metadata_beast +
  theme_tree2() +
  geom_tippoint(aes(colour = location, size = location, alpha = location)) +
  scale_colour_manual(values = cols) +
  scale_size_manual(values = c("Global" = 0.1, "Kenya" = 2.5), guide = "none") +
  scale_alpha_manual(values = c("Global" = 0.1, "Kenya" = 1), guide = "none") +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  labs(y = "", x = "Time", colour="Location")+
  theme(axis.text = element_text(colour = "black", size = 12), 
        legend.title = element_text(colour = "black", face = "bold", size = 12), 
        axis.title = element_text(colour = "black", face = "bold", size = 12), 
        legend.text = element_text(colour = "black", size = 12), 
        legend.position = c(0.1, 0.9))


beast_tree

node_tree <- ggtree(measles_beast)+
  geom_text2(aes(subset = !isTip, label = node), size = 2, hjust = 0.5)


ggsave("node_tree.pdf", height = 20, width = 15, )
 
measles_subset <- ggtree(measles_beast, mrsd = most_recent_sampling_date) %<+% metadata_beast %>%
   scaleClade(node = 407, 0.05, vertical_only = T) %>%
  scaleClade(node = 444, 0.05, vertical_only = T) %>%
   scaleClade(node = 453, 0.05, vertical_only = T) %>%
  scaleClade(node = 465, 0.05, vertical_only = T) %>%
   scaleClade(node = 474, 0.05, vertical_only = T) %>%
  scaleClade(node = 509, 0.05, vertical_only = T) %>%
   scaleClade(node = 525, 0.05, vertical_only = T) %>%
    scaleClade(node = 770, 0.05, vertical_only = T) %>%
  scaleClade(node = 801, 0.05, vertical_only = T) %>%
   collapse(407, 'min', fill = 'grey80', color = 'grey80') %>%
  collapse(444, 'min', fill = 'grey80', color = 'grey80') %>%
   collapse(453, 'min', fill = 'grey80', color = 'grey80') %>%
   collapse(465, 'min', fill = 'grey80', color = 'grey80') %>%
   collapse(474, 'min', fill = 'grey80', color = 'grey80') %>%
   collapse(509, 'min', fill = 'grey80', color = 'grey80') %>%
   collapse(525, 'min', fill = 'grey80', color = 'grey80') %>%
   collapse(770, 'min', fill = 'grey80', color = 'grey80') %>%
   collapse(801, 'min', fill = 'grey80', color = 'grey80') +
 theme_tree2()+ 
    geom_tiplab(aes(color = location), size = 2.5, offset = 0.0005, 
                show.legend=FALSE, fontface="bold") +
    geom_tippoint(aes(colour = location, subset = location == "Kenya"),
                  size = 2, show.legend = FALSE) +
    geom_text2(aes(label = label, 
                   subset = !isTip), size = 2.5, hjust = -0.1) +
    labs(y = "", x = "Time", colour="Location") +
    scale_color_manual(values = origin_cols) +
    theme(axis.text = element_text(colour = "black", size = 12), 
          legend.title = element_text(colour = "black", face = "bold", size = 12), 
          axis.title = element_text(colour = "black", face = "bold", size = 12), 
          legend.text = element_text(colour = "black", size = 12)) +
    scale_x_continuous(expand = expansion(mult = c(0.001, 0.1))) +
  coord_cartesian(clip = "off")+
  theme(plot.margin = margin(5, 120, 5, 5))
  


# beast_final <- plot_grid(root_tip_plot, measles_subset, 
#           rel_widths = c(0.6,1))
# 
# beast_final

measles_subset

Fig1 <- plot_grid(measles_subset,  amino_acid_plot,
          nrow = 2, rel_heights = c(1, 0.3), scale = 0.95, 
          labels = c("A", "B"))

Fig1
ggsave("plots/kilifi/Fig1.pdf", height = 12, width = 10, dpi = 300)  

###############################################################################
