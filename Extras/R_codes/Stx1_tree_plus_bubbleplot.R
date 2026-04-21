#code to attach a bubble plot of source data adjacent to stx-phylogeny
#bubble plots to show percentage from source for each profile/allele

#load required packages
library(ggtree)
library(reshape2)
library(ggplot2)
library(ggimage)
library(readxl)
library(RColorBrewer)
library(ggsci)

#set our working directory
setwd("~/R_codes/")

#read in our excel data
stxallelesdata <- read_excel("STEC_stx_alleles_counts_260420.xlsx", sheet="forR")
stxallelesdata

#need to separate the stx1 and stx2 data..
library(tidyverse)
stx1alleles <- stxallelesdata %>%
  filter(str_detect(Stx_allele, "Stx1"))
stx1alleles


#theme with nice horizontal dots along axis
theme_dotplotx <- function() {
  theme( ## remove the vertical grid lines
    panel.grid.major.x = element_blank() ,
    panel.grid.minor.x = element_blank() ,
    ## explicitly set the horizontal lines (or they will disappear too)
    panel.grid.major.y = element_line(color="grey70", linetype = 3),
    axis.text.y = element_text(size=rel(1.2)),
    ## use a white backgrounsd
    panel.background = element_rect(fill = "white", colour = NA),
    panel.border = element_rect(fill = NA, colour = "grey20"))
}

#a custom colour palette
source_bubbles_palette <- c('darkorange3',#Animal
                            'gold', #Animal feed
                            'green4', #Environmental
                            'red3', #Food
                            'purple4', #Human clinical
                            'white', #Other
                            'grey50') #Not Provided

#add percentage info for only those we were able to count, not the total number with StxProfile in our df
library(dplyr)
summeddfallele_stx1 <- stx1alleles %>%
  group_by(Stx_allele) %>%
  #summarize(total_counted = sum(total_from_source_with_profile, na.rm = TRUE))
  mutate(total_counted = sum(total_from_source_with_allele, na.rm = TRUE))


#now add percentage column
summeddfallele_stx1$percent <- summeddfallele_stx1$total_from_source_with_allele/summeddfallele_stx1$total_counted*100
summeddfallele_stx1


#you can see below we are subsetting the dataframe to only include alleles with >= 10 total
ggplot(subset(summeddfallele_stx1, Total_w_StxAllele >= 10),
                         aes(x=reorder(Stx_allele, Total_w_StxAllele), #reordering based on the number of sequences, so largest to smallest number
                             y=percent, 
                             group=Source, 
                             size=total_from_source_with_allele, 
                             fill=Source, 
                             color="black")#use colour to change the bubble outline color
) +
  geom_point(aes(y=percent,
                 x=reorder(Stx_allele, Total_w_StxAllele)), 
             stat="identity", alpha=0.5, shape=21, color="black") +
  scale_size(range=c(3,18), #use to change the range of bubble sizes
             name="No. Sequences",
             breaks=c(10,100,1000,10000)
  ) +
  scale_fill_manual(values = source_bubbles_palette, #using the colour palette I created above
                    #to manually change the labels in our legend:
                    labels = c("Animal","Animal Feed","Environmental","Food",
                               "Human Clinical","Not Provided","Other")
                    ) +
  scale_y_continuous(limits = c(0,100)) +
  theme_dotplotx() +
  #now use below to change the text sizes for the different variables
  theme(axis.text.x=element_text(size = 15), axis.title.x = element_text(size = 17),
        axis.text.y = element_text(size = 15), axis.title.y = element_text(size = 17),
        legend.text = element_text(size = 12),legend.title = element_text(size = 15)) +
  labs(x="Allele", y="Proportion from Source (%)") +
  coord_flip() + #swapping the x and y axes
  #legend fixes
  #use guides below to change the size of the points in the legend
  guides(fill = guide_legend(override.aes = list(size=5)), 
         size=guide_legend(override.aes = list(stroke=1)))

#going to subset the dataframe outside of the plot, just in case it gets angry if I try to plot it with the tree
head(summeddfallele_stx1)

stx1allele_greater10 <- summeddfallele_stx1 %>%
  filter(Total_w_StxAllele >= 10)
stx1allele_greater10

ggplot(stx1allele_greater10,
       aes(x=reorder(Stx_allele, Total_w_StxAllele), #reordering based on the number of sequences, so largest to smallest number
           y=percent, 
           group=Source, 
           size=total_from_source_with_allele, 
           fill=Source, 
           color="black")#use colour to change the bubble outline color
) +
  geom_point(aes(y=percent,
                 x=reorder(Stx_allele, Total_w_StxAllele)), 
             stat="identity", alpha=0.5, shape=21, color="black") +
  scale_size(range=c(3,18), #use to change the range of bubble sizes
             name="No. Sequences",
             breaks=c(10,100,1000,10000)
  ) +
  scale_fill_manual(values = source_bubbles_palette, #using the colour palette I created above
                    #to manually change the labels in our legend:
                    labels = c("Animal","Animal Feed","Environmental","Food",
                               "Human Clinical","Not Provided","Other")) +
  scale_y_continuous(limits = c(0,100)) +
  theme_dotplotx() +
  #now use below to change the text sizes for the different variables
  theme(axis.text.x=element_text(size = 15), axis.title.x = element_text(size = 17),
        axis.text.y = element_text(size = 15), axis.title.y = element_text(size = 17),
        legend.text = element_text(size = 12),legend.title = element_text(size = 15)) +
  labs(x="Allele", y="Proportion from Source (%)") +
  coord_flip() + #swapping the x and y axes
  #legend fixes
  #use guides below to change the size of the points in the legend
  guides(fill = guide_legend(override.aes = list(size=5)), 
         size=guide_legend(override.aes = list(stroke=1)))



# create the subsetted tree ------------------------------------------------------------

#now try to subset the tree
#import the treefile
stx1raxmltree <- read.tree(file="R_codes/Stx1_concatenated_aa_260420_Stx1e_removed_mafft_raxml_JTTG_1000boots.raxml.bestTree")
stx1raxmltree

#add the metadata
#bring in some metadata
stx1meta <- read_excel("R_codes/stx_tree_data_forR.xlsx", sheet="Stx1")
stx1meta

#the tree tip labels currently include the allele_pairs. We need to change the tip labels to the Stx_Type_Name from our metadata, because this is what matches the pies
library(treeio)
renamedstx1raxmltree <- rename_taxa(stx1raxmltree, stx1meta, Treetips, Stx_Type_Name)
renamedstx1raxmltree

#subset the tree to only include the alleles in our stx2 bubbleplot
unique(stx1allele_greater10$Stx_allele)

stx1alleles10list <- as.list(unique(stx1allele_greater10$Stx_allele))
stx1alleles10list

#now create the subsampled tree
stx1alleles_over10 <- drop.tip(renamedstx1raxmltree, setdiff(renamedstx1raxmltree$tip.label, stx1alleles10list))
stx1alleles_over10

#to plot the new tree with data, will want to fix our metadata so that our treetip labels are in first column
head(stx1meta)
substx1meta <- stx1meta[,c(2,1,3,4,5)]
substx1meta

#lets just look at the tree quickly
subsampledstx1tree <- ggtree(stx1alleles_over10, layout="daylight") %<+% substx1meta + #here we are attaching the reordered metadata to the treefile
  geom_tippoint(aes(fill=Shiga_toxin_variant, shape = Shiga_toxin_variant), size=3, alpha=0.7) +
  geom_tiplab(size = 2) +
  scale_fill_brewer(palette = "Dark2") + #using the above color palette
  scale_shape_manual(values = c(21,22,24)) #assigning the specific shapes I want used (so can use fill)
subsampledstx1tree


#now trying to plot on the tree
#linear tree
ggtree(stx1alleles_over10) %<+% substx1meta  + 
  geom_tippoint(aes(fill=Shiga_toxin_variant, 
                    #x=x+cos(angle*pi/180)*5, y=y+sin(angle*pi/180)*5,
                    shape=Shiga_toxin_variant
  ), 
  size=4, alpha=0.5) +
  scale_fill_brewer(palette = "Dark2") + #using the above color palette
  scale_shape_manual(values = c(21,22,24)) + #assigning the specific shapes I want used (so can use fill)
  theme(legend.title = element_text(size = 18), 
        legend.text = element_text(size = 17)
  ) +
  labs(fill="Stx Variant", shape="Stx Variant") +
  #overriding the legend using guide to make the legend's point sizes larger
  guides(fill=guide_legend(override.aes = list(size = 4)), 
         color=guide_legend(override.aes = list(size = 4)), 
         shape=guide_legend(override.aes = list(size = 4))) +
  theme_tree2()



# combining the tree and bubbleplot ---------------------------------------

#to do this, need to extract the plot legends, then save the plots without legends to patch them together with aplot
stx1lineartree <- ggtree(stx1alleles_over10) %<+% substx1meta  + 
  geom_tippoint(aes(fill=Shiga_toxin_variant, 
                    #x=x+cos(angle*pi/180)*5, y=y+sin(angle*pi/180)*5,
                    shape=Shiga_toxin_variant
  ), 
  size=4, alpha=0.5) +
  scale_fill_brewer(palette = "Dark2") + #using the above color palette
  scale_shape_manual(values = c(21,22,24)) + #assigning the specific shapes I want used (so can use fill)
  geom_tiplab(hjust = -0.4,
              size = 7, #making the font absurdly large so it runs off the page and doesnt show up
              align = TRUE
  ) +
  theme_tree2() +
  theme(legend.text = element_text(size = 14), legend.title = element_text(size = 15),
        legend.position = "bottom") +
  guides(fill = guide_legend(override.aes = list(size = 5))) +
  labs(fill="Stx Variant", shape="Stx Variant")


stx1lineartree

#extract tree legend
library(cowplot)
tree_legend <- get_legend(stx1lineartree)

#need to ensure our bubbleplot df has a 'label' column that matches the tree tip labels
head(stx1allele_greater10)
stx1allele_greater10$label <- stx1allele_greater10$Stx_allele  

library(ggtreeExtra)

#order the factor levels (Stx_allele or label) to match the tree order
stx1allele_greater10$label <- factor(stx1allele_greater10$label,
                                      levels = rev(get_taxa_name(stx1lineartree)))

stx1allele_greater10_bubbles <- 
  ggplot(stx1allele_greater10,
         aes(x=percent, 
             y=label, 
             group=Source, 
             size=total_from_source_with_allele, 
             fill=Source, 
             color="black")#use colour to change the bubble outline color
  ) +
  geom_point(aes(y=label,
                 #x=reorder(Stx_allele, Total_w_StxAllele)),
                 x = percent),
             stat="identity", alpha=0.5, shape=21, color="black") +
  scale_size(range=c(3,15), #use to change the range of bubble sizes
             name="No. Sequences",
             breaks=c(10,100,1000,10000)
  ) +
  scale_fill_manual(values = source_bubbles_palette, #using the colour palette I created above
                    #to manually change the labels in our legend:
                    labels = c("Animal","Animal Feed","Environmental","Food",
                               "Human Clinical","Not Provided","Other")) +
  scale_x_continuous(limits = c(0,100)) +
  theme_dotplotx() +
  #now use below to change the text sizes for the different variables
  theme(axis.text.x=element_text(size = 14), axis.title.x = element_text(size = 16),
        axis.text.y = element_text(size = 12), axis.title.y = element_blank(),
        legend.text = element_text(size = 13),legend.title = element_text(size = 15),
        legend.position = 'bottom') +
  labs(x="Proportion from Source (%)") +
  #ylab(NULL) +
  #legend fixes
  #use guides below to change the size of the points in the legend
  guides(fill = guide_legend(override.aes = list(size=5)), 
         size=guide_legend(override.aes = list(stroke=1),ncol = 2))
stx1allele_greater10_bubbles

#extract the bubbleplot legend
bubble_legend <- get_legend(stx1allele_greater10_bubbles)

#now re-make the plots without the legends
stx1lineartree2 <- stx1lineartree + theme(legend.position = "none")
stx1allele_greater10_bubbles2 <- stx1allele_greater10_bubbles + theme(legend.position = "none")

#now try to add it to the tree object we created
#will attempt using aplot
library(aplot)
combined_plots_stx1 <- stx1allele_greater10_bubbles2 %>% insert_left(stx1lineartree2, width = 0.8)
combined_plots_stx1

#now add the legends at the bottom using the plot_grid function from cowplot
#create the bottom row (legends side by side)
bottom_legends_stx1 <- plot_grid(tree_legend,bubble_legend,
                            rel_widths = c(0.4,0.62),nrow = 1)
bottom_legends_stx1

plot_grid(print(combined_plots_stx1), #need to use print to get aplot to be nice
          bottom_legends_stx1,
          ncol = 1,
          rel_heights = c(1,0.1)
)


#lets save it
dpi=300
jpeg(filename="Figures/Figure5-Stx1_tree_bubbleplot.jpg", width = 17*dpi, height = 12*dpi, res=dpi)
plot_grid(print(combined_plots_stx1), #need to use print to get aplot to be nice
          bottom_legends_stx1,
          ncol = 1,
          rel_heights = c(1,0.1)
)
dev.off()
