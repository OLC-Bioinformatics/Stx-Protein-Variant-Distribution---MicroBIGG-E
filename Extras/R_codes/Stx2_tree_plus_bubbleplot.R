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
library(ggtreeExtra)

#set our working directory
setwd("/home/olcbio/Documents/R/sarah/stx_paper_2026/")


#read in our excel data
stxallelesdata <- read_excel("STEC_stx_alleles_counts_260420.xlsx", sheet="forR")
stxallelesdata

#need to separate the stx1 and stx2 data..
library(tidyverse)
library(stringr)
stx2alleles <- stxallelesdata %>%
  filter(str_detect(Stx_allele, "Stx2"))
stx2alleles


# Making the bubble plots -------------------------------------------------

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
summeddfallele <- stx2alleles %>%
  group_by(Stx_allele) %>%
  #summarize(total_counted = sum(total_from_source_with_profile, na.rm = TRUE))
  mutate(total_counted = sum(total_from_source_with_allele, na.rm = TRUE))

#now add percentage column
summeddfallele$percent <- summeddfallele$total_from_source_with_allele/summeddfallele$total_counted*100


#you can see below we are subsetting the dataframe to only include alleles with >= 100 total
over100_bubble<- ggplot(subset(summeddfallele, Total_w_StxAllele >= 100),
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
             breaks=c(100,1000,10000)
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

#view it
over100_bubble

#going to subset the dataframe outside of the plot, just in case it gets angry if I try to plot it with the tree
head(summeddfallele)

stx2allele_greater100 <- summeddfallele %>%
  filter(Total_w_StxAllele >= 100)
unique(stx2allele_greater100$Stx_allele)

ggplot(stx2allele_greater100,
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
             breaks=c(100,1000,10000)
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


# Make the tree -----------------------------------------------------------


#now try to subset the tree
#import the treefile
stx2raxmltree <- read.tree(file="Stx2_251112_stx2eremoved_mafft_raxml_JTTGI.raxml.bestTree")
stx2raxmltree

#bring in some metadata
stx2meta <-  read_excel("sarah_email/stx_tree_data_forR.xlsx", sheet="Stx2")
stx2meta

#the tree tip labels currently include the allele_pairs. We need to change the tip labels to the Stx_Type_Name from our metadata, because this is what matches the pies
library(treeio)
renamedstx2raxmltree <- rename_taxa(stx2raxmltree, stx2meta, Treetips, Stx_Type_Name)


#subset the tree to only include the alleles in our stx2 bubbleplot
unique(stx2allele_greater100$Stx_allele)

stx2alleles100list <- as.list(unique(stx2allele_greater100$Stx_allele))

#now create the subsampled tree
stx2alleles_over100 <- drop.tip(renamedstx2raxmltree, setdiff(renamedstx2raxmltree$tip.label, stx2alleles100list))


#to plot the new tree with data, will want to fix our metadata so that our treetip labels are in first column
substx2meta <- stx2meta[,c(2,1,3,4,5)]
substx2meta


#lets just look at the tree quickly (no branch lengths to generate a tree faster)
ggtree(stx2alleles_over100, layout="daylight", branch.lengths = "none") %<+% 
  substx2meta + #here we are attaching the reordered metadata to the treefile
  geom_tippoint(aes(color=Shiga_toxin_variant, shape = Shiga_toxin_variant), size=3, alpha=0.7) +
  geom_tiplab(size = 2)


#now trying to plot the tree
#linear tree
tipshapes <- c(21,21,23,#a, a-f chimera, acd
               21,24,25,22,#b, c, d, dm-like
               21,21,23,21,23,#e, f,f-like, g, h
               24,21,22,23,#i,j,k,l
               24,25,21 #m,n,o
)


#from the stx2-tree
cols20like <- c('#e6194b', '#3cb44b', '#ffe119', '#4363d8', #a, a-f-chimera, acd,b 
                '#f58231', '#911eb4', '#46f0f0', '#f032e6','#f032e6', #c,d,e,f,f-like
                #'#bcf60c', '#fabebe', '#008080', '#e6beff', #g,h,i,j
                '#bcf60c', '#fabebe', '#008080', '#e6beff', #g,h,i,j
                '#000000', '#fffac8','#fffac8', '#800000','#800000', '#aaffc3', #k,l,l-like,m,dm-like(now m-like),n
                '#808000','#808000', #o, o-like
                '#ffd8b1', '#808080','#000075','#9a6324',#old k colour is at end here
                '#ffffff'
)

tipshapeslike <- c(21,21,23,#a, a-f chimera, acd
                   21,24,25,#b, c, d,
                   21,21,25,21,22,#e, f,f-like, g, h
                   #21,21,22,23,#i,j,k,l
                   24,24,21,23,25,#i,j,k,l,l-like
                   23,25, 25,21,25 #m,m-like,n,o, o-like
)


grtr100cols <- c('#e6194b', #'#3cb44b', '#ffe119', #a, a-f-chimera, acd,
                 '#4363d8', #b 
                 '#f58231', '#911eb4',#'#000075', #c,d,dm-like,
                 '#46f0f0', '#f032e6',#'#000000', #e,f,f-like
                 '#bcf60c', #'#fabebe', '#008080', #g,h,i,
                 '#e6beff', #j
                 '#000000', #k,
                 #'#fffac8', '#800000', #l,m
                 '#aaffc3',#n
                 '#808000', '#ffd8b1',  '#808080', #o
                 '#ffffff'
)

grtr100shapes <- c(21,#21,23,#a, a-f chimera, acd
                   21,24,25,#22,#b, c, d, dm-like
                   21,21,#23,#e, f,f-like,
                   21,#23, #g, h
                   #24,#i,
                   21,21,#23,#j,k,l
                   #24,
                   25#,21 #m,n,o
)

stx2lineartree <- ggtree(stx2alleles_over100) %<+% substx2meta + #here we are attaching the reordered metadata to the treefile
  #can overlay a tip shape so can easily tell what allele-variant pie-point belongs to
  geom_tippoint(aes(fill=Shiga_toxin_variant, shape=Shiga_toxin_variant), size=3.5, 
                alpha=0.7) +
  scale_fill_manual(values = grtr100cols) + scale_shape_manual(values = grtr100shapes) +
  geom_tiplab(hjust = -0.4,
              size = 3,
              align = TRUE
  ) +
  #theme_tree2() +
  theme(legend.text = element_text(size = 12), legend.title = element_text(size = 13),
        legend.position = "bottom") +
  guides(fill = guide_legend(override.aes = list(size = 4))) +
  labs(fill="Stx Variant", shape="Stx Variant")

stx2lineartree


# combining the tree and the bubbleplot -----------------------------------

#to do this, need to extract the plot legends, then save the plots without legends to patch them together with aplot
stx2lineartree <- ggtree(stx2alleles_over100) %<+% substx2meta + #here we are attaching the reordered metadata to the treefile
  #can overlay a tip shape so can easily tell what allele-variant pie-point belongs to
  geom_tippoint(aes(fill=Shiga_toxin_variant, shape=Shiga_toxin_variant), size=3.5, 
                alpha=0.7) +
  scale_fill_manual(values = grtr100cols) + scale_shape_manual(values = grtr100shapes) +
  geom_tiplab(hjust = -0.4,
              size = 7, #making the font absurdly large so it runs off the page and doesnt show up
              align = TRUE
  ) +
  #theme_tree2() +
  theme(legend.text = element_text(size = 12), legend.title = element_text(size = 13),
        legend.position = "bottom") +
  guides(fill = guide_legend(override.aes = list(size = 4))) +
  labs(fill="Stx Variant", shape="Stx Variant")

#extract tree legend
library(cowplot)
tree_legend <- get_legend(stx2lineartree)


#need to ensure our bubbleplot df has a 'label' column that matches the tree tip labels
head(stx2allele_greater100)
stx2allele_greater100$label <- stx2allele_greater100$Stx_allele  


#order the factor levels (Stx_allele or label) to match the tree order
stx2allele_greater100$label <- factor(stx2allele_greater100$label,
                                      levels = rev(get_taxa_name(stx2lineartree)))

stx2allele_greater100_bubbles <- 
  ggplot(stx2allele_greater100,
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
             breaks=c(100,1000,10000)
  ) +
  scale_fill_manual(values = source_bubbles_palette, #using the colour palette I created above
                    #to manually change the labels in our legend:
                    labels = c("Animal","Animal Feed","Environmental","Food",
                               "Human Clinical","Not Provided","Other")) +
  scale_x_continuous(limits = c(0,100)) +
  theme_dotplotx() +
  #now use below to change the text sizes for the different variables
  theme(axis.text.x=element_text(size = 14), axis.title.x = element_text(size = 16),
        axis.text.y = element_text(size = 10), axis.title.y = element_blank(),
        legend.text = element_text(size = 10),legend.title = element_text(size = 12),
        legend.position = 'bottom') +
  labs(x="Proportion from Source (%)") +
  #ylab(NULL) +
  #legend fixes
  #use guides below to change the size of the points in the legend
  guides(fill = guide_legend(override.aes = list(size=5)), 
         size=guide_legend(override.aes = list(stroke=1)))

#look at the bubble plot and double check that the y-axis Stx2-alleles have been ordered correctly
stx2allele_greater100_bubbles

#extract the bubbleplot legend
bubble_legend <- get_legend(stx2allele_greater100_bubbles)


#now re-make the plots without the legends
stx2lineartree2 <- stx2lineartree + theme(legend.position = "none")
stx2allele_greater100_bubbles2 <- stx2allele_greater100_bubbles + theme(legend.position = "none")


#now try to add it to the tree object we created
#will attempt using aplot
library(aplot)
combined_plots <- stx2allele_greater100_bubbles2 %>% insert_left(stx2lineartree2, width = 0.8)
combined_plots

#now add the legends at the bottom using the plot_grid function from cowplot
#create the bottom row (legends side by side)
bottom_legends <- plot_grid(tree_legend,bubble_legend,
                            rel_widths = c(0.4,0.6),nrow = 1)
bottom_legends


plot_grid(print(combined_plots), #need to use print to get aplot to be nice
          bottom_legends,
          ncol = 1,
          rel_heights = c(1,0.1)
)


#lets save it
dpi=300
jpeg(filename="Figure6-stx2_tree_bubbleplot.jpg", width = 15*dpi, height = 12*dpi, res=dpi)
plot_grid(print(combined_plots), #need to use print to get aplot to be nice
          bottom_legends,
          ncol = 1,
          rel_heights = c(1,0.1)
)
dev.off()


# Adding stx2 tree - daylight formation ------------------------------------------

stx2daylighttree <- ggtree(stx2alleles_over100, layout = "daylight") %<+% substx2meta + #here we are attaching the reordered metadata to the treefile
  #can overlay a tip shape so can easily tell what allele-variant pie-point belongs to
  geom_tippoint(aes(fill=Shiga_toxin_variant, shape=Shiga_toxin_variant), size=3.5, 
                alpha=0.7) +
  scale_fill_manual(values = grtr100cols) + scale_shape_manual(values = grtr100shapes) +
  #geom_tiplab(hjust = -0.4,
  #size = 7, #making the font absurdly large so it runs off the page and doesnt show up
  #align = TRUE
  #) +
  theme_tree2() +
  theme(legend.text = element_text(size = 12), legend.title = element_text(size = 13),
        legend.position = "none") +
  guides(fill = guide_legend(override.aes = list(size = 4))) +
  labs(fill="Stx Variant", shape="Stx Variant")

stx2daylighttree


#maybe we can add it to the other figure?
plot_grid(stx2daylighttree,
          print(combined_plots), #need to use print to get aplot to be nice
          bottom_legends,
          ncol = 1,
          rel_heights = c(1,1.6,0.1),
          labels = c("A","B",""),
          label_x = c(0,0),
          label_y = c(0.95,1)
)

#lets save it
dpi=300
jpeg(filename="Figures/Figure6-stx2_trees_bubbleplot.jpg", width = 15*dpi, height = 15*dpi, res=dpi)
plot_grid(stx2daylighttree,
          print(combined_plots), #need to use print to get aplot to be nice
          bottom_legends,
          ncol = 1,
          rel_heights = c(1,1.6,0.1),
          labels = c("A","B",""),
          label_x = c(0,0),
          label_y = c(0.95,1)
)
dev.off()
