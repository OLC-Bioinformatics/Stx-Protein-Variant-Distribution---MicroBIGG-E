#stx1_tree with 1000 boostraps
#genes were aligned using mafft, then used MEGA to determine the best substitution model (was JTT+G)
#then used RAxML-NG to create a tree from the alignment with 1000 bootstraps using the JTT+G model

#use the following to install ggtree
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

# The following initializes usage of Bioc devel
BiocManager::install(version='devel')

BiocManager::install("ggtree")

if (!requireNamespace("BiocManager", quietly=TRUE))
  install.packages("BiocManager")

BiocManager::install("BiocUpgrade") ## you may need this
BiocManager::install("ggtreeExtra")

#now load the packages
library(ggplot2)
library(ggtree)
#import the treefile
library(ape)
#rename the tree
library(treeio)
library(dplyr) #dataframe manipulation
#library(ggnewscale)#to add a new color scale and not mess with original color scale
library(readxl) #to read xlsx files
library(RColorBrewer) #color palettes

#the colorblind friendly brewer palettes:
display.brewer.all(colorblindFriendly = TRUE)

#set our working directory (wherever we have our stx-treefile and the stx_tree_data excel file)
#this directory is also where R will write the outputs to
setwd("/home/olcbio/Documents/R/sarah/stx_paper_2026/sarah_email")

#import the treefile
stx1tree <- read.tree(file="Stx1_concatenated_aa_260420_Stx1e_removed_mafft_raxml_JTTG_1000boots.raxml.bestTree")

#lets write the tip labels to a csv file so I can create a metadatatable in excel
write.csv(stx1tree$tip.label, file="stx1treetiplabels.csv")

#have a look at the tree (note the branch lengths are missing here, so it is round)
ggtree(stx1tree, 
       layout = "circular", branch.length = "none") +
  theme_tree()

#bring in some metadata
stx1meta <- read_excel("stx_tree_data_forR.xlsx", sheet="Stx1")
stx1meta

#attach metadata to the treefile
ggtree(stx1tree,
       layout = "circular", branch.length = "none") %<+% stx1meta + #here we are attaching the reordered metadata to the treefile
  geom_tippoint(aes(color=Shiga_toxin_variant, shape=Shiga_toxin_variant), size=3, alpha=0.7) +
  geom_tiplab(size=2)

#these daylight trees might take a few minutes for R to compile
ggtree(stx1tree,layout = "daylight"#, branch.length = "none"
       ) %<+% 
       stx1meta + #here we are attaching the reordered metadata to the treefile
  geom_tippoint(aes(color=Shiga_toxin_variant, shape=Shiga_toxin_variant), size=3, alpha=0.7)

#the Rcolorbrewere Dark2 palette is colorblind friendly. so will use some of those colors
#to list the codes for that palette:
display.brewer.pal(8, "Dark2")#shows the image of colors in the plot window
brewer.pal(8,"Dark2") #lists the hexadecimal codes in the console below


#first, will save one of the daylight trees to show the relationship(s) btwn the variants
#saving it as an object named treestx1
treestx1 <- ggtree(stx1tree,layout = "daylight"
) %<+% stx1meta  + 
  geom_tippoint(aes(fill=Shiga_toxin_variant, 
                    #x=x+cos(angle*pi/180)*5, y=y+sin(angle*pi/180)*5,
                    shape=Shiga_toxin_variant), size=3, alpha=0.5) +
  scale_fill_brewer(palette = "Dark2") + #using the above color palette
  scale_shape_manual(values = c(21,22,24)) + #assigning the specific shapes I want used (so can use fill)
  geom_treescale(x = 0, y = 0, fontsize = 6) +
  theme_tree2() %+replace%
  theme(
    legend.title = element_text(size = 24),
    legend.text  = element_text(size = 20),
    legend.key.size = unit(1.5, "lines")) +
  theme(legend.position = "inside", 
        legend.position.inside = c(0.8,0.5) #(x,y) coordinates
          ) +
  labs(fill="Stx Variant", shape="Stx Variant") +
  #overriding the legend using guide to make the legend's point sizes larger
  guides(fill=guide_legend(override.aes = list(size = 4)), 
         color=guide_legend(override.aes = list(size = 4)), 
         shape=guide_legend(override.aes = list(size = 4)))
treestx1

# Ashley's version:
treestx1_ashley <- ggtree(stx1tree,layout = "daylight"
) %<+% stx1meta  + 
  geom_tippoint(aes(fill=Shiga_toxin_variant, 
                    #x=x+cos(angle*pi/180)*5, y=y+sin(angle*pi/180)*5,
                    shape=Shiga_toxin_variant
  ), 
  size=3, alpha=0.5) +
  scale_fill_brewer(palette = "Dark2") + #using the above color palette
  scale_shape_manual(values = c(21,22,24)) + #assigning the specific shapes I want used (so can use fill)
  theme(legend.title = element_text(size = 18), 
        legend.text = element_text(size = 17),
        legend.position = "inside", legend.position.inside = c(0.8,0.5) #(x,y) coordinates
  ) +
  labs(fill="Stx Variant", shape="Stx Variant") +
  #overriding the legend using guide to make the legend's point sizes larger
  guides(fill=guide_legend(override.aes = list(size = 4)), 
         color=guide_legend(override.aes = list(size = 4)), 
         shape=guide_legend(override.aes = list(size = 4))) +
  theme_tree2()
treestx1_ashley

# adding labels
head(stx1meta)
unique(stx1meta$labels) #want to label only Stx1a-like

# Copilot
treestx1_ashley <- ggtree(stx1tree, layout = "daylight") %<+% stx1meta +
  geom_tippoint(
    aes(fill = Shiga_toxin_variant,
        shape = Shiga_toxin_variant),
    size = 3, alpha = 0.5
  ) +
  scale_fill_brewer(palette = "Dark2") +
  scale_shape_manual(values = c(21, 22, 24)) +
  labs(fill = "Stx Variant", shape = "Stx Variant") +
  guides(
    fill = guide_legend(override.aes = list(size = 3.5, stroke = 1))
  ) +
  theme_tree2() +   # ← apply this FIRST
  theme(
    legend.title = element_text(size = 20),
    legend.text  = element_text(size = 18),
    legend.position = "inside",
    legend.position.inside = c(0.8, 0.5)
  )

treestx1_ashley

head(stx1meta)

treestx1_ashley <- ggtree(stx1tree, layout = "daylight") %<+% stx1meta +
  geom_tippoint(
    aes(fill = Shiga_toxin_variant,
        shape = Shiga_toxin_variant),
    size = 3, alpha = 0.5
  ) +
  # Draw a dotted segment extending directly from the "Stx1a_76" tip
  geom_segment(
    data = function(x) subset(x, labels %in% c('Stx1a-like')),
    aes(
      x = x, 
      y = y, 
      # Uses a 155-degree upper-left trajectory for the single Stx1a-like label
      xend = x + cos(155 * pi / 180) * 0.002,  
      yend = y + sin(155 * pi / 180) * 0.002
    ),
    linetype = "dotted", 
    color = "black",
    linewidth = 0.5
  ) +
  
  # Add the text labels at the end of your custom-directed lines
  geom_text(
    data = function(x) subset(x, labels %in% c('Stx1a-like')),
    aes(
      # Updated to use the exact math from xend and yend
      x = x + cos(155 * pi / 180) * 0.0021,  
      y = y + sin(155 * pi / 180) * 0.0021,
      label = labels
    ),
    size = 4,
    color = "black",
    # Optional adjustments to prevent the text from overlapping the line tip
    hjust = 1, # Right-justifies text so it sits nicely next to a 155-degree line
    vjust = 0  
  ) +
  scale_fill_brewer(palette = "Dark2") +
  scale_shape_manual(values = c(21, 22, 24)) +
  labs(fill = "Stx Variant", shape = "Stx Variant") +
  guides(
    fill = guide_legend(override.aes = list(size = 3.5, stroke = 1))
  ) +
  theme_tree2() +   
  theme(
    legend.title = element_text(size = 20),
    legend.text  = element_text(size = 18),
    legend.position = "inside",
    legend.position.inside = c(0.8, 0.5)
  )

treestx1_ashley

#saving the file as a high resolution figure
dpi=250 #setting dpi to increase the resolution. I usually choose 200 or 300 depending on the figure size
jpeg("Figure1-Stx1_tree_1000boots_likelabels.jpg", width=14*dpi, height=9*dpi, res=dpi)
treestx1_ashley
dev.off() #need to turn of the graphic device so we arent saving anything else over the image we just saved

