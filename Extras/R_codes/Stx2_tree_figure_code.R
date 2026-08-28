#stx2_tree with 1000 boostraps
#genes were aligned using mafft, then used MEGA to determine the best substitution model (was JTT+G+I)
#then used RAxML-NG to create a tree from the alignment with 1000 bootstraps using the JTT+G+I model

#use the following to install ggtree
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

# The following initializes usage of Bioc devel
BiocManager::install(version='devel')

BiocManager::install("ggtree")
#install.packages("ggtree", repos = c("https://bioc.r-universe.dev", "https://cloud.r-project.org"))


#if (!requireNamespace("BiocManager", quietly=TRUE))
#  install.packages("BiocManager")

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

#set our working directory
setwd("/home/olcbio/Documents/R/sarah/stx_paper_2026/sarah_email")

#import the treefile
stx2raxmltree <- read.tree(file="Stx2_251112_stx2eremoved_mafft_raxml_JTTGI.raxml.bestTree")
stx2raxmltree


#import some metadata
stx2meta <- read_excel("stx_tree_data_forR.xlsx", sheet="Stx2")
stx2meta

stx2meta$Shiga_toxin_variant <- as.factor(stx2meta$Shiga_toxin_variant)
levels(stx2meta$Shiga_toxin_variant)


#color palette for 25 different colours
library(pals)
pal.bands(alphabet, alphabet2, cols25, glasbey, kelly, polychrome, 
          stepped, tol, watlington,
          show.names=FALSE)
#labs = c('cols25')
pal.bands(alphabet(), show.names = TRUE)
#going to make our own so we can continue the colours in subsetted trees
cols20 <- c('#3cb44b','#e6194b',  '#ffe119', '#4363d8', #novel (previously a-f-chimera),a,  acd,b 
            '#f58231', '#911eb4', '#46f0f0', '#f032e6','#000000', #c,d,e,f,f-like
            #'#bcf60c', '#fabebe', '#008080', '#e6beff', #g,h,i,j
            '#bcf60c', '#fabebe', '#008080', '#e6beff', #g,h,i,j
            '#9a6324', '#fffac8', '#800000','#000075', '#aaffc3', #k,l,m,dm-like(now m-like),n
            '#808000', #o
            '#ffd8b1', '#808080',
            '#ffffff'
)

#going to set a specific layout of tip shapes
tipshapes <- c(21,21,23,#a-f chimera,a,  acd
               21,24,25,#b, c, d,
               21,21,22,21,23,#e, f,f-like, g, h
               #21,21,22,23,#i,j,k,l
               24,24,22,23,#i,j,k,l
               24,22, 25,21 #m,m-like,n,o
)


#apparently daylight isnt really meant for trees with 1000s of tips... so this will take a while to generate
dpi=200
jpeg("Figure2-stx2_daylight_withbranchlengths_raxml_likelabels.jpeg", height=15*dpi, width=20*dpi, res=dpi)
ggtree(stx2raxmltree,layout = "daylight",
) %<+% stx2meta + #here we are attaching the reordered metadata to the treefile
  geom_tippoint(aes(fill=Shiga_toxin_variant, shape=Shiga_toxin_variant), color="black", size=4, alpha=0.6) +
  geom_tiplab(aes(label=like_labels), size=3, color="black") +
  scale_shape_manual(values = tipshapes) +
  scale_fill_manual(values=cols20) +
  theme(legend.text = element_text(size = 20), legend.title = element_text(size = 22)) +
  labs(fill="Stx Variant", shape="Stx Variant")
dev.off()


stx2tree <- ggtree(stx2raxmltree, layout = "daylight") %<+% stx2meta + 
  geom_tippoint(aes(fill=Shiga_toxin_variant, shape=Shiga_toxin_variant), color="black", size=4, alpha=0.6) +
  
  #Add dotted lines extending outward from the tip coordinates
  geom_segment(
    data = function(x) subset(x, like_labels %in% c('Stx2f_like_1348','Stx2m_like_547',
                                                    'Stx2o_like_1352','Stx2l_like_1345',
                                                    'Stx2a-Stx2f_chimera_621','Stx2f_like_1343',
                                                    'Stx2f_like_1349')
                              ), # Add more labels here if needed
    aes(
      x = x, 
      y = y, 
      xend = x + cos(angle * pi / 180) * 0.015,  # Adjust 0.04 to control line length
      yend = y + sin(angle * pi / 180) * 0.015
    ),
    linetype = "dotted", 
    color = "black",
    linewidth = 0.5
  ) +
  
  # Replaced geom_tiplab with geom_text2 for dynamic angle & offset handling
  geom_text2(
    data = function(x) subset(x, like_labels %in% c('Stx2f_like_1348','Stx2m_like_547',
                                                    'Stx2o_like_1352','Stx2l_like_1345',
                                                    'Stx2a-Stx2f_chimera_621','Stx2f_like_1343',
                                                    'Stx2f_like_1349')),
    aes(
      x = x + cos(angle * pi / 180) * 0.0151,    
      y = y + sin(angle * pi / 180) * 0.0151,
      label = like_labels,
      # Label ROTATIONS:
      # Stx2f 1343 is tilted downward slightly (-60 degrees) to dodge the tree line. 
      # 1348 remains completely flat (0 degrees).
      angle = ifelse(like_labels == "Stx2f_like_1343", -60,
                     ifelse(like_labels == "Stx2f_like_1348", 0, 
                            ifelse(angle > 90 & angle < 270, angle + 180, angle))),
      # Keep both left-aligned relative to their pointer lines
      hjust = ifelse(like_labels %in% c("Stx2f_like_1348", "Stx2f_like_1343"), 0, 
                     ifelse(angle > 90 & angle < 270, 1, 0))
    ),
    size = 4, 
    color = "black"
  ) +
  scale_shape_manual(values = tipshapes) +
  scale_fill_manual(values = cols20) +
  #EXPAND CANVAS: Adds 10% padding to all sides of the tree so labels fit perfectly
  hexpand(0.1) +
  theme_tree2() +
  theme(
    legend.position = c(1.2,0.95),
    legend.justification = c("right", "top"),
    legend.text = element_text(size = 20), 
    legend.title = element_text(size = 22)
  ) +
  labs(fill = "Stx Variant", shape = "Stx Variant")

stx2tree

dpi=200
jpeg("Figure2-stx2_daylight_withbranchlengths_raxml_likelabels.jpeg", height=15*dpi, width=22*dpi, res=dpi)
stx2tree
dev.off()



# modifying the shapes of the -like variants ------------------------------


cols20like <- c('#3cb44b', '#e6194b', '#ffe119', '#4363d8', #novel/a-f-chimera, a,  acd,b 
            '#f58231', '#911eb4', '#46f0f0', '#f032e6','#f032e6', #c,d,e,f,f-like
            #'#bcf60c', '#fabebe', '#008080', '#e6beff', #g,h,i,j
            '#bcf60c', '#fabebe', '#008080', '#e6beff', #g,h,i,j
            '#000000', '#fffac8','#fffac8', '#800000','#800000', '#aaffc3', #k,l,l-like,m,dm-like(now m-like),n
            '#808000','#808000', #o, o-like
            '#ffd8b1', '#808080','#000075','#9a6324',#old k colour is at end here
            '#ffffff'
)

#going to set a specific layout of tip shapes
tipshapeslike <- c(21,21,23,#a-f chimera/novel, a, acd
               21,24,25,#b, c, d,
               21,21,25,21,22,#e, f,f-like, g, h
               #21,21,22,23,#i,j,k,l
               24,24,21,23,25,#i,j,k,l,l-like
               23,25, 25,21,25 #m,m-like,n,o, o-like
)

stx2tree <- ggtree(stx2raxmltree, layout = "daylight") %<+% stx2meta + 
  geom_tippoint(aes(fill=Shiga_toxin_variant, shape=Shiga_toxin_variant), color="black", size=4, alpha=0.6) +
  
  #Add dotted lines extending outward from the tip coordinates
  geom_segment(
    data = function(x) subset(x, like_labels %in% c('Stx2f_like_1348','Stx2m_like_547',
                                                    'Stx2o_like_1352','Stx2l_like_1345',
                                                    'Stx2_novel_621','Stx2f_like_1343',
                                                    'Stx2f_like_1349')
    ), # Add more labels here if needed
    aes(
      x = x, 
      y = y, 
      xend = x + cos(angle * pi / 180) * 0.015,  # Adjust 0.04 to control line length
      yend = y + sin(angle * pi / 180) * 0.015
    ),
    linetype = "dotted", 
    color = "black",
    linewidth = 0.5
  ) +
  
  # Replaced geom_tiplab with geom_text2 for dynamic angle & offset handling
  geom_text2(
    data = function(x) subset(x, like_labels %in% c('Stx2f_like_1348','Stx2m_like_547',
                                                    'Stx2o_like_1352','Stx2l_like_1345',
                                                    'Stx2_novel_621','Stx2f_like_1343',
                                                    'Stx2f_like_1349')),
    aes(
      x = x + cos(angle * pi / 180) * 0.0151,    
      y = y + sin(angle * pi / 180) * 0.0151,
      label = like_labels,
      # Label ROTATIONS:
      # Stx2f 1343 is tilted downward slightly (-60 degrees) to dodge the tree line. 
      # 1348 remains completely flat (0 degrees).
      angle = ifelse(like_labels == "Stx2f_like_1343", -60,
                     ifelse(like_labels == "Stx2f_like_1348", 0, 
                            ifelse(angle > 90 & angle < 270, angle + 180, angle))),
      # Keep both left-aligned relative to their pointer lines
      hjust = ifelse(like_labels %in% c("Stx2f_like_1348", "Stx2f_like_1343"), 0, 
                     ifelse(angle > 90 & angle < 270, 1, 0))
    ),
    size = 4, 
    color = "black"
  ) +
  scale_shape_manual(values = tipshapeslike, guide = guide_legend(ncol = 1)) +
  scale_fill_manual(values = cols20like, guide = guide_legend(ncol = 1)) +
  #EXPAND CANVAS: Adds 10% padding to all sides of the tree so labels fit perfectly
  hexpand(0.1) +
  theme_tree2() +
  theme(
    legend.position = c(1.2,0.95),
    legend.justification = c("right", "top"),
    legend.text = element_text(size = 20), 
    legend.title = element_text(size = 22)
  ) +
  labs(fill = "Stx Variant", shape = "Stx Variant")

stx2tree

# subset the acd portion of the tree --------------------------------------


#subset the acd tree so we can visualise it as a sub-plot
# 1. Filter your metadata to find your target labels
keep_labels <- stx2meta$Treetips[stx2meta$subsettree == "TRUE"]

# 2. Prune the tree down to this selection (keeps original root structure)
subsetstxacd <- keep.tip(as.phylo(stx2raxmltree), tip = keep_labels, root.edge = 1)

#going to make our own so we can continue the colours in subsetted trees
colsacd <- c('#e6194b','#ffe119','#f58231', '#911eb4')

#going to set a specific layout of tip shapes
tipsacd <- c(21,23,24,25) #a,acd,c,d

head(stx2meta)

subacd <- ggtree(subsetstxacd,layout = "daylight",
       root.position = as.phylo(subsetstxacd)$root.edge
) %<+% stx2meta + #here we are attaching the reordered metadata to the treefile
  #made the points smaller for this subsetted tree
  
  geom_tippoint(aes(fill=Shiga_toxin_variant, shape=Shiga_toxin_variant), color="black", size=3, alpha=0.6) +
  #overlay a second geom_tippoint layer to highlight the acd tips
  geom_tippoint(data = function(x) subset(x, subset_labels %in% c('Stx2acd_304','Stx2acd_1025')),
                fill = '#ffe119', color = "black", shape = 23, size = 5, alpha = 0.7) +
  # Add the dotted lines extending outwards (Overridden angles for custom placement)
  geom_segment(
    data = function(x) subset(x, subset_labels %in% c('Stx2acd_304','Stx2acd_1025')),
    aes(
      x = x, 
      y = y, 
      # 135 degrees = Upper Left trajectory | 45 degrees = Upper Right trajectory - going to modify 125 to make it slightly lower
      xend = x + cos(ifelse(subset_labels == "Stx2acd_304", 135, 155) * pi / 180) * 0.013,  
      yend = y + sin(ifelse(subset_labels == "Stx2acd_304", 135, 155) * pi / 180) * 0.013
    ),
    linetype = "dotted", 
    color = "black",
    linewidth = 0.5
  ) +
  
  # Add the text labels at the end of your custom-directed lines
  geom_text(
    data = function(x) subset(x, subset_labels %in% c('Stx2acd_304','Stx2acd_1025')),
    aes(
      x = x + cos(ifelse(subset_labels == "Stx2acd_304", 135, 155) * pi / 180) * 0.0131,  
      y = y + sin(ifelse(subset_labels == "Stx2acd_304", 135, 155) * pi / 180) * 0.0131,
      label = subset_labels,
      # Rotates text readable horizontally or angled. Set to 0 if you want them completely flat.
      angle = ifelse(subset_labels == "Stx2acd_304", 135 - 180, 155 - 180), 
      # Ensures 304 sits right-justified on the left line, and 1025 sits left-justified on the right line
      hjust = ifelse(subset_labels == "Stx2acd_304", 1, 1)
    ),
    size = 4,
    color = "black"
  ) +
  scale_shape_manual(values = tipsacd) +
  scale_fill_manual(values=colsacd) +
  theme_tree2() +
  theme(legend.position = "none"
  ) 

subacd

#old subset tree with one label on left and one on the right
ggtree(subsetstxacd,layout = "daylight",
       root.position = as.phylo(subsetstxacd)$root.edge
) %<+% stx2meta + #here we are attaching the reordered metadata to the treefile
  #made the points smaller for this subsetted tree
  
  geom_tippoint(aes(fill=Shiga_toxin_variant, shape=Shiga_toxin_variant), color="black", size=3, alpha=0.6) +
  #overlay a second geom_tippoint layer to highlight the acd tips
  geom_tippoint(data = function(x) subset(x, subset_labels %in% c('Stx2acd_304','Stx2acd_1025')),
                fill = '#ffe119', color = "black", shape = 23, size = 5, alpha = 0.7) +
  # Add the dotted lines extending outwards (Overridden angles for custom placement)
  geom_segment(
    data = function(x) subset(x, subset_labels %in% c('Stx2acd_304','Stx2acd_1025')),
    aes(
      x = x, 
      y = y, 
      # 135 degrees = Upper Left trajectory | 45 degrees = Upper Right trajectory - going to modify 45 to 35 to make it slightly lower
      xend = x + cos(ifelse(subset_labels == "Stx2acd_304", 135, 35) * pi / 180) * 0.015,  
      yend = y + sin(ifelse(subset_labels == "Stx2acd_304", 135, 35) * pi / 180) * 0.015
    ),
    linetype = "dotted", 
    color = "black",
    linewidth = 0.5
  ) +
  
  # Add the text labels at the end of your custom-directed lines
  geom_text(
    data = function(x) subset(x, subset_labels %in% c('Stx2acd_304','Stx2acd_1025')),
    aes(
      x = x + cos(ifelse(subset_labels == "Stx2acd_304", 135, 35) * pi / 180) * 0.0151,  
      y = y + sin(ifelse(subset_labels == "Stx2acd_304", 135, 35) * pi / 180) * 0.0151,
      label = subset_labels,
      # Rotates text readable horizontally or angled. Set to 0 if you want them completely flat.
      angle = ifelse(subset_labels == "Stx2acd_304", 135 - 180, 35), 
      # Ensures 304 sits right-justified on the left line, and 1025 sits left-justified on the right line
      hjust = ifelse(subset_labels == "Stx2acd_304", 1, 0)
    ),
    size = 4,
    color = "black"
  ) +
  scale_shape_manual(values = tipsacd) +
  scale_fill_manual(values=colsacd) +
  theme(legend.position = "none"
  )




# combine the two plots with the subsetted tree as an inset ---------------


#can I add the subsetted tree onto the other tree as a plot inset?
library(patchwork)

#inset_element = object, left, bottom, right, top
stx2tree + inset_element(subacd, 1.2, 0.01, 1.6, 0.4,
                        clip = FALSE)
#to add a label
subacd + labs(tag = "(b)") +
  theme(plot.tag = element_text(size = 22, face = "bold")) 

dpi=250
jpeg("Figure2-Stx2_tree_with_subset_scalebar.jpeg", height=15*dpi, width=22*dpi, res=dpi)
stx2tree + labs(tag = "(a)") +
  theme(plot.tag = element_text(size = 22, face = "bold", hjust = -0.5, vjust = 0.1)) + 
  inset_element(subacd + labs(tag = "(b)") + theme(plot.tag = element_text(size = 22, face = "bold"), plot.tag.position = c(0.05, 0.95) # <-- x = 5% from left, y = 95% from bottom,
                                                   ), 
                left = 0.8, bottom = 0.01, right = 1.4, top = 0.451,
                        clip = FALSE)
dev.off()
