#stx2_tree with 1000 boostraps
#genes were aligned using mafft, then used MEGA to determine the best substitution model (was JTT+G+I)
#then used RAxML-NG to create a tree from the alignment with 1000 bootstraps using the JTT+G+I model

#use the following to install ggtree
#if (!require("BiocManager", quietly = TRUE))
#  install.packages("BiocManager")

# The following initializes usage of Bioc devel
#BiocManager::install(version='devel')

#BiocManager::install("ggtree")

#if (!requireNamespace("BiocManager", quietly=TRUE))
#  install.packages("BiocManager")

## BiocManager::install("BiocUpgrade") ## you may need this
#BiocManager::install("ggtreeExtra")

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
setwd("C:/Users/coopera/Documents/R_codes/Sarah/stx_paper/github_versions/R_codes/")

#import the treefile
stx2raxmltree <- read.tree(file="Stx2_251112_stx2eremoved_mafft_raxml_JTTGI.raxml.bestTree")
stx2raxmltree


#import some metadata
stx2meta <- read_excel("stx_tree_data_forR.xlsx", sheet="Stx2")
stx2meta


#color palette for 25 different colours
library(pals)
pal.bands(alphabet, alphabet2, cols25, glasbey, kelly, polychrome, 
          stepped, tol, watlington,
          show.names=FALSE)
#labs = c('cols25')
pal.bands(alphabet(), show.names = TRUE)
#going to make our own so we can continue the colours in subsetted trees
cols20 <- c('#e6194b', '#3cb44b', '#ffe119', '#4363d8', #a, a-f-chimera, acd,b 
            '#f58231', '#911eb4','#000075', '#46f0f0', '#f032e6','#000000', #c,d,dm-like,e,f,f-like
            '#bcf60c', '#fabebe', '#008080', '#e6beff', #g,h,i,j
            '#9a6324', '#fffac8', '#800000', '#aaffc3', #k,l,m,n
            '#808000', '#ffd8b1',  '#808080', #o
            '#ffffff'
)

#going to set a specific layout of tip shapes
tipshapes <- c(21,21,23,#a, a-f chimera, acd
               21,24,25,22,#b, c, d, dm-like
               21,21,22,21,23,#e, f,f-like, g, h
               21,21,22,23,#i,j,k,l
               24,25,21 #m,n,o
)


#apparently daylight isnt really meant for trees with 1000s of tips... so this will take a while to generate
dpi=200
jpeg("Figure2-stx2_daylight_withbranchlengths_raxml_NOtiplabels.jpeg", height=15*dpi, width=20*dpi, res=dpi)
ggtree(stx2raxmltree,layout = "daylight",
) %<+% stx2meta + #here we are attaching the reordered metadata to the treefile
  geom_tippoint(aes(fill=Shiga_toxin_variant, shape=Shiga_toxin_variant), color="black", size=4, alpha=0.6) +
  scale_shape_manual(values = tipshapes) +
  scale_fill_manual(values=cols20) +
  theme(legend.text = element_text(size = 20), legend.title = element_text(size = 22)) +
  labs(fill="Stx Variant", shape="Stx Variant")
dev.off()

