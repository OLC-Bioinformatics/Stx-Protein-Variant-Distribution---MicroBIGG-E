#now load the packages
library(ggplot2)
library(readxl)
library(paletteer) #colour palettes
paletteer_d("colorBlindness::Blue2Orange10Steps")
library(RColorBrewer) #color palettes
library(shadowtext)

#set our working directory
setwd("R_codes/")

#load in our data
protalleles_spp <- read_excel("protein_allele_counts.xlsx", sheet="forR_spp")
protalleles_spp

#need to convert the data to long format
library(tidyr)
protalleles_spp2 <- protalleles_spp %>%
  pivot_longer(
    cols = 2:8,
    names_to = "Organism",
    values_to = "Total_om"
  )

#check what organisms exist in our new dataframe:
unique(protalleles_spp2$Organism)

#now create a stacked barplot

#only E. coli shows up with > 1000 hits. With >100, we get a few shigella but still not much
#using a pseudo-log scale
all1000 <- #create a function so I can reorder the total numbers
  p_log <- pseudo_log_trans(sigma = 1, base = 10)
protalleles_spp2$log_total <- p_log$transform(protalleles_spp2$Total)

#make the plot
all1000 <- ggplot(subset(protalleles_spp2, Total > 1000 & Organism %in% c("Escherichia coli","Shigella spp", "Escherichia albertii")),
                  aes(x = Total_om, y = reorder(Allele, log_total), fill = Organism)) +
  geom_bar(stat = "identity",position = "identity", color = "black", alpha = 0.8) +
  theme_bw() +
  scale_fill_manual(values = c("#009E73", "#56B4E9", "#E69F00")) +
  theme(axis.text.y = element_text(size = 16), 
        axis.title.y = element_text(size = 16),
        axis.ticks.y = element_blank(),
        axis.text.x = element_text(size = 16), 
        axis.title.x = element_text(size = 16),
        legend.text = element_text(face = "italic", size = 15), 
        legend.title = element_text(face = "bold", size = 16),
        legend.position = "top") +
  
  # Replaced old scale with a pseudo-log scale
  scale_x_continuous(
    trans = "pseudo_log",
    expand = c(0, 0),
    # Exponential steps provide clean grid lines on log scales
    breaks = c(0, 1, 10, 100, 1000, 10000, 100000), 
    labels = label_number(big.mark = ","),
    limits = c(0, 250000) # Prevents the text '104988' from clipping on the right edge
  ) +
  
  #Changed horizontal adjustment to prevent log-scale distortion
  geom_shadowtext(aes(label = Total_om, colour = Organism), 
                  show.legend = FALSE, 
                  bg.color = "black",
                  size = 6,
                  bg.r = 0.03,
                  hjust = 0,       # Left-align text exactly at the bar end
                  nudge_x = 0.1) + # Tiny push forward on the log axis scale
  
  scale_color_manual(values = c("#009E73", "#56B4E9", "#E69F00")) +
  labs(y="Protein Allele", x= "Count (pseudo-log transformed")


all1000



#lets try to plot only the Shigella and E. albertii data
library(dplyr)

shigella_ealbertii <- protalleles_spp2 %>%
  filter(Organism %in% c("Shigella boydii","Shigella dysenteriae",
                         "Shigella flexneri","Shigella sonnei",
                         "Escherichia albertii"),
         Total_om != 0)

shigella_ealbertii


otherspp_colors <- c("#FDE725FF","#440154FF", "#3B528BFF", "#21908CFF", "#5DC863FF")

albertishig <- shigella_ealbertii %>%
  arrange(desc(Total_om)) %>%
  ggplot(aes(x=Total_om, y=reorder(Allele, Total), fill = Organism)) +
  geom_bar(stat = "identity",position = "identity", color = "black", alpha = 0.7) +
  theme_bw() +
  scale_fill_manual(values = weirdos_colors) +
  theme(axis.text.y = element_text(size = 16), axis.title.y = element_text(size = 16),axis.ticks.y = element_blank(),
        axis.text.x = element_text(size = 16), axis.title.x = element_text(size = 16),
        legend.text = element_text(size = 15, face = "italic"), legend.title = element_text(size = 16, face = "bold"),
        legend.position = 'top'
  ) +
  scale_x_continuous(
    trans = "pseudo_log",
    expand = c(0, 0),
    # Exponential steps provide clean grid lines on log scales
    breaks = c(0, 1, 10, 100, 175), 
    labels = label_number(big.mark = ","),
    limits = c(0, 220)
  ) +
  scale_color_manual(values = weirdos_colors) +
  geom_shadowtext(aes(label = Total_om, colour = Organism), 
                  show.legend = FALSE, 
                  bg.color = "black",
                  size = 6,
                  bg.r = 0.03,
                  hjust = 0,       # Left-align text exactly at the bar end
                  nudge_x = 0.01) + # Tiny push forward on the log axis scale
  labs(y="Protein Allele", x="Count (pseudo-log transformed)") 

albertishig


#plot them together
library(cowplot)

plot_grid(all1000, albertishig, ncol=1,
          labels = c("A","B"), label_size = 22
)

dpi=300
jpeg("Figure3-counts.jpg", width=15*dpi, height=17*dpi, res=dpi)
plot_grid(all1000, albertishig, 
          ncol=1,
          rel_heights = c(1,1.2),
          labels = c("(a)","(b)"), label_size = 22
)
dev.off()
