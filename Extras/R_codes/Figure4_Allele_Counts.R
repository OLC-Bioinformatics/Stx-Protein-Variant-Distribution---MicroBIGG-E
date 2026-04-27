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
all1000 <- ggplot(subset(protalleles_spp2, Total > 1000 & Organism %in% c("Escherichia coli","Shigella spp", "Escherichia albertii")),
                  aes(x=Total_om, y=reorder(Allele, Total), fill = Organism)) +
  geom_bar(stat="identity", aes(fill=Organism), color="black", alpha=0.8) +
  theme_bw() +
  scale_fill_manual(values = c( "#009E73","#56B4E9","#E69F00")) +
  theme(axis.text.y = element_text(size = 14), axis.title.y = element_text(size = 16),axis.ticks.y = element_blank(),
        axis.text.x = element_text(size = 14), axis.title.x = element_text(size = 16),
        legend.text = element_text(face="italic",size = 13), legend.title = element_text(face="bold",size = 14),
        legend.position = "top"
  ) +
  scale_x_continuous(limits = c(NA, 115000), expand = c(0,0),
                     breaks = c(0,25000,50000,75000,100000)) +
  labs(y="Protein Allele", x="Count") +
  geom_shadowtext(aes(label=Total_om, colour=Organism), show.legend = FALSE,
                  #colour = c("#E69F00", "#56B4E9", "#009E73"),
                  bg.color = "black",size = 6,
                  bg.r = 0.03,
                  hjust = -0.2) +
  scale_color_manual(values = c("#009E73","#56B4E9","#E69F00"))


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

albertishig <- ggplot(shigella_ealbertii, 
                      aes(x=Total_om, y=reorder(Allele, Total), fill = Organism)) +
  geom_bar(stat="identity", aes(fill=Organism), color="black",
           alpha = 0.9) +
  theme_bw() +
  scale_fill_manual(values = otherspp_colors) +
  theme(axis.text.y = element_text(size = 13), axis.title.y = element_text(size = 16),axis.ticks.y = element_blank(),
        axis.text.x = element_text(size = 14), axis.title.x = element_text(size = 16),
        legend.text = element_text(size = 13, face = "italic"), legend.title = element_text(size = 14, face = "bold"),
        legend.position = 'top'
  ) +
  scale_x_continuous(limits = c(NA, 380), 
                     expand = c(0,0)) +
  labs(y="Protein Allele", x="Count")

albertishig


#plot them together
library(cowplot)

plot_grid(all1000, albertishig, ncol=1,
          labels = c("A","B"), label_size = 22
)

dpi=300
png("Figure4.png", width=15*dpi, height=15*dpi, res=dpi)
plot_grid(all1000, albertishig, ncol=1,
          labels = c("A","B"), label_size = 22
)
dev.off()
