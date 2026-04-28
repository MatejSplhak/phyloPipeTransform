library(ggplot2)
library(dplyr)
library(tidyr)
library(ggrepel)

df <- read.csv("C:/Users/splha/Desktop/facets_annotated_results.csv")

chrom_info <- data.frame(
  chrom = paste0("chr", c(1:22, "X", "Y")),
  length = c(248956422, 242193529, 198295559, 190214555, 181538259, 170805979, 
             159345973, 145138636, 138394717, 133797422, 135086622, 133275309, 
             114364328, 107043718, 101991189, 90338345, 83257441, 80373285, 
             58617616, 64444167, 46709983, 50818468, 156040895, 57227415)
) %>%
  mutate(offset = lag(cumsum(as.numeric(length)), default = 0),
         midpoint = offset + (length / 2))

df_plot <- df %>% inner_join(chrom_info, by = "chrom") %>%
  mutate(start_cum = start + offset, end_cum = end + offset)

drivers_plot <- df %>%
  filter(!is.na(driverPositions)) %>%
  separate_rows(driverPositions, sep = ";") %>%
  separate(driverPositions, into = c("gene", "pos"), sep = ":") %>%
  mutate(pos = as.numeric(pos)) %>%
  inner_join(chrom_info, by = "chrom") %>%
  mutate(pos_cum = pos + offset) %>%
  select(gene, pos_cum, major) %>% distinct()

max_cn <- max(df_plot$major)
p <- ggplot() +
  geom_vline(xintercept = c(chrom_info$offset, max(chrom_info$offset + chrom_info$length)), 
             color = "grey80", linewidth = 0.5) +

  geom_rect(data = chrom_info, aes(xmin = offset, xmax = offset + length, 
                                   ymin = -0.5, ymax = max_cn + 4, 
                                   fill = factor(offset %% 2)), alpha = 0.1, show.legend = FALSE) +
  scale_fill_manual(values = c("0" = "white", "1" = "grey60")) +

  geom_segment(data = df_plot, aes(x = start_cum, xend = end_cum, y = major, yend = major, color = "Major Allele"), 
               linewidth = 1.2) +
  geom_segment(data = df_plot, aes(x = start_cum, xend = end_cum, y = minor - 0.1, yend = minor - 0.1, color = "Minor Allele"), 
               linewidth = 1.2) +

  geom_text_repel(data = drivers_plot, aes(x = pos_cum, y = major, label = gene),
                  nudge_y = 2.5, direction = "x", angle = 90, size = 3.5, fontface = "bold",
                  segment.size = 0.3, segment.color = "grey40", min.segment.length = 0) +

  scale_color_manual(name = "Allele Type", 
                     values = c("Major Allele" = "black", "Minor Allele" = "firebrick")) +
  scale_x_continuous(expand = c(0,0), 
                     breaks = chrom_info$midpoint, 
                     labels = gsub("chr", "", chrom_info$chrom)) +
  scale_y_continuous(breaks = seq(0, max_cn + 1)) +
  labs(title = paste("Allele-Specific CNA Profile - Sample:", unique(df$sample)),
       x = "Chromosome", y = "Copy Number") +
  theme_classic() +
  theme(legend.position = "top",
        axis.text.x = element_text(size = 9),
        panel.grid.major.y = element_line(color = "grey95"))

ggsave("CNA_Final_Profile-facets.jpg", plot = p, width = 20, height = 7, dpi = 300)