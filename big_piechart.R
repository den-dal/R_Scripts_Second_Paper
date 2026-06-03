library(ggplot2)

taxa_colors <- c(
  "Rhodophyta"                            = "#F07C7C",
  "Chlorophyta"                           = "#C49A00",
  "Ochrophyta(Phaeophyceae)"              = "#7A8F00",
  "Bryophyta"                             = "#00B050",
  "Tracheophyta"                          = "#18B7C9",
  "Chordata(Actinopterygii)(fish)"        = "#1E90FF",
  "Crustacea"                             = "#C77CFF",
  "Others (Cnidaria, Porifera, Tunicata)" = "#E78AC3"
)

tab_total <- read.table("18S_table_forpie_total.txt",
                        header = TRUE,
                        sep = "\t",
                        stringsAsFactors = FALSE,
                        check.names = FALSE)

colnames(tab_total)[1:2] <- c("Taxon", "Reads")
tab_total <- tab_total[tab_total$Reads > 0, ]

tab_total$Taxon <- factor(tab_total$Taxon, levels = names(taxa_colors))

# percentages
tab_total$Percent <- 100 * tab_total$Reads / sum(tab_total$Reads)
tab_total$Label <- ifelse(tab_total$Percent >= 2.5, # to not put% in small pieces
                          paste0(round(tab_total$Percent, 1), "%"),
                          "")

p_total <- ggplot(tab_total, aes(x = 1, y = Reads, fill = Taxon)) +
  geom_col(width = 1, color = "black") +
  coord_polar(theta = "y") +
  scale_fill_manual(values = taxa_colors, drop = FALSE) +
  geom_text(aes(x = 1.35, label = Label),
            position = position_stack(vjust = 0.5),
            size = 4) +
  theme_void() +
  xlim(0.5, 1.6) +
  labs(fill = "Diet component")

p_total

ggsave("18S_total_piechart.png", p_total, width = 7, height = 7, dpi = 300)