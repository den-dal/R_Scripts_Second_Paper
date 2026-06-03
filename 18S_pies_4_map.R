# install.packages(c("ggplot2", "scatterpie", "dplyr", "tidyr"))
library(ggplot2)
#install.packages("scatterpie")
library(scatterpie)
library(dplyr)
library(tidyr)

setwd("D:/Marine_Iguanas_Project/MARINE_IGUANAS/SECOND PAPER 2025")
library(ggplot2)
library(scatterpie)
library(dplyr)

# ----------------------------
# 1. Read table
# ----------------------------
tab <- read.table("18S_table_forpies.txt",
                  header = TRUE,
                  row.names = 1,
                  sep = "\t",
                  check.names = FALSE)

# ----------------------------
# 2. Sample sizes
# names must match colnames(tab)
# ----------------------------
sample_sizes <- c(
  DW = 20,
  ESa = 6,
  ESb = 13,
  FEa = 27,
  FEb = 30,
  FLa = 21,
  FLb = 16,
  FLc = 15,
  GE = 24,
  ISa = 16,
  ISb = 9,
  ISc = 15,
  ISd = 13,
  ISe = 1,
  ISf = 5,
  ISg = 9,
  ISh = 7,
  ISi = 7,
  MA = 34,
  PI = 21,
  SAa = 31,
  SAb = 10,
  SCa = 18,
  SCb = 15,
  SCc = 6,
  SFa = 17,
  SFb = 8,
  SRa = 36,
  SRb = 6,
  SRc = 26,
  SRd = 19,
  SRe = 1,
  SRf = 16,
  SRg = 2,
  WO = 12
)

# ----------------------------
# 3. Match order
# ----------------------------
sample_sizes <- sample_sizes[colnames(tab)]

# ----------------------------
# 4. Transpose table
# rows = localities, cols = taxa
# ----------------------------
pie_data <- as.data.frame(t(tab), check.names = FALSE)
pie_data$Locality <- rownames(pie_data)
rownames(pie_data) <- NULL

# these are the taxa columns
taxa_cols <- rownames(tab)

# add sample size
pie_data$n_samples <- sample_sizes[pie_data$Locality]

# radius: area proportional to sample size
scale_factor <- 0.13
pie_data$r <- sqrt(pie_data$n_samples / pi) * scale_factor

# make sure taxa columns are numeric
pie_data[taxa_cols] <- lapply(pie_data[taxa_cols], as.numeric)

# ----------------------------
# 5. Split into 3 figures
# ----------------------------
loc_groups <- list(
  pie_data$Locality[1:12],
  pie_data$Locality[13:24],
  pie_data$Locality[25:35]
)

# grid positions
make_positions <- function(localities, ncol = 4) {
  n <- length(localities)
  data.frame(
    Locality = localities,
    x = rep(1:ncol, length.out = n),
    y = rev(rep(ceiling(n / ncol):1, each = ncol))[1:n]
  )
}

# ----------------------------
# 6. Plot function
# ----------------------------
plot_pies <- function(group_localities, file_name, ncol_grid = 4) {
  
  df <- pie_data %>%
    filter(Locality %in% group_localities)
  
  pos <- make_positions(group_localities, ncol = ncol_grid)
  df <- left_join(df, pos, by = "Locality")
  
  legend_n <- c(1, 10, 20, 30)
  legend_r <- sqrt(legend_n / pi) * scale_factor
  
  p <- ggplot() +
    geom_scatterpie(
      data = df,
      aes(x = x, y = y, r = r),
      cols = taxa_cols,
      color = "black",
      linewidth = 0.3
    ) +
    geom_text(
      data = df,
      aes(x = x, y = y - r - 0.18, label = Locality),###aqui cambie
      size = 3
    ) +
    geom_scatterpie_legend(
      legend_r,
      x = max(df$x) + 1.2,
      y = min(df$y),
      n = length(legend_r),
      labeller = function(x) round((x / scale_factor)^2 * pi)
    ) +
    annotate("text",
             x = max(df$x) + 1.2,
             y = min(df$y) + 1.2,
             label = "Number of samples",
             fontface = "bold",
             size = 3.2) +
    coord_equal() +
    xlim(0.3, max(df$x) + 2.1) +
    ylim(0.3, max(df$y) + 0.8) +
    theme_void()
  
  ggsave(file_name, p, width = 11, height = 8.5, dpi = 300)
  p
}

# ----------------------------
# 7. Create figures
# ----------------------------
p1 <- plot_pies(loc_groups[[1]], "18S_piecharts_figure1.png")
p2 <- plot_pies(loc_groups[[2]], "18S_piecharts_figure2.png")
p3 <- plot_pies(loc_groups[[3]], "18S_piecharts_figure3.png")

p1
p2
p3
