library(vegan)
library(ggplot2)
library(geosphere)
library(dplyr)

# Create the data
island <- c("GENOVESA", "SANTIAGO", "PINTA", "ESPANOLA", "SANTA CRUZ", "SANTA FE", 
            "MARCHENA", "FERNANDINA", "SAN CRISTOBAL PP", "SAN CRISTOBAL SW", "ISABELA", "FLOREANA")

#genusxisland <- c(37, 40, 29, 41, 34, 41, 44, 44, X, X, 46, 46) 
zOTUsxisland <- c(143, 166, 113, 146, 121, 131, 226, 155, 174, 219, 195, 163)

gut_richness <- c(135.60, 151.10, 155.86, 143.35, 146.65, 130.31, 
                  165.28, 192.93, 112.75, 145.52, 184.42, 152.09)


#with jeffreysi
subspecies <- c("jeffreysi", "nanus", "wikelskii", "sielmanni", "hassi", 
                "trillmichi", "hayampi", "godzilla", "venustissimus", "cristatus", "mertensi")
zOTUsxsubspecies <- c(152, 143, 166, 113, 121, 131, 226, 174, 211, 245, 219)

#no jeffreysi
subspecies <- c("nanus", "wikelskii", "sielmanni", "hassi", 
                "trillmichi", "hayampi", "godzilla", "venustissimus", "cristatus", "mertensi")#no jeffreysi

zOTUsxsubspecies <- c(143, 166, 113, 121, 131, 226, 174, 211, 245, 219)# no jeffreysi
zOTUsxsubspecies <- c(143, 166, 113, 121, 131, 226, 49, 211, 245, 219)# no jeffreysi#2022
richnessxsubs <- c(18.5, 21.4, 18.7, 11, 17, 42.5, 19.3, 16.8, 15.1, 16.5)

# Create a data frame
df2 <- data.frame(island, zOTUsxisland, gut_richness)

dim(df1)
dim(df2)
dim(df3)
dim(df4)


# Perform Pearson correlation test

cor_test2 <- cor.test(df2$gut_richness, df2$zOTUsxisland, method = "pearson")


# Print the results

print(cor_test2)

library(ggplot2)
df2$gut_richness  <- as.numeric(df2$gut_richness)
df2$zOTUsxisland   <- as.numeric(df2$zOTUsxisland)
str(df2)

# Extract statistics for annotation
r_value <- round(cor_test2$estimate, 2)
p_value <- signif(cor_test2$p.value, 3)

# Scatter plot with linear regression
ggplot(df2, aes(x = gut_richness, y = zOTUsxisland)) +
  geom_point(size = 2) +
  geom_smooth(method = "lm", se = TRUE) +
  geom_text(
    aes(label = island),
    vjust = 0.5, hjust = -0.1, size = 3
  ) +
  scale_x_continuous(
    limits = c(110, 200)
  ) +
  labs(
    x = "Species richness of gut microbiome  per island",
    y = "Number of detected red macroalgal zOTUs per island",
    title = "Correlation between gut microbiome richness and diet diversity",
    subtitle = paste0("Pearson r = ", r_value, ", p = ", p_value)
  ) +
  theme_classic()

# Scatter plot with linear regression
r_value <- round(cor_test3$estimate, 2)
p_value <- signif(cor_test3$p.value, 3)

ggplot(df3, aes(x = avg_body_size_subspecies, y = zOTUsxsubspecies)) +
  geom_point(size = 2) +
  geom_smooth(method = "lm", se = TRUE) +
  geom_text(
    aes(label = subspecies),
    vjust = 0.5, hjust = -0.2, size = 3
  ) +
  scale_x_continuous(
    limits = c(50, 125),
    breaks = seq(50, 125, by = 10)
  ) +
  labs(
    x = "Average body size (cm) of each marine iguana subspecies",
    y = "Number of detected red macroalgal zOTUs per subspecies",
    title = "Correlation between iguana body size and diet richness",
    subtitle = paste0("Pearson r = ", r_value, ", p = ", p_value)
  ) +
  theme_classic()


# Optional: save figure
ggsave(
  "Correlation_allzOTUs_vs_body_size_per_subspecies.png",
  width = 16,
  height = 7,
  dpi = 300
)
