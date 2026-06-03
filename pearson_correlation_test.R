# Create the data
island <- c("DARWIN", "WOLF", "GENOVESA", "SANTIAGO", "PINTA", "ESPANOLA", "SANTA CRUZ", "SANTA FE", 
            "MARCHENA", "FERNANDINA", "SAN CRISTOBAL", "ISABELA", "FLOREANA")
avg_body_size <- c(54, 54, 60.38, 75.87, 82.62, 84.87, 86.27, 86.79, 94.46, 97.87, 108.7, 112.54, 117.35)
avg_body_size <- c(54, 54, 60.38, 75.87, 82.62, 84.87, 86.27, 86.79, 94.46, 102.66, 108.7, 112.54, 117.35)

genusxisland <- c(35, 31, 37, 40, 29, 41, 34, 41, 44, 44, 32, 46, 46) 
zOTUsxisland <- c(105, 106, 143, 166, 113, 146, 121, 131, 226, 155, 273, 195, 163)

#with jeffreysi
subspecies <- c("jeffreysi", "nanus", "wikelskii", "sielmanni", "hassi", 
                "trillmichi", "hayampi", "godzilla", "venustissimus", "cristatus", "mertensi")
avg_body_size_subspecies <- c(55, 60.38, 75.87, 82.62, 86.27, 86.79, 94.46, 100.88, 101.11, 107.6, 116.51)
zOTUsxsubspecies <- c(152, 143, 166, 113, 121, 131, 226, 174, 211, 245, 219)

#no jeffreysi
subspecies <- c("nanus", "wikelskii", "sielmanni", "hassi", 
                "trillmichi", "hayampi", "godzilla", "venustissimus", "cristatus", "mertensi")#no jeffreysi

avg_body_size_subspecies <- c(60.38, 75.87, 82.62, 86.27, 86.79, 94.46, 100.88, 101.11, 107.6, 116.51)# no jeffreysi

zOTUsxsubspecies <- c(143, 166, 113, 121, 131, 226, 174, 211, 245, 219)# no jeffreysi
zOTUsxsubspecies <- c(143, 166, 113, 121, 131, 226, 49, 211, 245, 128)# no jeffreysi#2022

#genusxsubspecies <- c(37, 40, 29, 34, 41, 44, 33, 52, 52, 35)# same for all as for 2022


richnessxsubs <- c(18.5, 21.4, 18.7, 11, 17, 42.5, 19.3, 16.8, 15.1, 16.5)
shannonxsubs <- c(1.24, 1.22, 1.51, 0.745, 1.23, 1.55, 1.23, 1.33, 1.16, 1.16 )

#richnessxsubs <- genusxsubspecies  
richnessxsubs <- shannonxsubs
  
# Create a data frame
df1 <- data.frame(island, genusxisland, avg_body_size)

df2 <- data.frame(island, zOTUsxisland, avg_body_size)

df3 <- data.frame(subspecies, zOTUsxsubspecies, avg_body_size_subspecies)

df4 <- data.frame(subspecies, richnessxsubs, avg_body_size_subspecies)

dim(df1)
dim(df2)
dim(df3)
dim(df4)
# Perform Pearson correlation test
cor_test <- cor.test(df$avg_body_size, df$genusxisland, method = "pearson")
cor_test2 <- cor.test(df2$avg_body_size, df2$zOTUsxisland, method = "pearson")
cor_test3 <- cor.test(df3$avg_body_size_subspecies, df3$zOTUsxsubspecies, method = "pearson")
cor_test4 <- cor.test(df4$avg_body_size_subspecies, df4$richnessxsubs, method = "pearson")

# Print the results
print(cor_test)
print(cor_test2)
print(cor_test3)
print(cor_test4)
library(ggplot2)
df2$avg_body_size  <- as.numeric(df2$avg_body_size)
df2$zOTUsxisland   <- as.numeric(df2$zOTUsxisland)
str(df2)

df3$avg_body_size_subspecies  <- as.numeric(df3$avg_body_size_subspecies)
df3$zOTUsxsubspecies   <- as.numeric(df3$zOTUsxsubspecies)
str(df3)

# Extract statistics for annotation
r_value <- round(cor_test2$estimate, 2)
p_value <- signif(cor_test2$p.value, 3)

# Scatter plot with linear regression
ggplot(df2, aes(x = avg_body_size, y = zOTUsxisland)) +
  geom_point(size = 2) +
  geom_smooth(method = "lm", se = TRUE) +
  geom_text(
    aes(label = island),
    vjust = 0.5, hjust = -0.1, size = 3
  ) +
  scale_x_continuous(
    limits = c(50, 125),
    breaks = seq(50, 125, by = 10)
  ) +
  labs(
    x = "Average body size (cm) of marine iguanas per island",
    y = "Number of detected red macroalgal zOTUs per island",
    title = "Correlation between iguana body size and diet diversity",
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
