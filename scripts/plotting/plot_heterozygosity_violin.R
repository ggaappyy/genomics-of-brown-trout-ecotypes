library(dplyr)
library(ggplot2)
library(readr)

df <- read_tsv("heterozygosity.tsv", show_col_types = FALSE)

df2 <- df %>%
  mutate(
    ecotype = factor(ecotype,
      levels = c("lacustrine", "riverine"),
      labels = c("jezerski", "potočni")
    ),
    pair = case_when(
      population %in% c("Bled") ~ "Bled",
      population %in% c("Bohinj") ~ "Bohinj",
      population %in% c("Siljan", "Fjatalven") ~ "Švedska",
      population %in% c("Lucerne", "Tributary") ~ "Švica",
      TRUE ~ population
    ),
    pair = factor(pair, levels = c("Bled", "Bohinj", "Švedska", "Švica"))
  )

p <- ggplot(df2, aes(x = ecotype, y = het, fill = ecotype, color = ecotype)) +
  geom_violin(
    trim = FALSE,
    alpha = 0.35,
    linewidth = 0.8,
    adjust = 2
  ) +
  geom_point(
    position = position_jitter(width = 0.08, height = 0),
    size = 2,
    alpha = 0.75
  ) +
  facet_grid(. ~ pair, switch = "x") +
  scale_fill_manual(values = c("jezerski" = "royalblue", "potočni" = "olivedrab")) +
  scale_color_manual(values = c("jezerski" = "royalblue", "potočni" = "olivedrab")) +
  labs(
    x = NULL,
    y = expression("Genomska heterozigotnost ("*H[e]*")")
  ) +
  theme_classic(base_size = 14) +
  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(size = 14, face = "bold"),
    axis.text.x = element_text(size = 12),
    axis.title.y = element_text(size = 14)
  )

p

ggsave("heterozigotnost_violin_simple.pdf", p, width = 8, height = 5)
ggsave("heterozigotnost_violin_simple.png", p, width = 8, height = 5, dpi = 300)