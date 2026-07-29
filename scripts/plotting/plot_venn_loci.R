library(VennDiagram)
library(grid)

# Final values reported in the dissertation.
n_baypass <- 34150
n_pcangsd <- 1836
n_overlap <- 28

png("venn_loci.png", width=2000, height=2000, res=300)

draw.pairwise.venn(
  area1 = n_baypass,
  area2 = n_pcangsd,
  cross.area = n_overlap,
  category = c("BayPass", "PCAngsd"),
  fill = c("steelblue", "darkorange"),
  alpha = 0.6,
  cex = 2,
  cat.cex = 2
)

dev.off()
