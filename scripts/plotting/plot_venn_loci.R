library(VennDiagram)
library(grid)

n_baypass <- 4009
n_pcangsd <- 1249
n_overlap <- 212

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