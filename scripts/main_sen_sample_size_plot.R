load("results/OC_sample_size.RData")

OC_p02 = subset(OC_diff, Target == 0.2)
OC_p03 = subset(OC_diff, Target == 0.3)

N = sort(unique(OC_diff$N))
OC_p02 = OC_p02[match(N, OC_p02$N), ]
OC_p03 = OC_p03[match(N, OC_p03$N), ]

#------------------------------------------- plot -------------------------------------------
pdf("figures/sen_sample_size.pdf", width=8, height=8)
par(ps = 15, mfrow = c(2, 2), family="serif", mar=c(4,4,3,1))

metric_names = c("PCS", "PCA", "Above_MTD", "ROD")
panel_names = expression((a)*~PCS, (b)*~PCA, 
                         (c)*~above~MTD, (d)*~ROD)

for (i in seq_along(metric_names)) {
  metric = metric_names[i]
  ylim = range(pretty(c(0, OC_diff[[metric]])))
  
  plot(N, OC_p02[[metric]],
       type="b", lty=1, pch=15, lwd=1.5,
       ylim=ylim,
       main=panel_names[i],
       xlab="Maximum sample size",
       ylab="Difference (percentage points)",
       axes=FALSE)
  
  lines(N, OC_p03[[metric]], type="b", 
        lty=1, lwd=1.5, pch=1)
  
  axis(1, at=N)
  axis(2, las=2)
  abline(h=0, lty=2, col="grey60")
  
  if (i == 1) {
    legend("topleft", 
           legend=expression(phi == 0.2, phi == 0.3),
           pch=c(15,1), lty=1, lwd=1.5, bty="n")
  }
}

dev.off()