args <- commandArgs(TRUE)
stopifnot(length(args)==2L)
scores <- read.csv(args[1])
stopifnot(nrow(scores)==14400L, !anyDuplicated(scores[c('replication','predictor_index')]),
          max(abs(scores$canonical_raw^2-scores$canonical_squared))<1e-12)
png(args[2], width=1428, height=477, res=96, bg='white')
par(mfrow=c(1,2),mar=c(5,5,2,1),font.lab=2)
for (v in c('canonical_squared','abs_pearson')) {
  z <- split(scores[[v]], scores$predictor_index)
  stopifnot(length(z)==144L, all(lengths(z)==100L))
  title <- if (v=='canonical_squared') 'Squared canonical correlation' else 'Absolute Pearson correlation'
  boxplot(z, col='lightblue', lwd=1, range=.7, xlab='Predictor index',
          ylab=title, main=title, whisklty=5, staplelty=2, outline=FALSE)
}
dev.off()
