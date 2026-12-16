render_figure2 <- function(res, output) {
eta <- .6
good<-Filter(function(x)isTRUE(x$ok),res);stopifnot(length(good)>0)
K<-max(vapply(good,function(x)x$M,numeric(1)));vals<-lapply(2:K,function(k)unlist(lapply(good,function(x)if(x$M>=k)x$ratios[k-1]else numeric())))
png(output,width=1428,height=954,res=192)
par(mar=c(4,4,3,1),font.lab=2)
boxplot(vals,col='lightblue',lwd=1.5,main='Boxplot of Stabilized RSS Ratios',xlab='RCRS search step (k)',ylab='RSS ratios',names=2:K,whisklty=1,staplelty=0,outline=FALSE)
abline(h=eta,lty=2,col='red');legend('topright',legend=expression(eta==0.6),lty=2,col='red',bty='n')
dev.off()
}
