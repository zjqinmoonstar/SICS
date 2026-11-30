base<-commandArgs(TRUE)[1]
b<-read.csv(file.path(base,'breaks.csv'))$value
png(file.path(base,'breaks_plot.png'),width=2280,height=1524,res=192)
par(mar=c(5,5,3,1));hh<-hist(b,breaks=0:600,plot=FALSE)
hist(b,breaks=0:600,col='#74c0fc',border='white',main='Distribution of Estimated Locations of Breaks',xlab='Time Point',ylab='Frequency',ylim=c(0,max(hh$counts)*1.08),xlim=c(0,600),xaxt='n',freq=TRUE)
axis(1,at=seq(0,600,50));grid(nx=NA,ny=NULL,col='gray90',lty=1);dev.off()
v<-read.csv(file.path(base,'selected.csv'))$value
png(file.path(base,'vs.png'),width=1428,height=954,res=192)
par(mar=c(5,5,3,1),font.lab=2)
hist(v,breaks=0:144,col='#74c0fc',border='white',main='Frequency of Estimated Index of Predictors',xlab='Index of Predictor',ylab='Frequency',ylim=c(0,200),xlim=c(0,144),xaxt='n',freq=TRUE)
axis(1,at=seq(0,144,8));grid(nx=NA,ny=NULL,col='gray90',lty=1);dev.off()

