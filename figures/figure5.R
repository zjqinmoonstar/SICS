if(!interactive()&&dev.cur()==1L)pdf(NULL)
source("main.R")
z<-simulate_table(2L,0L,200L)
data<-do.call(rbind,lapply(seq_len(nrow(z)),function(i){
 d<-table2_design(z$cell[i])
 data.frame(T=d$T,jp=d$jp,m0=d$m0,method=if(z$method[i]=='A')'Ours' else 'TX',value=z$mean[i])
}))
jp_values<-seq(.3,.7,.1)
  for (m in c(2,3)) {
    par(mar=c(6,4,3,1),mgp=c(2.3,0.7,0),las=1)
    plot(NA,xlim=range(jp_values),ylim=c(0,100),xaxt="n",yaxt="n",xlab=expression(j[p]),ylab="PCE (%)",main=bquote("Percentage of Correct Estimation (PCE) Comparison when" ~ m[0] == .(m)),cex.main=.89)
    axis(1,at=jp_values);axis(2,at=seq(0,100,25))
    abline(h=seq(0,100,25),v=jp_values,col="grey88",lty=3)
    sizes<-c(400,500,600);cols<-c("hotpink","brown","darkolivegreen");shapes<-c(9,5,18)
    for (i in seq_along(sizes)) for (method in c("TX","Ours")) {
      z<-data[data$m0==m & data$T==sizes[i] & data$method==method,]
      z<-z[order(z$jp),];stopifnot(isTRUE(all.equal(z$jp,jp_values)))
      lines(z$jp,z$value,type="o",pch=shapes[i],lty=if(method=="TX")2 else 1,lwd=2,col=cols[i])
    }
    legend("bottom",inset=c(0,-.40),xpd=NA,bty="n",horiz=TRUE,cex=.8,legend=c(paste0("T=",sizes),"Ours","TX"),pch=c(shapes,NA,NA),lty=c(NA,NA,NA,1,2),col=c(cols,"black","black"))
  }
