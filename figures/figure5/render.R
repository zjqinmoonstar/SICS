args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
tab <- read.csv(args[1])
stopifnot(nrow(tab)==30L, all(tab$attempted==200L),
          !anyDuplicated(tab[c("T", "jp", "m0")]))
pick <- function(metric, label) {
  data.frame(T=tab$T,jp=tab$jp,m0=tab$m0,method=label,value=tab[[metric]])
}
data <- rbind(pick("ours_PCE","Ours"),pick("tx_PCE","TX"))
out <- args[2]
dir.create(out, recursive=TRUE, showWarnings=FALSE)
jp_values <- c(0.3, 0.4, 0.5, 0.6, 0.7)
stopifnot(nrow(data) == 60L, all(is.finite(data$value)))

if (.Platform$OS.type == "windows" && Sys.getenv("SICS_FIG5_DEVICE","base") == "base") {
  for (m in c(2,3)) {
    grDevices::png(file.path(out,paste0("figtx",m-1,"_current_joint.png")),width=1490,height=954,res=192,bg="white")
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
    dev.off()
  }
} else {
suppressPackageStartupMessages(library(ggplot2))
create_plot <- function(data, m0_val) {

  plot_data <- data[data$m0 == m0_val, , drop=FALSE]


  color_palette <- c("400" = 'hotpink', "500" = 'brown', "600" = 'darkolivegreen')
  linetype_palette <- c("TX" = "dashed", "Ours" = "solid")

  shape_palette <- c("400" = 9, "500" = 5, "600" = 18)

  p <- ggplot(plot_data, aes(x = jp, y = value, color = factor(T), linetype = method, shape = factor(T))) +

    geom_line(linewidth = 1, alpha = 1) +

    geom_point(size = 6, alpha = 1) +
    scale_color_manual(values = color_palette) +
    scale_linetype_manual(values = linetype_palette) +
    scale_shape_manual(values = shape_palette) +
    labs(
      title = bquote("Percentage of Correct Estimation (PCE) Comparison when" ~ m[0] == .(m0_val)),
      x = bquote(j[p]),
      y = "PCE (%)",
      color = "Sample Size",
      linetype = "Method",
      shape = "Sample Size"
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 12, hjust = 0.5, margin = margin(b = 15)),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10),
      legend.position = "bottom",
      legend.box = "horizontal",

      legend.title = element_text(size = 12, face = "bold"),
      legend.text = element_text(size = 11),
      legend.key.width = unit(1.2, "cm"),
      panel.grid.major = element_line(color = "gray90", linewidth = 0.2),
      panel.grid.minor = element_blank(),
      plot.margin = margin(1, 1, 1, 1, "cm")
    ) +
    ylim(0, 100) +
    scale_x_continuous(breaks = jp_values) +

    geom_hline(yintercept = c(0, 25, 50, 75, 100), linetype = "dotted", color = "gray80", linewidth = 0.3)

  return(p)
}

for(m in c(2,3)) {
  grDevices::png(file.path(out,paste0('figtx',m-1,'_current_joint.png')),
      width=1490,height=954,res=192,bg='white')
  print(create_plot(data,m)); dev.off()
}
}
