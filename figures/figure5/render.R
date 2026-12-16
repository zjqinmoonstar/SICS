args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(dplyr))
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

create_plot <- function(data, m0_val) {
  
  plot_data <- data %>% filter(m0 == m0_val)
  
  
  color_palette <- c("400" = 'hotpink', "500" = 'brown', "600" = 'darkolivegreen')
  linetype_palette <- c("TX" = "dashed", "Ours" = "solid")
  
  shape_palette <- c("400" = 9, "500" = 5, "600" = 18)  
  
  p <- ggplot(plot_data, aes(x = jp, y = value, color = factor(T), linetype = method, shape = factor(T))) +
    
    geom_line(size = 1, alpha = 1) +
    
    geom_point(size = 6, alpha = 50) +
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
      panel.grid.major = element_line(color = "gray90", size = 0.2),
      panel.grid.minor = element_blank(),
      plot.margin = margin(1, 1, 1, 1, "cm")
    ) +
    ylim(0, 100) +
    scale_x_continuous(breaks = jp_values) +
    
    geom_hline(yintercept = c(0, 25, 50, 75, 100), linetype = "dotted", color = "gray80", size = 0.3)
  
  return(p)
}

for(m in c(2,3)) {
  png(file.path(out,paste0('figtx',m-1,'_current_joint.png')),
      width=1490,height=954,res=192,bg='white')
  print(create_plot(data,m)); dev.off()
}
