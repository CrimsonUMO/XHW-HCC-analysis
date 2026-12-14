
rm(list = ls())

# library -----------------------------------------------------------------

if(T){
  
  library(ggplot2)
  library(patchwork)
  
}


# load data ---------------------------------------------------------------

p.list <- list()

for(gene in c("NR1H4","ABCB11",'ABCB4')){
  for(extend in c('TCGA',"GSE15654","GSE54236","GSE40873")){
    path.rdata <- sprintf("../figure/R data/KM/%s_%s.rdata",gene,extend)
    load(path.rdata)
    p <- p+ggtitle(label = '',subtitle = '')+
      theme(axis.text.x = element_text(size = 8),
            axis.title.x = element_text(size = 8),
            axis.text.y = element_text(size = 8),
            axis.title.y = element_text(size = 8))
    p.list[[length(p.list)+1]] <- p
  }
}


# output ------------------------------------------------------------------

if(T){
  
  p.com <- Reduce(`+`,p.list)+
    plot_layout(ncol = 4)
  
  pdf('../figure/figure 6 - KM_new.pdf',width = 7,height = 7)
  print(p.com)
  dev.off()
  
}
