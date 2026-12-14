rm(list = ls())

# library -----------------------------------------------------------------

if(T){
  library(tibble)
  library(dplyr)
  library(pheatmap)
  source("./functions.R")
}

# setting -----------------------------------------------------------------
save.folder.root = "../20250103.results/"
opt.save.folder = sprintf("%s/joint analysis",save.folder.root)

if(!dir.exists(opt.save.folder)){dir.create(opt.save.folder)}

# read data ---------------------------------------------------------------
if(T){
  df.diff.com <- read.csv("../11-22-results/CON vs XHW/meta_diff.csv")%>%
    filter(group!='stable')
  
  df.meta <- read.csv("../data/com_matrix.csv")%>%
    filter(X%in%df.diff.com$Compound)%>%
    column_to_rownames(var = 'X')%>%
    t(.)%>%
    as.data.frame(.,check.names = FALSE)%>%
    filter(!grepl("NL",rownames(.)))
  
  df.diff.gene <- read.csv(sprintf("%s/CON vs XHW/DESeq2 DEGs.csv",save.folder.root))%>%
    filter(group!='stable')
  
  # load("../data/tpm.rdata")
  
  df.gene <- read.csv("../20250103.results/CON vs XHW/exp.running.csv")%>%
    column_to_rownames(var = "X")%>%
    filter(rownames(.)%in%df.diff.gene$X)%>%
    t(.)%>%
    as.data.frame(.,check.names = FALSE)%>%
    filter(!grepl("NL",rownames(.)))
}

# cor ---------------------------------------------------------------------

if(T){
  # reshape data
  vec.samples <- intersect(rownames(df.gene),rownames(df.meta))
  
  print(vec.samples)
  df.cor.gene <- df.gene%>%
    filter(rownames(.)%in%vec.samples)
  df.cor.meta <- df.meta%>%
    filter(rownames(.)%in%vec.samples)
  
  # calculate cor
  cor.obj <- cor(df.cor.meta,df.cor.gene,method = "pearson")
  write.csv(cor.obj,file = sprintf("%s/cor.com-gene.csv",opt.save.folder))
  annotation_col = df.diff.gene%>%
    dplyr::select(X,group)%>%
    mutate(order  =  match(X, colnames(cor.obj)))%>%
    arrange(order)%>%
    column_to_rownames(var = 'X')%>%
    dplyr::select(-order)
  annotation_row = df.diff.com%>%
    dplyr::select(Compound,group)%>%
    mutate(order  =  match(Compound, rownames(cor.obj)))%>%
    arrange(order)%>%
    column_to_rownames(var = 'Compound')%>%
    dplyr::select(-order)
  ann_colors = list(
    group = c(down = "skyblue", up='lightcoral')
  )
  
  pdf(file=sprintf("%s/cor.heatplot.pdf",opt.save.folder),
      family = "Times",width = 8,height = 4,onefile = F)
  p <- pheatmap(cor.obj,show_rownames = F, show_colnames = F,
           annotation_col = annotation_col,
           annotation_row = annotation_row,
           annotation_colors = ann_colors)
  dev.off()
  save(p,file = "../figure/R data/meta-gene-cor.rdata")
}

# pathways ----------------------------------------------------------------

if(T){
  # reshape data
  path.running.gene <- sprintf("%s/running.pathinteg.gene.csv",opt.save.folder)
  input.gene <- df.diff.gene%>%
    dplyr::select(X,log2FoldChange)%>%
    dplyr::rename(logFC = log2FoldChange)%>%
    column_to_rownames(var='X')%>%
    write.csv(.,path.running.gene)
    
  path.running.meta <- sprintf("%s/running.pathinteg.meta.csv",opt.save.folder)
  input.meta <- df.diff.com%>%
    dplyr::select(Compound,logFC)%>%
    column_to_rownames(var='Compound')%>%
    write.csv(.,path.running.meta)
  
  # upload and analyse Online
  # URL:
  # https://new.metaboanalyst.ca/MetaboAnalyst/upload/PathUploadView.xhtml
  
  # visualization
  plot.data <- read.csv(sprintf("%s/Download/MetaboAnalyst_result_pathway.csv",opt.save.folder),row.names = 'X')%>%
    dplyr::rename(hits = Hits,total = Total)

  META_ENRICH_PLOT(re.df = plot.data,
                   path.save = sprintf("%s/meta.joint.pathways.pdf",opt.save.folder),
                   num.label = 5,selected = c("bile","Galactose","Glycolysis"))
}
