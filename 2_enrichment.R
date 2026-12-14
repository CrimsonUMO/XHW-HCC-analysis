library(clusterProfiler)
library(ggplot2)
library(org.Mm.eg.db)
library(dplyr)

rm(list = ls())
GO_ENRICH <- function(gene,basepath,name){
  hg <- bitr(gene,fromType="SYMBOL",toType=c("ENTREZID","ENSEMBL","SYMBOL"),OrgDb="org.Mm.eg.db")
  go <- enrichGO(hg$ENTREZID,
                 OrgDb = org.Mm.eg.db,
                 ont='ALL',
                 pAdjustMethod = 'BH',
                 pvalueCutoff = 0.05, 
                 qvalueCutoff = 0.2,
                 keyType = 'ENTREZID')
  if(length(which(go@result[["pvalue"]]<0.05))!=0){
    write.csv(go,file=paste0(basepath,name,"_GO.csv"))
    bplot <- barplot(go,showCategory=20,drop=T)+
      scale_fill_gradient(low="red",high="green")#??״ͼ
    pdf(file = paste0(basepath,name,"_GO_barplot.pdf"))
    print(bplot)
    dev.off()
    dplot <- dotplot(go,showCategory=20)+
      scale_colour_gradient(low="red",high="green")#????ͼ
    pdf(file = paste0(basepath,name,"_GO_dotplot.pdf"))
    print(dplot)
    dev.off()
    print(paste(name,"finished"))
  }else{
    print(paste(name,"returns No Result"))
  }
}
KEGG_ENRICH <- function(gene,basepath,name){
  hg <- bitr(gene,fromType="SYMBOL",toType=c("ENTREZID","ENSEMBL","SYMBOL"),OrgDb="org.Mm.eg.db")
  kegg <- enrichKEGG(gene = hg$ENTREZID, 
                     organism = 'mmu', 
                     keyType = 'kegg', 
                     pvalueCutoff = 0.2, 
                     pAdjustMethod = 'fdr', 
                     minGSSize = 3, 
                     maxGSSize = 500, 
                     qvalueCutoff = 1, 
                     use_internal_data = FALSE)
  kk=DOSE::setReadable(kegg, OrgDb='org.Mm.eg.db',keyType='ENTREZID')
  if (length(which(kk@result[["qvalue"]]<0.05))!=0) {
    write.csv(kk,file=paste0(basepath,name,"_kegg.csv"))
    dplot <- kk %>% 
    pdf(file = paste0(basepath,name,"_kegg_dotplot.pdf"))
    
    print(dotplot(kegg, showCategory=20)+
            scale_colour_gradient(low="red",high="green"))
    dev.off()
    pdf(file = paste0(basepath,name,"_kegg_barplot.pdf"))
    print(barplot(kegg, showCategory=20)+
            scale_fill_gradient(low="red",high="green"))
    dev.off()
    print(paste(name,"finished"))
  }else{
    print(paste(name,"returns No Result"))
  }
}
data_list <- c("CON_vs_NL",
               "XHW_vs_CON")
key_list <- c("up","down")

# KEGG error in download --------------------------------------------------
if(T){
  library(R.utils)
  R.utils::setOption("clusterProfiler.download.method",'auto')
  options(clusterProfiler.download.method = "wininet")
}
# GO_enrichment -----------------------------------------------------------
for (n in 1:length(data_list)) {
  load(paste0("./result/1_DEG/",data_list[n],".rdata"))
  gene <- rownames(res)[which(res$group!="stable")]
  GO_ENRICH(gene,basepath = "./2_enrichment/",name = paste0(data_list[n],"_all"))
  for (i in 1:2) {
    key <- key_list[i]
    gene <- rownames(res)[which(res$group==key)]
    GO_ENRICH(gene,basepath = "./2_enrichment/",name = paste0(data_list[n],"_",key_list[i]))
  }
}

# KEGG enrichment ---------------------------------------------------------
for (n in 1:length(data_list)) {
  load(paste0("./result/1_DEG/",data_list[n],".rdata"))
  gene <- rownames(res)[which(res$group!="stable")]
  KEGG_ENRICH(gene,basepath = "./2_enrichment/",name = paste0(data_list[n],"_all"))
  for (i in 1:2) {
    key <- key_list[i]
    gene <- rownames(res)[which(res$group==key)]
    KEGG_ENRICH(gene,basepath = "./2_enrichment/",name = paste0(data_list[n],"_",key_list[i]))
  }
}