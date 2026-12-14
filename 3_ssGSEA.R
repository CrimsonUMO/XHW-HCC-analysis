library(genefilter)
library(GSVA)
library(Biobase)
library(msigdbr)
library(car)
library(pheatmap)
if(T){
  col <- colorspace::qualitative_hcl(3,palette="Set2")
  col
  col <- c(col[2],col[1],col[3])
}
color <- c("#00D65C","#FF9289","#82B7FF")
rm(list = ls())


# ssGSEA data preparation -------------------------------------------------------
load("./data/exp_tpm.rdata")
msigdbr_species()

# choose pathways ---------------------------------------------------------
## hallmarks ------------------------------------------------------------
m_df = msigdbr(
  species = "Mus musculus", 
  category = "H")
# C2 metabolic
m_df = msigdbr(
  species = "Mus musculus", 
  category = "C2")

m_list = m_df %>% split(x = .$gene_symbol, f = .$gs_name)

tpms <- as.matrix(exp_tpm)
gsva_matrix<- gsva(
  expr = tpms,
  gset.idx.list = m_list,
  method='ssgsea',
  kcdf='Gaussian',
  abs.ranking=TRUE)
rownames(gsva_matrix) <- gsub("HALLMARK_","",rownames(gsva_matrix))
save(gsva_matrix,file="./result/3_ssGSEA/ssGSEA_hallmarks.rdata")
## heatmap -----------------------------------------------------------------
gsva_matrix1<- t(scale(t(gsva_matrix)))
gsva_matrix1[gsva_matrix1< -2] <- -2
gsva_matrix1[gsva_matrix1>2] <- 2
normalization<-function(x){
  return((x-min(x))/(max(x)-min(x)))}
nor_gsva_matrix1 <- normalization(gsva_matrix1)
annotation_col = data.frame(group = substr(colnames(tpms),1,3))
annotation_col$group <- factor(annotation_col$group,levels = c('NL',"CON","XHW"))
rownames(annotation_col)<-colnames(nor_gsva_matrix1)
#bk = unique(c(seq(0,1, length=100)))
col <- colorRampPalette(c("navy", "white", "firebrick3"))(100)
pheatmap(
  nor_gsva_matrix1,
  color = col,
  show_colnames = T,
  cluster_rows = T,
  cluster_cols = F,
  annotation_col = annotation_col,
  #breaks=bk,
  cellwidth=5,
  cellheight=5,
  fontsize=5,
  #gaps_row = c(12,20),
  filename = './ssGSEA/Hallmark.png')

if(F){
  pdf(file="./heatmap.pdf",
      family = "Times",width=10,height = 6)
  print(p)
  dev.off()
}



# comparision table -------------------------------------------------------------
tmp <- as.data.frame(gsva_matrix)
colnames(tmp) <- substr(colnames(tmp),1,3)
tmp <- reshape2::melt(data = gsva_matrix)
colnames(tmp) <- c("hallmark","group","score")
tmp$group <- substr(tmp$group,1,3)

re <- data.frame(matrix(nrow = 50,ncol = 5))
colnames(re) <- c("Hallmark","CON_P","CON_sig","XHW_P","XHW_sig")
re$Hallmark <- rownames(gsva_matrix)
for (i in 1:nrow(gsva_matrix)) {
  a <- tmp[which(tmp$hallmark==rownames(gsva_matrix)[i]),]
  a1 <- a[which(a$group!="XHW"),]
  re[i,"CON_P"] <- wilcox.test(a1$score~a1$group)[["p.value"]]
  a2 <- a[which(a$group!="NML"),]
  re[i,"XHW_P"] <- wilcox.test(a2$score~a2$group)[["p.value"]]
}
re$CON_sig <- ifelse(re$CON_P<0.05,T,F)
re$XHW_sig <- ifelse(re$XHW_P<0.05,T,F)
table(re$CON_sig,re$XHW_sig)
list <- re$Hallmark[which(re$CON_sig==T&re$XHW_sig==T)]
# comparision plot --------------------------------------------------------------------
library(ggplot2)
library(ggpubr)
comparison <- list(c("CON","NML"),
                   c("CON","XHW"))
for (i in 1:length(list)) {
  plot <- tmp[which(tmp$hallmark==list[i]),]
  plot$group <- factor(plot$group,levels = c("NML","CON","XHW"))
  plot$score <- as.numeric(plot$score)
  p <- ggplot(data=plot,
         aes(x=group,y=score))+
    geom_boxplot(aes(x=group,
                     y=score,
                     fill=NULL,
                     color=group))+
    geom_jitter(alpha = 1,width = 0.2,size=2,
                aes(x=group,
                    y=score,
                    color=group))+
    scale_color_manual(values = col)+
    scale_fill_manual(values = col)+
    theme_bw()+
    #theme(legend.position = 'none')+#去掉legend
    theme(axis.text.x = element_text(size = 12) )+
    theme(panel.grid = element_blank())+
    stat_compare_means(method="wilcox.test",
                       comparison=comparison,#必须是个List
                       hide.ns = F,
                       label="p.format")+
    ggtitle(label = list[i])
  pdf(file = paste0("./ssGSEA/hallmark_",list[i],".pdf"),width = 3,height = 4
      )
  print(p)
  dev.off()
}

# KEGG_GSEA ---------------------------------------------------------------
list <- c("KEGG_PRIMARY_BILE_ACID_BIOSYNTHESIS",
          "KEGG_FATTY_ACID_METABOLISM",
          "KEGG_BIOSYNTHESIS_OF_UNSATURATED_FATTY_ACIDS",
          "KEGG_GLYCOLYSIS_GLUCONEOGENESIS",
          "KEGG_WNT_SIGNALING_PATHWAY")
m_df = msigdbr(
  species = "Mus musculus", 
  category = "C2")
m_df <- m_df[which(m_df$gs_name%in%list),]
table(m_df$gs_name)
m_list = m_df %>% split(x = .$gene_symbol, f = .$gs_name)
tpms <- as.matrix(tpms)
gsva_matrix<- gsva(
  expr = tpms,
  gset.idx.list = m_list,
  method='ssgsea',
  kcdf='Gaussian',
  abs.ranking=TRUE)
#heatmap as previously performed
#comparision
tmp <- as.data.frame(gsva_matrix)
colnames(tmp) <- substr(colnames(tmp),1,3)
tmp <- reshape2::melt(data = gsva_matrix)
colnames(tmp) <- c("pathway","group","score")
tmp$group <- substr(tmp$group,1,3)

re <- data.frame(matrix(nrow = nrow(gsva_matrix),ncol = 5))
colnames(re) <- c("pathway","CON_P","CON_sig","XHW_P","XHW_sig")
re$pathway <- rownames(gsva_matrix)
for (i in 1:nrow(gsva_matrix)) {
  a <- tmp[which(tmp$pathway==rownames(gsva_matrix)[i]),]
  a1 <- a[which(a$group!="XHW"),]
  re[i,"CON_P"] <- wilcox.test(a1$score~a1$group)[["p.value"]]
  a2 <- a[which(a$group!="NML"),]
  re[i,"XHW_P"] <- wilcox.test(a2$score~a2$group)[["p.value"]]
}
re$CON_sig <- ifelse(re$CON_P<0.05,T,F)
re$XHW_sig <- ifelse(re$XHW_P<0.05,T,F)
table(re$CON_sig,re$XHW_sig)
list <- re$pathway[which(re$CON_sig==T&re$XHW_sig==T)]

# comparision plot --------------------------------------------------------
comparison <- list(c("CON","NML"),
                   c("CON","XHW"))
list <- tmp$pathway[!duplicated(tmp$pathway)]
for (i in 1:length(list)) {
  plot <- tmp[which(tmp$pathway==list[i]),]
  plot$group <- factor(plot$group,levels = c("NML","CON","XHW"))
  plot$score <- as.numeric(plot$score)
  p <- ggplot(data=plot,
              aes(x=group,y=score))+
    geom_boxplot(aes(x=group,
                     y=score,
                     fill=NULL,
                     color=group))+
    geom_jitter(alpha = 1,width = 0.2,size=2,
                aes(x=group,
                    y=score,
                    color=group))+
    scale_color_manual(values = col)+
    scale_fill_manual(values = col)+
    theme_bw()+
    theme(legend.position = 'none')+#去掉legend
    theme(axis.text.x = element_text(size = 12) )+
    theme(panel.grid = element_blank())+
    stat_compare_means(method="wilcox.test",
                       comparison=comparison,#必须是个List
                       hide.ns = F,
                       label="p.format")+
    ggtitle(label = gsub("KEGG_","",list[i]))
  png(filename = paste0("./ssGSEA/pathway_",gsub("KEGG_","",list[i]),".png"),width = 300,height = 400 )
  print(p)
  dev.off()
}

# gene heatmap ------------------------------------------------------------
annotation_col = data.frame(group = substr(colnames(tpms),1,3))
rownames(annotation_col)<-colnames(tpms)
annotation_col$group <- factor(annotation_col$group,levels = c('NML',"CON","XHW"))
deg <- XHW_deg$X[which(XHW_deg$group!="Stable")]
for (i in 1:length(m_list)) {
  exp <- log2(tpms[which(rownames(tpms)%in%m_list[[i]]),]+1)
  exp <- scale(exp)
  exp[exp< -2] <- -2
  exp[exp>2] <- 2
  pheatmap(exp,
           show_colnames = T,
           cluster_rows = T,
           cluster_cols = F,
           annotation_col = annotation_col,
           color = col,
           #breaks=bk,
           cellwidth=5,
           scale = 'row',
           cellheight=5,
           fontsize=5,
           #gaps_row = c(12,20),
           filename = paste0('./ssGSEA/',names(m_list)[i],'_all_genes_scale.png'))
  if(nrow(na.omit(exp[match(deg,rownames(exp)),]))>=2){
    pheatmap(exp[which(rownames(exp)%in%deg),],
             show_colnames = T,
             cluster_rows = T,
             cluster_cols = F,
             color = col,
             annotation_col = annotation_col,
             #breaks=bk,
             cellwidth=5,
             cellheight=5,
             #scale = 'row',
             fontsize=5,
             #gaps_row = c(12,20),
             filename = paste0('./ssGSEA/',names(m_list)[i],'_deg.png'))
  }
}
m_list = m_df %>% split(x = .$gene_symbol, f = .$gs_name)
palette = c("#1f78b4", "#33a02c", "#ff7f00")
barplot(c(1,2,3),col = c("#1f78b4", "#33a02c", "#ff7f00"))
LIP <- c("USF","SREBP","ChREBP","LXR","Akt","mTORC1","MAPK","GSK3","LINCADL","SREBF1","FASN","NR1H3","SCD","INSIG1","MORC2","ACACA","NR1H2","ACLY","CEBPA","CNR1","MLXIPL","PCK1","THRSP")

# Hallmarks heatmap -------------------------------------------------------
library(pheatmap)
library(msigdbr)
m_df = msigdbr(
  species = "Mus musculus", 
  category = "H")
m_list = m_df %>% split(x = .$gene_symbol, f = .$gs_name)
names(m_list)
m_list[[26]]#INF-α
m_list[[27]]#INF-β
load("./tpms.rdata")
colnames(tpms) <- gsub("NML","NL",colnames(tpms))
#INF-α
num <- 27
annotation_col = data.frame(group = substr(colnames(tpms),1,3))
annotation_col$group[1:4] <- rep("NL",4)
rownames(annotation_col) <- colnames(tpms)
annotation_col$group <- factor(annotation_col$group,levels = c('NL',"CON","XHW"))
plot <- tpms[which(rownames(tpms)%in%m_list[[num]]),]
plot <- log2(plot+1)
plot <- scale(plot)
plot[plot < -2] <- -2
plot[plot > 2] <- 2
col <- colorRampPalette(c("navy", "white", "firebrick3"))(100)
pheatmap(plot,
         show_colnames = T,
         cluster_rows = T,
         cluster_cols = F,
         annotation_col = annotation_col,
         color = col,
         #breaks=bk,
         cellwidth=5,
         scale = 'row',
         cellheight=5,
         filename = './ssGSEA/INF-β.png',
         fontsize=5
         )

res <- data.frame(plot)
res$mean_NL <- NA
res$mean_CON <- NA
res$mean_XHW <- NA
res$CON_NL <- NA
res$XHW_CON <- NA
for (i in 1:nrow(res)) {
  res$mean_NL[i] <- mean(as.numeric(res[i,1:4]))
  res$mean_CON[i] <- mean(as.numeric(res[i,5:9]))
  res$mean_XHW[i] <- mean(as.numeric(res[i,10:12]))
  res$CON_NL[i] <- wilcox.test(as.numeric(res[i,5:9]),as.numeric(res[i,1:4]))[["p.value"]]
  res$XHW_CON[i] <- wilcox.test(as.numeric(res[i,10:12]),as.numeric(res[i,5:9]))[["p.value"]]
}
res$CON_NL_sig <- ifelse(res$CON_NL<0.05,T,F)
res$XHW_CON_sig <- ifelse(res$XHW_CON<0.05,T,F)
res$tar <- ifelse(res$CON_NL_sig==T&res$XHW_CON_sig==T,T,F)
table(res$tar)
write.csv(res,file="./ssGSEA/IFN-α.csv")
write.csv(res,file="./ssGSEA/IFN-β.csv")
library(ggplot2)
library(ggpubr)
gene <- rownames(res)[which(res$tar==T)]
gene[6:14] <- rownames(res)[which(res$tar==T)]
gene <- gene[!duplicated(gene)]
plot <- tpms[gene,]
plot <- log2(plot+1)
colnames(plot) <- gsub("\\d","",colnames(plot))
plist <- list()
comparison <- list(c("CON","NL"),
                   c("CON","XHW"))
for (i in 1:length(gene)) {
  tmp <- plot[gene[i],]
  tmp <- data.frame(exp = t(tmp),
                    group = colnames(tmp))
  colnames(tmp)[1] <- "exp"
  tmp$exp <- as.numeric(tmp$exp)
  tmp$group <- factor(tmp$group,levels = c("NL","CON","XHW"))
  plist[[i]] <- ggplot(data=tmp,
                       aes(x=group,
                           y=exp,
                           color=group))+
    geom_boxplot(width=0.3)+
    scale_color_manual(values=col)+
    stat_compare_means(method="wilcox.test",
                       comparison=comparison,#必须是个List
                       hide.ns = F,
                       paired = F,
                       label="p.format")+
    theme(panel.background =element_blank())+
    theme(axis.line=element_line(color="black"))+
    theme(axis.text.x = element_text(size = 12,
                                     vjust = 0.5))+#坐标轴修饰
    theme(legend.position = "none")+
    ggtitle(gene[i])
}
png(filename = "./ssGSEA/all_genes.png",width = 2400,height = 3600,res = 300)
patchwork::wrap_plots(plist,ncol = 3,nrow = 3,guides = "collect")
dev.off()
