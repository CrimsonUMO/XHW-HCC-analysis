library(limma)
library(DESeq2)
library(edgeR)
library(ggplot2)
library(FactoMineR)
library(factoextra)
library(colorspace)
library(ggfortify)
library(dplyr)
library(reshape2)
rm(list = ls())
# limma ---------------------------------------------------------------------
load("./data/exp_fpkm_new.rdata")
table(exp_fpkm_new<0)
exp_fpkm_new <- log2(exp_fpkm_new+2)
colnames(exp_fpkm_new)
rownames(exp_fpkm_new)[1:10]

## CON vs NL -------------------------------------------------------------
exp <- exp_fpkm_new[,c(grep("NL",colnames(exp_fpkm_new)),
                            grep("CON",colnames(exp_fpkm_new)))]
dim(exp)
list <- c(rep("NL",4),rep("CON",5)) %>% factor(., levels = c("NL", "CON"), ordered = F)
list <- model.matrix(~factor(list)+0)
colnames(list) <- c("NL", "CON")
exp.fit <- lmFit(exp, list)
exp.matrix <- makeContrasts(CON - NL , levels = list)
fit <- contrasts.fit(exp.fit, exp.matrix)
fit <- eBayes(fit)
res <- topTable(fit,n = Inf, adjust = "fdr")

summary(res$logFC)
summary(res$P.Value)

cutoff <- 1.5
#cutoff <- mean(abs(res2$log2FoldChange))+2*sd(abs(res2$log2FoldChange))
res$group <- ifelse(abs(res$logFC)<cutoff,"stable",
                    ifelse(res$logFC>0,"up","down"))
res$group[which(res$P.Value>=0.05)] <- "stable"
save(res,file = "./result/1_DEG/CON_vs_NL.rdata")

## XHW vs CON -------------------------------------------------------------
exp <- exp_fpkm_new[,c(grep("CON",colnames(exp_fpkm_new)),
                       grep("XHW",colnames(exp_fpkm_new)))]
dim(exp)
list <- c(rep("CON",5),rep("XHW",5)) %>% 
  factor(., levels = c("CON", "XHW"), ordered = F)
list <- model.matrix(~factor(list)+0)
colnames(list) <- c("CON", "XHW")
exp.fit <- lmFit(exp, list)
exp.matrix <- makeContrasts(XHW - CON , levels = list)
fit <- contrasts.fit(exp.fit, exp.matrix)
fit <- eBayes(fit)
res <- topTable(fit,n = Inf, adjust = "fdr")

summary(res$logFC)
summary(res$P.Value)

cutoff <- 1.5
#cutoff <- mean(abs(res2$log2FoldChange))+2*sd(abs(res2$log2FoldChange))
res$group <- ifelse(abs(res$logFC)<cutoff,"stable",
                    ifelse(res$logFC>0,"up","down"))
res$group[which(res$P.Value>=0.05)] <- "stable"
save(res,file = "./result/1_DEG/XHW_vs_CON.rdata")

## result summary ----------------------------------------------------------
rm(list = ls())
res_summary <- data.frame(matrix(nrow = 2,ncol = 6))
colnames(res_summary) <- c("Control","Case","Down","Stable","Up","Total")
res_summary[1,1:2] <- c("NL","CON")
res_summary[2,1:2] <- c("CON","XHW")
load("./result/1_DEG/CON_vs_NL.rdata")
res_summary[1,3:5] <- table(res$group)
res_summary[1,6] <- nrow(res)
load("./result/1_DEG/XHW_vs_CON.rdata")
res_summary[2,3:5] <- table(res$group)
res_summary[2,6] <- nrow(res)
writexl::write_xlsx(res_summary,path = "./result/1_DEG/res_summary.xlsx")

# DESeq2 ------------------------------------------------------------------
rm(list = ls())
load("./data/exp_count_new.rdata")
exp <- exp_count_new
table(exp<0)
min(exp)
colnames(exp)
rownames(exp)[1:10]
## CON vs NL --------------------------------------------------------------
count <- exp[,c(grep("NL",colnames(exp)),
                grep("CON",colnames(exp)))]
dim(count)
colnames(count)
myDesign <- data.frame(sampleID=colnames(count),
                       condition=c(rep("NL",4),rep("CON",5)))
myDesign$condition <- as.factor(myDesign$condition)
colnames(count)==myDesign$sampleID
#myDesign$batch <- factor(c(rep("batch1",8),rep("batch2",2)))
table(count<0)
str(count)
for (i in 1:ncol(count)) {
  count[,i] <- as.integer(count[,i])
}
dds <- DESeqDataSetFromMatrix(
  countData = count,
  colData = myDesign,
  design = ~ condition)
min(count)
dds$condition <- relevel(dds$condition,ref="CON")  #设置对照组
dds <- DESeq(dds)
res <- results(dds)
res <- as.data.frame(res)

summary(res$log2FoldChange)
summary(res$pvalue)

cutoff <- 1.5
#cutoff <- mean(abs(res2$log2FoldChange))+2*sd(abs(res2$log2FoldChange))
res$group <- ifelse(abs(res$log2FoldChange)<cutoff,"stable",
                    ifelse(res$log2FoldChange>0,"up","down"))
res$group[which(res$pvalue>=0.05)] <- "stable"
table(res$group)
save(res,file = "./result/1_DEG/CON_vs_NL.rdata")


## XHW vs CON --------------------------------------------------------------
count <- exp[,c(grep("CON",colnames(exp)),
                      grep("XHW",colnames(exp)))]
dim(count)
colnames(count)
myDesign <- data.frame(sampleID=colnames(count),
                       condition=c(rep("CON",5),rep("XHW",5)))
myDesign$condition <- as.factor(myDesign$condition)
colnames(count)==myDesign$sampleID
myDesign$batch <- factor(c(rep("batch1",8),rep("batch2",2)))
table(count<0)
str(count)
for (i in 1:ncol(count)) {
  count[,i] <- as.integer(count[,i])
}
dds <- DESeqDataSetFromMatrix(
  countData = count,
  colData = myDesign,
  design = ~ condition+batch)
min(count)
dds$condition <- relevel(dds$condition,ref="CON")  #设置对照组
dds <- DESeq(dds)
res <- results(dds)
res <- as.data.frame(res)

summary(res$log2FoldChange)
summary(res$pvalue)

cutoff <- 1.5
#cutoff <- mean(abs(res2$log2FoldChange))+2*sd(abs(res2$log2FoldChange))
res$group <- ifelse(abs(res$log2FoldChange)<cutoff,"stable",
                    ifelse(res$log2FoldChange>0,"up","down"))
res$group[which(res$pvalue>=0.05)] <- "stable"
table(res$group)
save(res,file = "./result/1_DEG/XHW_vs_CON.rdata")


## result summary ----------------------------------------------------------
rm(list = ls())
res_summary <- data.frame(matrix(nrow = 2,ncol = 6))
colnames(res_summary) <- c("Control","Case","Down","Stable","Up","Total")
res_summary[1,1:2] <- c("NL","CON")
res_summary[2,1:2] <- c("CON","XHW")
load("./result/1_DEG/CON_vs_NL.rdata")
res_summary[1,3:5] <- table(res$group)
res_summary[1,6] <- nrow(res)
load("./result/1_DEG/XHW_vs_CON.rdata")
res_summary[2,3:5] <- table(res$group)
res_summary[2,6] <- nrow(res)
writexl::write_xlsx(res_summary,path = "./result/1_DEG/res_summary.xlsx")

# Volcano -----------------------------------------------------------------
## CON vs NL -------------------------------------------------------------
rm(list = ls())
load("./result/1_DEG/CON_vs_NL.rdata")
plot <- na.omit(res)
colnames(plot)
p <- ggplot(data=plot, 
            aes(x=log2FoldChange, 
                y=-log10(pvalue),
                color=group)) +
  geom_point(alpha=0.5,
             data = plot[which(plot$group=="stable"),],
             colour="black")+
  geom_hline(yintercept = -log10(0.05), #水平参考线
             linetype = "dashed", 
             color = "#999999")+
  geom_vline(xintercept = c(-1.5,1.5),#垂直参考线
             linetype = "dashed", 
             color = "#999999")+
  geom_point(alpha=0.9,
             data = plot[which(plot$group=="down"),],
             colour="blue")+
  geom_point(alpha=0.9,
             data = plot[which(plot$group=="up"),],
             colour="red")+
  theme_set(theme_set(theme_bw(base_size=20)))+
  xlab("log2 fold change") + 
  ylab("-log10 p-value") +
  ggtitle("Volcano",
          subtitle = paste0("cutoff = 1.5")) + 
  theme(plot.title = element_text(size=15,hjust = 0.5))+
  theme_bw()
save(p,file = "./figure/1_DEG/Volcano_CON_NL.rdata")
pdf("./figure/1_DEG/Volcano_CON_NL.pdf",width = 6,height = 6,family = "Times")
print(p)
dev.off()

## XHW vs CON --------------------------------------------------------------
rm(list = ls())
load("./result/1_DEG/XHW_vs_CON.rdata")
plot <- na.omit(res)
colnames(plot)
p <- ggplot(data=plot, 
            aes(x=log2FoldChange, 
                y=-log10(pvalue),
                color=group)) +
  geom_point(alpha=0.5,
             data = plot[which(plot$group=="stable"),],
             colour="black")+
  geom_hline(yintercept = -log10(0.05), #水平参考线
             linetype = "dashed", 
             color = "#999999")+
  geom_vline(xintercept = c(-1.5,1.5),#垂直参考线
             linetype = "dashed", 
             color = "#999999")+
  geom_point(alpha=0.9,
             data = plot[which(plot$group=="down"),],
             colour="blue")+
  geom_point(alpha=0.9,
             data = plot[which(plot$group=="up"),],
             colour="red")+
  theme_set(theme_set(theme_bw(base_size=20)))+
  xlab("log2 fold change") + 
  ylab("-log10 p-value") +
  ggtitle("Volcano",
          subtitle = paste0("cutoff = 1.5")) + 
  theme(plot.title = element_text(size=15,hjust = 0.5))+
  theme_bw()
save(p,file = "./figure/1_DEG/Volcano_XHW_CON.rdata")
pdf("./figure/1_DEG/Volcano_XHW_CON.pdf",width = 6,height = 6,family = "Times")
print(p)
dev.off()


# Dimensionality reduction ---------------------------------------------------------------------
rm(list = ls())
load("./data/exp_fpkm.rdata")
group_list <- ifelse(substr(colnames(exp_fpkm),1,2)=="NL","NL",
                     ifelse(substr(colnames(exp_fpkm),1,3)=="CON","CON","XHW"))
group_list <- factor(group_list,levels = c("NL","CON","XHW"))
table(group_list)

exp_fpkm <- apply(exp_fpkm, 1, FUN = as.numeric)

## col -------------------------------------------------------------------
hcl_palettes(type="Qualitative",palette = "Set 2",
             plot=T)
col <- qualitative_hcl(palette = "Set 2",n = 3)
print(col)
barplot(rep(1,3),col = col)

## PCA --------------------------------------------------------------------

barplot(c(1,1,1),col = col)
col <- c(col[2],col[1],col[3])
barplot(rep(1,length(col)), col = col)

dat.pca <- PCA(exp_fpkm, graph = FALSE) 
p <- fviz_pca_ind(dat.pca,
                  geom.ind = "point", 
                  col.ind = group_list, 
                  addEllipses = F, 
                  legend.title = "condition",
                  palette = col)
save(p,file = "./figure/1_DEG/PCA.rdata")
pdf("./figure/1_DEG/PCA.pdf",width = 5,height = 5,family = "Times")
print(p)
dev.off()

## MDS ---------------------------------------------------------------------
dis = dist(exp_fpkm,'manhattan')#曼哈顿距离
gc();memory.size(F)
mds_x = cmdscale(dis)
mds_x = data.frame(mds_x)
xy = cbind(mds_x, group_list)

p <- ggplot(xy, aes(x=X1,y=X2, 
               fill = group_list,
               colour = group_list))+
  geom_point(size = 2)+
  scale_fill_manual(values = col)+
  scale_color_manual(values = col)+
  labs(colour = "condition",fill = "condition")
save(p,file = "./figure/1_DEG/MDS.rdata")
pdf("./figure/1_DEG/MDS.pdf",width = 5,height = 5,family = "Times")
print(p)
dev.off()

# sankey diagram ----------------------------------------------------------
rm(list = ls())
load("./result/1_DEG/CON_vs_NL.rdata")
san <- data.frame(gene = rownames(res),
                  group = res$group)
table(is.na(san$group))
load("./result/1_DEG/XHW_vs_CON.rdata")
san$group2 <- res$group
san <- na.omit(san)

colnames(san) <- c("gene","group_CON","group_XHW")


san <- san[-which(san$group_CON=="stable"&san$group_XHW=="stable"),]
san$group_CON <- paste0(san$group_CON,"_CON")
san$group_XHW <- paste0(san$group_XHW,"_XHW")
table(san$group_CON)

links <- data.frame(table(san$group_CON,san$group_XHW))
colnames(links) <- c("source","target","value")
nodes <- data.frame( 
  name=c(as.character(links$source), 
         as.character(links$target)) %>% unique() 
)
links$IDsource <- match(links$source, nodes$name)-1 
links$IDtarget <- match(links$target, nodes$name)-1 
links %>% head(3) 
networkD3::sankeyNetwork(Links = links, 
                         Nodes = nodes, 
              Source = "IDsource", 
              Target = "IDtarget", 
              Value = "value", 
              NodeID = "name",
              fontSize = 12,
              fontFamily = "Times") 
save(links,nodes,san,file="./figure/1_DEG/sankey.rdata")
san_summary <- data.frame(table(san$group_CON,san$group_XHW))
san_summary <- reshape2::dcast(data = san_summary,formula = Var1~Var2,value.var = "Freq")
writexl::write_xlsx(x = san_summary,path = "./result/1_DEG/san_summary.xlsx")
