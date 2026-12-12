# =====================================================================
# 遗留第3项（完整阶梯）：H脚本口径，TCGA VST 由补全6基因版替换，
# 产出 L0(头条)/L1(组成校正)/L2(marker-disjoint) 沉积 vs 完整基因集对比。
# 全部输入为已沉积制品；只读 F 盘；输出落 D 盘。2026-12-11
# =====================================================================
suppressPackageStartupMessages({library(data.table); library(GSVA); library(stats)})
options(stringsAsFactors=FALSE)
set.seed(20261122)
BASE <- "D:/AIwork/OSF/mSystems/P1_P8_supplement_20261207"
CACHE <- file.path(BASE,"P8/_tcga_cache"); OUT <- file.path(BASE,"output")
ARCH <- "F:/Project_Design/Colorectal_Gut_Macrophage/OSF_CCF_BiomniRunning_materials/00_experiment/03_outputs"

sp <- function(x,y) suppressWarnings(cor(x[is.finite(x)&is.finite(y)], y[is.finite(x)&is.finite(y)], method="spearman"))
pS <- function(x,y,z){ok<-is.finite(x)&is.finite(y)&is.finite(z);if(sum(ok)<10)return(NA_real_);x<-x[ok];y<-y[ok];z<-z[ok];r<-rank(x);s<-rank(y);t<-rank(z);suppressWarnings(cor(residuals(lm(r~t)),residuals(lm(s~t)),method="pearson"))}
pS2 <- function(x,y,z1,z2){ok<-is.finite(x)&is.finite(y)&is.finite(z1)&is.finite(z2);if(sum(ok)<10)return(NA_real_);x<-x[ok];y<-y[ok];z1<-z1[ok];z2<-z2[ok];r<-rank(x);s<-rank(y);suppressWarnings(cor(residuals(lm(r~z1+z2)),residuals(lm(s~z1+z2)),method="pearson"))}
zmean <- function(genes,mat){g<-intersect(genes,rownames(mat));if(length(g)<2)return(rep(NA_real_,ncol(mat)));rowMeans(scale(t(mat[g,,drop=FALSE])))}
ssgsea_score <- function(genes,mat){sg<-intersect(genes,rownames(mat));if(length(sg)<5)return(rep(NA_real_,ncol(mat)));p<-ssgseaParam(as.matrix(mat),list(S=sg),minSize=1);v<-as.numeric(gsva(p,verbose=FALSE)[1,]);names(v)<-colnames(mat);v}

sets <- list(cytotox=c("GZMB","PRF1","GNLY","NKG7","GZMA"),
             exhaustion=c("PDCD1","TIGIT","LAG3","HAVCR2","LAYN"),
             treg=c("FOXP3","IL2RA","CCR8"), cd8=c("CD8A","CD8B"))
myeloid_proxy_genes <- c("IL1B","NLRP3","CXCL9","CXCL10","IDO1","S100A8","S100A9","LYZ","VCAN")
c2_tab <- read.csv(file.path(ARCH,"M2_scrna/M2b_C2_FOLR2TAM_signature_full.csv"),row.names=NULL,check.names=FALSE,stringsAsFactors=FALSE)
c2 <- unique(as.character(c2_tab$gene[c2_tab$p_val_adj<0.01 & c2_tab$avg_log2FC>0.5]))
all_mark <- unique(c(unlist(sets,use.names=FALSE), myeloid_proxy_genes))
c2_dis <- setdiff(c2, all_mark)
f2 <- read.csv(file.path(ARCH,"M3_wgcna/M3a_tcga_folr2tam_score.csv")); names(f2)[1]<-"sample"; names(f2)[2]<-"folr2"
f2 <- f2[!duplicated(f2$sample),]; f2v <- setNames(f2$folr2,f2$sample)

run_one <- function(mat, label) {
  imm <- sapply(sets,function(g) zmean(g,mat)); rownames(imm)<-colnames(mat)
  myelo <- zmean(myeloid_proxy_genes,mat); names(myelo)<-colnames(mat)
  k <- intersect(names(f2v),rownames(imm)); f<-f2v[k]; imm<-imm[k,,drop=FALSE]; myelo<-myelo[k]
  imm_dis <- sapply(sets,function(g) zmean(setdiff(g,c2),mat)); rownames(imm_dis)<-colnames(mat); imm_dis<-imm_dis[k,,drop=FALSE]
  f2_dis <- ssgsea_score(c2_dis,mat); f2_dis<-f2_dis[k]
  L0 <- sapply(colnames(imm),function(s) sp(f,imm[,s]))
  L1 <- sapply(colnames(imm),function(s) pS2(f,imm[,s],imm[,"cd8"],myelo))
  L2 <- sapply(names(sets),function(s){y<-imm_dis[,s]; if(all(is.finite(y))) pS2(f2_dis,y,imm_dis[,"cd8"],myelo) else NA_real_})
  list(L0=L0,L1=L1,L2=L2,n=length(k))
}

vst_dep <- as.matrix(readRDS(file.path(CACHE,"tcga_vst.rds")))
vst_full <- as.matrix(readRDS(file.path(OUT,"rebuilt_tcga_vst_full_geneset.rds")))
dep <- run_one(vst_dep,"deposited"); full <- run_one(vst_full,"full")
cat("C2 genes:",length(c2),"-> marker-disjoint:",length(c2_dis),"\n")
cat("dep n=",dep$n," full n=",full$n,"\n\n")

out <- data.frame(signature=c(names(dep$L0),names(dep$L1),names(dep$L2)),
  layer=c(rep("L0_headline",4),rep("L1_composition_adj",4),rep("L2_markerdisjoint_adj",4)),
  rho_deposited=c(dep$L0,dep$L1,dep$L2),
  rho_full_geneset=c(full$L0,full$L1,full$L2))
out$delta <- out$rho_full_geneset-out$rho_deposited
fwrite(out, file.path(OUT,"TCGA_ladder_deposited_vs_fullgeneset.csv"))
cat("== L0/L1/L2 沉积(缺6基因) vs 完整基因集 ==\n")
print(out,digits=5)
cat("\nDONE\n")
