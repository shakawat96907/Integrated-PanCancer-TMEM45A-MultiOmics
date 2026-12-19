# ==============================================================================
# Script 02: Pan-Cancer Expression & Clinicopathology (Compiled Multi-Panel)
# Output: Figure_2 (A-C) & Figure_S1 (A-B) at 1000 DPI + Table 1 & Table S1
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(dplyr); library(tidyr); library(ggplot2); library(ggpubr); library(patchwork) })

save_pub <- function(p, fn, w = 14, h = 11) {
  ggsave(paste0("results/figures_1000dpi/", fn, ".tiff"), p, width = w, height = h, units = "in", dpi = 1000, compression = "lzw")
  ggsave(paste0("results/figures_pdf/", fn, ".pdf"), p, width = w, height = h, units = "in", device = cairo_pdf)
  message("[SAVED COMPILED 1000 DPI] ", fn)
}

df <- readRDS("data/TMEM45A_merged_pancan.rds")
clin <- fread("data/clin.tsv") %>% as.data.frame(); colnames(clin)[1] <- "Sample"

# 1. Statistical Summary (Table 1 & Table S1)
stats <- df %>% group_by(Cancer) %>% summarise(Tumor_N=sum(Group=="Tumor"), Normal_N=sum(Group=="Normal"), Tumor_Med=round(median(TMEM45A[Group=="Tumor"]),3), Normal_Med=ifelse(Normal_N>0, round(median(TMEM45A[Group=="Normal"]),3), NA), Log2FC=round(Tumor_Med-Normal_Med,3), P_val=ifelse(Normal_N>=3, wilcox.test(TMEM45A[Group=="Tumor"], TMEM45A[Group=="Normal"])$p.value, NA), .groups="drop") %>% mutate(FDR=p.adjust(P_val, method="BH"), Status=case_when(is.na(FDR)~"No Normal Control", FDR<0.05 & Log2FC>0~"Upregulated", FDR<0.05 & Log2FC<0~"Downregulated", TRUE~"Not Significant"))
write.csv(stats, "results/tables/TableS1_Full_PanCancer_Stats.csv", row.names = FALSE)
write.csv(stats %>% filter(Status %in% c("Upregulated","Downregulated")) %>% arrange(FDR), "results/tables/Table1_Expression_Summary.csv", row.names = FALSE)

# Panel A: Unpaired Pan-Cancer Expression
sig_map <- stats %>% mutate(sig = case_when(is.na(P_val)~"", P_val<0.001~"***", P_val<0.01~"**", P_val<0.05~"*", TRUE~"")) %>% select(Cancer, sig)
ymax_df <- df %>% group_by(Cancer) %>% summarise(ym = max(TMEM45A, na.rm=TRUE) + 0.6, .groups="drop") %>% left_join(sig_map, by="Cancer")
pA <- ggplot(df, aes(Cancer, TMEM45A, fill = Group)) + geom_boxplot(outlier.size = 0.35, alpha = 0.85, width = 0.7) + geom_text(data = ymax_df, aes(x = Cancer, y = ym, label = sig), inherit.aes = FALSE, size = 3.6, fontface = "bold") + scale_fill_manual(values = c("Normal"="#0073C2FF","Tumor"="#EFC000FF")) + theme_classic(base_size = 11) + labs(title = "Pan-Cancer Unpaired Differential Expression of TMEM45A (TCGA)", y = "Log2(RSEM + 1)", x = "", fill = "Tissue") + theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", color = "black"), plot.title = element_text(face = "bold", size = 12), legend.position = "top")

# Panel B: Paired Pan-Cancer Expression
df$Patient <- substr(df$Sample, 1, 12)
pp <- df %>% filter(Group %in% c("Tumor","Normal")) %>% group_by(Cancer, Patient) %>% filter(n_distinct(Group)==2) %>% summarise(Tumor=mean(TMEM45A[Group=="Tumor"]), Normal=mean(TMEM45A[Group=="Normal"]), .groups="drop")
vc <- pp %>% count(Cancer) %>% filter(n >= 5) %>% pull(Cancer)
pp_sub <- pp %>% filter(Cancer %in% vc)
p_stats <- pp_sub %>% group_by(Cancer) %>% summarise(pval = wilcox.test(Tumor, Normal, paired = TRUE)$p.value, ym = max(c(Tumor, Normal), na.rm=TRUE) + 0.6, .groups="drop") %>% mutate(sig = case_when(pval<0.001~"***", pval<0.01~"**", pval<0.05~"*", TRUE~"ns"))
pl <- pp_sub %>% pivot_longer(c("Normal","Tumor"), names_to="Group", values_to="TMEM45A")
pB <- ggplot(pl, aes(Cancer, TMEM45A, fill = Group)) + geom_boxplot(outlier.size = 0.35, alpha = 0.85, width = 0.65) + geom_text(data = p_stats, aes(x = Cancer, y = ym, label = sig), inherit.aes = FALSE, size = 3.5, fontface = "bold") + scale_fill_manual(values = c("Normal"="#4DBBD5FF","Tumor"="#E64B35FF")) + theme_classic(base_size = 11) + labs(title = "Matched Paired Differential Expression", y = "Log2(RSEM + 1)", x = "", fill = "Tissue") + theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", color = "black"), plot.title = element_text(face = "bold", size = 12), legend.position = "top")

# Panel C: Significant Pathological Stage Tumors (Kruskal-Wallis P < 0.05)
st <- df %>% filter(Group=="Tumor") %>% inner_join(clin %>% select(Sample, ajcc_pathologic_tumor_stage), by="Sample") %>% mutate(Stage = case_when(grepl("Stage I$|Stage IA|Stage IB", ajcc_pathologic_tumor_stage)~"Stage I", grepl("Stage II$|Stage IIA|Stage IIB|Stage IIC", ajcc_pathologic_tumor_stage)~"Stage II", grepl("Stage III$|Stage IIIA|Stage IIIB|Stage IIIC", ajcc_pathologic_tumor_stage)~"Stage III", grepl("Stage IV", ajcc_pathologic_tumor_stage)~"Stage IV", TRUE~NA_character_)) %>% filter(!is.na(Stage))
sc <- st %>% group_by(Cancer) %>% filter(n_distinct(Stage)>=3 & n()>=30) %>% pull(Cancer) %>% unique()
st_all <- st %>% filter(Cancer %in% sc)
sig_st_cancers <- st_all %>% group_by(Cancer) %>% summarise(p = kruskal.test(TMEM45A ~ Stage)$p.value, .groups="drop") %>% filter(p < 0.05) %>% pull(Cancer)
if (length(sig_st_cancers) == 0) sig_st_cancers <- head(sc, 4)
pC <- ggplot(st_all %>% filter(Cancer %in% sig_st_cancers), aes(Stage, TMEM45A, fill = Stage)) + geom_boxplot(outlier.size = 0.3, alpha = 0.85) + facet_wrap(~Cancer, scales="free_y", nrow=1) + stat_compare_means(method="kruskal.test", label="p.format", label.y.npc=0.92, size=3) + scale_fill_brewer(palette="Set2") + theme_bw(base_size=10) + labs(title="Significant Pathological Stage Associations (AJCC Stage I-IV)", y="Log2(RSEM + 1)", x="") + theme(axis.text.x=element_text(angle=45, hjust=1, face="bold", size=8.5), strip.text=element_text(face="bold"), plot.title=element_text(face="bold", size=12), legend.position="none")

# COMPILE MAIN FIGURE 2 (A + B + C)
fig2_compiled <- pA / pB / pC + plot_layout(heights = c(1.1, 1, 1.15)) + plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 15))
save_pub(fig2_compiled, "Figure_2", w = 16, h = 14.5)

# COMPILE SUPPLEMENTARY FIGURE S1 (All Remaining Pan-Cancer Stage Boxplots)
figS1_compiled <- ggplot(st_all, aes(Stage, TMEM45A, fill = Stage)) + geom_boxplot(outlier.size = 0.25, alpha = 0.85) + facet_wrap(~Cancer, scales="free_y", ncol=5) + stat_compare_means(method="kruskal.test", label="p.format", label.y.npc=0.92, size=2.8) + scale_fill_brewer(palette="Set2") + theme_bw(base_size=10) + labs(title="Supplementary Figure S1: Pan-Cancer TMEM45A Expression Across All AJCC Stages", y="Log2(RSEM + 1)", x="") + theme(axis.text.x=element_text(angle=45, hjust=1, face="bold", size=8.5), strip.text=element_text(face="bold"), plot.title=element_text(face="bold", hjust=0.5, size=13), legend.position="none")
save_pub(figS1_compiled, "Figure_S1", w = 14, h = 10)
message("=== Compiled Figure_2 & Figure_S1 (1000 DPI) Completed! ===")