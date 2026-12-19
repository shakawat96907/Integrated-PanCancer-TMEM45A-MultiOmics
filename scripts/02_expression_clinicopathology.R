# ==============================================================================
# Script 02: Pan-Cancer Expression & Clinicopathology (Large Publication Fonts)
# Output: Figure_2 (A-C) & Figure_S1 at 1000 DPI + Table 1 & Table S1
# ==============================================================================
suppressPackageStartupMessages({ library(data.table); library(dplyr); library(tidyr); library(ggplot2); library(ggpubr); library(patchwork) })

save_pub <- function(p, fn, w = 16, h = 15) {
  ggsave(paste0("results/01_main_figures_1000dpi/", fn, ".tiff"), p, width = w, height = h, units = "in", dpi = 1000, compression = "lzw")
  ggsave(paste0("results/02_main_figures_pdf/", fn, ".pdf"), p, width = w, height = h, units = "in", device = cairo_pdf)
  message("[SAVED HIGH-READABILITY 1000 DPI] ", fn)
}

df <- readRDS("data/TMEM45A_merged_pancan.rds")
clin <- fread("data/clin.tsv") %>% as.data.frame(); colnames(clin)[1] <- "Sample"
stats <- read.csv("results/06_supp_tables/TableS1_Full_PanCancer_Stats.csv")

# Panel A: Unpaired Pan-Cancer Expression
sig_map <- stats %>% mutate(sig = case_when(is.na(P_val)~"", P_val<0.001~"***", P_val<0.01~"**", P_val<0.05~"*", TRUE~"")) %>% select(Cancer, sig)
ymax_df <- df %>% group_by(Cancer) %>% summarise(ym = max(TMEM45A, na.rm=TRUE) + 0.7, .groups="drop") %>% left_join(sig_map, by="Cancer")
pA <- ggplot(df, aes(Cancer, TMEM45A, fill = Group)) +
  geom_boxplot(outlier.size = 0.5, alpha = 0.85, width = 0.7) +
  geom_text(data = ymax_df, aes(x = Cancer, y = ym, label = sig), inherit.aes = FALSE, size = 5, fontface = "bold") +
  scale_fill_manual(values = c("Normal"="#0073C2FF","Tumor"="#EFC000FF")) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.14))) +
  theme_classic(base_size = 15) +
  labs(title = "Pan-Cancer Unpaired Differential Expression of TMEM45A (TCGA)", y = "Log2(RSEM + 1)", x = "", fill = "Tissue") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", color = "black", size = 12.5),
        axis.text.y = element_text(face = "bold", color = "black", size = 12),
        axis.title.y = element_text(face = "bold", size = 14),
        plot.title = element_text(face = "bold", size = 16),
        legend.title = element_text(face = "bold", size = 13),
        legend.text = element_text(face = "bold", size = 12.5),
        legend.position = "top")

# Panel B: Paired Pan-Cancer Expression (Clean stars only, no ns)
df$Patient <- substr(df$Sample, 1, 12)
pp <- df %>% filter(Group %in% c("Tumor","Normal")) %>% group_by(Cancer, Patient) %>% filter(n_distinct(Group)==2) %>% summarise(Tumor=mean(TMEM45A[Group=="Tumor"]), Normal=mean(TMEM45A[Group=="Normal"]), .groups="drop")
vc <- pp %>% count(Cancer) %>% filter(n >= 5) %>% pull(Cancer)
pp_sub <- pp %>% filter(Cancer %in% vc)
p_stats <- pp_sub %>% group_by(Cancer) %>% summarise(pval = wilcox.test(Tumor, Normal, paired = TRUE)$p.value, ym = max(c(Tumor, Normal), na.rm=TRUE) + 0.7, .groups="drop") %>% mutate(sig = case_when(pval<0.001~"***", pval<0.01~"**", pval<0.05~"*", TRUE~""))
pl <- pp_sub %>% pivot_longer(c("Normal","Tumor"), names_to="Group", values_to="TMEM45A")
pB <- ggplot(pl, aes(Cancer, TMEM45A, fill = Group)) +
  geom_boxplot(outlier.size = 0.5, alpha = 0.85, width = 0.65) +
  geom_text(data = p_stats, aes(x = Cancer, y = ym, label = sig), inherit.aes = FALSE, size = 5, fontface = "bold") +
  scale_fill_manual(values = c("Normal"="#4DBBD5FF","Tumor"="#E64B35FF")) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.14))) +
  theme_classic(base_size = 15) +
  labs(title = "Matched Paired Differential Expression", y = "Log2(RSEM + 1)", x = "", fill = "Tissue") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", color = "black", size = 13),
        axis.text.y = element_text(face = "bold", color = "black", size = 12),
        axis.title.y = element_text(face = "bold", size = 14),
        plot.title = element_text(face = "bold", size = 16),
        legend.title = element_text(face = "bold", size = 13),
        legend.text = element_text(face = "bold", size = 12.5),
        legend.position = "top")

# Panel C: Significant Pathological Stages (Large, clear facet labels & p-values)
st <- df %>% filter(Group=="Tumor") %>% inner_join(clin %>% select(Sample, ajcc_pathologic_tumor_stage), by="Sample") %>% mutate(Stage = case_when(grepl("Stage I$|Stage IA|Stage IB", ajcc_pathologic_tumor_stage)~"Stage I", grepl("Stage II$|Stage IIA|Stage IIB|Stage IIC", ajcc_pathologic_tumor_stage)~"Stage II", grepl("Stage III$|Stage IIIA|Stage IIIB|Stage IIIC", ajcc_pathologic_tumor_stage)~"Stage III", grepl("Stage IV", ajcc_pathologic_tumor_stage)~"Stage IV", TRUE~NA_character_)) %>% filter(!is.na(Stage))
sc <- st %>% group_by(Cancer) %>% filter(n_distinct(Stage)>=3 & n()>=30) %>% pull(Cancer) %>% unique()
st_all <- st %>% filter(Cancer %in% sc)
sig_st_cancers <- st_all %>% group_by(Cancer) %>% summarise(p = kruskal.test(TMEM45A ~ Stage)$p.value, .groups="drop") %>% filter(p < 0.05) %>% pull(Cancer)
pC <- ggplot(st_all %>% filter(Cancer %in% sig_st_cancers), aes(Stage, TMEM45A, fill = Stage)) +
  geom_boxplot(outlier.size = 0.4, alpha = 0.85) +
  facet_wrap(~Cancer, scales="free_y", nrow=1) +
  stat_compare_means(method="kruskal.test", label="p.format", label.y.npc=0.96, size=4.2, fontface="bold") +
  scale_fill_brewer(palette="Set2") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
  theme_bw(base_size=14) +
  labs(title="Significant Pathological Stage Associations (AJCC Stage I-IV)", y="Log2(RSEM + 1)", x="") +
  theme(axis.text.x=element_text(angle=45, hjust=1, face="bold", color="black", size=11.5),
        axis.text.y=element_text(face="bold", color="black", size=11.5),
        axis.title.y=element_text(face="bold", size=14),
        strip.text=element_text(face="bold", size=13),
        plot.title=element_text(face="bold", size=16),
        legend.position="none")

fig2_compiled <- pA / pB / pC + plot_layout(heights = c(1.1, 1.05, 1.2)) + plot_annotation(tag_levels = "A") & theme(plot.tag = element_text(face = "bold", size = 20))
save_pub(fig2_compiled, "Figure_2", w = 16, h = 15)

figS1_compiled <- ggplot(st_all %>% filter(!(Cancer %in% sig_st_cancers)), aes(Stage, TMEM45A, fill = Stage)) + geom_boxplot(outlier.size = 0.35, alpha = 0.85) + facet_wrap(~Cancer, scales="free_y", ncol=4) + stat_compare_means(method="kruskal.test", label="p.format", label.y.npc=0.95, size=3.8, fontface="bold") + scale_fill_brewer(palette="Set2") + scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) + theme_bw(base_size=13) + labs(title="Supplementary Figure S1: Pan-Cancer TMEM45A Expression Across Non-Significant AJCC Stages (P >= 0.05)", y="Log2(RSEM + 1)", x="") + theme(axis.text.x=element_text(angle=40, hjust=1, face="bold", size=11), strip.text=element_text(face="bold", size=12), plot.title=element_text(face="bold", hjust=0.5, size=15), legend.position="none")
ggsave("results/03_supp_figures_1000dpi/Figure_S1.tiff", figS1_compiled, width=16, height=12, units="in", dpi=1000, compression="lzw"); ggsave("results/04_supp_figures_pdf/Figure_S1.pdf", figS1_compiled, width=16, height=12, units="in", device=cairo_pdf)