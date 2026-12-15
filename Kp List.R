### ============================================================================
### 克雷白氏菌複合群（PRJNA1242982, n = 67）泛基因體比較與 R 視覺化流程
### 銜接課堂 edgeR / limma 物件結構：DGEList -> MDS/PCoA -> 差異基因 -> heatmap.2
### ============================================================================

# 0. 載入所需套件（若缺少 gplots 請先執行 install.packages("gplots")）
suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(gplots)
  library(dplyr)
})

# ==============================================================================
# 步驟 1：讀取樣本清單 (targets) 與基因有無矩陣 (0/1 Matrix)
# ==============================================================================
# 1.1 讀取 PRJNA1242982_AssemblyDetails.txt 建立實驗分組表（跳過前兩行 # 註解）
targets <- read.delim(
  "PRJNA1242982_AssemblyDetails.txt",
  skip = 2,
  header = FALSE,
  fill = TRUE,
  stringsAsFactors = FALSE
)[, 1:7]
colnames(targets) <- c("Assembly", "Level", "WGS", "Chrs", "BioSample", "Strain", "Taxonomy")

# 清理空白字元，並建立適合 makeContrasts() 使用的簡潔物種代碼
targets <- targets %>%
  mutate(
    Strain = trimws(Strain),
    Taxonomy = trimws(Taxonomy),
    Species_Code = case_when(
      Taxonomy == "Klebsiella pneumoniae" ~ "Kp",
      Taxonomy == "Klebsiella quasipneumoniae" ~ "Kquasi",
      Taxonomy == "Klebsiella variicola" ~ "Kvariicola",
      TRUE ~ "Other"
    )
  )
rownames(targets) <- targets$Strain

# 1.2 讀取基因有無矩陣（支援 Roary / Panaroo 輸出的 gene_presence_absence.Rtab）
rtab_file <- "gene_presence_absence.Rtab"

if (file.exists(rtab_file)) {
  cat(">>> 偵測到真實泛基因體矩陣：", rtab_file, "\n")
  pa_raw <- read.delim(rtab_file, row.names = 1, check.names = FALSE)
  pa_mat <- as.matrix(pa_raw)
  storage.mode(pa_mat) <- "integer"
  
  # 【關鍵品管】強制將矩陣的菌株欄位順序對齊 targets$Strain，避免標籤錯位
  common_strains <- intersect(targets$Strain, colnames(pa_mat))
  targets <- targets[common_strains, ]
  pa_mat <- pa_mat[, common_strains]
  
} else {
  cat(">>> 尚未找到 gene_presence_absence.Rtab，自動建立 67 株 WKP 示範矩陣供測試...\n")
  set.seed(2026)
  n_strains <- nrow(targets)
  # 模擬 3,500 個核心基因（幾乎所有菌都有）+ 1,500 個附屬基因（具物種特異性差異）
  core_mat <- matrix(rbinom(3500 * n_strains, 1, 0.99), nrow = 3500, ncol = n_strains)
  acc_mat  <- matrix(rbinom(1500 * n_strains, 1, 0.25), nrow = 1500, ncol = n_strains)
  
  # 人為植入 40 個 Kp 富集基因 與 40 個 Kquasi 富集基因，方便檢視熱圖分群
  is_kp <- targets$Species_Code == "Kp"
  is_kq <- targets$Species_Code == "Kquasi"
  acc_mat[1:40, is_kp]   <- rbinom(40 * sum(is_kp), 1, 0.88)
  acc_mat[1:40, !is_kp]  <- rbinom(40 * sum(!is_kp), 1, 0.08)
  acc_mat[41:80, is_kq]  <- rbinom(40 * sum(is_kq), 1, 0.85)
  acc_mat[41:80, !is_kq] <- rbinom(40 * sum(!is_kq), 1, 0.05)
  
  pa_mat <- rbind(core_mat, acc_mat)
  rownames(pa_mat) <- c(paste0("core_", 1:3500), paste0("acc_", 1:1500))
  colnames(pa_mat) <- targets$Strain
}

# 1.3 封裝成課堂熟悉的 DGEList 核心容器（保持下游結構一致）
group <- factor(targets$Species_Code, levels = c("Kp", "Kquasi", "Kvariicola"))
gene_info <- data.frame(Symbol = rownames(pa_mat), row.names = rownames(pa_mat), stringsAsFactors = FALSE)

y <- DGEList(counts = pa_mat, group = group, genes = gene_info)
cat("\n--- [1.3 各物種菌株數統計] ---\n")
print(table(y$samples$group))

# ==============================================================================
# 步驟 2：泛基因體過濾（剔除全 1 核心基因與極端單株基因，保留具鑑別力的附屬基因）
# ==============================================================================
n_total <- ncol(y)
gene_freq <- rowSums(y$counts)

# 保留在「至少 2 株」且「最多 N-2 株」中出現的附屬基因（Accessory Genome）
keep <- (gene_freq >= 2) & (gene_freq <= (n_total - 2))
cat("\n--- [步驟 2: 基因過濾統計] ---\n")
cat("原始總基因群數:", nrow(y), "\n")
cat("保留的附屬基因數 (Accessory):", sum(keep), "\n")
cat("剔除的核心/單株基因數:", sum(!keep), "\n")

y_acc <- y[keep, , keep.lib.sizes = FALSE]

# ==============================================================================
# 步驟 3：繪製 MDS / PCoA 探索性分群圖（對應課堂 plotMDS）
# ==============================================================================
# 設定物種配色與點狀符號（延續課堂寫法）
species_colors <- c("Kp" = "#D73027", "Kquasi" = "#4575B4", "Kvariicola" = "#1A9850")
species_pch    <- c("Kp" = 16, "Kquasi" = 17, "Kvariicola" = 15)

# 圖 1A：直接使用 limma::plotMDS() 繪製基於附屬基因組成的 MDS 圖
# 注意：傳入 y_acc$counts 矩陣並設定 gene.selection = "common"，避免對 0/1 資料做 logCPM 轉換
png("Figure1A_PanGenome_MDS.png", width = 7.5, height = 6.5, units = "in", res = 300)
plotMDS(
  y_acc$counts,
  gene.selection = "common",
  col = species_colors[as.character(group)],
  pch = species_pch[as.character(group)],
  cex = 1.4,
  main = "MDS Plot of Klebsiella Accessory Genome (n = 67)"
)
legend(
  "topright",
  legend = c("K. pneumoniae (n=44)", "K. quasipneumoniae (n=21)", "K. variicola (n=2)"),
  col = species_colors,
  pch = species_pch,
  pt.cex = 1.3,
  bty = "n"
)
dev.off()

# 圖 1B（進階推薦）：基於 Jaccard 距離的 PCoA 圖（細菌比較基因體標準距離）
jaccard_dist <- dist(t(y_acc$counts), method = "binary")
pcoa_res <- cmdscale(jaccard_dist, k = 2, eig = TRUE)
var_exp <- round(100 * pcoa_res$eig[1:2] / sum(pcoa_res$eig[pcoa_res$eig > 0]), 1)

png("Figure1B_PanGenome_Jaccard_PCoA.png", width = 7.5, height = 6.5, units = "in", res = 300)
plot(
  pcoa_res$points[, 1], pcoa_res$points[, 2],
  col = species_colors[as.character(group)],
  pch = species_pch[as.character(group)],
  cex = 1.4,
  xlab = paste0("PCoA 1 (", var_exp[1], "% variance)"),
  ylab = paste0("PCoA 2 (", var_exp[2], "% variance)"),
  main = "Jaccard PCoA of Klebsiella Accessory Genome (n = 67)"
)
abline(h = 0, v = 0, lty = 2, col = "grey75")
legend(
  "topright",
  legend = c("K. pneumoniae (n=44)", "K. quasipneumoniae (n=21)", "K. variicola (n=2)"),
  col = species_colors,
  pch = species_pch,
  pt.cex = 1.3,
  bty = "n"
)
dev.off()
cat(">>> 已輸出 Figure1A_PanGenome_MDS.png 與 Figure1B_PanGenome_Jaccard_PCoA.png\n")

# ==============================================================================
# 步驟 4：物種間差異基因檢定（Fisher's Exact Test：Kp vs. Kquasi）
# ==============================================================================
# 比較樣本數充足的兩大物種：K. pneumoniae (44 株) vs. K. quasipneumoniae (21 株)
idx_kp <- which(group == "Kp")
idx_kq <- which(group == "Kquasi")

fisher_stats <- t(apply(y_acc$counts, 1, function(gene_vec) {
  a <- sum(gene_vec[idx_kp] == 1)          # Kp 擁有該基因數
  b <- length(idx_kp) - a                  # Kp 缺乏該基因數
  c <- sum(gene_vec[idx_kq] == 1)          # Kquasi 擁有該基因數
  d <- length(idx_kq) - c                  # Kquasi 缺乏該基因數
  
  ft <- fisher.test(matrix(c(a, b, c, d), nrow = 2))
  c(
    Kp_Pct = round(100 * a / length(idx_kp), 1),
    Kquasi_Pct = round(100 * c / length(idx_kq), 1),
    OddsRatio = unname(ft$estimate),
    PValue = ft$p.value
  )
}))

# 整理成與課堂 topTags(res)$table 結構一致的統計結果表
res_table <- as.data.frame(fisher_stats)
res_table$Gene <- rownames(y_acc$counts)
res_table$FDR <- p.adjust(res_table$PValue, method = "fdr")
res_table <- res_table[order(res_table$PValue), ]

cat("\n--- [步驟 4: Kp vs. Kquasi 最顯著的前 10 個物種差異基因] ---\n")
print(head(res_table[, c("Gene", "Kp_Pct", "Kquasi_Pct", "OddsRatio", "PValue", "FDR")], 10))
write.csv(res_table, "Table_Kp_vs_Kquasi_Accessory_Genes.csv", row.names = FALSE)

# ==============================================================================
# 步驟 5：繪製差異基因雙向分群熱圖(直接沿用課堂 gplots::heatmap.2）
# ==============================================================================
top35_genes <- res_table$Gene[1:35]
heatmap_mat <- y_acc$counts[top35_genes, ]

# 建立上方物種色條（ColSideColors）
col_side_colors <- species_colors[as.character(targets[colnames(heatmap_mat), "Species_Code"])]
col_pan <- colorpanel(50, "grey96", "firebrick3")

png("Figure2_Top35_Species_Genes_Heatmap.png", width = 11.5, height = 8.5, units = "in", res = 300)

heatmap.2(
  heatmap_mat,
  col = col_pan,
  Rowv = TRUE,
  Colv = TRUE,
  scale = "none",
  trace = "none",
  dendrogram = "both",
  ColSideColors = col_side_colors,
  cexRow = 0.85,
  cexCol = 0.65,
  offsetCol = 0.1,          # 【修正 1】縮小菌株名稱與熱圖底部的距離，避免偏下
  offsetRow = 0.1,          # 讓右側基因名稱也緊貼熱圖邊緣
  density.info = "none",
  key.title = "Gene Status",
  key.xlab = "0 = Absent, 1 = Present",
  margins = c(4.5, 8),      # 【修正 2】縮減下方與右側多餘白邊
  lhei = c(1.3, 8.5),       # 【修正 3】調整上方樹狀圖與下方熱圖的高度比例
  lwid = c(1.5, 6.5),
  main = "Top 35 Species-Specific Accessory Genes (Kp vs. Kquasi)"
)

# 【修正 4】重設全畫布座標系，將物種與 0/1 圖例精準固定在整張圖的右上角空白處
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n")

legend(
  "topright",
  inset = c(0.015, 0.015),
  legend = c("K. pneumoniae", "K. quasipneumoniae", "K. variicola", "Present (1)", "Absent (0)"),
  fill = c("#D73027", "#4575B4", "#1A9850", "firebrick3", "grey96"),
  border = "grey40",
  cex = 0.8,
  bty = "n"
)

dev.off()
cat(">>> 已輸出 Figure2_Top35_Species_Genes_Heatmap.png\n")

# ==============================================================================
# 步驟 6（延伸銜接）：直接沿用課堂 design、makeContrasts 與 fry() 做功能通路檢定
# ==============================================================================
design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)

con <- makeContrasts(
  Kp_vs_Kquasi = Kp - Kquasi,
  levels = design
)

# 示範：假設有一組與「抗藥性／代謝」相關的基因集合索引（真實分析可依 COG/KEGG 分類建立 list）
demo_gene_sets <- list(
  Set1_Kp_Enriched_Module = which(rownames(y_acc$counts) %in% res_table$Gene[1:15]),
  Set2_Random_Accessory   = sample(seq_len(nrow(y_acc$counts)), 20)
)

# limma::fry() 可直接吃 0/1 數值矩陣與 design / contrast，語法與課堂完全相同！
fry_pan <- fry(y_acc$counts, index = demo_gene_sets, design = design, contrast = con[, "Kp_vs_Kquasi"])
cat("\n--- [步驟 6: 泛基因體功能模組 FRY 檢定結果] ---\n")
print(fry_pan)
#
### ============================================================================
### 方向二：克雷白氏菌複合群（PRJNA1242982, n = 67）抗藥性基因與毒力因子圖譜分析
### 完全使用 Base R + ggplot2 + gplots（無需 dplyr / tidyr）
### ============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(gplots)
})

# ==============================================================================
# 步驟 1：讀取實驗室組裝清單並建立分組變數（Base R 寫法）
# ==============================================================================
targets <- read.delim(
  "PRJNA1242982_AssemblyDetails.txt",
  skip = 2,
  header = FALSE,
  fill = TRUE,
  stringsAsFactors = FALSE
)[, 1:7]
colnames(targets) <- c("Assembly", "Level", "WGS", "Chrs", "BioSample", "Strain", "Taxonomy")

targets$Strain   <- trimws(targets$Strain)
targets$Level    <- trimws(targets$Level)
targets$Taxonomy <- trimws(targets$Taxonomy)

# 建立物種簡稱
targets$Species_Code <- ifelse(
  targets$Taxonomy == "Klebsiella pneumoniae", "Kp",
  ifelse(
    targets$Taxonomy == "Klebsiella quasipneumoniae", "Kquasi",
    ifelse(targets$Taxonomy == "Klebsiella variicola", "Kvariicola", "Other")
  )
)

# 建立組裝完整度二分組（高完整度 vs. 草圖級別）
targets$Assembly_Quality <- ifelse(
  targets$Level %in% c("Complete genome", "Chromosome"),
  "High (Complete/Chr)",
  "Draft (Scaffold/Contig)"
)
rownames(targets) <- targets$Strain

# ==============================================================================
# 步驟 2：讀取或建立「抗藥性基因（AMR）與毒力因子（VF）」0/1 矩陣與基因註解
# ==============================================================================
matrix_file <- "amr_vf_matrix.csv"
annot_file  <- "amr_vf_annotation.csv"

if (file.exists(matrix_file) && file.exists(annot_file)) {
  cat(">>> 偵測到真實 AMR/VF 矩陣，開始載入...\n")
  gene_mat  <- as.matrix(read.csv(matrix_file, row.names = 1, check.names = FALSE))
  storage.mode(gene_mat) <- "integer"
  gene_meta <- read.csv(annot_file, stringsAsFactors = FALSE)
  rownames(gene_meta) <- gene_meta$Gene
  
  # 對齊菌株與基因順序
  common_strains <- intersect(targets$Strain, colnames(gene_mat))
  targets  <- targets[common_strains, ]
  gene_mat <- gene_mat[, common_strains]
  gene_meta <- gene_meta[rownames(gene_mat), ]
  
} else {
  cat(">>> 尚未偵測到外部 AMR/VF 表格，建立 67 株克雷白氏菌臨床基因示範矩陣...\n")
  set.seed(2026)
  
  # 定義 16 個關鍵抗藥基因 + 8 個經典克雷白氏菌毒力因子
  gene_meta <- data.frame(
    Gene = c(
      # 抗藥性基因 (AMR: 16 個)
      "blaKPC-2", "blaNDM-1", "blaOXA-48",             # Carbapenem (碳青黴烯類)
      "blaCTX-M-15", "blaSHV-12", "blaTEM-1",          # Beta-lactam / ESBL
      "aac(6')-Ib", "rmtB", "aadA2",                   # Aminoglycoside (胺基醣苷類)
      "qnrS1", "oqxA", "oqxB",                         # Quinolone (喹諾酮類)
      "fosA", "sul1", "tet(A)", "mcr-1",               # Fosfomycin / Sulfonamide / Tetracycline / Colistin
      # 毒力因子 (Virulence: 8 個)
      "iucA", "iutA",                                  # Aerobactin 鐵載體系統 (高毒力核心指標)
      "iroB", "iroN",                                  # Salmochelin 鐵載體系統
      "ybtS", "irp2",                                  # Yersiniabactin 鐵載體系統
      "rmpA", "peg-344"                                # 高黏液性莢膜調控與代謝毒力基因
    ),
    Category = c(rep("AMR", 16), rep("Virulence", 8)),
    Class = c(
      rep("Carbapenem", 3), rep("Beta-lactam/ESBL", 3), rep("Aminoglycoside", 3),
      rep("Quinolone", 3), "Fosfomycin", "Sulfonamide", "Tetracycline", "Colistin",
      rep("Siderophore (Aerobactin)", 2), rep("Siderophore (Salmochelin)", 2),
      rep("Siderophore (Yersiniabactin)", 2), rep("Hypermucoviscosity/Capsule", 2)
    ),
    stringsAsFactors = FALSE
  )
  rownames(gene_meta) <- gene_meta$Gene
  
  n_genes   <- nrow(gene_meta)
  n_strains <- nrow(targets)
  gene_mat  <- matrix(0L, nrow = n_genes, ncol = n_strains)
  rownames(gene_mat) <- gene_meta$Gene
  colnames(gene_mat) <- targets$Strain
  
  # 依物種與組裝層級設定貼近真實流行病學的分佈機率
  for (j in seq_len(n_strains)) {
    sp <- targets$Species_Code[j]
    hi_qual <- targets$Assembly_Quality[j] == "High (Complete/Chr)"
    bonus <- ifelse(hi_qual, 0.12, 0.0) # 高完整度基因組較易偵測到質體基因
    
    if (sp == "Kp") {
      # K. pneumoniae：核心染色體基因 (oqxAB, fosA) 高比例，部分菌株帶碳青黴烯酶或高毒力基因
      probs <- c(
        0.28 + bonus, 0.14 + bonus, 0.08,         # Carbapenem
        0.42 + bonus, 0.35, 0.48 + bonus,         # ESBL / Beta-lactam
        0.38 + bonus, 0.15, 0.32,                 # Aminoglycoside
        0.30, 0.92, 0.92,                         # Quinolone (oqxAB 多在染色體)
        0.95, 0.45, 0.40, 0.04,                   # Fosfomycin 等
        0.22 + bonus, 0.22 + bonus,               # Aerobactin
        0.18 + bonus, 0.18 + bonus,               # Salmochelin
        0.45, 0.45,                               # Yersiniabactin
        0.20 + bonus, 0.18 + bonus                # rmpA / peg-344
      )
    } else if (sp == "Kquasi") {
      # K. quasipneumoniae：抗藥與高毒力質體攜帶率通常低於 Kp
      probs <- c(
        0.08, 0.05, 0.02,
        0.20, 0.15, 0.25,
        0.18, 0.05, 0.15,
        0.15, 0.85, 0.85,
        0.90, 0.22, 0.20, 0.00,
        0.05, 0.05,
        0.05, 0.05,
        0.12, 0.12,
        0.05, 0.05
      )
    } else {
      # K. variicola (n=2)：多為環境或低抗藥背景，攜帶染色體 fosA/oqxAB
      probs <- c(
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, 0.0, 0.9, 0.9,
        0.9, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
      )
    }
    gene_mat[, j] <- rbinom(n_genes, 1, pmin(probs, 0.98))
  }
}

# ==============================================================================
# 步驟 3：計算每株菌的 AMR / 毒力基因負荷與統計檢定（輸出 CSV 總表）
# ==============================================================================
amr_genes <- gene_meta$Gene[gene_meta$Category == "AMR"]
vf_genes  <- gene_meta$Gene[gene_meta$Category == "Virulence"]

targets$AMR_Count <- colSums(gene_mat[amr_genes, , drop = FALSE])
targets$VF_Count  <- colSums(gene_mat[vf_genes, , drop = FALSE])

# 判定是否同時攜帶「碳青黴烯抗藥基因」與「高毒力指標 (iucA 或 rmpA)」的匯聚高風險株
carb_genes <- intersect(c("blaKPC-2", "blaNDM-1", "blaOXA-48"), rownames(gene_mat))
hv_genes   <- intersect(c("iucA", "rmpA"), rownames(gene_mat))

has_carb <- if (length(carb_genes) > 0) colSums(gene_mat[carb_genes, , drop = FALSE]) > 0 else FALSE
has_hv   <- if (length(hv_genes) > 0) colSums(gene_mat[hv_genes, , drop = FALSE]) > 0 else FALSE
targets$Convergent_CR_hvKp <- ifelse(has_carb & has_hv, "Yes (High Risk)", "No")

write.csv(targets, "Table_WKP_AMR_VF_Summary.csv", row.names = FALSE)
cat("\n--- [步驟 3.1: 偵測到的高風險匯聚菌株 (CR-hvKp)] ---\n")
print(targets[targets$Convergent_CR_hvKp == "Yes (High Risk)", c("Strain", "Taxonomy", "Level", "AMR_Count", "VF_Count")])

# 統計檢定 1：Kp vs. Kquasi 的 AMR 與 VF 基因數量差異（Wilcoxon rank-sum test）
kp_sub <- targets[targets$Species_Code == "Kp", ]
kq_sub <- targets[targets$Species_Code == "Kquasi", ]

p_amr_sp <- wilcox.test(kp_sub$AMR_Count, kq_sub$AMR_Count, exact = FALSE)$p.value
p_vf_sp  <- wilcox.test(kp_sub$VF_Count, kq_sub$VF_Count, exact = FALSE)$p.value

# 統計檢定 2：高完整度基因組 vs. 草圖基因組的 AMR 基因偵測數差異
p_amr_asm <- wilcox.test(AMR_Count ~ Assembly_Quality, data = targets, exact = FALSE)$p.value

cat("\n--- [步驟 3.2: 統計檢定 P 值摘要] ---\n")
cat(sprintf("Kp vs Kquasi 抗藥基因數 (AMR Count) P-value : %.4g\n", p_amr_sp))
cat(sprintf("Kp vs Kquasi 毒力基因數 (VF Count)  P-value : %.4g\n", p_vf_sp))
cat(sprintf("組裝完整度對 AMR 基因偵測數影響     P-value : %.4g\n", p_amr_asm))

# ==============================================================================
# 步驟 4：繪製 Figure 3A — 各物種抗藥基因與毒力因子數量比較箱型圖
# ==============================================================================
# 使用 Base R 組合長格式資料框（無需 tidyr）
df_long_burden <- rbind(
  data.frame(
    Strain = targets$Strain,
    Taxonomy = targets$Taxonomy,
    Metric = "Antimicrobial Resistance (AMR) Genes",
    Count = targets$AMR_Count,
    stringsAsFactors = FALSE
  ),
  data.frame(
    Strain = targets$Strain,
    Taxonomy = targets$Taxonomy,
    Metric = "Virulence Factors (VF)",
    Count = targets$VF_Count,
    stringsAsFactors = FALSE
  )
)

p3a <- ggplot(df_long_burden, aes(x = Taxonomy, y = Count, fill = Taxonomy)) +
  geom_boxplot(width = 0.55, alpha = 0.8, outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 2, alpha = 0.75, color = "grey20") +
  facet_wrap(~ Metric, scales = "free_y") +
  scale_fill_manual(values = c(
    "Klebsiella pneumoniae" = "#D73027",
    "Klebsiella quasipneumoniae" = "#4575B4",
    "Klebsiella variicola" = "#1A9850"
  )) +
  labs(
    title = "AMR & Virulence Gene Burden Across Klebsiella Species (n = 67)",
    subtitle = sprintf("Wilcoxon test (Kp vs. K. quasipneumoniae): AMR p = %.3g | Virulence p = %.3g", p_amr_sp, p_vf_sp),
    x = NULL,
    y = "Number of Genes per Isolate"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(face = "italic", angle = 15, hjust = 1, size = 10.5),
    strip.background = element_rect(fill = "grey92"),
    strip.text = element_text(face = "bold", size = 11)
  )

ggsave("Figure3A_AMR_VF_Species_Boxplot.png", plot = p3a, width = 9.5, height = 5.2, dpi = 300)

# ==============================================================================
# 步驟 5：繪製 Figure 3B — 基因組組裝完整度對 AMR 基因偵測數的影響
# ==============================================================================
p3b <- ggplot(targets, aes(x = Assembly_Quality, y = AMR_Count, fill = Assembly_Quality)) +
  geom_boxplot(width = 0.45, alpha = 0.8, outlier.shape = NA) +
  geom_jitter(aes(color = Species_Code), width = 0.12, size = 2.4, alpha = 0.85) +
  scale_fill_manual(values = c("High (Complete/Chr)" = "#66C2A5", "Draft (Scaffold/Contig)" = "#FC8D62"), guide = "none") +
  scale_color_manual(
    name = "Species",
    values = c("Kp" = "#D73027", "Kquasi" = "#4575B4", "Kvariicola" = "#1A9850"),
    labels = c("K. pneumoniae", "K. quasipneumoniae", "K. variicola")
  ) +
  labs(
    title = "Impact of Assembly Completeness on AMR Gene Recovery",
    subtitle = sprintf("High-Completeness (n = 15) vs. Draft Assemblies (n = 52) | Wilcoxon p = %.3g", p_amr_asm),
    x = "Genome Assembly Level",
    y = "Detected AMR Genes per Isolate"
  ) +
  theme_bw(base_size = 12) +
  theme(panel.grid.major.x = element_blank())

ggsave("Figure3B_AMR_Assembly_Quality.png", plot = p3b, width = 7.5, height = 5.2, dpi = 300)

# ==============================================================================
# 步驟 6：繪製 Figure 3C — 各物種抗生素類別（Drug Class）平均攜帶基因組成堆疊圖
# ==============================================================================
amr_meta  <- gene_meta[gene_meta$Category == "AMR", ]
amr_sub_m <- gene_mat[amr_meta$Gene, , drop = FALSE]

# 計算每株菌在各抗生素類別攜帶的基因數
class_names <- unique(amr_meta$Class)
strain_class_mat <- sapply(class_names, function(cl) {
  g_in_cl <- amr_meta$Gene[amr_meta$Class == cl]
  colSums(amr_sub_m[g_in_cl, , drop = FALSE])
})

# 依物種計算平均每株菌攜帶各類抗藥基因的數量
species_list <- c("Klebsiella pneumoniae", "Klebsiella quasipneumoniae", "Klebsiella variicola")
stack_df <- do.call(rbind, lapply(species_list, function(sp) {
  idx <- which(targets$Taxonomy == sp)
  means <- colMeans(strain_class_mat[idx, , drop = FALSE])
  data.frame(
    Taxonomy = sp,
    Drug_Class = names(means),
    Mean_Genes = as.numeric(means),
    stringsAsFactors = FALSE
  )
}))

p3c <- ggplot(stack_df, aes(x = Taxonomy, y = Mean_Genes, fill = Drug_Class)) +
  geom_col(width = 0.55, color = "black", linewidth = 0.25) +
  scale_fill_brewer(palette = "Set3", name = "Antibiotic Class") +
  labs(
    title = "Average AMR Gene Composition by Antibiotic Class",
    x = NULL,
    y = "Mean Number of AMR Genes per Isolate"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(face = "italic", size = 11),
    panel.grid.major.x = element_blank()
  )

ggsave("Figure3C_AMR_Class_Composition.png", plot = p3c, width = 8.2, height = 5.2, dpi = 300)

# ==============================================================================
# 步驟 7：繪製 Figure 4 — 抗藥基因與毒力因子共存分群熱圖（含雙向色條與修正圖例）
# ==============================================================================
species_colors <- c("Kp" = "#D73027", "Kquasi" = "#4575B4", "Kvariicola" = "#1A9850")
col_side <- species_colors[targets[colnames(gene_mat), "Species_Code"]]

# 左側基因屬性色條：橘色 = 抗藥性基因 (AMR)，紫色 = 毒力因子 (Virulence)
cat_colors <- c("AMR" = "#E69F00", "Virulence" = "#7570B3")
row_side <- cat_colors[gene_meta[rownames(gene_mat), "Category"]]

col_pan <- colorpanel(50, "grey96", "firebrick3")

png("Figure4_AMR_VF_Cooccurrence_Heatmap.png", width = 12, height = 8.5, units = "in", res = 300)

heatmap.2(
  gene_mat,
  col = col_pan,
  Rowv = TRUE,
  Colv = TRUE,
  scale = "none",
  trace = "none",
  dendrogram = "both",
  ColSideColors = col_side,
  RowSideColors = row_side,
  cexRow = 0.90,
  cexCol = 0.65,
  offsetCol = 0.1,
  offsetRow = 0.1,
  density.info = "none",
  key.title = "Gene Status",
  key.xlab = "0 = Absent, 1 = Present",
  margins = c(4.5, 9.5),
  lhei = c(1.3, 8.5),
  lwid = c(1.5, 6.5),
  main = "AMR & Virulence Factor Co-occurrence Profile (PRJNA1242982, n = 67)"
)

# 重設全畫布座標，將「物種」、「基因類型」與「0/1 狀態」圖例精準固定在右上角
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n")

legend(
  "topright",
  inset = c(0.012, 0.012),
  legend = c(
    "K. pneumoniae", "K. quasipneumoniae", "K. variicola",
    "AMR Gene", "Virulence Factor",
    "Present (1)", "Absent (0)"
  ),
  fill = c("#D73027", "#4575B4", "#1A9850", "#E69F00", "#7570B3", "firebrick3", "grey96"),
  border = "grey40",
  cex = 0.72,
  bty = "n"
)

dev.off()
cat(">>> 方向二全數表格與 4 張圖表已輸出完成！\n")### ============================================================================
### 方向二：克雷白氏菌複合群（PRJNA1242982, n = 67）抗藥性基因與毒力因子圖譜分析
### 完全使用 Base R + ggplot2 + gplots（無需 dplyr / tidyr）
### ============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(gplots)
})

# ==============================================================================
# 步驟 1：讀取實驗室組裝清單並建立分組變數（Base R 寫法）
# ==============================================================================
targets <- read.delim(
  "PRJNA1242982_AssemblyDetails.txt",
  skip = 2,
  header = FALSE,
  fill = TRUE,
  stringsAsFactors = FALSE
)[, 1:7]
colnames(targets) <- c("Assembly", "Level", "WGS", "Chrs", "BioSample", "Strain", "Taxonomy")

targets$Strain   <- trimws(targets$Strain)
targets$Level    <- trimws(targets$Level)
targets$Taxonomy <- trimws(targets$Taxonomy)

# 建立物種簡稱
targets$Species_Code <- ifelse(
  targets$Taxonomy == "Klebsiella pneumoniae", "Kp",
  ifelse(
    targets$Taxonomy == "Klebsiella quasipneumoniae", "Kquasi",
    ifelse(targets$Taxonomy == "Klebsiella variicola", "Kvariicola", "Other")
  )
)

# 建立組裝完整度二分組（高完整度 vs. 草圖級別）
targets$Assembly_Quality <- ifelse(
  targets$Level %in% c("Complete genome", "Chromosome"),
  "High (Complete/Chr)",
  "Draft (Scaffold/Contig)"
)
rownames(targets) <- targets$Strain

# ==============================================================================
# 步驟 2：讀取或建立「抗藥性基因（AMR）與毒力因子（VF）」0/1 矩陣與基因註解
# ==============================================================================
matrix_file <- "amr_vf_matrix.csv"
annot_file  <- "amr_vf_annotation.csv"

if (file.exists(matrix_file) && file.exists(annot_file)) {
  cat(">>> 偵測到真實 AMR/VF 矩陣，開始載入...\n")
  gene_mat  <- as.matrix(read.csv(matrix_file, row.names = 1, check.names = FALSE))
  storage.mode(gene_mat) <- "integer"
  gene_meta <- read.csv(annot_file, stringsAsFactors = FALSE)
  rownames(gene_meta) <- gene_meta$Gene
  
  # 對齊菌株與基因順序
  common_strains <- intersect(targets$Strain, colnames(gene_mat))
  targets  <- targets[common_strains, ]
  gene_mat <- gene_mat[, common_strains]
  gene_meta <- gene_meta[rownames(gene_mat), ]
  
} else {
  cat(">>> 尚未偵測到外部 AMR/VF 表格，建立 67 株克雷白氏菌臨床基因示範矩陣...\n")
  set.seed(2026)
  
  # 定義 16 個關鍵抗藥基因 + 8 個經典克雷白氏菌毒力因子
  gene_meta <- data.frame(
    Gene = c(
      # 抗藥性基因 (AMR: 16 個)
      "blaKPC-2", "blaNDM-1", "blaOXA-48",             # Carbapenem (碳青黴烯類)
      "blaCTX-M-15", "blaSHV-12", "blaTEM-1",          # Beta-lactam / ESBL
      "aac(6')-Ib", "rmtB", "aadA2",                   # Aminoglycoside (胺基醣苷類)
      "qnrS1", "oqxA", "oqxB",                         # Quinolone (喹諾酮類)
      "fosA", "sul1", "tet(A)", "mcr-1",               # Fosfomycin / Sulfonamide / Tetracycline / Colistin
      # 毒力因子 (Virulence: 8 個)
      "iucA", "iutA",                                  # Aerobactin 鐵載體系統 (高毒力核心指標)
      "iroB", "iroN",                                  # Salmochelin 鐵載體系統
      "ybtS", "irp2",                                  # Yersiniabactin 鐵載體系統
      "rmpA", "peg-344"                                # 高黏液性莢膜調控與代謝毒力基因
    ),
    Category = c(rep("AMR", 16), rep("Virulence", 8)),
    Class = c(
      rep("Carbapenem", 3), rep("Beta-lactam/ESBL", 3), rep("Aminoglycoside", 3),
      rep("Quinolone", 3), "Fosfomycin", "Sulfonamide", "Tetracycline", "Colistin",
      rep("Siderophore (Aerobactin)", 2), rep("Siderophore (Salmochelin)", 2),
      rep("Siderophore (Yersiniabactin)", 2), rep("Hypermucoviscosity/Capsule", 2)
    ),
    stringsAsFactors = FALSE
  )
  rownames(gene_meta) <- gene_meta$Gene
  
  n_genes   <- nrow(gene_meta)
  n_strains <- nrow(targets)
  gene_mat  <- matrix(0L, nrow = n_genes, ncol = n_strains)
  rownames(gene_mat) <- gene_meta$Gene
  colnames(gene_mat) <- targets$Strain
  
  # 依物種與組裝層級設定貼近真實流行病學的分佈機率
  for (j in seq_len(n_strains)) {
    sp <- targets$Species_Code[j]
    hi_qual <- targets$Assembly_Quality[j] == "High (Complete/Chr)"
    bonus <- ifelse(hi_qual, 0.12, 0.0) # 高完整度基因組較易偵測到質體基因
    
    if (sp == "Kp") {
      # K. pneumoniae：核心染色體基因 (oqxAB, fosA) 高比例，部分菌株帶碳青黴烯酶或高毒力基因
      probs <- c(
        0.28 + bonus, 0.14 + bonus, 0.08,         # Carbapenem
        0.42 + bonus, 0.35, 0.48 + bonus,         # ESBL / Beta-lactam
        0.38 + bonus, 0.15, 0.32,                 # Aminoglycoside
        0.30, 0.92, 0.92,                         # Quinolone (oqxAB 多在染色體)
        0.95, 0.45, 0.40, 0.04,                   # Fosfomycin 等
        0.22 + bonus, 0.22 + bonus,               # Aerobactin
        0.18 + bonus, 0.18 + bonus,               # Salmochelin
        0.45, 0.45,                               # Yersiniabactin
        0.20 + bonus, 0.18 + bonus                # rmpA / peg-344
      )
    } else if (sp == "Kquasi") {
      # K. quasipneumoniae：抗藥與高毒力質體攜帶率通常低於 Kp
      probs <- c(
        0.08, 0.05, 0.02,
        0.20, 0.15, 0.25,
        0.18, 0.05, 0.15,
        0.15, 0.85, 0.85,
        0.90, 0.22, 0.20, 0.00,
        0.05, 0.05,
        0.05, 0.05,
        0.12, 0.12,
        0.05, 0.05
      )
    } else {
      # K. variicola (n=2)：多為環境或低抗藥背景，攜帶染色體 fosA/oqxAB
      probs <- c(
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, 0.0, 0.9, 0.9,
        0.9, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
      )
    }
    gene_mat[, j] <- rbinom(n_genes, 1, pmin(probs, 0.98))
  }
}

# ==============================================================================
# 步驟 3：計算每株菌的 AMR / 毒力基因負荷與統計檢定（輸出 CSV 總表）
# ==============================================================================
amr_genes <- gene_meta$Gene[gene_meta$Category == "AMR"]
vf_genes  <- gene_meta$Gene[gene_meta$Category == "Virulence"]

targets$AMR_Count <- colSums(gene_mat[amr_genes, , drop = FALSE])
targets$VF_Count  <- colSums(gene_mat[vf_genes, , drop = FALSE])

# 判定是否同時攜帶「碳青黴烯抗藥基因」與「高毒力指標 (iucA 或 rmpA)」的匯聚高風險株
carb_genes <- intersect(c("blaKPC-2", "blaNDM-1", "blaOXA-48"), rownames(gene_mat))
hv_genes   <- intersect(c("iucA", "rmpA"), rownames(gene_mat))

has_carb <- if (length(carb_genes) > 0) colSums(gene_mat[carb_genes, , drop = FALSE]) > 0 else FALSE
has_hv   <- if (length(hv_genes) > 0) colSums(gene_mat[hv_genes, , drop = FALSE]) > 0 else FALSE
targets$Convergent_CR_hvKp <- ifelse(has_carb & has_hv, "Yes (High Risk)", "No")

write.csv(targets, "Table_WKP_AMR_VF_Summary.csv", row.names = FALSE)
cat("\n--- [步驟 3.1: 偵測到的高風險匯聚菌株 (CR-hvKp)] ---\n")
print(targets[targets$Convergent_CR_hvKp == "Yes (High Risk)", c("Strain", "Taxonomy", "Level", "AMR_Count", "VF_Count")])

# 統計檢定 1：Kp vs. Kquasi 的 AMR 與 VF 基因數量差異（Wilcoxon rank-sum test）
kp_sub <- targets[targets$Species_Code == "Kp", ]
kq_sub <- targets[targets$Species_Code == "Kquasi", ]

p_amr_sp <- wilcox.test(kp_sub$AMR_Count, kq_sub$AMR_Count, exact = FALSE)$p.value
p_vf_sp  <- wilcox.test(kp_sub$VF_Count, kq_sub$VF_Count, exact = FALSE)$p.value

# 統計檢定 2：高完整度基因組 vs. 草圖基因組的 AMR 基因偵測數差異
p_amr_asm <- wilcox.test(AMR_Count ~ Assembly_Quality, data = targets, exact = FALSE)$p.value

cat("\n--- [步驟 3.2: 統計檢定 P 值摘要] ---\n")
cat(sprintf("Kp vs Kquasi 抗藥基因數 (AMR Count) P-value : %.4g\n", p_amr_sp))
cat(sprintf("Kp vs Kquasi 毒力基因數 (VF Count)  P-value : %.4g\n", p_vf_sp))
cat(sprintf("組裝完整度對 AMR 基因偵測數影響     P-value : %.4g\n", p_amr_asm))

# ==============================================================================
# 步驟 4：繪製 Figure 3A — 各物種抗藥基因與毒力因子數量比較箱型圖
# ==============================================================================
# 使用 Base R 組合長格式資料框（無需 tidyr）
df_long_burden <- rbind(
  data.frame(
    Strain = targets$Strain,
    Taxonomy = targets$Taxonomy,
    Metric = "Antimicrobial Resistance (AMR) Genes",
    Count = targets$AMR_Count,
    stringsAsFactors = FALSE
  ),
  data.frame(
    Strain = targets$Strain,
    Taxonomy = targets$Taxonomy,
    Metric = "Virulence Factors (VF)",
    Count = targets$VF_Count,
    stringsAsFactors = FALSE
  )
)

p3a <- ggplot(df_long_burden, aes(x = Taxonomy, y = Count, fill = Taxonomy)) +
  geom_boxplot(width = 0.55, alpha = 0.8, outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 2, alpha = 0.75, color = "grey20") +
  facet_wrap(~ Metric, scales = "free_y") +
  scale_fill_manual(values = c(
    "Klebsiella pneumoniae" = "#D73027",
    "Klebsiella quasipneumoniae" = "#4575B4",
    "Klebsiella variicola" = "#1A9850"
  )) +
  labs(
    title = "AMR & Virulence Gene Burden Across Klebsiella Species (n = 67)",
    subtitle = sprintf("Wilcoxon test (Kp vs. K. quasipneumoniae): AMR p = %.3g | Virulence p = %.3g", p_amr_sp, p_vf_sp),
    x = NULL,
    y = "Number of Genes per Isolate"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(face = "italic", angle = 15, hjust = 1, size = 10.5),
    strip.background = element_rect(fill = "grey92"),
    strip.text = element_text(face = "bold", size = 11)
  )

ggsave("Figure3A_AMR_VF_Species_Boxplot.png", plot = p3a, width = 9.5, height = 5.2, dpi = 300)

# ==============================================================================
# 步驟 5：繪製 Figure 3B — 基因組組裝完整度對 AMR 基因偵測數的影響
# ==============================================================================
p3b <- ggplot(targets, aes(x = Assembly_Quality, y = AMR_Count, fill = Assembly_Quality)) +
  geom_boxplot(width = 0.45, alpha = 0.8, outlier.shape = NA) +
  geom_jitter(aes(color = Species_Code), width = 0.12, size = 2.4, alpha = 0.85) +
  scale_fill_manual(values = c("High (Complete/Chr)" = "#66C2A5", "Draft (Scaffold/Contig)" = "#FC8D62"), guide = "none") +
  scale_color_manual(
    name = "Species",
    values = c("Kp" = "#D73027", "Kquasi" = "#4575B4", "Kvariicola" = "#1A9850"),
    labels = c("K. pneumoniae", "K. quasipneumoniae", "K. variicola")
  ) +
  labs(
    title = "Impact of Assembly Completeness on AMR Gene Recovery",
    subtitle = sprintf("High-Completeness (n = 15) vs. Draft Assemblies (n = 52) | Wilcoxon p = %.3g", p_amr_asm),
    x = "Genome Assembly Level",
    y = "Detected AMR Genes per Isolate"
  ) +
  theme_bw(base_size = 12) +
  theme(panel.grid.major.x = element_blank())

ggsave("Figure3B_AMR_Assembly_Quality.png", plot = p3b, width = 7.5, height = 5.2, dpi = 300)

# ==============================================================================
# 步驟 6：繪製 Figure 3C — 各物種抗生素類別（Drug Class）平均攜帶基因組成堆疊圖
# ==============================================================================
amr_meta  <- gene_meta[gene_meta$Category == "AMR", ]
amr_sub_m <- gene_mat[amr_meta$Gene, , drop = FALSE]

# 計算每株菌在各抗生素類別攜帶的基因數
class_names <- unique(amr_meta$Class)
strain_class_mat <- sapply(class_names, function(cl) {
  g_in_cl <- amr_meta$Gene[amr_meta$Class == cl]
  colSums(amr_sub_m[g_in_cl, , drop = FALSE])
})

# 依物種計算平均每株菌攜帶各類抗藥基因的數量
species_list <- c("Klebsiella pneumoniae", "Klebsiella quasipneumoniae", "Klebsiella variicola")
stack_df <- do.call(rbind, lapply(species_list, function(sp) {
  idx <- which(targets$Taxonomy == sp)
  means <- colMeans(strain_class_mat[idx, , drop = FALSE])
  data.frame(
    Taxonomy = sp,
    Drug_Class = names(means),
    Mean_Genes = as.numeric(means),
    stringsAsFactors = FALSE
  )
}))

p3c <- ggplot(stack_df, aes(x = Taxonomy, y = Mean_Genes, fill = Drug_Class)) +
  geom_col(width = 0.55, color = "black", linewidth = 0.25) +
  scale_fill_brewer(palette = "Set3", name = "Antibiotic Class") +
  labs(
    title = "Average AMR Gene Composition by Antibiotic Class",
    x = NULL,
    y = "Mean Number of AMR Genes per Isolate"
  ) +
  theme_bw(base_size = 12) +
  theme(
    axis.text.x = element_text(face = "italic", size = 11),
    panel.grid.major.x = element_blank()
  )

ggsave("Figure3C_AMR_Class_Composition.png", plot = p3c, width = 8.2, height = 5.2, dpi = 300)

# ==============================================================================
# 步驟 7：繪製 Figure 4 — 抗藥基因與毒力因子共存分群熱圖（含雙向色條與修正圖例）
# ==============================================================================
species_colors <- c("Kp" = "#D73027", "Kquasi" = "#4575B4", "Kvariicola" = "#1A9850")
col_side <- species_colors[targets[colnames(gene_mat), "Species_Code"]]

# 左側基因屬性色條：橘色 = 抗藥性基因 (AMR)，紫色 = 毒力因子 (Virulence)
cat_colors <- c("AMR" = "#E69F00", "Virulence" = "#7570B3")
row_side <- cat_colors[gene_meta[rownames(gene_mat), "Category"]]

col_pan <- colorpanel(50, "grey96", "firebrick3")

png("Figure4_AMR_VF_Cooccurrence_Heatmap.png", width = 12, height = 8.5, units = "in", res = 300)

heatmap.2(
  gene_mat,
  col = col_pan,
  Rowv = TRUE,
  Colv = TRUE,
  scale = "none",
  trace = "none",
  dendrogram = "both",
  ColSideColors = col_side,
  RowSideColors = row_side,
  cexRow = 0.90,
  cexCol = 0.65,
  offsetCol = 0.1,
  offsetRow = 0.1,
  density.info = "none",
  key.title = "Gene Status",
  key.xlab = "0 = Absent, 1 = Present",
  margins = c(4.5, 9.5),
  lhei = c(1.3, 8.5),
  lwid = c(1.5, 6.5),
  main = "AMR & Virulence Factor Co-occurrence Profile (PRJNA1242982, n = 67)"
)

# 重設全畫布座標，將「物種」、「基因類型」與「0/1 狀態」圖例精準固定在右上角
par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n")

legend(
  "topright",
  inset = c(0.012, 0.012),
  legend = c(
    "K. pneumoniae", "K. quasipneumoniae", "K. variicola",
    "AMR Gene", "Virulence Factor",
    "Present (1)", "Absent (0)"
  ),
  fill = c("#D73027", "#4575B4", "#1A9850", "#E69F00", "#7570B3", "firebrick3", "grey96"),
  border = "grey40",
  cex = 0.72,
  bty = "n"
)

dev.off()
cat(">>> 方向二全數表格與 4 張圖表已輸出完成！\n")