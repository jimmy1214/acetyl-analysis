# DYL 乙醯化胜肽分析：Con vs OS（沿用課堂流程，改用適合強度資料的 limma）
library(readxl)
library(limma)
library(gplots)

## 讀檔 ------------------------------------------------------------
# 檔案需與本程式放在同一資料夾
d <- read_excel("20260326_DYL-Acetyl_peptides_OS_更新版.xlsx",
                sheet = 1, .name_repair = "minimal")
samples <- c("5_DYL-Con", "5_DYL-OS", "6_DYL-Con", "6_DYL-OS")
cols <- 51:54   # AY:BB 欄
stopifnot(identical(names(d)[cols], paste("Intensity", samples)))

x <- as.matrix(d[, cols])
colnames(x) <- samples
genes <- sub(";.*", "", d[["Gene names"]])
rownames(x) <- make.unique(paste(genes, sub(";.*", "", d[["Positions within proteins"]]), sep = "_K"))

batch <- factor(c("5", "5", "6", "6"))
group <- factor(c("Con", "OS", "Con", "OS"), levels = c("Con", "OS"))

## 有/無偵測總表（0 代表沒偵測到，不等於表現量為 0） ---------------
detected <- data.frame(site = rownames(x), x, check.names = FALSE,
                       n_Con = rowSums(x[, group == "Con"] > 0),
                       n_OS  = rowSums(x[, group == "OS"] > 0))
write.csv(detected, "detection_summary.csv", row.names = FALSE)

## 過濾、log2、中位數標準化 ----------------------------------------
keep <- rowSums(x > 0) == 4      # 只分析 4 個樣本都有定量的位點
table(keep)
y <- log2(x[keep, ])
y <- sweep(y, 2, apply(y, 2, median) - median(y))

## MDS -------------------------------------------------------------
png("MDS.png", 1200, 1000, res = 180)
plotMDS(y, col = c("blue", "red")[group], labels = samples)
dev.off()

## 線性模型（batch 作為配對因子） ----------------------------------
design <- model.matrix(~ batch + group)
fit <- lmFit(y, design)

res <- eBayes(fit)
all_res <- topTable(res, coef = "groupOS", number = Inf)
write.csv(all_res, "OS_vs_Con.csv")
print(all_res)

# 對應課堂的 glmTreat：檢定變化是否顯著大於 1.5 倍
tr <- treat(fit, lfc = log2(1.5))
print(topTreat(tr, coef = "groupOS", number = Inf))

## MD plot ---------------------------------------------------------
png("MDplot.png", 1200, 1000, res = 180)
plotMD(res, column = "groupOS", main = "OS vs Con")
abline(h = 0, col = "red", lty = 2)
text(res$Amean, res$coefficients[, "groupOS"], rownames(y), pos = 3, cex = 0.6)
dev.off()

## Heatmap ---------------------------------------------------------
png("heatmap.png", 1400, 1600, res = 180)
heatmap.2(t(scale(t(y))), col = colorpanel(100, "blue", "white", "red"),
          scale = "none", trace = "none", density.info = "none",
          margins = c(10, 9))
dev.off()

sessionInfo()
