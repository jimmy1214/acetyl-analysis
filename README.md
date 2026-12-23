# DYL 乙醯化（Acetyl-K）胜肽分析：OS vs Con

## 資料
MaxQuant 輸出的 35 個乙醯化位點，Con 與 OS 各 2 個樣本（批次 5、6）。原始資料未放入本專案。

## 執行方式
1. 將 `20260326_DYL-Acetyl_peptides_OS_更新版.xlsx` 與 `analysis.R` 放在同一資料夾。
2. 在 R 安裝套件：
   `install.packages(c("readxl", "gplots", "BiocManager")); BiocManager::install("limma")`
3. 執行 `source("analysis.R", echo = TRUE)`。

## 方法
課堂使用的 edgeR 適用於 RNA-seq 的 read counts；本資料是質譜強度，因此改用 limma：
log2 轉換、中位數標準化、`~ batch + group` 模型、`treat`（1.5 倍門檻）、MDS、MD plot、heatmap。

## 限制
- 每組只有 2 個樣本，且僅部分位點在 4 個樣本皆有定量，結果屬探索性質。
- 只有少數位點時，中位數標準化與 eBayes 的估計較不穩定。
- 未偵測到（0）的值不做插補，另列於 `detection_summary.csv`。

## 結果
| MDS | MD plot | Heatmap |
|---|---|---|
| ![MDS](MDS.png) | ![MD plot](MDplot.png) | ![Heatmap](heatmap.png) |

- 7 個 4 樣本皆有定量的位點中，沒有任何位點達統計顯著（adj. P 最小約 0.46）。
- CMYA5_K2683 在 OS 組有上升趨勢，SYT1_K105 有下降趨勢，兩者皆未達顯著。

本頁的圖與 `OS_vs_Con.csv` 由 `make_figures.py`（Python）依相同流程產生；`analysis.R` 為 R 版本。
