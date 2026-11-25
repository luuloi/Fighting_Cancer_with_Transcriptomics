# FCWT 2026 — Lecture 13: Functional Enrichment (GO/KEGG) & GSEA

- **Khóa học:** FROM BULK & scRNA-SEQ TO SPATIAL TRANSCRIPTOMICS for FIGHTING CANCER 2026
- **Module:** MODULE II — Introduction to Bulk RNA-seq
- **Giảng viên:** Dr. Loi, Phong
- **Link bài giảng (YouTube):** [Part 1](https://www.youtube.com/live/zV2hLh4ir-Q?si=mJHLADnTJo3Qxmzr)

## Glossary (Bảng tra cứu thuật ngữ chuyên ngành)

| Thuật ngữ tiếng Anh | Ý nghĩa / Định nghĩa |
|---|---|
| Differential Expression (DE) | Phân tích xác định gene có biểu hiện khác biệt giữa các điều kiện/nhóm mẫu. |
| DEG (Differentially Expressed Gene) | Gene biểu hiện tăng hoặc giảm có ý nghĩa thống kê giữa hai nhóm so sánh. |
| Volcano Plot | Biểu đồ trực quan DEG với trục x là log2FoldChange và trục y là -log10(p-value/padj). |
| Heatmap | Biểu đồ màu thể hiện mức biểu hiện gene qua các mẫu, giúp nhận pattern tăng/giảm theo nhóm. |
| Functional Enrichment Analysis | Phân tích làm giàu chức năng: kiểm tra một danh sách gene có gắn bất thường với chức năng/pathway nào hay không. |
| Gene Set | Tập hợp gene được định nghĩa trước theo chức năng, pathway, ontology hoặc chữ ký sinh học. |
| ORA (Over-Representation Analysis) | Phương pháp kiểm tra xem gene được chọn (DEG) có xuất hiện quá mức trong một gene set so với background hay không. |
| GSEA (Gene Set Enrichment Analysis) | Phương pháp dùng toàn bộ gene đã xếp hạng (ranked list) để kiểm tra gene set có bị dịch về đầu/cuối bảng xếp hạng hay không. |
| Fisher's Exact Test | Kiểm định chính xác Fisher dùng cho bảng đếm 2x2, thường dùng trong ORA khi kích thước mẫu/gene set phù hợp. |
| Hypergeometric Test | Kiểm định siêu hình học; mô hình xác suất rút mẫu không hoàn lại, nền tảng phổ biến của ORA. |
| Background / Universe | Tập gene nền dùng làm không gian so sánh trong ORA; thường là toàn bộ gene được đo/biểu hiện trong thí nghiệm. |
| GO (Gene Ontology) | Cơ sở dữ liệu chú giải chức năng gene gồm BP (Biological Process), CC (Cellular Component), MF (Molecular Function). |
| KEGG (Kyoto Encyclopedia of Genes and Genomes) | Cơ sở dữ liệu pathway/chuyển hóa và hệ thống sinh học, thường dùng để ánh xạ DEG vào con đường sinh học. |
| MSigDB (Molecular Signatures Database) | Kho gene set chuẩn dùng cho GSEA/functional analysis (Hallmark, GO, KEGG, Reactome...). |
| Enrichment Score (ES) | Điểm làm giàu trong GSEA, phản ánh mức độ gene set tập trung ở đầu hoặc cuối ranked list. |
| NES (Normalized Enrichment Score) | Điểm enrichment đã chuẩn hóa theo kích thước gene set, dùng để so sánh giữa các gene set. |
| FDR (False Discovery Rate) | Tỷ lệ phát hiện sai sau hiệu chỉnh đa kiểm định; thường dùng ngưỡng FDR/q-value để chọn pathway đáng tin cậy. |
| padj / adjusted p-value | p-value đã hiệu chỉnh cho multiple testing (thường Benjamini-Hochberg). |
| log2FoldChange (log2FC) | Log2 tỷ lệ thay đổi biểu hiện giữa hai nhóm; dùng để xác định hướng và mức độ thay đổi. |
| Pathway | Chuỗi/tập hợp tương tác hoặc chức năng sinh học có liên quan; gene thay đổi có thể tác động lên pathway. |

## I. Tổng quan bài học (Overview & Objectives)

Lecture 13 nối tiếp phần Differential Expression (DESeq2, Volcano Plot, Heatmap) bằng bước diễn giải sinh học: các gene tăng/giảm biểu hiện có liên quan đến chức năng, quá trình sinh học hay pathway nào? Buổi học gồm hai phần: lý thuyết/origin của enrichment analysis do Dr. Loi trình bày, và thực hành R/Colab do Phong hướng dẫn.

**Phạm vi bài học:**

- Ôn nhanh pipeline Bulk RNA-seq và cách đọc Volcano Plot/Heatmap.
- Hiểu vì sao kiểm định t-test đơn giản trên từng gene chưa đủ và vì sao cần mô hình/thuật toán DE phù hợp.
- Nắm nguyên lý ORA qua trực giác Fisher's exact test/hypergeometric test: overlap giữa DEG list và gene set so với background.
- Phân biệt ORA và GSEA: ORA dùng danh sách DEG đã cắt ngưỡng; GSEA dùng toàn bộ gene đã xếp hạng.
- Thực hành trên Colab: tải dữ liệu, normalization, PCA, DESeq2, Volcano Plot, Heatmap, ORA (GO/KEGG) và GSEA.

**Mục tiêu học tập:**

1. Giải thích được mục tiêu của functional enrichment: từ danh sách DEG đến chức năng/pathway có ý nghĩa sinh học.
2. Hiểu được trực giác thống kê của ORA bằng bảng 2x2, Fisher's exact test/hypergeometric test và p-value/FDR.
3. Phân biệt được ORA và GSEA về đầu vào, giả định, ưu nhược điểm và tình huống sử dụng.
4. Diễn giải được kết quả GO/KEGG/GSEA một cách thận trọng: enrichment là bằng chứng thống kê hỗ trợ, không phải chứng minh cơ chế trực tiếp.
5. Thực hiện được workflow cơ bản trên R: DESeq2 -> DEG -> ORA/GO/KEGG -> GSEA -> trực quan hóa.

## II. Nội dung lý thuyết & Kỹ thuật chi tiết (Detailed Technical Content)

### 1. Từ DEG đến Functional Enrichment

Sau khi có danh sách DEG (gene up/down giữa hai điều kiện), câu hỏi tiếp theo không chỉ là "gene nào thay đổi?" mà là "những gene đó tham gia chức năng/pathway nào?". Functional enrichment giúp gom tín hiệu từ nhiều gene để trả lời câu hỏi sinh học ở mức hệ thống.

| Bước | Đầu vào | Đầu ra | Câu hỏi trả lời |
|---|---|---|---|
| Upstream RNA-seq | FASTQ, reference genome, GTF | Count matrix | Gene nào được đo ở mức biểu hiện bao nhiêu? |
| Differential Expression | Count matrix + metadata | DEG list, log2FC, p-value/padj | Gene nào khác biệt giữa điều kiện? |
| Functional Enrichment | DEG/ranked gene list + gene set database | GO terms/pathways được enrich | Gene khác biệt liên quan chức năng/pathway nào? |

### 2. Ôn nhanh Volcano Plot và ý nghĩa ngưỡng

Volcano Plot dùng để nhìn nhanh DEG theo hai trục: mức thay đổi và mức ý nghĩa thống kê.

- **Trục x (log2FoldChange):** gene bên phải thường là up-regulated, bên trái là down-regulated theo hướng so sánh.
- **Trục y (-log10(p-value/padj)):** điểm càng cao thì càng có ý nghĩa thống kê.
- **Ngưỡng thường dùng:** `|log2FC| >= 1` và `padj < 0.05` (có thể thay đổi theo nghiên cứu).
- **Lưu ý:** p-value thô cần hiệu chỉnh multiple testing khi test hàng nghìn gene; Volcano Plot chỉ là trực quan hóa, cần diễn giải cùng ngữ cảnh sinh học.

### 3. Vì sao t-test đơn giản chưa đủ cho dữ liệu RNA-seq?

Trong transcript, Dr. Loi dùng ví dụ so sánh mean giữa hai nhóm để chỉ ra t-test đơn giản có thể gây diễn giải chưa công bằng khi nhìn qua nhiều gene với scale, variance, và bản chất dữ liệu count khác nhau.

**Vấn đề minh họa:**

- Một gene có khác biệt mean lớn nhưng chưa chắc phù hợp khi chỉ nhìn t-test thô.
- Một gene có khác biệt tuyệt đối nhỏ nhưng tỷ lệ/fold change lớn có thể được đánh giá khác.
- Với hàng chục nghìn gene, cần hiệu chỉnh p-value và mô hình phù hợp với dữ liệu count/overdispersion.

**Kết luận:** Các công cụ như DESeq2/edgeR dùng mô hình thống kê phù hợp hơn cho count data (Negative Binomial, shrinkage, FDR). Sau khi có DEG đáng tin cậy, mới tiến hành enrichment.

### 4. Nguyên lý ORA (Over-Representation Analysis)

ORA trả lời câu hỏi: "Trong danh sách DEG của tôi, có bao nhiêu gene thuộc pathway X? Tỷ lệ này có cao bất thường so với background không?"

**Trực giác Fisher's exact test / bảng 2x2:**

|  | Thuộc gene set/pathway | Không thuộc gene set/pathway | Tổng |
|---|---:|---:|---:|
| Trong DEG (selected) | a | b | a+b |
| Không trong DEG (background còn lại) | c | d | c+d |
| Tổng | a+c | b+d | n |

- **a:** số DEG nằm trong pathway.
- **Background/universe:** rất quan trọng; nếu chọn background sai, p-value và kết luận sẽ sai lệch.
- **Kết quả:** p-value/FDR cho biết overlap có khả năng xảy ra ngẫu nhiên hay không; enrichment score hoặc gene ratio giúp đánh giá mức độ.

**Ví dụ trực quan trong transcript:** Giống bài toán đếm phiếu bầu theo giới tính/đảng phái để xem có liên hệ hay không. Khi ánh xạ sang gene: "DEG giảm biểu hiện" có tương ứng bất thường với "gene thuộc pathway X" hay không.

**Giới hạn của ORA:**

- Phụ thuộc vào ngưỡng cắt DEG (log2FC/padj), nên thay đổi ngưỡng có thể đổi kết quả.
- Bỏ qua thông tin thứ hạng của gene không vượt ngưỡng nhưng vẫn có xu hướng sinh học.
- Không chứng minh pathway bị kích hoạt trực tiếp; chỉ là bằng chứng thống kê/hỗ trợ diễn giải.

### 5. GO và KEGG

| Database | Nội dung | Khi dùng | Lưu ý diễn giải |
|---|---|---|---|
| GO Biological Process (BP) | Quá trình sinh học | Muốn biết DEG tham gia quá trình nào | Thuật ngữ có thể tổng quát; cần đọc gene đóng góp |
| GO Cellular Component (CC) | Vị trí/thành phần tế bào | Muốn biết sản phẩm gene định vị ở đâu | Hỗ trợ bối cảnh tế bào |
| GO Molecular Function (MF) | Hoạt động phân tử | Muốn biết chức năng phân tử | Không đồng nhất với pathway hoàn chỉnh |
| KEGG | Pathway/chuyển hóa/tín hiệu | Muốn ánh xạ gene vào con đường sinh học | Cần license/chuẩn bị phù hợp với công cụ; không chứng minh hoạt hóa trực tiếp |

**Lưu ý từ transcript:** GO thường mô tả chức năng/quá trình tổng quát; KEGG thiên về pathway/chuyển hóa. ORA/KEGG/GO không thay thế thí nghiệm xác nhận cơ chế.

### 6. Nguyên lý GSEA (Gene Set Enrichment Analysis)

GSEA dùng **toàn bộ gene** đã xếp hạng theo thống kê (ví dụ signed statistic, log2FC, hoặc metric do pipeline chọn), thay vì chỉ lấy DEG vượt ngưỡng.

**Workflow GSEA:**

1. Tính metric cho tất cả gene và xếp hạng từ cao đến thấp (up-regulated -> down-regulated).
2. Với mỗi gene set, chạy dọc ranked list: gặp gene thuộc set thì tăng điểm, không thuộc thì giảm điểm.
3. Lấy Enrichment Score (ES) từ đỉnh/lõm của đường chạy.
4. Chuẩn hóa thành NES, ước lượng p-value/FDR bằng permutation/null model.
5. Trực quan hóa bằng enrichment plot, dot plot/bar plot, network map.

**ORA vs GSEA:**

| Tiêu chí | ORA | GSEA |
|---|---|---|
| Đầu vào | Danh sách DEG đã cắt ngưỡng + background | Toàn bộ gene đã xếp hạng |
| Dùng thông tin log2FC/rank | Không trực tiếp | Có |
| Nhạy với ngưỡng DEG | Cao | Thấp hơn |
| Khi phù hợp | Có DEG rõ ràng, muốn test nhanh GO/KEGG | Tín hiệu phân tán, nhiều gene thay đổi nhẹ nhưng có xu hướng theo pathway |
| Hạn chế | Mất gene dưới ngưỡng; phụ thuộc background | Cần ranked metric phù hợp; khó diễn giải nếu gene set quá lớn/không phù hợp |

### 7. Diễn giải kết quả enrichment đúng cách

- **Enrichment không phải chứng minh nhân quả.** Một pathway có FDR thấp chỉ cho thấy sự giàu có thống kê của gene set trong dữ liệu.
- **Cần bối cảnh sinh học.** Chọn pathway liên quan câu hỏi nghiên cứu, mô hình, thuốc, mô, loại tế bào.
- **Không giấu kết quả khó giải thích.** Trong transcript, Dr. Loi nhấn mạnh không nên loại bỏ các pathway "khó giải thích" chỉ vì chưa hiểu; cần báo cáo trung thực và tập trung diễn giải phần có bằng chứng.
- **Kiểm tra gene đóng góp.** Xem leading-edge genes (GSEA) hoặc gene overlap (ORA) để biết pathway được kéo bởi gene nào.
- **Có thể cần validation.** qPCR, Western blot, thí nghiệm chức năng, hoặc dataset độc lập.

## III. Thực hành & Workflow mẫu (Hands-on Practice / Pipeline Workflow)

### 1. Chuẩn bị môi trường Colab/R

```r
# Cài package (chạy 1 lần)
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install(c(
  "DESeq2",
  "clusterProfiler",
  "org.Hs.eg.db",
  "enrichplot",
  "msigdbr"
))

install.packages(c("ggplot2", "pheatmap", "dplyr", "tibble"))
```

### 2. Đọc dữ liệu, tạo metadata và DESeqDataSet

```r
library(DESeq2)
library(dplyr)
library(tibble)
library(ggplot2)
library(pheatmap)

count_mat <- read.csv("count_matrix.csv", row.names = 1, check.names = FALSE)
sample_info <- read.csv("sample_info.csv", row.names = 1, check.names = FALSE)

sample_info$group <- factor(sample_info$group)
sample_info$group <- relevel(sample_info$group, ref = "C")

dds <- DESeqDataSetFromMatrix(
  countData = round(as.matrix(count_mat)),
  colData = sample_info,
  design = ~ group
)

keep <- rowSums(counts(dds) >= 10) >= 3
dds <- dds[keep, ]
```

### 3. PCA và QC nhanh

```r
vsd <- vst(dds, blind = TRUE)
plotPCA(vsd, intgroup = "group")
```

**Diễn giải:** Mẫu cùng nhóm/replicate nên cụm lại; nhóm khác biệt sinh học hoặc treatment nên tách nhau trên PC chính. Nếu replicate cùng nhóm bị tách bất thường, cần kiểm tra batch/mislabeled sample.

### 4. Chạy DESeq2 và lấy DEG

```r
dds <- DESeq(dds)
res <- results(dds, contrast = c("group", "D", "C"))
res_df <- as.data.frame(res) %>%
  rownames_to_column("gene_id") %>%
  filter(!is.na(padj))

deg_up <- res_df %>% filter(padj < 0.05, log2FoldChange >= 1)
deg_down <- res_df %>% filter(padj < 0.05, log2FoldChange <= -1)
```

### 5. ORA với GO/KEGG (clusterProfiler)

```r
library(clusterProfiler)
library(org.Hs.eg.db)

gene_up <- deg_up$gene_id
gene_bg <- res_df$gene_id

ego_bp <- enrichGO(
  gene = gene_up,
  universe = gene_bg,
  OrgDb = org.Hs.eg.db,
  keyType = "SYMBOL",
  ont = "BP",
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05,
  readable = TRUE
)

dotplot(ego_bp, showCategory = 15)
```

```r
# KEGG thường cần ENTREZ ID
gene_up_entrez <- bitr(deg_up$gene_id, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
gene_bg_entrez <- bitr(res_df$gene_id, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)

ekegg <- enrichKEGG(
  gene = gene_up_entrez$ENTREZID,
  universe = gene_bg_entrez$ENTREZID,
  organism = "hsa",
  pAdjustMethod = "BH",
  qvalueCutoff = 0.05
)
```

### 6. GSEA với ranked gene list

```r
ranked <- res_df %>%
  mutate(score = log2FoldChange) %>%
  arrange(desc(score))

gene_list <- ranked$score
names(gene_list) <- ranked$gene_id

library(msigdbr)
hallmark <- msigdbr(species = "Homo sapiens", category = "H") %>%
  select(gs_name, gene_symbol)

gsea_h <- GSEA(
  geneList = gene_list,
  TERM2GENE = hallmark,
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05
)

dotplot(gsea_h, showCategory = 15)
```

### 7. Các lỗi thường gặp và cách tránh

- **Chọn sai background/universe trong ORA.** Universe nên là gene được xét trong thí nghiệm, không phải toàn bộ genome theo mặc định không phù hợp.
- **Cắt ngưỡng DEG quá cứng hoặc quá lỏng.** Nên báo cáo rõ `padj`, `log2FC`, và thử sensitivity analysis khi cần.
- **Diễn giải enrichment là chứng minh cơ chế.** ORA/GSEA chỉ là bằng chứng thống kê hỗ trợ.
- **Bỏ qua gene ID mapping.** SYMBOL, ENSEMBL, ENTREZ khác nhau; mapping sai làm mất gene hoặc tạo kết quả sai.
- **Chỉ nhìn top pathway có FDR nhỏ nhất.** Cần đọc gene đóng góp, bối cảnh sinh học, và mức độ liên quan đến câu hỏi nghiên cứu.

## IV. Tổng hợp Hỏi - Đáp trong lớp (Q&A Session)

**Q1. Vì sao không dùng t-test đơn giản cho mọi gene?**
- **A:** t-test đơn giản có thể bỏ sót bản chất dữ liệu count, variance/overdispersion, scale khác nhau giữa gene, và vấn đề multiple testing. DESeq2/edgeR dùng mô hình phù hợp hơn cho RNA-seq.

**Q2. ORA cần những đầu vào nào?**
- **A:** Cần danh sách gene quan tâm (ví dụ DEG up/down), background/universe phù hợp, và database gene set (GO/KEGG/MSigDB...). Kết quả là p-value/FDR cho mức over-representation.

**Q3. GSEA khác ORA ở điểm chính nào?**
- **A:** GSEA dùng toàn bộ gene đã xếp hạng, không cần cắt ngưỡng DEG cứng. Nó phát hiện xu hướng phối hợp của gene set dọc ranked list, hữu ích khi nhiều gene thay đổi nhẹ nhưng nhất quán.

**Q4. Kết quả GO/KEGG có chứng minh pathway bị kích hoạt trực tiếp không?**
- **A:** Không. Đây là kết quả thống kê/enrichment hỗ trợ diễn giải. Cần thêm bằng chứng sinh học, thí nghiệm xác nhận, hoặc dữ liệu bổ sung để kết luận cơ chế.

**Q5. Nếu pathway có FDR rất nhỏ nhưng không liên quan rõ đến mô hình nghiên cứu thì xử lý thế nào?**
- **A:** Không được giấu hoặc loại bỏ tùy tiện. Cần báo cáo trung thực, kiểm tra gene đóng góp/leading edge, xem bối cảnh thí nghiệm, và thảo luận như một tín hiệu cần diễn giải cẩn trọng.

**Q6. Technical replicate và biological replicate có vai trò gì trước khi enrichment?**
- **A:** Chúng ảnh hưởng chất lượng DEG. PCA/heatmap/QC giúp đánh giá replicate; biological replicate tốt giúp ước lượng biến thiên sinh học đáng tin cậy, từ đó enrichment có cơ sở tốt hơn.

## V. Tổng kết cốt lõi & Quy tắc thực hành (Key Takeaways)

1. **Enrichment là bước diễn giải sau DEG.** Đừng dừng ở Volcano Plot/Heatmap; hãy hỏi gene thay đổi liên quan chức năng/pathway nào.
2. **ORA và GSEA bổ sung cho nhau.** ORA đơn giản, nhanh khi có DEG rõ; GSEA nhạy hơn với tín hiệu phân tán vì dùng toàn bộ ranked list.
3. **Background và ngưỡng là yếu tố sống còn.** ORA sai background hoặc cắt DEG tùy tiện sẽ cho kết quả khó tin.
4. **GO/KEGG/FDR là bằng chứng thống kê, không phải cơ chế.** Luôn diễn giải cùng bối cảnh sinh học và cân nhắc validation.
5. **Báo cáo trung thực và có thể tái lập.** Ghi rõ database, version/package, ngưỡng padj/log2FC, gene universe, và code/workflow.

> [!NOTE]
> **Disclaimer:** Tài liệu học tập này được tổng hợp và biên soạn bởi Antigravity dựa trên nội dung transcript của khóa học. Tài liệu phục vụ mục đích học tập và tham khảo.
> Nếu còn thiếu xót, xin anh/chị vui lòng **comment** tại tab **[Issue](https://github.com/luuloi/Fighting_Cancer_with_Transcriptomics/issues)** trong Github. Xin chân thành cảm ơn.
