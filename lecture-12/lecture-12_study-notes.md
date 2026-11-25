# FCWT 2026 — Lecture 12: Differential Expression (DESeq2), Volcano Plot & Heatmap

- **Khóa học:** FROM BULK & scRNA-SEQ TO SPATIAL TRANSCRIPTOMICS for FIGHTING CANCER 2026
- **Module:** MODULE II — Introduction to Bulk RNA-seq
- **Giảng viên:** PhD cand. Lê Hồng Sơn
- **Link bài giảng (YouTube):** [Part 1](https://www.youtube.com/live/f3fXjtr9DuQ?si=6CizWwQneazwEaxz)

## Glossary (Bảng tra cứu thuật ngữ chuyên ngành)

| Thuật ngữ tiếng Anh | Ý nghĩa / Định nghĩa |
|---|---|
| Bulk RNA-seq | Phương pháp giải trình tự RNA trên quần thể tế bào/mẫu sinh học để đo mức biểu hiện gene trung bình của mẫu. |
| Count matrix | Ma trận đếm số read/fragment gán vào từng gene (hàng) cho từng sample (cột); đầu vào chính của DESeq2. |
| Metadata / Sample information | Bảng thông tin mẫu, mô tả sample ID, điều kiện sinh học, replicate, treatment, cell line, control/treatment group. |
| Gene annotation | Bảng chú giải gene (gene ID, symbol, gene name, chức năng, pathway...), dùng để ánh xạ ID kỹ thuật sang ý nghĩa sinh học. |
| Library size | Tổng số read/fragment đếm được trong một sample/thư viện; khác nhau giữa các sample do kỹ thuật thu mẫu, tách chiết, sequencing depth. |
| Library size bias / Composition bias | Hiện tượng sample có library size lớn hơn khiến count thô cao hơn, gây so sánh sai nếu không chuẩn hóa. |
| Normalization | Bước chuẩn hóa dữ liệu count để loại bỏ sai lệch kỹ thuật/library size, làm các sample có thể so sánh công bằng. |
| Size factor | Hệ số chuẩn hóa của mỗi sample trong DESeq2; count thô được chia cho size factor để đưa mẫu về cùng thang đo. |
| Geometric mean | Trung bình nhân; trong DESeq2 dùng để tính điểm tham chiếu giả định cho từng gene qua các sample, bền hơn với outlier so với trung bình cộng. |
| DESeq2 | Gói R/Bioconductor phân tích Differential Expression từ count matrix, dùng mô hình Negative Binomial và ước lượng dispersion/shrinkage. |
| Differential Expression (DE) | Phân tích xác định gene có mức biểu hiện khác biệt có ý nghĩa thống kê giữa các điều kiện/nhóm. |
| DEG (Differentially Expressed Gene) | Gene biểu hiện khác biệt có ý nghĩa giữa hai điều kiện, thường dựa trên ngưỡng padj và log2FoldChange. |
| Biological replicate | Lặp lại sinh học: các mẫu độc lập từ các cá thể/tế bào/mẫu sinh học khác nhau trong cùng điều kiện. |
| Technical replicate | Lặp lại kỹ thuật: lặp lại thao tác đo/giải trình tự trên cùng một mẫu sinh học để đánh giá biến thiên kỹ thuật. |
| Poisson distribution | Phân phối Poisson; mô hình đếm với giả định mean = variance, phù hợp một phần với technical replicate nhưng thường không đủ cho bulk RNA-seq có biến thiên sinh học. |
| Overdispersion | Hiện tượng variance lớn hơn mean; phổ biến trong RNA-seq do biến thiên sinh học và kỹ thuật. |
| Negative Binomial (NB) | Phân phối nhị thức âm; mở rộng của Poisson cho dữ liệu count có overdispersion, là mô hình nền của DESeq2. |
| Dispersion | Độ phân tán/biến thiên của count quanh giá trị kỳ vọng; trong DESeq2 liên quan hệ số alpha trong mô hình NB. |
| Shrinkage / Empirical Bayes | Kỹ thuật kéo ước lượng dispersion hoặc log2FC bất thường về xu hướng chung của dữ liệu, giúp ước lượng ổn định hơn. |
| Design matrix / Design formula | Cách khai báo biến thiết kế thí nghiệm cho DESeq2 (ví dụ `~ group`) để mô hình biết so sánh nhóm nào với baseline nào. |
| Baseline / Reference level | Mức tham chiếu của factor; các nhóm khác được so sánh với baseline khi tính log2FoldChange. |
| log2FoldChange (log2FC) | Log2 của tỷ lệ thay đổi biểu hiện giữa hai nhóm; dương thường biểu thị up-regulation, âm biểu thị down-regulation theo hướng so sánh. |
| Wald test | Kiểm định thống kê trong DESeq2 dùng để đánh giá log2FC có khác 0 có ý nghĩa hay không. |
| p-value | Xác suất quan sát được kết quả cực đoan như vậy nếu giả thuyết không đúng; dùng để đánh giá mức ý nghĩa thống kê. |
| Multiple testing | Vấn đề kiểm định hàng nghìn gene cùng lúc làm tăng false positive nếu không hiệu chỉnh. |
| FDR (False Discovery Rate) | Tỷ lệ phát hiện sai; mức kiểm soát false positive trong nhiều kiểm định. |
| Benjamini-Hochberg (BH) / padj | Phương pháp hiệu chỉnh p-value kiểm soát FDR; giá trị sau hiệu chỉnh thường gọi là adjusted p-value hoặc padj. |
| Volcano Plot | Biểu đồ trực quan hóa DEG: trục x thường là log2FoldChange, trục y thường là -log10(p-value/padj), giúp thấy gene up/down và mức ý nghĩa. |
| Heatmap | Biểu đồ màu biểu diễn mức biểu hiện/biến thiên của nhiều gene qua nhiều sample; thường dùng cho DEG để xem pattern giữa điều kiện. |
| TPM / FPKM / RPKM | Các chỉ số chuẩn hóa/định lượng theo độ dài gene và library size; hữu ích cho một số mục đích, nhưng không phải đầu vào thô khuyến nghị cho DESeq2. |

## I. Tổng quan bài học (Overview & Objectives)

Buổi học Lecture 12 do giảng viên Sơn phụ trách, tập trung vào bước phân tích Differential Expression (DE) trong pipeline Bulk RNA-seq sau khi đã có count matrix. Nội dung cốt lõi là hiểu vì sao không so sánh count thô trực tiếp, cơ chế chuẩn hóa và mô hình thống kê của DESeq2, cách đọc kết quả DEG, và cách trực quan hóa bằng Volcano Plot và Heatmap.

**Phạm vi bài học:**

- Ôn lại ba file đầu vào quan trọng của downstream RNA-seq analysis: `count matrix`, `metadata/sample information`, và `gene annotation`.
- Giải thích hiện tượng library size bias/composition bias bằng ví dụ trực quan và minh họa bằng dữ liệu count.
- Lý giải vì sao cần DESeq2 thay vì so sánh count thô; so sánh nhanh với TPM/FPKM/RPKM/edgeR theo mục đích sử dụng.
- Đi qua workflow 6 bước của DESeq2: input, normalization, dispersion estimation, model fitting/log2FC, statistical testing, multiple-testing correction.
- Phân biệt biological replicate và technical replicate; giải thích Poisson, overdispersion và Negative Binomial.
- Demo R/RStudio: tạo `DESeqDataSet`, lọc gene count thấp, chạy `DESeq()`, lấy `results()`, vẽ dispersion plot, Volcano Plot và Heatmap.

**Mục tiêu học tập:**

1. Nhận diện đúng cấu trúc và vai trò của count matrix, metadata và gene annotation trong phân tích DE.
2. Giải thích được vì sao count thô có thể gây kết luận sai do library size bias.
3. Mô tả được trực giác cơ chế chuẩn hóa size factor/geometric mean trong DESeq2.
4. Phân biệt được biological replicate và technical replicate, và hiểu vì sao bulk RNA-seq thường overdispersed.
5. Hiểu mô hình Negative Binomial, ý nghĩa dispersion, design/baseline, log2FoldChange, Wald test, p-value và padj/FDR.
6. Biết quy trình cơ bản chạy DESeq2 trong R và đọc hai biểu đồ trực quan phổ biến: Volcano Plot và Heatmap.

## II. Nội dung lý thuyết & Kỹ thuật chi tiết (Detailed Technical Content)

### 1. Ba file đầu vào của phân tích Differential Expression

Trước khi chạy DESeq2, cần chuẩn bị đúng ba loại dữ liệu. Đây là đầu ra quan trọng sau giai đoạn upstream/quantification và là đầu vào của downstream analysis.

| File | Cấu trúc chính | Vai trò | Ví dụ nội dung |
|---|---|---|---|
| Count matrix | Hàng là gene/transcript ID; cột là sample ID; ô là raw count | Cung cấp số lượng read gán cho từng gene trong từng sample | Gene `ENSG...` có 623 reads ở sample A1 |
| Metadata / Sample info | Hàng là sample; cột là thuộc tính mẫu | Mô tả điều kiện thực nghiệm, replicate, treatment, control/treatment group, cell line | `GSM...`, sample A1, BCC9, control/treatment, replicate |
| Gene annotation | Hàng là gene ID; cột là symbol/name/description/pathway | Ánh xạ ID kỹ thuật sang tên gene và ý nghĩa sinh học | `STRING ID`, `symbol`, `gene name`, chức năng |

**Điểm quan trọng từ transcript:**

- Count matrix cho biết "đếm được bao nhiêu read", nhưng chưa đủ để kết luận gene nào khác biệt sinh học.
- Metadata quyết định phép so sánh: sample nào thuộc control, sample nào thuộc treatment, replicate nào là biological/technical.
- Gene annotation giúp diễn giải kết quả DE: gene lên/xuống là gene nào, thuộc chức năng/con đường nào.

### 2. Vì sao không so sánh count thô trực tiếp?

Một câu hỏi phổ biến là: đã có count matrix thì có thể tính p-value/DEG trực tiếp không? Câu trả lời là không nên, vì count thô chịu ảnh hưởng mạnh của library size và các biến thiên kỹ thuật.

**Ví dụ trực quan "hai thùng đậu" (library size bias):**

- Có hai thùng đậu với 4 loại đậu A, B, C, D, tỷ lệ thật trong mỗi thùng được trộn đều.
- Ông Bụt múc một muỗng lớn, Tấm múc một muỗng nhỏ. Tổng số đậu đếm được của ông Bụt lớn hơn Tấm ở hầu hết loại đậu.
- Nếu chỉ nhìn số đếm thô, có thể kết luận sai rằng mọi loại đậu ở thùng ông Bụt đều nhiều hơn.
- Khi quy về tỷ lệ/tỷ số theo cùng thang đo, mới phát hiện chỉ loại đậu D mới thực sự nhiều hơn ở thùng ông Bụt.

**Ánh xạ sang RNA-seq:**

| Trong ví dụ đậu | Trong RNA-seq |
|---|---|
| Thùng đậu | Mẫu sinh học/điều kiện |
| Loại đậu A/B/C/D | Gene A/B/C/D |
| Muỗng lớn/muỗng nhỏ | Library size/sequencing depth khác nhau |
| Đếm thô | Raw count trong count matrix |
| Chuẩn hóa theo tỷ lệ | Normalization bằng size factor/DESeq2 |

**Kết luận:** Sự khác biệt count thô có thể chỉ là khác biệt kỹ thuật (sequencing depth/library size), không phải khác biệt biểu hiện sinh học thật. Nếu bỏ qua bước chuẩn hóa, downstream analysis như DEG, pathway enrichment có thể bị false positive/false negative.

### 3. Vì sao chọn DESeq2?

DESeq2 được chọn vì nó giải quyết trực tiếp bài toán so sánh biểu hiện gene giữa các điều kiện từ count matrix, có xử lý chuẩn hóa, overdispersion, kiểm định thống kê và hiệu chỉnh multiple testing.

| Công cụ/chỉ số | Mục đích chính | Phù hợp khi nào | Ghi chú |
|---|---|---|---|
| TPM / FPKM / RPKM | Chuẩn hóa theo library size và/hoặc gene length | So sánh tương đối trong một số ngữ cảnh mô tả; không phải mô hình DE count thô | Trong transcript: hữu ích cho so sánh gene trong cùng mẫu/nhóm mẫu theo độ dài transcript; không thay thế DESeq2 cho DE. |
| DESeq2 | Differential Expression từ raw count | So sánh gene giữa điều kiện/nhóm với replicate | Mô hình Negative Binomial, size factor, dispersion shrinkage, Wald test, BH-FDR. |
| edgeR | Differential Expression từ raw count | Tương tự DESeq2, phổ biến trong RNA-seq | Cùng họ công cụ NB-based; transcript nêu edgeR/DESeq2 thường cluster gần nhau trong benchmark. |
| limma-voom | DE cho RNA-seq sau biến đổi | Một số pipeline dùng voom + limma | Không được demo chi tiết trong buổi này. |

**Nhận định từ transcript:** TPM/FPKM/RPKM giải quyết một lớp bài toán khác (đặc biệt liên quan độ dài transcript/gene khi so sánh trong mẫu), còn DESeq2 giải quyết bài toán so sánh gene giữa các sample/condition với hiện tượng library size bias và biến thiên sinh học.

### 4. Workflow 6 bước của DESeq2

```text
Raw count matrix
      │
      ▼
1. Input: count matrix + metadata/sample info + design
      │
      ▼
2. Normalization: geometric mean, ratio, size factor
      │
      ▼
3. Dispersion estimation: gene-wise, trend, shrinkage (MAP/empirical Bayes)
      │
      ▼
4. Model fitting / log2FoldChange: Negative Binomial GLM, baseline comparison
      │
      ▼
5. Statistical test: Wald test, p-value
      │
      ▼
6. Multiple testing correction: Benjamini-Hochberg / padj (FDR)
      │
      ▼
DEG table + Volcano Plot + Heatmap
```

### 5. Normalization trong DESeq2: geometric mean, ratio, size factor

DESeq2 không dùng trung bình cộng đơn giản để tìm "trung tâm" vì count RNA-seq thường có outlier và library size bias. Thay vào đó, nó dùng geometric mean và ratio.

**Trực giác thuật toán (theo ví dụ trong transcript):**

1. Với mỗi gene, lấy geometric mean của count qua các sample: `GM_gene = (count_sample1 * count_sample2 * ... )^(1/n)`.
2. Với mỗi sample và mỗi gene, tính ratio: `ratio = count_gene_sample / GM_gene`.
3. Với mỗi sample, lấy median của các ratio (bỏ gene có GM bằng 0 hoặc ratio không ổn định) làm `size factor`.
4. Chuẩn hóa count: `normalized_count = raw_count / size_factor`.

**Vì sao dùng geometric mean thay vì arithmetic mean?**

- Trung bình cộng dễ bị kéo lệch bởi gene có count rất lớn/outlier.
- Trung bình nhân phản ánh điểm tham chiếu ổn định hơn trên dữ liệu nhân/tỷ lệ.

**Bảng minh họa ý tưởng (đơn giản hóa từ transcript):**

| Gene | Sample 1 (raw) | Sample 2 (raw) | Nhận xét thô | Sau chuẩn hóa/đánh giá tỷ lệ |
|---:|---:|---:|---|---|
| A | 100 | 200 | Sample 2 cao gấp 2 | Có thể do library size |
| B | 1000 | 2000 | Sample 2 cao gấp 2 | Có thể do library size |
| C | 500 | 1000 | Sample 2 cao gấp 2 | Có thể do library size |
| D | 300 | 3000 | Sample 2 cao gấp 10 | Khác biệt nổi bật hơn, cần đánh giá sinh học |

### 6. Biological replicate, technical replicate và biến thiên dữ liệu

| Tiêu chí | Biological replicate | Technical replicate |
|---|---|---|
| Định nghĩa | Lặp lại trên các cá thể/mẫu sinh học độc lập trong cùng điều kiện | Lặp lại thao tác đo/giải trình tự trên cùng một mẫu |
| Ví dụ | 3 con chuột khác nhau cùng điều kiện control | 1 mẫu máu/1 ống RNA tách chiết, chia aliquot chạy sequencing nhiều lần |
| Biến thiên phản ánh | Biến thiên sinh học + kỹ thuật | Chủ yếu biến thiên kỹ thuật |
| Ý nghĩa trong DESeq2 | Rất quan trọng để ước lượng dispersion sinh học | Hữu ích nhưng không thay thế biological replicate |

**Ý chính từ transcript:** Trong thực tế bulk RNA-seq, cùng điều kiện nhưng các cá thể khác nhau vẫn có khác biệt sinh học tự nhiên (trạng thái, cân nặng, sức khỏe, phản ứng...), nên count không ổn định như technical replicate thuần túy.

### 7. Poisson, overdispersion và Negative Binomial

**Poisson:**

- Phù hợp với dữ liệu đếm khi các sự kiện xảy ra độc lập và tốc độ trung bình ổn định.
- Giả định quan trọng: `mean = variance`.
- Có thể gần đúng trong trường hợp technical replicate thuần túy (cùng một mẫu, đo lặp lại nhiều lần).

**Overdispersion trong RNA-seq:**

- Khi có biological replicate, variance thường lớn hơn mean: `variance > mean`.
- Nguyên nhân: biến thiên sinh học giữa mẫu/cá thể + biến thiên kỹ thuật.
- Nếu dùng Poisson trong tình huống này, mô hình sẽ đánh giá thấp biến thiên và có thể tạo false positive.

**Negative Binomial trong DESeq2:**

- DESeq2 dùng mô hình Negative Binomial: `Var(K) = mu + alpha * mu^2`.
- `mu`: mean/giá trị kỳ vọng của count.
- `alpha`: hệ số dispersion, mô tả mức dao động thêm ngoài Poisson.
- Khi `alpha -> 0`, mô hình tiến gần Poisson.

**Ví dụ trực giác từ transcript:**

| Gene | Replicate counts | Mean | SD/Variance | Nhận xét |
|---|---|---:|---:|---|
| Gene A | 90, 100, 110 | 100 | SD nhỏ | Dao động thấp, ước lượng ổn định hơn |
| Gene B | 50, 100, 150 | 100 | SD lớn | Cùng mean nhưng dao động lớn, ít tin cậy hơn |

Hai gene có thể có cùng mean nhưng dispersion khác nhau. DESeq2 cần ước lượng dispersion để đánh giá độ tin cậy khi kiểm định DE.

### 8. Dispersion estimation và shrinkage

DESeq2 ước lượng dispersion cho từng gene, nhưng với số replicate hạn chế, ước lượng gene-wise có thể nhiễu. Vì vậy DESeq2 dùng thông tin từ toàn bộ gene để ổn định ước lượng.

**Các ý tưởng chính:**

- **Gene-wise dispersion:** ước lượng alpha riêng cho từng gene dựa trên replicate của gene đó.
- **Trend/mean-dispersion curve:** các gene có mean tương tự thường có xu hướng dispersion tương tự; DESeq2 fit một đường xu hướng chung.
- **Shrinkage/Empirical Bayes (MAP):** kéo dispersion gene-wise quá cực đoan về gần đường xu hướng, tránh overfit/noise do ít replicate.
- Gene có count thấp thường có dispersion biến thiên mạnh hơn; gene count cao thường ổn định hơn.

**Trực giác từ transcript:** Nếu một gene có mean ~100 nhưng dispersion ước lượng cá biệt quá cao so với trend chung của các gene mean ~100, DESeq2 có thể shrink về gần trend để có ước lượng hợp lý hơn, trừ khi dữ liệu đủ mạnh cho thấy gene đó thực sự dao động lớn.

### 9. Design, baseline, log2FoldChange và Wald test

**Design/baseline:**

- DESeq2 cần biết biến so sánh trong metadata, ví dụ `design = ~ group`.
- Trong demo, group có các mức như `PCC`, `PCC_BC9`, `PCC_AGR`... và baseline được đặt về control (ví dụ `PCC`).
- Mô hình dùng design matrix để so sánh từng nhóm với baseline hoặc theo contrast được chọn.

**log2FoldChange:**

- `log2FC = log2(expression_group / expression_baseline)` (trực giác).
- `log2FC > 0`: gene up-regulated ở nhóm so sánh so với baseline.
- `log2FC < 0`: gene down-regulated.
- `log2FC = 1` tương đương fold change ~2 lần.

**Wald test:**

- Kiểm định giả thuyết log2FC có khác 0 hay không.
- Kết quả cho `stat`, `pvalue`.
- Cần kết hợp với standard error: log2FC lớn nhưng SE lớn/không ổn định thì độ tin cậy giảm.

### 10. Multiple testing và hiệu chỉnh FDR bằng Benjamini-Hochberg

Trong RNA-seq, ta kiểm định hàng nghìn đến hàng chục nghìn gene cùng lúc. Nếu dùng ngưỡng p-value 0.05 trực tiếp cho từng gene, sẽ có nhiều false positive do ngẫu nhiên.

**Ví dụ trực giác:** Với 20,000 gene và không có DEG thật, ngưỡng 0.05 vẫn có thể tạo ~1,000 gene "significant" ngẫu nhiên.

**Benjamini-Hochberg (BH):**

- Sắp xếp p-value từ nhỏ đến lớn.
- Điều chỉnh p-value theo rank để kiểm soát FDR.
- Giá trị sau hiệu chỉnh là `padj`/FDR-adjusted p-value.
- Gene thường được gọi là DEG khi thỏa `padj < 0.05` và `|log2FC| >= threshold` (tùy nghiên cứu).

### 11. Volcano Plot và Heatmap

| Biểu đồ | Trục/dữ liệu | Dùng để làm gì | Cách đọc nhanh |
|---|---|---|---|
| Volcano Plot | X: `log2FoldChange`; Y: `-log10(pvalue/padj)` | Xem đồng thời mức thay đổi và mức ý nghĩa thống kê của gene | Điểm xa hai bên và cao phía trên thường là DEG nổi bật |
| Dispersion Plot | X: mean of normalized counts; Y: dispersion | QC/hiểu ước lượng dispersion và shrinkage của DESeq2 | Gene-wise estimate, fitted trend, final/shrunk estimate |
| Heatmap | Hàng: gene; cột: sample; màu: biểu hiện đã chuẩn hóa/scaled | Xem pattern biểu hiện của DEG giữa nhóm | Cụm sample/gene có pattern tương tự; phân tách control/treatment |

**Ngưỡng minh họa trong transcript:**

- `padj < 0.05` (đường ngang theo `-log10(padj)`).
- `|log2FC| >= 1` (hai đường dọc).
- Gene nằm ngoài vùng cắt và có ý nghĩa: bên phải là up-regulated, bên trái là down-regulated.

## III. Thực hành & Workflow mẫu (Hands-on Practice / Pipeline Workflow)

### 1. Chuẩn bị dữ liệu đầu vào

Trong demo, giảng viên sử dụng ba file: count matrix, metadata/sample info, và annotation. Cấu trúc thư mục dự án được gợi ý theo dạng project R/RStudio.

```text
project/
├── input/
│   ├── count_matrix.csv
│   ├── sample_info.csv
│   └── annotation.csv
├── scripts/
│   └── deseq2_volcano_heatmap.R
├── results/
│   ├── deseq2_results.csv
│   ├── volcano_plot.png
│   └── heatmap.png
└── README.md
```

### 2. Cài đặt package cần thiết

```r
# Cài đặt Bioconductor (chạy 1 lần nếu chưa có)
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install(c("DESeq2"))
install.packages(c("ggplot2", "pheatmap", "dplyr", "tibble"))
```

### 3. Đọc dữ liệu và thiết lập factor/baseline

```r
library(DESeq2)
library(ggplot2)
library(pheatmap)
library(dplyr)
library(tibble)

# Đặt working directory về thư mục project
# setwd("/path/to/project")

count_mat <- read.csv("input/count_matrix.csv", row.names = 1, check.names = FALSE)
sample_info <- read.csv("input/sample_info.csv", row.names = 1, check.names = FALSE)

# Kiểm tra sample name khớp giữa count matrix và metadata
all(colnames(count_mat) == rownames(sample_info))

# Tạo group/factor và đặt baseline (reference)
sample_info$group <- factor(sample_info$group)
sample_info$group <- relevel(sample_info$group, ref = "PCC")
```

### 4. Tạo đối tượng DESeqDataSet và lọc gene count thấp

```r
dds <- DESeqDataSetFromMatrix(
  countData = round(as.matrix(count_mat)),
  colData = sample_info,
  design = ~ group
)

# Lọc gene có count thấp: ví dụ giữ gene có >= 10 count ở ít nhất 3 sample
keep <- rowSums(counts(dds) >= 10) >= 3
dds <- dds[keep, ]

dds
```

**Lý do lọc:** Gene có count quá thấp thường nhiều nhiễu, tốn tài nguyên tính toán và ít thông tin cho kiểm định DE.

### 5. Chạy DESeq2 và lấy kết quả

```r
dds <- DESeq(dds)

# Danh sách các coefficient/contrast có thể có
resultsNames(dds)

# Lấy kết quả so sánh cụ thể, ví dụ PCC_BC9 vs PCC
res <- results(dds, contrast = c("group", "PCC_BC9", "PCC"))
res_df <- as.data.frame(res) %>%
  rownames_to_column("gene_id") %>%
  arrange(padj)

write.csv(res_df, "results/deseq2_PCC_BC9_vs_PCC.csv", row.names = FALSE)
```

### 6. Vẽ dispersion plot

```r
png("results/dispersion_plot.png", width = 1600, height = 1200, res = 200)
plotDispEsts(dds)
dev.off()
```

**Cách đọc:** Các chấm đen là gene-wise dispersion; đường đỏ là fitted trend; chấm xanh là final/shrunk dispersion. Gene count thấp thường phân tán mạnh hơn; shrinkage giúp ổn định ước lượng.

### 7. Vẽ Volcano Plot

```r
vol_df <- res_df %>%
  mutate(
    neg_log10_padj = -log10(padj),
    status = case_when(
      !is.na(padj) & padj < 0.05 & log2FoldChange >= 1 ~ "Up",
      !is.na(padj) & padj < 0.05 & log2FoldChange <= -1 ~ "Down",
      TRUE ~ "Not significant"
    )
  )

p <- ggplot(vol_df, aes(x = log2FoldChange, y = neg_log10_padj, color = status)) +
  geom_point(alpha = 0.6, size = 1.2) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  scale_color_manual(values = c("Up" = "red", "Down" = "blue", "Not significant" = "grey70")) +
  labs(
    title = "Volcano Plot: PCC_BC9 vs PCC",
    x = "log2FoldChange",
    y = "-log10(padj)",
    color = "Status"
  ) +
  theme_bw()

ggsave("results/volcano_plot.png", p, width = 8, height = 6, dpi = 200)
```

### 8. Vẽ Heatmap cho DEG

```r
sig_genes <- vol_df %>%
  filter(status %in% c("Up", "Down"), !is.na(padj)) %>%
  arrange(padj) %>%
  slice_head(n = 50) %>%
  pull(gene_id)

vsd <- vst(dds, blind = FALSE)
mat <- assay(vsd)[sig_genes, ]
mat_scaled <- t(scale(t(mat)))

png("results/heatmap_deg.png", width = 1800, height = 2200, res = 200)
pheatmap(
  mat_scaled,
  annotation_col = as.data.frame(colData(dds)[, "group", drop = FALSE]),
  show_rownames = TRUE,
  show_colnames = TRUE,
  cluster_rows = TRUE,
  cluster_cols = TRUE
)
dev.off()
```

### 9. Các lỗi/thực hành cần tránh

- **Không dùng raw count chưa chuẩn hóa để kết luận DEG.** Library size bias có thể tạo khác biệt giả.
- **Không nhầm technical replicate với biological replicate.** DESeq2 cần biến thiên sinh học thật để ước lượng dispersion đáng tin cậy.
- **Không bỏ qua baseline/reference level.** Sai baseline sẽ đảo hoặc làm sai ý nghĩa log2FC.
- **Không lọc theo p-value thô khi test hàng nghìn gene.** Cần dùng `padj`/FDR.
- **Không diễn giải Volcano Plot chỉ bằng log2FC.** Gene có log2FC lớn nhưng padj kém có thể không đáng tin cậy.
- **Không xem Heatmap là bằng chứng nhân quả.** Heatmap cho thấy pattern biểu hiện, cần kết hợp thiết kế thí nghiệm và phân tích downstream.

## IV. Tổng hợp Hỏi - Đáp trong lớp (Q&A Session)

**Q1. Có thể dùng trực tiếp count matrix để tính p-value và kết luận gene up/down không?**
- **A:** Không nên. Count thô chịu ảnh hưởng library size/sequencing depth và bias kỹ thuật. Cần chuẩn hóa (ví dụ size factor trong DESeq2) trước khi kiểm định DE.

**Q2. Vì sao hai sample có tổng count khác nhau nhưng chưa chắc gene đó khác biệt sinh học?**
- **A:** Có thể do hiện tượng library size bias/composition bias. Ví dụ "thùng đậu/muỗng lớn-muỗng nhỏ" cho thấy số đếm thô lớn hơn chưa chắc tỷ lệ thật lớn hơn.

**Q3. TPM/FPKM/RPKM khác gì DESeq2? Khi nào dùng?**
- **A:** TPM/FPKM/RPKM là các cách chuẩn hóa/định lượng thường liên quan library size và độ dài transcript/gene, hữu ích cho một số so sánh mô tả. DESeq2 dùng raw count và mô hình Negative Binomial để kiểm định DE giữa điều kiện, có dispersion estimation và FDR correction.

**Q4. Biological replicate và technical replicate khác nhau thế nào?**
- **A:** Biological replicate là lặp lại trên mẫu/cá thể sinh học độc lập trong cùng điều kiện; technical replicate là lặp lại kỹ thuật trên cùng mẫu. DESeq2 cần biological replicate để nắm bắt biến thiên sinh học thật.

**Q5. Vì sao dữ liệu RNA-seq thường không theo phân phối Poisson?**
- **A:** Poisson giả định mean = variance, thường phù hợp hơn với technical replicate. Với biological replicate, variance thường lớn hơn mean do biến thiên sinh học và kỹ thuật, gọi là overdispersion.

**Q6. Negative Binomial giải quyết vấn đề gì?**
- **A:** Negative Binomial thêm tham số dispersion `alpha`, mô hình hóa variance lớn hơn mean: `Var = mu + alpha * mu^2`. Khi `alpha` tiến về 0, mô hình gần Poisson.

**Q7. Dispersion shrinkage/MAP trong DESeq2 có ý nghĩa gì?**
- **A:** Với ít replicate, dispersion gene-wise có thể nhiễu. DESeq2 dùng xu hướng dispersion theo mean của toàn bộ gene để kéo các ước lượng cực đoan về mức hợp lý hơn, giúp kiểm định ổn định hơn.

**Q8. Tại sao cần hiệu chỉnh p-value bằng Benjamini-Hochberg/FDR?**
- **A:** Vì kiểm định hàng nghìn gene cùng lúc làm tăng false positive. BH điều chỉnh p-value theo rank để kiểm soát False Discovery Rate, tạo ra `padj`.

**Q9. Có thể dùng DESeq2 cho single-cell RNA-seq giống bulk RNA-seq không?**
- **A:** Không nên dùng trực tiếp như nhau. Trong transcript có thảo luận: các công cụ/mô hình single-cell có đặc thù riêng (dropout, sparsity, cấu trúc dữ liệu khác). Cần dùng pipeline/công cụ phù hợp với single-cell.

**Q10. Volcano Plot và Heatmap cho biết điều gì?**
- **A:** Volcano Plot cho thấy gene nào up/down và mức ý nghĩa thống kê (log2FC và -log10(padj)). Heatmap cho thấy pattern biểu hiện của các DEG qua mẫu/nhóm. Hai biểu đồ này giúp trực quan hóa xu hướng, không thay thế diễn giải sinh học và kiểm chứng downstream.

## V. Tổng kết cốt lõi & Quy tắc thực hành (Key Takeaways)

1. **Không kết luận DE từ raw count.** Luôn kiểm tra library size bias và chuẩn hóa bằng size factor/DESeq2 trước khi kiểm định.
2. **Ba file đầu vào phải khớp nhau:** count matrix, metadata/sample info, gene annotation. Sai metadata hoặc sai baseline sẽ làm sai toàn bộ phép so sánh.
3. **Biological replicate là nền tảng của DE đáng tin cậy.** Technical replicate không thay thế biến thiên sinh học giữa các mẫu độc lập.
4. **RNA-seq count thường overdispersed.** Mô hình Negative Binomial của DESeq2 phù hợp hơn Poisson trong đa số bài toán bulk RNA-seq có replicate sinh học.
5. **Đọc kết quả DESeq2 bằng cả log2FC và padj.** Không dùng p-value thô khi test nhiều gene; cần FDR/Benjamini-Hochberg.
6. **Volcano Plot và Heatmap là công cụ trực quan hóa, không phải kết luận cuối.** Sau DEG cần diễn giải gene, pathway/function enrichment và bối cảnh sinh học của thí nghiệm.

> [!NOTE]
> **Disclaimer:** Tài liệu học tập này được tổng hợp và biên soạn bởi Antigravity dựa trên nội dung transcript của khóa học. Tài liệu phục vụ mục đích học tập và tham khảo.
> Nếu còn thiếu xót, xin anh/chị vui lòng **comment** tại tab **[Issue](https://github.com/luuloi/Fighting_Cancer_with_Transcriptomics/issues)** trong Github. Xin chân thành cảm ơn.
