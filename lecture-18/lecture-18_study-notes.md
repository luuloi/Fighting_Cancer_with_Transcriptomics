# FCWT 2026 — Lecture 18: Single-Cell Technology, Flow Sorting & Upstream Cell Ranger Pipeline

- **Khóa học:** From Bulk & scRNA-seq to Spatial Transcriptomics for Fighting Cancer 2026
- **Buổi học:** Lecture 18 — Kỹ thuật single cell (wet lab) & upstream Cell Ranger (Module III: Introduction to Single-cell RNA-seq)
- **Ngày:** 20/12/2026
- **Giảng viên:** Dr. Lợi (phần lý thuyết) & Anh Đức (phần thực hành Cell Ranger - phụ trách 4 bài single cell)
- **Link bài giảng (YouTube):** [Single-Cell Technology, Flow Sorting & Upstream Cell Ranger Pipeline](https://www.youtube.com/live/KcwCwFPo0qI)
- **Transcript gốc:** [`FCWT_2026_L18 Single-Cell Technology, Flow Sorting & Upstream Cell Ranger Pipeline.txt`](../_transcripts/FCWT_2026_L18%20Single-Cell%20Technology,%20Flow%20Sorting%20%26%20Upstream%20Cell%20Ranger%20Pipeline.txt)
- **Lecture slides:** [`Single_Cell_Transcriptomics.pdf`](./Single_Cell_Transcriptomics.pdf) — slide gốc của Friederike Dündar (Applied Bioinformatics Core, Weill Cornell Medicine, 17/03/2020), được Dr. Lợi chọn vì vẫn đầy đủ và phù hợp hướng ứng dụng/phân tích thay vì đào sâu thuật toán.

---

## Bảng tra cứu thuật ngữ chuyên ngành (Glossary)

| Thuật ngữ tiếng Anh | Ý nghĩa / Định nghĩa |
|---|---|
| Bulk RNA-seq | Trình tự RNA của cả mẫu mô/máu: mỗi gen cho một giá trị trung bình của tất cả tế bào trong mẫu |
| scRNA-seq (single-cell RNA-seq) | Trình tự transcriptome của từng tế bào đơn; cho ma trận gen × cell thay vì gen × mẫu |
| Count matrix | Ma trận biểu hiện gen; với bulk là gen × mẫu, với single cell là gen × cell (barcode) |
| Cell barcode | Trình tự 16 nt trên bead của 10x, đặc trưng cho một tế bào/giọt dầu; gom mọi read cùng barcode về một cell |
| UMI (Unique Molecular Identifier) | Trình tự 10 nt đặc trưng cho một transcript riêng lẻ; dùng để khử khuếch đại PCR khi đếm |
| Bead (hydrogel bead) | Hạt gel trong giọt dầu, mang đầy đủ barcode: poly(dT), cell barcode, UMI, adapter Illumina |
| GEM (Gel-in-Emulsion) | Giọt dầu chứa một tế bào + một bead + dung dịch lysis/RT; đơn vị phản ứng của 10x/inDrop |
| Droplet-based sequencing | Phương pháp bao gói tế bào vào giọt dầu (10x Chromium, inDrop); thông lượng cao, đếm đầu 3' |
| Microfluidics | Kỹ thuật dòng chảy vi mô tạo giọt dầu và đưa tế bào qua ống nhỏ từng cell một |
| FACS (Fluorescence-Activated Cell Sorting) | Sọt tế bào bằng tia laser theo màu marker nhuộm; độ tinh khiết cao, throughput thấp |
| FISH (Fluorescence in situ hybridization) | Lai probe phát quang với mRNA trên tiêu bản mô, quan sát bằng kính hiển vi |
| Mass cytometry | Sọt/đo tế bào bằng nguyên tố kim loại nặng đánh dấu antibody; đo được hàng chục marker, cả triệu cell |
| Smart-seq2 | Phương pháp manual isolation: chọn từng tế bào, tổng hợp cDNA full-length, độ phủ sâu, ít cell (~10²) |
| CEL-seq2 | Phương pháp manual tương tự Smart-seq2, bắt gen yếu tốt, đa dạng gen cao |
| 10x Chromium | Nền tảng droplet thương mại của 10x Genomics; 10³–10⁴ cell, đếm đầu 3' |
| inDrop | Nền tảng droplet học thuật, cấu trúc barcode tương tự 10x |
| TSO (Template Switch Oligo) | Oligo dùng trong second-strand synthesis của Smart-seq2, lai với vùng CCC thêm vào bởi RT |
| Full-length transcript | Trình tự bao phủ toàn bộ chiều dài transcript; chỉ Smart-seq/CEL-seq2 mới có khi giải |
| 3' end counting | Chỉ giải ~đầu 3' của transcript (nơi polyA lai với polyT); đặc trưng của 10x/inDrop |
| Strand specificity | Thông tin chiều sợi của transcript; được giữ lại cả ở droplet-based nhờ cấu trúc thư viện |
| Sensitivity vs quantity | Trade-off: độ phủ sâu/ít cell (nhạy) hay nhiều cell/độ phủ thấp (số lượng) |
| Throughput | Số cell xử lý được một lần; multiplexing ~vài trăm, fluidics ~1.000, nanodroplet/picowell 10⁴–10⁵, in situ barcoding ~10⁵ |
| Multiplexing | Gộp nhiều cell/mẫu vào chung một phản ứng rồi tách bằng barcode |
| Nanodroplet / picowell | Giọt dầu nano / giếng picolit; cho phép phản ứng song song 10.000+ cell |
| In situ barcoding | Gắn barcode ngay tại vị trí tế bào trong mô; thông lượng ~100.000 cell, giữ không gian |
| Atlas | Danh mục các loại tế bào của một cơ quan/mô (não, gan, tụy...); xây bằng single cell |
| Clonotyping | Phân loại clone của T/B cell từ trình tự receptor; phân biệt nhiều trạng thái hoạt hóa |
| CNV (Copy Number Variation) | Bất thường số lượng copy nhiễm sắc thể; từ scRNA-seq suy ra được trạng thái aneuploid của tế bào ung thư |
| Cell–cell interaction | Phân tích tương tác giữa các tế bào đơn trong mẫu (ligand–receptor) |
| Trajectory inference / pseudotime | Sắp xếp tế bào theo tiến trình phát triển dựa trên biểu hiện gen tăng/giảm dần |
| RNA velocity | Suy luận tốc độ thay đổi của mRNA dựa trên cân bằng spliced/unspliced |
| Aneuploid | Tế bào bất thường số nhiễm sắc thể (thường gặp ở tế bào ung thư) |
| Cell Ranger | Bộ phần mềm phân tích chuẩn của 10x Genomics: FASTQ → count matrix, kèm QC và visualize |
| cellranger count | Lệnh chính của Cell Ranger: map FASTQ lên reference, gom theo cell barcode/UMI, xuất ma trận đếm |
| FASTQ R1/R2/I2 | Ba file của một mẫu 10x: R1 = cell barcode + UMI (26 bp), R2 = trình tự transcript (50–90 bp), I2 = index (8–10 bp) |
| fastq-dump | Tool của SRA Toolkit tách/giải nén file FASTQ từ SRA, có cờ split-3 để tách R1/R2/I2 |
| SRA Toolkit | Bộ tool NCBI tải và xử lý dữ liệu trình tự từ DB SRA |
| Reference genome | Genome tham chiếu (human từ 10x, ~30–32 GB) để map read và tạo index |
| --localcores / --localmem | Cờ cellranger cấp số nhân CPU và RAM GB cho một lần chạy |
| --nosecondary | Bỏ bước phân tích phụ (t-SNE sơ bộ) của cellranger count, chỉ trả ma trận |
| filtered_feature_bc_matrix | Ba file output chính của cellranger count: matrix.h5, features.h5, barcodes.tsv.gz |
| web_summary.html | Trang tổng quan output của cellranger count: số cell, median UMI, độ bão hòa, cluster |
| Batch effect | Nhiễu kỹ thuật giữa các lô chạy khác nhau (phiên bản/tool/setting khác nhau), khó khử khi ghép dataset |

---

## I. Tổng quan bài học (Overview & Objectives)

- **Phạm vi:** Buổi học mở Module III — Introduction to Single-cell RNA-seq. Phần lý thuyết (Dr. Lợi) đi qua phần 1 (why single cell), phần 2 (how to sequence the single-cell transcriptome) và một ít của phần 3 (processing overview) theo slide Dündar 2020; phần thực hành (Đức) Cover bước upstream: cài Cell Ranger, tải FASTQ/reference genome, chạy `cellranger count`.
- **Kiến thức nền:** Đã học xong Module I (batch script, R plotting) và Module II (bulk RNA-seq: count matrix gen × mẫu, normalization, DEG). Slide gốc là bài giảng Single Cell Transcriptomics của Friederike Dündar (ABC, Weill Cornell Medicine, 2020).
- **Mục tiêu buổi học:** (1) hiểu vì sao bulk RNA-seq không đủ và phải đo từng tế bào đơn; (2) nắm các kỹ thuật wet lab: manual isolation vs droplet-based, trade-off sensitivity/quantity, cấu trúc barcode/UMI; (3) cài và chạy được Cell Ranger từ file FASTQ công khai để sinh count matrix.
- **Lộ trình module (Dr. Lợi công bố đầu buổi):** ngoài phân tích biểu hiện, sẽ học thêm suy luận CNV (tế bào ung thư aneuploid về số nhiễm sắc thể), cell–cell interaction, trajectory/pseudotime và RNA velocity; trọng tâm nghiêng về ung thư nhưng không chỉ riêng ung thư (nhiều phần về miễn dịch).
- **Tài nguyên:** slide [`Single_Cell_Transcriptomics.pdf`](./Single_Cell_Transcriptomics.pdf); notebook Google Colab và file Jupyter gửi qua nhóm Zalo (link Colab chỉ sống 24 giờ); dataset là một mẫu của bài báo mà anh Đức phụ trách, dùng để reproduce các kết quả QC về sau.

---

## II. Nội dung lý thuyết & Kỹ thuật chi tiết (Detailed Technical Content)

### 1. Why measure single cells? — hạn chế của bulk RNA-seq

- Bulk RNA-seq giải "một cục" mô hoặc mẫu máu và trả về ma trận gen × mẫu, mỗi ô là **giá trị trung bình** biểu hiện của tất cả cell trong mẫu (~200 USD/mẫu, có thể hơn kém tùy loại mẫu).
- **Mô vốn lẫn nhiều loại tế bào:** ví dụ mô mỡ có adipocyte, fibroblast, epithelium, tuyến nước bọt, mạch máu, hạch thần kinh, lymphocyte, macrophage, stem cell...; mẫu máu có hồng cầu, bạch cầu, macrophage, lymphocyte. Ly giải tách bạch từng loại rất tốn công và vẫn mất bản chất thật của mô.
- **Cùng một loại tế bào vẫn không đồng nhất:** cell cycle khác pha (G1/G2/M...), tuổi khác nhau, vùng bị stress hoặc môi trường kích thích khác nhau cho trạng thái khác nhau. Ví dụ GAPDH (housekeeping gene) đo trên từng cell: cell 1 gần như không biểu hiện, cell 2 ít, cell 3 nhiều — giá trị trung bình không đặc trưng cho bất kỳ cell nào.
- **Phiên mã là quá trình stochastic, bursting:** một gen không biểu hiện đều mà "burst" — có lúc lên rất cao rồi tắt; phân bố không theo normal distribution mà kiểu hai trạng thái (hoặc burst mạnh hoặc gần như không). Giá trị trung bình của cả triệu cell không phản ánh hành vi của từng cell đơn.
- **Ứng dụng thực tế của single cell (tổng hợp tới 2020):** nghiên cứu quá trình phát triển phôi (số phôi đưa đi rất ít, 3–5 phôi); xây cell type atlas cho cơ quan (não, gan, tụy, phổi, retina...); nghiên cứu hệ miễn dịch với clonotyping, phân biệt trạng thái T/B cell (exhausted, activated, khỏe mạnh...); nghiên cứu ung thư — phân biệt tế bào ung thư với tế bào sinh lý, tế bào miễn dịch tấn công tế bào ung thư, vi môi trường khối u.

### 2. Kỹ thuật single cell truyền thống và giới hạn của nó

| Phương pháp | Cách đo | Số cell | Số marker/gen | Hạn chế |
|---|---|---|---|---|
| FACS (flow cytometry) | Tia laser đọc màu marker, sọt vào eppendorf | ~300–1.000 | tới 17 màu | màu hạn chế, tốn công sọt |
| Kính hiển vi / FISH | Lai probe phát quang, chụp hình | vài vị trí quan sát | ít màu, khó phân biệt sắc độ | cảm tính, không định lượng toàn transcriptome |
| Mass cytometry | Nguyên tố kim loại nặng trên antibody | cả triệu cell | tới ~40 | chỉ protein, đắt |
| qPCR | Định lượng từng gen | — | 10–30 gen | chỉ biết trước gen |
| scRNA-seq | Trình tự toàn transcriptome | 10³–10⁴ | 3.000–5.000 gen/cell (tùy độ phủ) | cần kỹ thuật cao, đắt |

- Ví dụ thực tế lab: fibroblast phân cổ điển thành 3 loại (alveolar, adventitial, myofibroblast) đã cần 16–17 marker, cộng myofibroblast subtype tới gần 60 marker — FISH/marker nhuộm không đủ màu, chỉ scRNA-seq mới phân loại sâu được.

### 3. Từ bulk sang single cell: ba thử thách kỹ thuật

1. **Tách cell tự động:** mẫu lỏng (máu) tách dễ; mẫu đặc (gan, tim, cơ) dính vào nhau — giải pháp là FACS (cũ) hoặc microfluidics (dòng chảy hiển vi, ống micro chỉ cho cell đủ nhỏ trôi qua; cell quá lớn thì tách nhân ra rồi cho nhân qua ống).
2. **Khuếch đại toàn transcriptome không chọn lọc:** đầu vào chuẩn cần 0.1–1 µg total RNA, nhưng mỗi cell chỉ có 0.1–50 pg mRNA — phải amplify không chọn lọc (PCR thường chỉ ~10 mồi, không đủ cho 3.000–5.000 gen).
3. **Xử lý song song:** làm đồng thời nhiều cell trong wells (<100 cell), microchambers (chip Fluidigm), nanochambers/droplet (10.000+ cell) thay vì từng cell một.

- **Lịch sử thông lượng:** multiplexing vài trăm cell → fluidics ~1.000 cell → nanodroplet/picowell 10⁴–10⁵ cell → in situ barcoding ~10⁵ cell. Smart-seq ra đời 2014 (vài trăm cell, full-length); 10x Genomics phải tới 2017 mới có kit thư viện high-throughput thương mại.

### 4. Trade-off sensitivity vs quantity

- Với tổng số read cố định: hoặc giải ít cell thật sâu (độ phủ sâu, full-length), hoặc giải nhiều cell ở độ phủ thấp. "Được cái này thì mất cái kia", muốn cả hai thì bỏ nhiều tiền.
- **Manual cell isolation (SMART-seq, CEL-seq2):** throughput thấp, tốn công và đắt (mỗi cell một thư viện riêng), 100 cell ⇒ 100K–4M read/cell; cho full-length transcript, bắt được cả gen yếu, đa dạng gen cao.
- **Droplet-based (inDrop, 10x Chromium):** tự động hóa được, 1.000–10.000+ cell, 20K–200K read/cell; thường chỉ đếm đầu 3' nhưng vẫn giữ thông tin strand.
- Cách chọn: chỉ cần biết gen có biểu hiện hay không + nhiều cell rẻ tiền → 10x; muốn xem exon nào, alternative splicing, full-length, tế bào hiếm (cần sọt tay, spike-in, độ phủ sâu) → Smart-seq; ngân sách quyết định ("liệu cơm gắp mắm"). 10x được dùng nhiều nhất nên dataset công khai nhiều nhất — học kỹ thuật nào có nhiều dataset để thực hành.

### 5. So sánh từng bước Smart-seq2 vs 10x Chromium

| Bước | Smart-seq2 | 10x Chromium |
|---|---|---|
| Cô lập cell | FACS hoặc microfluidics, chọn tay từng cell | Droplet: tế bào + bead vào giọt dầu |
| Second-strand synthesis (TSO) | Có (TSO lai vùng CCC do RT thêm vào) | Không |
| Full-length cDNA synthesis | Có | Có (nhưng lúc giải không full-length) |
| PCR mở rộng library | Có, từng cell | Có, gộp chung library nhiều cell nhờ UMI |
| Gene coverage khi giải | Full-length | Chỉ đầu 3' (polyA lai polyT) |
| Số cell | ~10² (trăm) | 10³–10⁴ (nghìn, atlas tới mười nghìn) |
| Strand specificity | Có | Có |

### 6. Cơ chế droplet-based sequencing (10x Chromium / inDrop)

- **Tạo GEM:** tế bào chạy qua dòng chảy gặp giọt dầu; mỗi giọt chứa một tế bào + một bead + dung dịch lysis/RT. Bead mang: oligo(dT) bắt polyA-mRNA, cell barcode (định danh cell), UMI (định danh transcript), adapter Illumina (R1: 10x barcode + UMI + polyT; R2: trình tự transcript; index B5/B7).
- **Lysis & RT:** lysis reagent phá màng tế bào cho mRNA thoát ra, polyA lai với polyT trên bead; ở 4°C có cDNA primer + cell lysis, tăng lên 50°C tổng hợp cDNA theo chiều 3'→ trên barcode.
- **PCR khuếch đại:** sau lai giữ mRNA, cắt phần thừa và đưa thư viện đi giải; nhiều giọt giống nhau được gộp chung library một lần vì có UMI.
- **Giải trình tự paired-end:** R1 chứa cell barcode + UMI (26 bp = 16 + 10), R2 chứa trình tự transcript (50–90 bp); cùng một mẫu phải match R1 với R2 mới biết read thuộc cell nào, transcript nào. Nhiều dataset public bị gộp hai file thành một (xem phần thực hành).
- **Đếm:** mọi read cùng cell barcode gom về một cell; mọi read cùng UMI là cùng một transcript → chỉ giữ một count, khử khuếch đại PCR.

### 7. Processing overview (phần slide còn lại, giới thiệu nhanh)

- Pipeline chuẩn: (1) lấy count matrix từ 2 file FASTQ/mẫu (CellRanger, STARsolo, scumi, scPipe, alevin, kallisto/bustools); (2) QC count matrix (số cell, độ phủ, gen contaminant, doublet); (3) normalization (khử khác biệt library size; scTransform cho droplet/UMI); (4) batch correction/integration (MNN, CCA/Seurat) khi ghép nhiều mẫu; (5) insight sinh học: feature selection (HVG), dimensionality reduction (PCA, UMAP, tSNE, diffusion maps), clustering (graph-based/Louvain), marker gene, trajectory inference (slingshot), multimodal. Chi tiết từng bước sẽ học ở các buổi sau.

---

## III. Thực hành & Workflow mẫu (Hands-on Practice / Pipeline Workflow)

### 1. Bối cảnh: Cell Ranger và workflow wet lab → dry lab

- Cell Ranger là bộ phân tích chuẩn của 10x Genomics: sắp xếp read lên reference genome, tạo count matrix, QC và visualize dữ liệu single cell. Workflow: mẫu → Chromium tạo thư viện → giải trình tự → file FASTQ (public dataset thường public FASTQ) → `cellranger count` → count matrix để phân tích.
- Công đoạn tạo FASTQ từ BCL trước đây dùng `mkfastq`, nay 10x chuyển sang `bcl-convert` (tối ưu hơn) — lý do ưu tiên dữ liệu có file FASTQ.
- Bốn phần workflow phân tích single cell (anh Đức phụ trách 4 bài): preprocessing (raw data → matrices) → QC, giảm chiều, chuẩn hóa, khử batch effect → clustering & chú giải cụm tế bào → phân tích chuyên sâu (pathway, so sánh tế bào u với tế bào cận u/bình thường). Buổi này cover bước đầu tiên: FASTQ → count matrix.
- Mỗi sample cần 2 file FASTQ: R1 (cell barcode + UMI) và R2 (trình tự mRNA); file index nếu có thì bỏ chung vào chạy, không có cũng không ảnh hưởng nhiều.

### 2. Cài đặt Cell Ranger — 4 bước

```bash
# 1. Tải về: vào trang 10x Genomics, bấm link software, nhập tên/đơn vị để nhận link tải
wget https://cf.10xgenomics.com/samples/cell/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz  # ví dụ
# (link thật lấy từ form trên trang 10x; copy lệnh tải về terminal)

# 2. Giải nén
tar -xzf cellranger-9.0.1.tar.gz   # phiên bản mới nhất update tháng 11

# 3. Tạo đường dẫn (PATH) để gọi ra dễ
export PATH=$PWD/cellranger-9.0.1:$PATH

# 4. Chạy thử với tài nguyên giới hạn (~5 phút)
cellranger count --id=test --sample=pbmc3k \
  --fastq=/data/pbmc3k_fastqs \
  --transcriptome=/data/reference \
  --localcores=4 --localmem=8
# Thành công khi cuối log hiện: "Pipeline completed successfully"
```

- `--localcores` là số nhân CPU cấp cho lần chạy, `--localmem` là số GB RAM; chạy trên máy cá nhân nên tắt các tab khác để tiết kiệm RAM.
- Google Colab free chỉ có 2 nhân CPU ảo và ~12 GB RAM, chạy chậm và không đủ chạy full reference; tốt nhất chạy trên Ubuntu/máy cá nhân hoặc Jupyter notebook gửi qua Zalo.

### 3. Tải và kiểm tra FASTQ

```bash
# Tải từ SRA bằng SRA Toolkit (full file ~1.4 GB)
fastq-dump --split-files SRRxxxxx        # tách R1/R2/I2 thành 3 file riêng
# Dataset chỉ có MỘT file FASTQ duy nhất: thêm cờ split-files, không thì ra 89 dòng gộp
# Trường hợp R1/R2 bị xen kẽ (interleaved, hiếm — do wet lab đặc biệt): dùng lệnh
# batch tách thành đúng cấu trúc 10x rồi mới chạy cellranger count

# Kiểm tra độ dài read đúng cấu trúc 10x:
#   R1: 26 bp  = 16 bp cell barcode + 10 bp UMI
#   R2: 50–90 bp (thường 56–57+) = trình tự mRNA
#   I2: 8–10 bp = index
# Đổi tên file theo đúng cú pháp 10x yêu cầu (sample_R1_001.fastq.gz ...) thì mới chạy được
```

- Cách biết file bị gộp hay xen kẽ: đã chạy `fastq-dump --split-files` mà vẫn chỉ ra một file thì mới nghĩ tới trường hợp xen kẽ; đọc mô tả dataset trên NCBI cũng ghi rõ cấu trúc.

### 4. Reference genome

- Tải human reference genome từ website 10x Genomics (~30–32 GB). Trên máy cá nhân chạy full được với `--localmem 8` nhưng mất vài tiếng; trên Colab phải split genome chỉ lấy 4 nhiễm sắc thể để tạo index nhỏ hơn.

### 5. Chạy cellranger count và đọc output

```bash
cellranger count --id=<sample_name> \
  --fastq=<thu_muc_chua_R1_R2> \
  --sample=<ten_sample> \
  --transcriptome=<reference> \
  --localcores=<n> --localmem=<GB> \
  --nosecondary            # bỏ t-SNE sơ bộ, chỉ trả ma trận (bật khi cần nhanh)
# Giữ --reorder (mặc định bật) nếu cần file BAM cho phân tích downstream chuyên sâu;
# buổi này bỏ vì quá chậm trên Colab.
```

- Chạy 3–5 phút trên Colab; thành công khi hiện dòng successfully. Output chính trong thư mục kết quả: `filtered_feature_bc_matrix/` gồm ba file — `matrix.h5` (ma trận đếm), `features.h5` (danh sách gen), `barcodes.tsv.gz` (cell barcode) — cộng `web_summary.html` với số cell, median UMI, độ bão hòa giải trình tự; bản chạy đầy đủ còn kèm cluster và t-SNE sơ bộ. Ba file matrix sẽ được dùng trực tiếp cho buổi QC tuần sau.
- Mục tiêu bài tập về nhà: tải Cell Ranger + reference genome, chạy được `cellranger count` trên máy cá nhân (4–5 tiếng), tra trên trang 10x các flag của cellranger để cá nhân hóa phân tích theo mục tiêu.

---

## IV. Tổng hợp Hỏi - Đáp trong lớp (Q&A Session)

- **Chi phí mỗi cell là bao nhiêu?** Bulk RNA-seq ~200–250 USD/mẫu (20 triệu read, 150 bp paired-end). Smart-seq tính tiền theo từng cell, cỡ ~200 USD/cell — làm 50 cell là rất đắt. 10x Genomics: chuẩn bị thư viện cỡ một nửa giá mẫu bulk (chưa giải), phần giải phụ thuộc platform và độ phủ (Illumina đắt hơn vì adapter B5/B7 thuộc Illumina).
- **Chỗ "VDJ"/special info trên slide là gì, và sao mất thông tin không gian?** Khi ly giải mô ra từng cell, phân bố không gian của tế bào trong mô bị mất — chỉ biết có loại tế bào đó chứ không biết nó nằm ở đâu trong miếng mô. Muốn giữ thông tin không gian phải dùng kỹ thuật khác: spatial transcriptomics, sẽ học ở Module IV.
- **Vì sao vẫn phải chạy cellranger từ FASTQ nếu bài báo đã public ma trận đếm?** Khi kết hợp nhiều dataset, mỗi nhóm dùng phiên bản cellranger và setting khác nhau; dùng thẳng ma trận của người khác sẽ đưa theo batch effect khó khử. Chạy lại từ FASTQ kiểm soát tốt nhất dữ liệu đầu vào cho phân tích downstream.
- **Làm sao biết file FASTQ bị gộp (merge) hay xen kẽ (interleaved)?** Lệnh `fastq-dump --split-files` đã xử lý trường hợp gộp; nếu chạy rồi mà vẫn chỉ ra một file thì mới là xen kẽ (ít gặp, do phương pháp wet lab đặc biệt). Đọc mô tả dataset trên NCBI cũng ghi rõ cấu trúc file.
- **Vùng màu đen trên slide có hai danh sách là gì?** Đó là cấu trúc paired-end: một bên là read chứa barcode/UMI, bên đen là transcript (cDNA) — vì paired-end nên trình tự transcript được gom về read thứ hai.
- **Dữ liệu ví dụ trên Colab có bao nhiêu cell/gen?** Anh Đức để ~200 nghìn read, ra cỡ 200–300 cell × 200–300 gen chỉ để học; thực tế nhiều hơn nhiều — lab dùng máy tới 1 TB RAM khi phân tích bằng R cỡ 10.000 cell/mẫu.

---

## V. Tổng kết cốt lõi & Quy tắc thực hành (Key Takeaways)

1. Bulk RNA-seq chỉ cho giá trị trung bình của cả triệu cell; mô lẫn nhiều loại tế bào, cùng loại còn khác nhau vì cell cycle/tuổi/stress, và phiên mã bursting — muốn hiểu tế bào đơn phải profile từng cell.
2. Kỹ thuật single cell luôn có trade-off sensitivity vs quantity: Smart-seq/CEL-seq2 full-length ít cell và đắt; 10x/inDrop droplet đếm đầu 3' nhiều cell rẻ — chọn theo câu hỏi nghiên cứu và ngân sách, ưu tiên kỹ thuật có nhiều dataset công khai.
3. Droplet 10x = GEM (cell + bead + lysis/RT); bead mang polyT + cell barcode (16 bp) + UMI (10 bp); R1 giữ barcode/UMI, R2 giữ trình tự transcript; UMI cho phép đếm từng transcript và khử PCR bias.
4. Upstream chuẩn: FASTQ (R1/R2 đúng cấu trúc 10x, tách file merge/interleaved bằng fastq-dump) → reference genome → `cellranger count` → `filtered_feature_bc_matrix` + `web_summary.html`; chạy từ FASTQ thay vì ma trận có sẵn để kiểm soát batch effect khi ghép dataset.
5. Tài nguyên là nút thắt thật của single cell: reference 30–32 GB, máy cá nhân chạy vài tiếng, Colab free chỉ đủ bản thu nhỏ — cân nhắc `--localcores`/`--localmem` và tắt tab không cần khi chạy.
6. Buổi sau (tuần sau): QC và làm sạch dữ liệu trên chính ba file output của cellranger count; các buổi xa hơn: CNV, cell–cell interaction, trajectory/pseudotime, RNA velocity, rồi spatial (Module IV).

> [!NOTE]
> **Disclaimer:** Tài liệu học tập này được tổng hợp và biên soạn bởi trợ lý AI của khóa học dựa trên nội dung transcript của khóa học. Tài liệu phục vụ mục đích học tập và tham khảo.
> Nếu còn thiếu xót, xin anh/chị vui lòng **comment** tại tab **[Issue](https://github.com/luuloi/Fighting_Cancer_with_Transcriptomics/issues)** trong Github. Xin chân thành cảm ơn.