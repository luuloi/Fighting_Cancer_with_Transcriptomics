# FCWT 2026 — Lecture 17: Midterm Examination (Giữa kỳ)

- **Khóa học:** From Bulk & scRNA-seq to Spatial Transcriptomics for Fighting Cancer 2026
- **Buổi học:** Lecture 17 — Thi giữa kỳ (ôn Module I–II: lập trình & bulk analysis)
- **Ngày:** 06/12/2026
- **Giảng viên:** Dr. Lợi (hỗ trợ: Phong, Quỳnh — điền bảng, chấm thi cùng học viên)
- **Link bài giảng (YouTube):** [Midterm examination](https://www.youtube.com/live/bZ4dmbfwoUs?si=Pr4EokbogbH_z8KP)
- **Transcript gốc:** [`FCWT_2026_L17 Midterm examination.txt`](../_transcripts/FCWT_2026_L17%20Midterm%20examination.txt)

---

## Bảng tra cứu thuật ngữ chuyên ngành (Glossary)

| Thuật ngữ tiếng Anh | Ý nghĩa / Định nghĩa |
|---|---|
| Coding gene | Gen được phiên mã và dịch mã thành protein; chiếm < 3% genome |
| Non-coding RNA | RNA không dịch mã thành protein, bao gồm nhiều chức năng (assembly protein, điều hòa biểu hiện gen...) |
| MicroRNA (miRNA) | RNA không mã nhỏ, chiều dài 18–23 nt, điều hòa biểu hiện gen |
| tRNA | Transfer RNA, mang amino acid đến ribosome khi dịch mã |
| siRNA | Small interfering RNA, một loại short non-coding RNA tham gia RNA interference |
| pre-mRNA | RNA tiền chất của mRNA, còn chứa cả exon lẫn intron, chưa cắt ghép |
| mRNA | Messenger RNA, bản sao mang thông tin mã hóa protein, có polyA tail |
| rRNA | Ribosomal RNA, thành phần cấu tạo ribosome; chiếm 90–95% tổng RNA tế bào |
| PolyA tail / polyA signal | Đuôi poly-A ở 3' end mRNA; tín hiệu polyA đánh dấu điểm cắt cuối gen |
| Promoter | Vùng điều hòa phía trước gen, nơi RNA polymerase bám vào; chứa TATA box |
| TATA box | Trình tự đặc trưng trong promoter, xác định vị trí phiên mã |
| TSS (Transcription Start Site) | Vị trí bắt đầu phiên mã trên DNA |
| Intron | Trình tự xen kẽ trong pre-mRNA, bị cắt bỏ khi splice |
| Exon | Trình tự được giữ lại trong mRNA trưởng thành |
| Splice-aware aligner | Aligner nhận biết được exon/intron (splice junction), ví dụ STAR, TopHat |
| Non-splice aligner | Aligner không nhận biết splice junction, ví dụ BWA, Bowtie2, Stampy |
| De novo assembly | Lắp ráp transcriptome không cần reference genome, ví dụ Trinity, Trans-ABySS |
| featureCounts | Tool đếm read theo level (gene hoặc transcript) từ BAM |
| Count matrix | Ma trận chứa số đếm read của mỗi gen ở mỗi mẫu, đầu vào của phân tích DEG |
| Gene-level quantification | Định lượng biểu hiện theo level gen (mặc định của featureCounts) |
| Transcript-level quantification | Định lượng theo level transcript/isoform, cần option thêm |
| qPCR / qRT-PCR | Phương pháp định lượng biểu hiện gen bằng khuếch đại có định lượng ngược chiều |
| FISH | Fluorescence in situ hybridization, định vị biểu hiện gen trên tế bào |
| Trimmomatic | Tool tiền xử lý (cắt adapter, lọc read) cho file FASTQ |
| FASTQ | Định dạng file trình tự đọc kèm điểm chất lượng |
| GFF / GTF | Định dạng annotation gen (gene annotation) cho reference genome |
| Microarray | Kỹ thuật lai phân tử trên chip, đo cường độ huỳnh quang (intensity) |
| Intensity | Cường độ màu/ánh sáng trên microarray, tương đương mức biểu hiện gen |
| Dynamic range | Khoảng động — khả năng phân biệt mức biểu hiện cao/thấp của microarray (thấp) |
| Normalization | Chuẩn hóa dữ liệu expression trước khi so sánh/định lượng |
| DEG analysis | Differential gene expression analysis — tìm gen biểu hiện khác biệt giữa các nhóm |
| Pathway enrichment analysis | Phân tích làm giàu con đường chuyển hóa/sinh học cho danh sách DEG |
| GO analysis | Gene Ontology analysis — gán chức năng phân tử cho danh sách gen |
| Volcano plot | Biểu đồ log2 fold-change vs significance, hiển thị gen khác biệt |
| Heatmap | Bản đồ nhiệt hiển thị expression của nhiều gen trên nhiều mẫu |
| Waterfall plot | Biểu đồ cột/ waterfall hiển thị kết quả pathway enrichment |
| Technical replicate | Lặp kỹ thuật — cùng một mẫu chia nhiều ống/lần đo |
| Biological replicate | Lặp sinh học — nhiều cá thể/mẫu sinh học độc lập |
| Sample size (cỡ mẫu) | Số mẫu cần thiết để đủ lực thống kê, không phải cứ n=3 là đủ |

---

## I. Tổng quan bài học (Overview & Objectives)

1. Buổi thi giữa kỳ tổng ôn toàn bộ Module I (lập trình: Linux, R, xử lý stream) và Module II (bulk analysis: RNA-seq, microarray, bố trí thí nghiệm, đọc hình).
2. Format thi trực tiếp trên slide: (a) trò ghép nối cột A (thuật ngữ) với cột B (định nghĩa), (b) điền chỗ trống vào sơ đồ workflow RNA-seq, (c) điền chỗ trống vào sơ đồ central dogma / cấu trúc gen / microarray, (d) nhận xét đồ tương quan microarray vs RNA-seq, (e) bố trí thí nghiệm và đọc các loại hình (volcano, heatmap, GO, pathway).
3. Mục tiêu: kiểm tra khả năng nhớ lại quy trình bulk analysis, hiểu vì sao chọn công cụ/bước nào, và đọc được kết quả sau phân tích.
4. Đề thi dùng lại từ 2–3 năm trước (bản AI làm lại bị quá dài nên giữ bản cũ); 13/80 câu được chọn ngẫu nhiên.
5. Học viên tham gia thi: Phong, Quỳnh và 4 học viên khác (thêm 1 học viên khi bắt đầu phần workflow).

## II. Nội dung lý thuyết & Kỹ thuật chi tiết (Detailed Technical Content)

### A. Trò ghép nối cột A – cột B (13 cặp)

| Cặp | Đáp án | Ghi chú từ lớp |
|---|---|---|
| 3a | Coding gene | Gen được translated, chiếm < 3% genome |
| 11b | Non-coding RNA | Cover wide range of function, gồm protein assembly, gene expression regulation |
| 6c | MicroRNA | Chiều dài 18–23 nt |
| 9d | Pathway / GO / functional enrichment analysis | Tools trên slide: g:Profiler, GSEA, DAVID |
| 4e | Microarray (Affymetrix) | Chip lai phân tử |
| 8f | Non-splice aligner | BWA, Bowtie2, Stampy — aligner không nhận biết splice |
| 1g | mRNA polyA | mRNA thường có polyA tail |
| 12h | Reference-independent (de novo) | Trinity, Trans-ABySS — de novo assembly không phụ thuộc reference |
| 10y | Gene-level quantification (featureCounts) | featureCounts đếm theo gene level; muốn transcript level phải thêm option |
| 7 (chay) | Measurement of expression | qPCR, qRT-PCR, FISH, microarray — đo lường biểu hiện gen |
| 5k | Preprocessing (FASTQ, Trimomatic) | Tiền xử lý file FASTQ |
| 2l | rRNA chiếm 90–95% | Ribosomal RNA chiếm phần lớn tổng RNA |
| 13m | Splice-aware aligner | STAR, TopHat — nhận biết splice, tách exon để align |

### B. Sơ đồ workflow RNA-seq (8 chỗ trống)

| Số | Đáp án | Giải thích |
|---|---|---|
| 1 | FASTQ file | Input trình tự đọc thô |
| 2 | Gene annotation (GFF/GTF) | Reference annotation đi kèm reference genome FASTA |
| 3 | Trimming | Tiền xử lý/lọc read (Trimomatic) |
| 4 | STAR (splice-aware aligner) | Bên trái grid: aligner nhận biết splice; bên phải là non-splice |
| 5 | BAM/SAM file | Output của alignment (không phải "align read") |
| 6 | De novo assembly | Khi không có reference guide thì lắp ráp transcriptome từ đầu |
| 7 | Gene-level quantification | featureCounts ở level gen (vs transcript/isoform level) |
| 8 | Count matrix | File ma trận đếm (CSV/TSV) — đầu vào phân tích DEG |

### C. Các loại RNA (điền chỗ trống + lời giải)

- Options trên slide: tRNA, rRNA/non-coding RNA, Protein-coding RNA, Long non-coding RNA, DNA, RNA, Unstranded RNA/Phosphate bond, Hydro bond/stranded.
- Số 1: tRNA (sau khi một học viên sửa số 4 thành lncRNA thì số 1 là tRNA).
- Số 2: non-coding RNA; số 3: coding RNA.
- Số 4: long non-coding RNA (lncRNA) — một học viên bổ sung, không phải tRNA.
- Số 5: DNA; số 6: RNA.
- Số 7: sugar-phosphate backbone (khung đường-phosphate); số 8: hydrogen bond.
- Bones discussion: liên kết phosphate-ester của backbone; siRNA cũng nằm trong short non-coding RNA nên không sai khi ghi chồng.

### D. Sơ đồ central dogma & cấu trúc gen

| Số | Đáp án | Giải thích |
|---|---|---|
| 1 | pre-mRNA | Chứa cả exon lẫn intron, chưa splice |
| 2 | rRNA | Tạo thành ribosome |
| 3 | Cytosol (tế bào chất) | Nơi dịch mã |
| 4 | Protein isoform | Sản phẩm cuối sau splice alternative |
| 5 | MicroRNA | Điều hòa biểu hiện |

Cấu trúc gen: số 1 promoter (chứa TATA box nằm phía trước), số 2 TSS, số 3 intron, số 4 polyA signal / polyA tail (điểm cắt trước khi kết thúc).

### E. Microarray: nguyên lý & hạn chế

- Sơ đồ: số 1 reference genome (probe lai vào), số 2 intensity — cường độ phát quang tỉ lệ với mức biểu hiện (lai nhiều → sáng mạnh → expression cao).
- Hạn chế (số 3): low sensitivity, low dynamic range, không capture được alternative splicing ("no splicing") — vì probe đã biết trước, chỉ lai phân tử, không đọc được trình tự.
- Ưu điểm RNA-seq (số 4): đọc ở level align read, phát hiện alternative splicing, dynamic range rộng.

### F. So sánh workflow microarray vs RNA-seq

- Cả hai: input → bulk analysis → quantification → DEG analysis → pathway/functional analysis.
- Điểm chuẩn hóa: microarray đo drop-level intensity rồi phải **normalization trước khi định lượng/so sánh** — sửa lại chỗ "quantification" của học viên: chuẩn hóa data trước, rồi mới đếm/so sánh.
- RNA-seq: count matrix → normalization → DEG → pathway.

### G. Nhập môn single cell (visEnabled của module sau)

- Số 1: isolation / dissociation — phân lập/mã hóa mẫu thành từng tế bào.
- Số 2: bulk = average — signature trung bình của nhiều loại cell.
- Số 3: single cell (individual) — đo từng tế bào riêng lẻ.
- Lý do học single cell: bulk là trung bình của mọi loại tế bào trong mẫu (kể cả không phải tế bào ung thư); muốn biết signature đến từ loại cell nào phải giải từng cell.

### H. Tương quan microarray vs RNA-seq (8.520 gene, log2)

| Percentile biểu hiện | Tương quan |
|---|---|
| Top 75% trở lên | 0.95 |
| 50–75% | 0.93 |
| 25–50% | 0.87 |
| Dưới 25% (thấp) | 0.7 |

- Gen biểu hiện cao: hai kỹ thuật đồng thuận cao; gen biểu hiện thấp: microarray không bắt được (lai yếu) nên tương quan giảm — RNA-seq vẫn bắt được nếu độ phủ sâu.

### I. Bố trí thí nghiệm: replicate & cỡ mẫu

- Technical replicate: cùng một mẫu chia 3 ống, tách chiết/đo 3 lần — đánh giá nhiễu kỹ thuật.
- Biological replicate: 3 cá thể/mẫu sinh học độc lập — đơn vị kết luận thật sự (n).
- Quy tắc: lúc nào cũng làm tối thiểu 3 cái; mẫu hiếm (vd. bệnh nhân đột quỵ — 6 tháng chỉ một người) thì chấp nhận n=1 sinh học, bù bằng technical replicate nhưng kết luận chỉ n=1.
- Cỡ mẫu phải tính (power analysis); n=3 chưa chắc đủ; không có sự "thông cảm" trong khoa học — sai là sai.

### J. Tăng độ phủ read hay tăng replicate?

- Trục X: số read (triệu); trục Y: số DEG tìm được; càng đậm = càng nhiều replicate.
- Độ phủ: 5M read → ~1.500 DEG; 10M → tăng nhưng ~15M là plateau.
- Replicate: 2 rep @10M → ~2.000 DEG; 3 rep @10M → gần 3.000 DEG; tăng replicate đều tăng, không plateau sớm như depth.
- Kết luận: muốn tìm nhiều DEG hơn thì tăng replicate, không cần tăng quá 10M read/mẫu.

### K. Đọc hình kết quả downstream

- Volcano plot, heatmap, GO term, pathway enrichment (bar/waterfall plot), box plot — bộ bốn loại hình bắt buộc phải đọc được khi viết/đọc bài báo; đây là nền trước khi học các plot phức tạp hơn.

## III. Tổng hợp Hỏi - Đáp trong lớp (Q&A Session)

- **Lịch học:** lý thuyết chủ nhật (Dr. Lợi rảnh chủ nhật; thứ tư Loi dạy lớp data science cao học bên Khoa học Tự nhiên), thực hành thứ tư do Phong và Quỳnh bố trí — dành cho anh chị em bác sĩ muốn học lý thuyết và được trả lời thắc mắc trực tiếp.
- **Đề thi:** lấy lại đề cũ 2–3 năm trước vì bản AI làm lại quá dài; 13/80 câu chọn ngẫu nhiên, mục tiêu ôn lại chứ không bắt học thuộc.
- **Tiến độ khóa:** đã đi 2/5 module (lập trình + bulk analysis); còn single cell, spatial và các seminar báo cáo chuyên môn.
- **Đọc hình:** mọi người đã rành volcano/heatmap/GO/pathway từ các buổi trước — bài chỉ xác nhận lại.

## IV. Tổng kết cốt lõi & Quy tắc thực hành (Key Takeaways)

1. RNA-seq chuẩn: FASTQ → trimming → splice-aware aligner (STAR/TopHat) → BAM/SAM → (de novo nếu không có reference) → featureCounts → count matrix → normalization → DEG → pathway/GO.
2. Chọn aligner theo splice: STAR/TopHat nhận biết splice junction; BWA/Bowtie2/Stampy thì không — đây là lỗi phân loại hay gặp nhất trong thi.
3. Microarray chỉ phù hợp gen biểu hiện cao: tương quan với RNA-seq giảm từ 0.95 (top) xuống 0.7 (thấp); low sensitivity, low dynamic range, không bắt được alternative splicing.
4. Tăng replicate có giá trị hơn tăng depth trên ~10M read/mẫu: depth plateau, replicate không.
5. Bố trí thí nghiệm tối thiểu 3 biological replicate; mẫu hiếm thì chấp nhận n=1 và nói rõ; cỡ mẫu phải tính, không "làm cho đủ".
6. Normalization luôn đứng trước định lượng/so sánh — cả microarray lẫn RNA-seq.

> [!NOTE]
> **Disclaimer:** Tài liệu học tập này được tổng hợp và biên soạn bởi Antigravity dựa trên nội dung transcript của khóa học. Tài liệu phục vụ mục đích học tập và tham khảo.
> Nếu còn thiếu xót, xin anh/chị vui lòng **comment** tại tab **[Issue](https://github.com/luuloi/Fighting_Cancer_with_Transcriptomics/issues)** trong Github. Xin chân thành cảm ơn.
