# FCWT 2026 — Lecture 15: Bulk Deconvolution with Single-Cell References

- **Khóa học:** FROM BULK & scRNA-SEQ TO SPATIAL TRANSCRIPTOMICS for FIGHTING CANCER 2026
- **Module:** MODULE II — Introduction to Bulk RNA-seq
- **Giảng viên:** Lê Quỳnh
- **Link bài giảng (YouTube):** [Live](https://www.youtube.com/live/FgblPu3wzYY?si=PJ7Xo6-DwMY1oli1)

## Glossary (Bảng tra cứu thuật ngữ chuyên ngành)

| Thuật ngữ tiếng Anh | Ý nghĩa / Định nghĩa |
|---|---|
| Bulk RNA-seq | Kỹ thuật giải trình tự nghiền nát cả khối mô, thu được tín hiệu trung bình của rất nhiều tế bào. |
| Deconvolution (giải chấp/phân rã) | Bài toán giải ngược: dùng signature từ single-cell reference để phân rã tín hiệu bulk thành tỷ lệ phần trăm từng quần thể tế bào. |
| Signature (matrix S) | Ma trận mức biểu hiện gene đặc trưng của từng loại tế bào, xây dựng từ dữ liệu single-cell reference. |
| Proportion (β) | Vector tỷ lệ các loại tế bào cần tìm; tổng các tỷ lệ bằng 1. |
| Bulk observation (B) | Vector tín hiệu đo được từ dữ liệu bulk (ví dụ insulin, GCG của từng mẫu). |
| Forward problem | Biết tỷ lệ tế bào β và signature S, tính ra tín hiệu bulk B (dễ). |
| Inverse problem | Biết B và S, giải ngược ra tỷ lệ tế bào β — chính là deconvolution. |
| NNLS (Non-negative Least Squares) | Bình phương tối thiểu có ràng buộc không âm: tìm β làm tổng bình phương sai số (B − Sβ) nhỏ nhất. |
| MuSiC (Multi-subject Single-cell Deconvolution) | Thuật toán NNLS có trọng số: gán trọng số w = 1/variance cho gene, ưu tiên gene ổn định giữa các donor. |
| Gene weight (w) | Trọng số tin cậy của từng gene; gene phương sai cao giữa các donor nhận w nhỏ. |
| Cell size factor | Hiệu chỉnh kích thước tế bào trong MuSiC: tế bào to chứa nhiều RNA, không chia sẽ tính sai tỷ lệ. |
| Bisque | Phương pháp deconvolution dùng linear rescaling để đưa dữ liệu bulk về đúng thang đo của single-cell reference trước khi giải. |
| Linear rescaling | Phép biến đổi (trừ trung bình, nhân tỷ lệ lệch chuẩn, cộng trung bình reference) đưa bulk về thang reference, không thay đổi bản chất tỷ lệ β. |
| CIBERSORT | Phương pháp reference-based dùng ma trận S cố định (nổi tiếng nhất là LM22 — 22 loại tế bào miễn dịch) và robust fit. |
| LM22 | Ma trận signature cố định của CIBERSORT gồm 22 loại tế bào miễn dịch từ máu ngoại vi. |
| ε-insensitive loss | Hàm chi phí của CIBERSORT: sai lệch trong ngưỡng cho phép bị bỏ qua (chi phí = 0), vượt ngưỡng mới phạt theo bậc 1 → ít nhạy với outlier. |
| Marker-based method | Phương pháp không giải ma trận mà dùng vài gene marker chấm điểm xâm nhập tế bào (ví dụ MCP-counter, xCell). |
| Pseudobulk | Mẫu bulk tổng hợp từ single-cell với tỷ lệ tế bào biết trước, dùng để validate thuật toán. |
| Condition number | Số điều kiện đo độ nhạy của sai số tỷ lệ β theo sai số dữ liệu bulk; càng lớn, nhiễu bị phóng đại càng mạnh. |
| Dropout | Hiện tượng gene biểu hiện thấp trong single-cell bị bắt hụt về mức 0. |
| 3' sequencing | Công nghệ single-cell (10x) chỉ đọc phần đuôi 3' mRNA, khác bulk (đọc toàn bộ transcript). |
| HbA1c | Chỉ số đường huyết trung bình 2–3 tháng; < 6.5% bình thường, ≥ 6.5% là đái tháo đường type 2. |
| TCGA-style validation metrics | RMSE (cận phương bình phương sai số), MAD (bias trung bình), r (tương quan) dùng đánh giá độ chính xác deconvolution. |

## I. Tổng quan bài học (Overview & Objectives)

Lecture 15 trả lời câu hỏi mà DEG trước đó bỏ sót: không chỉ "gene nào thay đổi" mà là **loại tế bào nào thay đổi**, và bao nhiêu phần trăm biến động biểu hiện gene thực chất đến từ thay đổi thành phần tế bào. Buổi học đi qua 6 phần: đặt vấn đề → toán học của thuật toán → đánh giá phương pháp xây reference và so sánh các thuật toán phổ biến (MuSiC, Bisque, CIBERSORT) → kiểm chứng sai số hệ thống → Colab → ứng dụng. Bộ dữ liệu thực hành là **đảo tụy người (89 donor, kèm tuổi/BMI/giới tính/HbA1c)**.

**Mục tiêu học tập:**

1. Phát biểu được bài toán deconvolution: giải ngược B = S × β để tìm tỷ lệ tế bào từ tín hiệu bulk hỗn hợp.
2. Phân biệt được bài toán xuôi (dễ) và bài toán ngược (cần thuật toán), và hiểu vì sao bulk signal giảm chưa chắc do tế bào giảm phiên mã.
3. Nắm được NNLS, điểm yếu của nó, và cách MuSiC khắc phục bằng trọng số gene w = 1/variance cùng hiệu chỉnh kích thước tế bào.
4. Hiểu ba khác biệt kỹ thuật bulk vs single-cell (độ phủ 3', sốc dissociation, dropout) và hệ quả lệch thang đo; biết Bisque xử lý bằng linear rescaling.
5. Biết CIBERSORT dùng ma trận S cố định (LM22) và ε-insensitive loss; nhận diện bẫy dùng sai loại signature cho mô không có trong reference.
6. Đánh giá được độ chính xác bằng pseudobulk (RMSE, MAD, r) và kiểm chứng sinh học (HbA1c vs tỷ lệ beta).
7. Nắm các bẫy thực hành: đơn vị đầu vào (raw count vs CPM), thiếu tế bào trong S, RNA proportion ≠ cell proportion.

## II. Nội dung lý thuyết & Kỹ thuật chi tiết (Detailed Technical Content)

### 1. Hạn chế của Bulk RNA-seq và ý tưởng deconvolution

Bulk RNA-seq nghiền nát khối mô, thu được **một con số biểu hiện trung bình** của hỗn hợp rất nhiều tế bào — không có thông tin cấu trúc không gian hay thành phần tế bào. Câu hỏi đặt ra: những loại tế bào nào có mặt và tỷ lệ của chúng là bao nhiêu?

**Ví dụ mở đầu (định lượng insulin):** hai mẫu mô tụy, mỗi mẫu 10 tế bào — mẫu A có 7 beta + 3 alpha, mẫu B có 2 beta + 8 alpha. Giả sử mỗi tế bào beta tiết 300 đơn vị insulin, mỗi alpha tiết 0; mỗi beta tiết 0 GCG, alpha tiết 100 GCG. Kết quả bulk: insulin của A thấp hơn B khoảng 3.5 lần, GCG của A cao hơn B khoảng 2.7 lần. Phải chăng tế bào beta của B suy giảm chức năng? **Không** — tế bào beta của B vẫn tiết đúng 300 đơn vị; insulin tổng giảm chỉ vì **ít tế bào beta hơn**. Đây chính là nhược điểm của bulk: trung bình cộng che giấu giữa "giảm phiên mã mỗi tế bào" và "giảm số lượng tế bào".

**Khái quát toán học:** với mỗi gen, tín hiệu bulk = Σ (tỷ lệ tế bào × lượng gen mỗi tế bào tiết ra). Bài toán xuôi (biết β, tính B) dễ; bài toán ngược (biết B, tìm β) chính là **deconvolution**, cần giải bằng thống kê + đại số tuyến tính với ma trận signature S lấy từ single-cell reference.

**Hai kịch bản cùng cho insulin giảm một nửa:** (1) điều hòa — số beta giữ nguyên nhưng mỗi tế bào chỉ sản xuất 150 đơn vị; (2) thành phần tế bào — beta vẫn bình thường nhưng giảm còn một nửa tỷ lệ (20% → 10%). Cả hai đều cho ra cùng kết quả bulk; DEG chỉ thấy "gen khác biệt" mà không biết nguyên nhân → phải dùng deconvolution để tách hai khả năng.

### 2. Các cách đo tỷ lệ tế bào và vị thế của deconvolution

| Phương pháp | Cách làm | Ưu | Nhược |
|---|---|---|---|
| Hóa bệnh phẩm + nhuộm mô | Đúc mô, nhuộm màu, đếm bằng mắt | Trực quan vị trí tế bào | Chỉ đếm được vài marker; mẫu mỏng |
| Flow cytometry | Kháng thể huỳnh quang + laser | Chính xác | Cần mô tươi, không trữ đông được |
| Single-cell RNA-seq | Solus từng tế bào rồi giải trình tự | Rất chính xác | Đắt; quy trình tách tế bào có thể làm sai lệch tỷ lệ thực tế |
| **Deconvolution** | Dùng dữ liệu single-cell (có thể từ phẫu thuật/bài báo khác) làm reference, áp vào bulk | Tận dụng kho bulk rẻ và sẵn có; bulk nhiều mẫu | Phụ thuộc chất lượng reference; reference phải "chuẩn" |

### 3. Dạng ma trận và bài toán ngược

Với một gene, phương trình là tỷ lệ tế bào nhân lượng gen; với hàng nghìn gene, viết gọn thành **nhân ma trận**: khối B (bulk đo được) = khối S (signature từ single-cell) × khối β (tỷ lệ cần tìm). Quy tắc nhân ma trận: hàng của S gặp cột của β.

**Bài tập ví dụ (2 gene):** gene BRSL1 chỉ do alpha tạo ra (100 đơn vị/tế bào), gene ACTB chỉ do beta tạo ra (100), alpha cũng tạo ACTB 140. Bulk đo BRSL1 = 40, ACTB = 116. Phương trình: 0×β_beta + 100×β_alpha = 40 → β_alpha = 0.4 (40%); vì tổng tỷ lệ = 1 nên β_beta = 0.6. Đây là trường hợp "sạch" số phương trình bằng số ẩn.

**Thực tế khó hơn:** dữ liệu có tới ~20.000 gene nhưng chỉ 2–6 loại tế bào, kèm nhiễu — không tồn tại β khớp 100% mọi gene (gene có xây số, bị hệ thống bôi đều). Giải pháp: tìm β **phù hợp nhất** thay vì hoàn hảo → bình phương tối thiểu.

### 4. NNLS và hạn chế → MuSiC

**NNLS (Non-negative Least Squares):** tìm β sao cho tổng (B_obs − Sβ)² nhỏ nhất, với ràng buộc β không âm. Bình phương để (1) khử dấu âm và (2) phạt nặng sai số lớn. Máy thử nhiều bộ β và chọn bộ có tổng sai số nhỏ nhất.

**Nhược điểm NNLS:** đối xử **như nhau với tất cả gene**, trong khi một số gene rất ổn định, một số gene có phương sai cao **giữa các donor** (không phải giữa các loại tế bào). Tin các gene nhiều phương sai → kết quả sai.

**MuSiC (Multi-subject Single-cell Deconvolution):** thêm trọng số **w = 1/variance(g)** — gene càng biến thiên giữa các donor thì w càng nhỏ, ảnh hưởng lên phương trình càng nhỏ; gene ổn định nhận w lớn. MuSiC không chỉ tìm đáp án phù hợp nhất mà còn **ưu tiên tin các gene đáng tin cậy hơn**. Ngoài ra MuSiC còn tính **kích thước tế bào**: tế bào alpha to chứa nhiều RNA hơn; không chia theo kích thước sẽ tính sai tỷ lệ. Công thức ước lượng: độ đọc gene phụ thuộc độ sâu giải trình tự × tổng (tỷ lệ tế bào × kích thước tế bào × mức biến thiên).

**Cơ chế lặp:** MuSiC chạy NNLS đoán β → dựa trên β tính lại gene nào gây nhiễu → tính lại trọng số w → chạy lại NNLS → lặp đến khi β không đổi nữa thì dừng.

### 5. Chọn gene đưa vào ma trận S

Không nên ném toàn bộ 20.000 gene vào S — càng nhiều gene nhiễu càng tệ. Gene tốt cần 3 yếu tố:

1. **Marker đặc hiệu:** biểu hiện cực cao ở một loại tế bào, cực thấp ở các loại khác (ví dụ INS ở beta, GCG ở alpha).
2. **Ổn định giữa các donor:** phương sai thấp giữa người hiến này với người hiến kia.
3. **Tránh gene dùng chung:** gene hai loại tế bào đều sản xuất ở mức tương đương (alpha/beta đều là tế bào nội tiết) — đưa vào thì máy không biết tế bào nào tạo ra.

**Condition number (số điều kiện):** đo mức nhạy của sai số β theo sai số S/B. Nếu điều kiện k = 19 thì bulk nhiễu 1% có thể làm tỷ lệ beta lệch tới 19%. Đưa gene rác vào làm condition number tăng → kết quả sai hỏng.

**Xây S từ single-cell:** lấy **trung bình cộng** biểu hiện của từng loại tế bào (công thức tổng quát phức tạp hơn nhưng bản chất là trung bình có xét trọng số). Bẫy: lấy càng nhiều tế bào (n lớn) thì độ lệch chuẩn càng nhỏ, trung bình càng đáng tin → **nên lấy nhiều tế bào**.

### 6. Khác biệt kỹ thuật bulk vs single-cell và cách Bisque xử lý

Ba khác biệt cốt lõi khiến hai nền tảng dữ liệu lệch nhau:

1. **Độ đọc transcript:** bulk đọc toàn bộ phân tử; single-cell (10x) thường chỉ đọc đuôi 3' → gene dài hay bị đọc thiếu ở single-cell.
2. **Dissociation:** tách tế bào bằng enzyme + sốc nhiệt → tế bào stress bật các gene sốc nhiệt (FOS, JUN...) trong khi thực tế mô không cao → xuất hiện ảo trong single-cell.
3. **Dropout:** lượng RNA trong một tế bào rất ít, gene biểu hiện thấp có thể bị bắt hụt về 0.

**Hệ quả thực tế (bảng tỷ lệ bulk/single-cell):** gen giữ nhà ICTP tỷ lệ ≈ 1 (hai nền tảng giống nhau); gen stress FOXC1 tỷ lệ 2.3x; gen MALAT1 tỷ lệ **49x** — single-cell đo cao gấp 49 lần bulk (có thể vì công nghệ 3' không bắt được poly-A trong dòng tiết tạo...). Cùng một mô nhưng **mỗi gene lệch một mức khác nhau** → nếu đếm thẳng B = Sβ với S lấy từ single-cell thì β bị sai.

**Bisque** xử lý bằng **linear rescaling** từng gene, đưa bulk về thang reference trước khi chạy NNLS. Ví dụ gen FOS: bulk mẫu này = 247 CPM, mean bulk = 113, SD bulk = 134; reference mean = 256, SD = 159. Ba bước: (1) lấy giá trị trừ mean bulk: 247 − 113 = 134 (cao hơn trung bình 1 SD); (2) nhân tỷ lệ SD: 134 × (159/134) = 159 (quy về 1 SD của reference); (3) cộng mean reference: 256 + 159 = 415. Phép biến đổi **không làm thay đổi bản chất B = Sβ** — tỷ lệ β vẫn được giữ nguyên, chỉ đổi thang đo. Sau đó mới chạy NNLS.

**Bisque vs MuSiC trên 89 donor:** scatter plot (trục x = kết quả MuSiC, y = Bisque; nét đứt = đường lý tưởng). Alpha/alpha γ/delta: r ≈ 0.99 (hai thuật toán đồng ý); delta/beta: r chỉ 0.32–0.4 — điểm phân tán, không theo quy luật. **Bài học:** không thuật toán nào hoàn hảo; với loại tế bào khó, sai lệch giữa các phương pháp rất lớn → phải chạy nhiều thuật toán để ước lượng và hiểu giới hạn từng cái.

### 7. CIBERSORT

- Dùng **ma trận S cố định** — nổi tiếng nhất là **LM22** (22 loại tế bào miễn dịch, xây từ máu ngoại vi); cũng có thể tự xây S riêng.
- Thuật toán khớp (robust fit) dùng **ε-insensitive loss** thay least squares: sai lệch trong ngưỡng cho phép → chi phí = 0 (vùng an toàn, bỏ qua); vượt ngưỡng mới phạt **theo bậc 1** (nhẹ hơn bậc 2 của least squares) → ít nhạy với outlier, chỉ 1–2 gene nhiễu không kéo lệch kết quả, tập trung vào tín hiệu mạnh rõ ràng nhất.
- **Bẫy quan trọng:** LM22 chỉ có tế bào miễn dịch. Chạy trên dữ liệu tụy (beta/alpha) → vì thiếu loại tế bào tụy, thuật toán **bắt buộc gắn tín hiệu tế bào tụy vào các tế bào miễn dịch có sẵn** (tổng tỷ lệ luôn ép về 100%) → kết quả nhìn đẹp nhưng sai sinh học (ví dụ "nhiều đại thực bào" trong khi thực tế ít). Phải chọn S khớp chính xác loại mô đang phân tích.

### 8. So sánh công cụ và khi nào dùng

| Tiêu chí | MuSiC | Bisque | CIBERSORT |
|---|---|---|---|
| Thuật toán | NNLS có trọng số | NNLS + linear rescaling (sửa lệch thang đo) | Robust fit, ε-insensitive loss |
| Đầu vào | CPM + single-cell reference của **nhiều donor** | CPM + single-cell reference (tốt nhất là có cả bulk và single-cell cùng mẫu để học cách sửa sai số) | Expression + ma trận S có sẵn (LM22 hoặc tự xây) |
| Xử lý vấn đề gì | Phương sai gene giữa các donor, kích thước tế bào | Lệch thang đo bulk vs single-cell | Outlier/nhiễu gene |
| Khi nào dùng tốt | Nhiều donor, tế bào trông giống nhau (alpha/beta tụy) | Có cả bulk + single-cell của cùng mẫu | Immunophore/miễn dịch; mô có trong signature |

Khuyến nghị: chạy **nhiều hơn một thuật toán** để đối chiếu, hoặc thêm thực nghiệm vệ sinh học (hóa mô miễn dịch) để chứng minh.

### 9. RNA proportion ≠ cell proportion

Bulk đo **RNA**, không đo lượng tế bào. Ví dụ: alpha và beta tỷ lệ tế bào 50:50, nhưng alpha to hơn (chứa nhiều RNA) → máy đo 67% RNA là của alpha. Công thức: RNA proportion (k) = tỷ lệ tế bào × kích thước (RNA mass) tế bào. Muốn ra tỷ lệ tế bào thực: **chia RNA proportion cho tỷ lệ kích thước tế bào** trước khi tin kết quả.

### 10. Validate kết quả deconvolution

1. **Pseudobulk (biết đáp án):** trộn tế bào với tỷ lệ biết trước (ví dụ 30% beta, 70% alpha) → chạy deconvolution → kết quả phải đúng/gần đúng tỷ lệ trộn.
2. **Kiểm tra sinh học:** kết quả phải hợp lý với kiến thức đã biết (ví dụ HbA1c tăng thì tỷ lệ beta giảm).
3. **Thực nghiệm độc lập:** hóa mô (IHC) hoặc flow cytometry đếm trực tiếp — chính xác nhưng tốn kém.

## III. Thực hành & Workflow mẫu (Hands-on Practice / Pipeline Workflow)

### 1. Cấu trúc Colab (script shell)

- **Shell đầu tiên:** thiết lập môi trường — cài đặt package (deconvolution, ggplot...) và chuẩn bị; chạy trước, tốn thời gian.
- **Cell 1a — tải dữ liệu:** ba bộ RDS: (1) bulk 89 donor (mã GSE50244, ~32.000 gene); (2) single-cell reference 6 donor (>1.000 tế bào); (3) pseudo-bulk test đã biết tỷ lệ đáp án.
- **Cell 1b — bảng chéo:** dùng `table()` đếm số tế bào từng loại theo từng donor (ví dụ donor 1: 4 alpha, 12 beta...); `write.csv` lưu file.
- **Cell 1c — trực quan:** `ggplot` biểu đồ cột chồng: x = donor 1–6, y = số lượng tế bào, màu = loại tế bào. Nhận xét: chiều cao cột khác nhau giữa các donor (donor 4 nhiều tế bào, donor 1 ít) → **biến thiên giữa donor lớn → cần trọng số w (MuSiC) thay vì NNLS**.
- **Cell 2a/2b — chạy MuSiC:** hàm lõi `deconvolve_mu()`: đầu vào là ma trận bulk (bê), ma trận S (single-cell reference), khai báo cột chứa loại tế bào và tên donor; chỉ định 6 loại tế bào muốn tính → giúp loại bỏ tế bào nhiễu/hiếm; kết quả lưu ra biến/csv.
- **Cell 2c/2d — trích xuất & hiển thị:** lấy kết quả β, vẽ biểu đồ tỷ lệ; ví dụ beta chiếm tỷ lệ khá cao, alpha nhỏ hơn.
- **Cell 3a — gộp clinical:** merge tuổi, BMI, giới tính với tỷ lệ beta; `complete.cases` loại bệnh nhân thiếu thông tin (89 → 77 người sạch).
- **Cell 3b — linear model:** `lm()` kiểm tra tương quan HbA1c vs tỷ lệ beta sau khi trừ ảnh hưởng tuổi/BMI/giới tính; cột effect của HbA1c: **MuSiC p = 0.019 (âm, có ý nghĩa thống kê)** vs **NNLS p = 0.2 (không ý nghĩa)** → trọng số giúp MuSiC phát hiện quan hệ sinh học chính xác hơn.
- **Cell 4a — tạo pseudo-bulk:** `bulk_construct()` tạo 18 mẫu giả từ single-cell với tỷ lệ biết trước.
- **Cell 4b — sai số:** RMSE (cận phương bình phương sai số), MAD (bias trung bình), r (tương quan). Kết quả: MuSiC RMSE ≈ 0.099, MAD ≈ 0.064, r ≈ 0.938; NNLS RMSE ≈ 0.127, MAD ≈ 0.188, r ≈ 0.86 → **MuSiC sai số thấp hơn, tương quan cao hơn**.
- **Cell 4c — scatter:** x = tỷ lệ thực, y = tỷ lệ ước tính, nét đứt = đường lý tưởng. MuSiC bám sát đường chéo (đặc biệt beta/alpha); NNLS phân tán rộng (đặc biệt alpha đỏ, beta xanh).
- **Cell 4d — biểu đồ bias:** y = estimate − truth (dương = ước tính cao hơn thực tế). NNLS: alpha bị tính **cao hơn thực tế** một khoảng lớn, beta bị tính **thấp hơn** rất nhiều → gắn nhầm tín hiệu; MuSiC các cột gần như bằng phẳng.
- **Cell 4e (bài tập):** tự chạy CIBERSORT/Bisque trên pseudo-bulk để so sánh, rồi áp thuật toán thắng cho bộ dữ liệu chính (chưa biết đáp án).

### 2. Kiểm chứng sinh học HbA1c (Cell 3)

Trục x: HbA1c (đường đứt 6.5% = ngưỡng chẩn đoán đái tháo đường type 2); trục y: tỷ lệ beta ước tính. **MuSiC:** điểm đi xuống rõ theo đường hồi quy, dải tin cậy 95% bao → xu hướng chắc chắn (HbA1c tăng → beta giảm, đúng sinh học). **NNLS:** điểm phân tán hoảng loạn, đường hồi quy gần như ngang → không phát hiện được suy giảm beta.

### 3. Vì sao NNLS thất bại với alpha/beta

Alpha và beta đều là tế bào nội tiết, share nhiều gene chung. Không có trọng số điều chỉnh, NNLS dễ **nhum nhẫm lẫn**: lấy tín hiệu beta gắn sang alpha (cột alpha cao hơn hẳn, cột beta bẹp xuống ~1% ở 55/89 người trong khi MuSiC cho ~8/89... theo chiều hướng ngược lại của từng lỗi). Đây cũng giải thích vì sao NNLS không nhìn ra suy giảm beta ở bệnh nhân tiểu đường.

### 4. Ba ứng dụng của tỷ lệ tế bào

1. **Kiểm tra sinh học:** ví dụ dùng tỷ lệ beta kiểm tra tương quan nghịch với HbA1c — bộ data có "cài" lại với kiến thức sinh học thực tế hay không.
2. **Làm sạch phân tích DEG:** so sánh đái tháo đường vs khỏe mạnh có hàng nghìn gene thay đổi; đưa tỷ lệ tế bào vào mô hình thống kê để loại bỏ nhiễu: bao nhiêu thay đổi do bệnh lý thật, bao nhiêu do mẫu mất tế bào/lấy mẫu thiếu.
3. **Vi môi trường khối u / tái phân tích bulk cũ** trên các cơ sở dữ liệu công khai.

### 5. Bẫy cần tránh

| Bẫy | Hậu quả | Cách tránh |
|---|---|---|
| Đưa dữ liệu đã log-transform (VST/rlog) vào B = Sβ | Phép cộng log không tuyến tính → sai lệch hệ thống, không phải nhiễu ngẫu nhiên | Dùng đơn vị đo tuyến tính (CPM/count thô) đúng yêu cầu từng công cụ |
| Sai đơn vị đầu vào | Mỗi công cụ yêu cầu định dạng khác nhau (MuSiC cần count/CPM, MCP-counter cần FPKM...) | Đọc bảng yêu cầu đầu vào của từng tool |
| Reference thiếu loại tế bào (chạy LM22 cho mô tụy) | Tỷ lệ bị ép tổng = 1, tín hiệu tế bào tụy gắn khống lên tế bào miễn dịch → kết quả đẹp nhưng sai | Chọn S chứa đầy đủ các loại tế bào có mặt trong mẫu thực tế |
| Nhầm RNA proportion với cell proportion | Tế bào to chứa nhiều RNA bị "đếm" thừa | Chia RNA proportion cho tỷ lệ kích thước tế bào trước khi kết luận |

### 6. Bài tập tình huống: thiếu tế bào delta trong reference

Mẫu tụy thực tế chứa ~x% tế bào delta, nhưng ma trận S (thiếu delta) chỉ có alpha, beta, gamma, acinar, duct. Câu hỏi: tín hiệu delta đi đâu? **Trả lời:** tín hiệu không biến mất — thuật toán ép tổng tỷ lệ = 1 nên nó gán delta cho loại "trông giống nhất" (alpha/beta/gamma đều là nội tiết, share gene) → tỷ lệ alpha/beta bị đẩy lên cao hơn thực tế. **Cách phát hiện lỗi thiếu:** (1) nhìn **residual/phần dư**: gene đặc trưng delta (SST, PCSK1...) có phần dư rất lớn vì mô hình không giải thích được nguồn; (2) **fit index** thấp hơn bình thường; (3) chắc chắn nhất: đem nhuộm mô. **Giải pháp:** đừng dùng reference thiếu — buộc S chứa đầy đủ tế bào có mặt trong mẫu, deconvolution mới chính xác.

## IV. Tổng hợp Hỏi - Đáp trong lớp (Q&A Session)

**Q1. Deconvolution khác gì đo tỷ lệ tế bào bằng thực nghiệm?**
- **A:** Deconvolution dùng dữ liệu single-cell reference để tính ngược tỷ lệ từ chính dữ liệu bulk rẻ và số lượng lớn; không cần mô tươi (flow), không cần đắt (solus từng tế bào), nhưng phụ thuộc chất lượng reference và phải chuẩn hóa reference kỹ.

**Q2. Vì sao bulk insulin giảm không kết luận được tế bào beta suy giảm?**
- **A:** Vì cùng kết quả "giảm một nửa" có thể do (1) mỗi beta giảm sản xuất insulin (điều hòa) hoặc (2) số beta giảm (thành phần tế bào). Bulk là trung bình cộng, không phân biệt được hai nguyên nhân → cần deconvolution tách β ra.

**Q3. Có nên đưa tất cả gene vào ma trận S không?**
- **A:** Không. Càng nhiều gene nhiễu, thuật toán càng nhiễu. Gene tốt phải: marker đặc hiệu (cao ở một loại, thấp ở loại khác), ổn định giữa các donor (phương sai thấp), tránh gene hai loại cùng tiết ở mức tương đương.

**Q4. Vì sao MuSiC tốt hơn NNLS trên dữ liệu này?**
- **A:** NNLS coi mọi gene như nhau nên bị các gene phương sai cao giữa donor chi phối; MuSiC gán trọng số w = 1/variance nên ưu tiên gene đáng tin, cộng thêm hiệu chỉnh kích thước tế bào và lặp đến khi β ổn định → p-value có ý nghĩa hơn (0.019 vs 0.2), RMSE/MAD thấp hơn, r cao hơn trên pseudobulk.

**Q5. Bisque và MuSiC xử lý vấn đề gì khác nhau?**
- **A:** MuSiC xử lý nhiễu giữa các donor (trọng số gene) và kích thước tế bào; Bisque xử lý **lệch thang đo** giữa bulk và single-cell (linear rescaling từng gene) vì 3' sequencing, dissociation stress và dropout khiến mỗi gene lệch một mức khác nhau.

**Q6. Vì sao không nên chạy CIBERSORT LM22 cho dữ liệu tụy?**
- **A:** LM22 chỉ gồm tế bào miễn dịch; thiếu beta/alpha/duct, thuật toán ép tổng tỷ lệ về 100% nên gắn tín hiệu tế bào tụy vào các tế bào miễn dịch → kết quả nhìn đẹp nhưng sai sinh học. Signature phải khớp loại mô phân tích.

**Q7. Làm sao biết kết quả deconvolution là đúng khi không có đáp án?**
- **A:** Ba tầng: (1) pseudobulk trộn tế bào biết trước tỷ lệ rồi kiểm tra; (2) kiểm tra sinh học (HbA1c ↔ beta); (3) thực nghiệm độc lập (IHC, flow). Ngoài ra chạy nhiều thuật toán và so sánh — tế bào khó (beta, delta) sẽ cho r giữa các tool rất khác nhau.

**Q8. Deconvolution liên quan gì đến các bài sau (single-cell, spatial)?**
- **A:** Đây là bước trọng tâm/cửa ngõ: phải hiểu thành phần tế bào của mẫu bulk trước khi đi sâu single-cell; sau single-cell, biết vị trí tế bào trong mô chính là spatial ("spoiler" cho module sau).

## V. Tổng kết cốt lõi & Quy tắc thực hành (Key Takeaways)

1. **Bulk = trung bình có trọng số của tế bào:** B = S × β; deconvolution là giải ngược tìm β, tách "giảm phiên mã" khỏi "mất tế bào".
2. **NNLS là nền tảng nhưng naive:** đối xử đều với mọi gene; MuSiC thêm trọng số 1/variance + kích thước tế bào + lặp; Bisque thêm linear rescaling sửa lệch thang đo; CIBERSORT thêm ε-insensitive loss chống outlier.
3. **Reference quyết định tất cả:** S phải chứa đầy đủ loại tế bào có mặt trong mẫu; thiếu loại nào, tín hiệu loại đó bị gắn khống lên loại giống nhất — kết quả đẹp nhưng sai.
4. **Dùng đúng đơn vị đầu vào:** không đưa dữ liệu đã log-transform vào phương trình cộng tuyến tính; mỗi tool có yêu cầu định dạng riêng.
5. **RNA proportion ≠ cell proportion:** tế bào to chứa nhiều RNA; chia cho kích thước trước khi tin tỷ lệ.
6. **Không có thuật toán hoàn hảo:** validate bằng pseudobulk (biết đáp án) + kiểm tra sinh học + chạy ≥2 thuật toán; với tế bào nội tiết giống nhau (alpha/beta), NNLS dễ nhầm lẫn và cho p-value không ý nghĩa.

> [!NOTE]
> **Disclaimer:** Tài liệu học tập này được tổng hợp và biên soạn bởi Antigravity dựa trên nội dung transcript của khóa học. Tài liệu phục vụ mục đích học tập và tham khảo.
> Nếu còn thiếu xót, xin anh/chị vui lòng **comment** tại tab **[Issue](https://github.com/luuloi/Fighting_Cancer_with_Transcriptomics/issues)** trong Github. Xin chân thành cảm ơn.