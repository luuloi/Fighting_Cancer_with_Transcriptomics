# TÀI LIỆU HỌC TẬP: KHÓA HỌC FIGHTING CANCER WITH TRANSCRIPTOMICS 2026

## BÀI 11: INPUT DATA, NORMALIZATION & PCA — TỪ COUNT MATRIX TỚI TRỰC QUAN HOÁ DỮ LIỆU

*(Input Data, Normalization & PCA)*

- **Link bài giảng (YouTube):** [Live](https://www.youtube.com/live/8TXTnbBsIic?si=ejpiky2TfwYWQmiV)
- **Link notebook thực hành (Colab):** [lecture-11_normalization_pca.ipynb](https://colab.research.google.com/drive/1E5RrfwmMMf7YuZyCfAm3VuXfy3OJL7OP?usp=sharing) ([local](./lecture-11_normalization_pca.ipynb))
- **Giảng viên / người trình bày:** Nguyễn Anh Đức — 15/11/2026

> [!TIP]
> **Phạm vi bài này:** Bài 11 nối tiếp phần alignment của bài 08: đầu vào là **count matrix** do featureCounts/HTSeq sinh ra. Bài đi theo **hai nhánh** của một RNA-seq workflow hoàn chỉnh: (1) **normalize** để chuẩn bị phân tích differential expression, (2) **QC** bằng **data transformation + PCA + heatmap** để đảm bảo dữ liệu sạch trước khi tin vào bất cứ kết luận sinh học nào. Triết lý của bài: *raw count không đáng tin ở mặt số học; PCA không mặc nhiên giải thích bằng treatment; mỗi quyết định "bỏ mẫu" phải có bằng chứng.*

---

### I. TỪ VỰNG & THUẬT NGUYÊN (GLOSSARY)

> **Ghi chú:** transcript PhoWhisper phiên âm tiếng Anh sang tiếng Việt ("di sích" = DESeq2, "ro khao / rô cao" = raw count, "rít" = read, "sâm bộ / sân bồ" = sample, "chin / chi" = gene, "nê gát típ" = negative binomial, "phồi son / loại son" = Poisson, "sai phếch tờ" = size factor, "lock thu / lốc xu" = log2, "r lốc" = rlog, "bca / bê xê" = PCA, "hitmark" = heatmap, "lai bồ" = label, "hack tới sức cao" = HTSeq-count, "ply băng tru" = `blind = TRUE`). Toàn bộ được chuẩn hóa trong tài liệu này.

| Thuật ngữ (Term) | Ý nghĩa (Definition) |
| :--- | :--- |
| **count matrix** | Ma trận count. Hàng = gene ID, cột = mẫu, giá trị = **số read** ánh xạ vào gene đó trong mẫu đó. Dạng **số tự nhiên**, raw. |
| **colData / metadata** | Bảng mô tả mẫu **tự tạo**: mỗi hàng một mẫu, các cột ghi nhóm (`treatment`, `group`, giới tính, bệnh nhân…). Dùng để chọn mẫu và phân nhóm theo tiêu chí phân tích. |
| **biological replicate** | Mẫu từ các cá thể **độc lập** (5 con chuột khác nhau, 3 bệnh nhân khác nhau). Bộ mẫu trong bài là biological replicate. |
| **technical replicate** | Cùng một mẫu, chia ra, giải trình tự nhiều lần. Khóa nhấn mạnh: **không** phải loại replicate trong dataset bài này. |
| **histogram** | Biểu đồ phân bố tần suất count. Đa số gene có **0 read**, một số gene có **rất nhiều read** → phân bố **rất lệch**. |
| **Poisson distribution** | Phân bố một tham số λ. Dấu hiệu nhận biết: **variance = mean**. Dữ liệu đếm lý tưởng theo Poisson. |
| **mean–variance plot** | Mỗi chấm là một gene: trục x = mean count, trục y = variance. Nếu dữ liệu Poisson, **mọi chấm nằm trên đường y = x**. |
| **overdispersion** | Hiện tượng **variance ≫ mean**. Dấu hiệu đặc trưng của dữ liệu RNA-seq: Poisson **không dùng được**. |
| **Negative Binomial (NB)** | Phân bố **hai tham số**: μ (expected expression) và α (dispersion). Cho phép variance > mean. Là mô hình DESeq2 dùng. |
| **dispersion (α)** | Tham số điều khiển **độ phân tán** của dữ liệu quanh mean. α = 0 → về Poisson; α càng lớn → spread càng rộng. |
| **sequencing depth** | Tổng số read một mẫu nhận được. Mẫu giải trình tự **sâu hơn** có count cao hơn ở **mọi gene** — không phải biểu hiện cao hơn. |
| **gene length** | Độ dài gene. Gene dài hơn (nhiều exon hơn) nhận nhiều read hơn trong **cùng một mẫu**. |
| **RNA composition** | Thành phần thư viện. Một gene biểu hiện **quá mức** chiếm phần lớn read → các gene khác bị hạ thấp **giả tạo**. |
| **CPM** | Counts Per Million — chuẩn hóa theo tổng read. Xử lý **depth**; không xử lý gene length, không xử lý composition. |
| **TPM** | Transcripts Per Million — chuẩn hóa theo độ dài, rồi theo tổng. Xử lý **depth + gene length**; không xử lý composition. |
| **FPKM** | Fragments Per Kilobase per Million — bản paired-end của TPM. Cùng giới hạn như TPM. |
| **median-of-ratios** | Thuật toán chuẩn hóa của **DESeq2**: geometric mean → ratio → **median** (size factor) → chia. Xử lý **depth + RNA composition**. |
| **geometric mean** | Trung bình nhân: nhân các giá trị rồi lấy căn bậc n. Ổn định hơn trung bình cộng khi có gene count khổng lồ. |
| **size factor** | Median của các ratio (sample / reference), **mỗi mẫu một giá trị**. DESeq2 dùng nó làm normalization factor. |
| **normalized count** | raw count / size factor. Ra **số thập phân**; dùng để **hiển thị/so sánh**, không dùng cho kiểm định thống kê. |
| **pseudocount** | Giá trị **+1** cộng vào mọi count để log2(0) xác định. **Tác dụng phụ:** phóng đại biến thiên ở vùng count thấp. |
| **log2 transform** | Biến đổi log cơ số 2: nén khoảng cách ở vùng count cao. log2(1)=1, log2(2)=2, log2(1024)=10. |
| **rlog (regularized log)** | Log có **shrinkage**: gene count thấp bị kéo về giá trị fitted/trung bình. Làm phẳng dữ liệu, ổn định cho trực quan. Chậm khi số mẫu lớn. |
| **VST (variance stabilizing transformation)** | Biến đổi dựa trên **quan hệ mean–variance** của từng nhóm gene. Nhanh, dùng được cho **tập mẫu lớn** (hàng trăm mẫu). |
| **`blind = TRUE`** | Chế độ **mù** khi transform: không cho model biết mẫu nào thuộc nhóm nào → không bị bias bởi metadata, giữ tính công bằng khi trực quan hóa. |
| **PCA** | Principal Component Analysis — **giảm chiều**: từ vài chục ngàn gene (vài chục ngàn chiều) về 2–4 chiều để quan sát tương quan giữa các mẫu. |
| **PC1 / PC2 / PC3** | PC1 = hướng **variance lớn nhất**; PC2 = hướng **vuông góc** PC1, variance lớn thứ hai; PC3 = variance lớn thứ ba. Không mặc nhiên là hướng của treatment. |
| **biplot / scatter plot PCA** | Mỗi chấm là **một mẫu**. Mẫu gần nhau = profile biểu hiện gene **giống nhau**; mẫu xa nhau = khác nhau. |
| **heatmap** | Ma trận gene × mẫu tô màu theo giá trị, kèm clustering. So sánh **pairwise** từng cặp mẫu. |
| **hierarchical clustering** | Cây phân cụm dựng từ khoảng cách pairwise giữa các mẫu/gene. |
| **correlation cutoff (0.8)** | Ngưỡng tương quan giữa hai mẫu. Cùng một loài (mouse): correlation **< 0.8** → nghi mẫu nhiễm/mẫu lỗi → loại. |
| **swap** | Tráo mẫu / gắn nhãn nhầm (lộn tube, lộn label) ở bước giải trình tự → PCA lệch theo dòng/nhãn. |
| **top 500 genes** | PCA mặc định chỉ chọn **500 gene biến thiên mạnh nhất** để dựng không gian. |
| **nuisance / batch factor** | Yếu tố nhiễu không muốn đo: giới tính, lồng, dòng chuột, lô giải trình tự — tạo biến thiên **lớn hơn** tín hiệu thuốc. |
| **linear regression** | Mô hình `design ~ nuisance + treatment`: cho phép tách phần biến thiên do treatment ra khỏi phần do nuisance. |

---

### II. NỘI DUNG LÝ THUYẾT & KỸ THUẬT CHI TIẾT

#### 1. Vị trí của bài trong pipeline

Bài nối tiếp bài 08: sau FASTQC → STAR alignment → **featureCounts / HTSeq-count**, ta có file output là **count matrix**. Bài này xử lý chính file đó:

```
FASTQ ── FASTQC ── STAR ── featureCounts/HTSeq ──► count matrix (raw)
                                                        │
                                                        ├── Nhánh A: normalize → phân tích DGE (differential gene expression)
                                                        └── Nhánh B: QC = data transformation → PCA → heatmap
```

> [!IMPORTANT]
> **Thứ tự làm việc:** normalize → transform → QC **trước khi** kết luận sinh học. Mục đích là đảm bảo dữ liệu đạt độ sạch lớn nhất, để không **nhầm lẫn giữa tín hiệu nhiễu và tín hiệu sinh học**.

#### 2. Cấu trúc count matrix

| Thành phần | Ý nghĩa |
| :--- | :--- |
| **Cột** | Mỗi cột là **một mẫu** |
| **Hàng** | Mỗi hàng là **một gene** (gene ID / symbol) |
| **Giá trị trong ô** | **Số read** ánh xạ vào gene đó ở mẫu đó — số tự nhiên |
| **colData / metadata** | Bảng tự tạo: chọn mẫu muốn phân tích, phân nhóm theo tiêu chí (`treatment`, giới tính, bệnh nhân…) |

Kiểm tra nhanh bằng histogram: **rất nhiều gene không có read nào**, và **một số gene có rất nhiều read** → phân bố **không đồng đều** giữa các gene. Ba nguyên nhân của độ lệch này:

1. **Độ sâu giải trình tự** (sequencing depth) — mẫu giải trình tự nhiều lần hơn.
2. **Độ dài gene** (gene length).
3. **Thành phần RNA** (RNA composition) trong từng mẫu.

Ba điều này là lý do **không thể** lấy raw count đi phân tích DGE ngay. Bắt buộc **normalize** để đảm bảo tín hiệu khác biệt giữa các mẫu là do **biểu hiện thật**, không do **nhiễu**, lỗi kỹ thuật, hay lỗi chuẩn bị thư viện.

#### 3. Từ Poisson tới Negative Binomial

**(a) Giả thuyết đầu tiên: Poisson.** Với RNA-seq, số gene rất lớn, xác suất một gene biểu hiện khác nhau giữa hai mẫu là thấp — khá khớp điều kiện đầu vào của Poisson.

**(b) Kiểm định bằng plot mean–variance.** Mỗi chấm là một gene: x = mean count, y = variance. **Quy định của Poisson là variance = mean**, nên nếu dữ liệu Poisson, mọi chấm phải nằm trên đường đỏ `y = x`.

**(c) Thực tế:** variance **lớn hơn mean rất nhiều**. Đây là **đặc trưng** của dữ liệu RNA-seq (và dữ liệu sinh học nói chung): độ sai khác giữa các gene khá lớn → Poisson **bị loại**, chuyển sang **Negative Binomial**.

**(d) NB thêm tham số α (dispersion)** — tham số điều khiển **độ phân tán** dữ liệu.

Ví dụ lớp dùng (đo chiều cao một lớp học, mean chung là 1.50 m ở cả ba hình):

| Độ phân tán | Range chiều cao trong lớp | Đọc ra |
| :--- | :--- | :--- |
| α = 0 (Poisson) | 1.43 – 1.64 m | Chênh lệch giữa các bạn **nhỏ** |
| α trung bình | rộng hơn | Chênh lệch trung bình |
| α lớn | 1.20 – 1.70 m | **Cùng mean**, nhưng spread rất rộng |

Dữ liệu RNA-seq chính dạng α lớn: **mean cố định, variance lớn hơn nhiều**. NB khớp xu hướng này.

**(e) Công thức tổng quát của NB:** phân bố của count `y` bị chi phối bởi hai yếu tố — **expected expression (μ)** và **α (dispersion)**.

#### 4. Vì sao nhìn mean là chưa đủ: ví dụ control vs treatment

Thí nghiệm: **control** và **treatment**, mỗi nhóm **5 biological replicate** (5 con chuột độc lập).

- Mean count nhóm treatment **nhỏ hơn** mean count nhóm control.
- Nếu dữ liệu theo Poisson → kết luận "thuốc làm gene tăng/giảm" là **chắc chắn**.
- Nhưng dữ liệu là NB: **độ sai khác giữa các mẫu trong cùng nhóm có thể rất lớn**.
- Analogy lớp dùng: lớp 5A mean 1.6 m, lớp 5B mean 1.7 m. **Không phải** bạn nào của 5B cũng cao hơn bạn của 5A — trong 5B có bạn 1.2 m, 1.4 m.

Cú twist: NB cho phép hỏi "sai khác trong nhóm có **đủ lớn** để làm kết quả 'thuốc có tác dụng' **bị bác bỏ** hay không". Đây chính là nội dung kiểm định thống kê trong DGE.

#### 5. Ba bias cần normalize

**(a) Sequencing depth.** Sample A có count gấp đôi sample B ở mọi gene. Lý do: sample A được giải trình tự **nhiều lần hơn**, không phải gene ở A biểu hiện mạnh hơn.

**(b) Gene length.** Gene nào dài hơn thì nhận nhiều read hơn trong **cùng một mẫu** — không phải biểu hiện nhiều hơn.

**(c) RNA composition.** Hai sample có số gene như nhau, gene so sánh cũng tương đương, nhưng một gene bị **đột biến/tác động** khiến nó biểu hiện **quá mức**, lấn át các gene còn lại. Analogy lớp dùng: trong phòng đông người nói chuyện bình thường, **một người cầm mic hát**. Ghi âm lại → chủ yếu nghe tiếng hát; những người kia "nhỏ" không phải vì họ chủ động nói nhỏ, mà vì mic chỉ thu tiếng hát. Hệ quả: gene bị lấn át bị kết luận **nhầm là bị bất hoạt/ức chế** → kết luận sai.

**(d) Bảng phương pháp:**

| Phương pháp | Depth | Gene length | RNA composition |
| :--- | :--- | :--- | :--- |
| **CPM** | ✅ | ❌ | ❌ |
| **TPM** | ✅ | ✅ | ❌ |
| **FPKM** | ✅ | ✅ | ❌ |
| **median-of-ratios (DESeq2)** | ✅ | *(không xử lý)* | ✅ |

> [!NOTE]
> **Vì sao bài không cần gene length:** phân tích của bài là **cùng một gene ở các mẫu khác nhau**, nên gene length không đổi giữa các mẫu → bias gene length không xuất hiện. Bài tập trung **median-of-ratios** vì nó giải quyết **depth + RNA composition**.

#### 6. Median-of-ratios qua 4 bước (phương pháp DESeq2)

Bối cảnh ví dụ: 2 mẫu (untreated, treated), các gene với số read tương ứng.

**Bước 1 — geometric mean reference per gene (nhân các raw count rồi căn bậc n).**

Câu hỏi lớp nêu: *tại sao trung bình nhân, không trung bình cộng?* Trả lời: gene X có thể cho tới **10,000 read**, bật lên hẳn so với các gene khác → gây **nhiễu cục bộ**. Trung bình cộng bị kéo tăng rất mạnh; **trung bình nhân** giảm nhiễu cục bộ, tạo tham chiếu **ổn định hơn** và **đại diện cho nhiều gene hơn**.

Ví dụ số, 5 mẫu, gene có count `10000, 100, 100, 100, 100`:

| Phép trung bình | Kết quả |
| :--- | :--- |
| Arithmetic mean | **2080** — bị gene 10,000 kéo |
| **Geometric mean** | **251** — ở thang của các gene "thường" |

**Bước 2 — ratio: raw count / geometric mean, cho từng gene ở từng mẫu.** Gene có count = 0 → **không sử dụng** (loại khỏi bước tính ratio).

**Bước 3 — median của các ratio trong một mẫu = size factor.** "Median" chính là tên phương pháp. Mỗi mẫu một size factor.

**Bước 4 — normalized count = raw count / size factor.**

Ví dụ số sạch (các gene nền tỉ lệ thuận nhau để size factor xác định rõ — lớp chọn các gene có count gần nhau để dễ tính tay; dữ liệu thật ratio sẽ tản và median picking ở giữa):

| Gene | raw untreated | raw treated | geometric mean | ratio untreated | ratio treated |
| :--- | :--- | :--- | :--- | :--- | :--- |
| G1 | 300 | 1000 | 547.72 | 0.5477 | 1.8257 |
| G2 | 150 | 500 | 273.86 | 0.5477 | 1.8257 |
| G3 | 30 | 100 | 54.77 | 0.5477 | 1.8257 |
| **G4 (gene C của lớp)** | **6** | **20** | 10.95 | 0.5477 | 1.8257 |

| Size factor | Untreated | Treated |
| :--- | :--- | :--- |
| median của ratio | **0.5477** | **1.8257** |

Normalized count G4: untreated `6 / 0.5477 = 10.95`, treated `20 / 1.8257 = 10.95` → **bằng nhau**.

> [!IMPORTANT]
> **Kết luận bị đảo:** raw treated 20 vs raw untreated 6 đọc là "gene G4 tăng biểu hiện **gấp 3 lần** khi dùng thuốc". Sau normalize, gene **gần như không đổi**. Toàn bộ khoảng cách đó là **do depth**, không phải do thuốc. Normalize đánh giá gene trên từng mẫu **công bằng hơn** và loại bỏ nhiễu.

Cùng số count cao nhưng size factor khác nhau → đó là cách lọc bớt nhiễu.

#### 7. Normalized count ra số thập phân — có sai không?

Kết quả normalize **không còn là số tự nhiên** (10.95, 3.46…), trong khi count phải là số read nguyên ("không thể là nửa read"). Trả lời của bài:

- **Không làm sai.** Con số thập phân là bình thường của chuẩn hóa.
- **DESeq2 không tính ra số này để phân tích.** DESeq2 dùng **trực tiếp raw count** đưa vào **hệ Negative Binomial**, cùng size factor.
- Bốn bước tay làm ở trên có mục đích: cho người phân tích **nhìn thấy** bản chất, và **thấy được độ chính xác** của dữ liệu sau khi loại 3 yếu tố nhiễu. Số normalized dùng cho **cảm quan và trực quan hóa**, **không** dùng cho kiểm định sâu.

#### 8. Data transformation: log2 → pseudocount → rlog → VST

**(a) Vì sao phải transform.** Raw count có đường cong đi lên rất mạnh: gene count quá lớn không biểu diễn được trên biểu đồ; PCA **không vẽ được** trực tiếp từ raw count — các điểm **không ổn định** để đọc tương quan giữa các nhóm. Bắt buộc **nén dữ liệu** xuống không gian biểu diễn được.

**(b) log2.** Từ gene 0 read → 1 read khoảng cách lớn; càng nhiều read, khoảng cách giữa các gene **càng hẹp dần** → nén được.

**(c) Pseudocount +1.** Dùng `log2(count + 1)` vì `log2(0) = -Inf`. **Vấn đề sinh ra:** gene biểu hiện thấp bị phóng đại. 0 → 1 là nhảy **100%** (tăng gấp đôi), trong khi gene biểu hiện cao thay đổi rất ít. Trong DGE, thay đổi nhỏ ở gene thấp sẽ tạo **tín hiệu significant giả**.

**(d) rlog (regularized log).** Vẫn là log, nhưng xử lý gene biểu hiện thấp: tính biểu hiện của **từng gene trên từng mẫu**, lấy **giá trị trung bình của cả tập**, rồi **kéo và thu hẹp khoảng cách** giữa giá trị riêng và giá trị trung bình (shrinkage). Kết quả: dữ liệu **ổn định, phẳng**, sẵn sàng cho trực quan hóa.

**Nhược điểm:** tính **gene × mẫu** → rất lâu. 10–20 mẫu thì tốt; **~200 mẫu thì không còn tốt**.

**(e) VST (variance stabilizing transformation).** Cùng mục đích (giảm noise từ gene count thấp và gene count quá cao), nhưng thay vì shrink từng giá trị, VST **mô phỏng quan hệ mean–variance** của từng nhóm gene → **nhanh hơn** và làm được trên **tập mẫu lớn**. Thực hành dùng VST chủ yếu vì nhanh và hợp tập mẫu lớn.

| Phép | Cơ chế | Tốc độ | Quy mô mẫu |
| :--- | :--- | :--- | :--- |
| **log2 (count + 1)** | Nén log, pseudocount | Nhanh | Mọi quy mô, nhưng vùng count thấp bị phóng đại |
| **rlog** | Shrinkage về fitted value | Chậm | 10–20 mẫu |
| **VST** | Mô hình mean–variance | Nhanh | Hàng trăm mẫu |

**(f) `blind = TRUE`.** Quá trình transform **không được** cung cấp metadata (mẫu nào thuộc nhóm nào) → tránh bias, đảm bảo tính ngẫu nhiên/công bằng; nhiệm vụ của transform là giảm hỗn loạn giữa gene biểu hiện quá thấp và quá cao, không phải làm đẹp theo nhóm.

#### 9. PCA: giảm chiều và cách đọc

**(a) Không thể đọc trực tiếp** một count matrix vài chục ngàn gene × nhiều mẫu, cũng không thể trực quan hóa dữ liệu vài chục ngàn chiều. PCA đưa **vài chục ngàn chiều về không gian 2 chiều** để quan sát tương quan giữa các mẫu.

**(b) PC1** = hướng có **variance lớn nhất** — không phải "sai khác của hai mẫu", mà là hướng hình thành bởi **đóng góp của rất nhiều gene**. **PC2** = hướng **vuông góc** PC1, variance lớn thứ hai.

**(c) Cảnh báo cốt lõi:** PC1/PC2 chỉ là hướng biến thiên **lớn nhất**, **chưa chắc** là hướng do treatment/biological condition cần tìm.

**(d) Đọc biplot:** mỗi chấm là một mẫu. Mẫu gần nhau = biểu hiện gene **giống/tương tự nhau**; mẫu xa nhau = khác nhau.

#### 10. Case study 12 con chuột (4 yếu tố): cách truy xuất nguyên nhân

Bối cảnh: 12 mẫu (12 con chuột), chia theo **dòng chuột**, **chuồng (3 lồng)**, **giới tính**, **treatment (chích thuốc / không chích)**.

| Tô màu theo | Kết quả trên PC1/PC2 | Kết luận |
| :--- | :--- | :--- |
| **Treatment** | **Hỗn loạn, không phân cụm** | PC1/PC2 **không** do thuốc |
| **Chuồng (1, 2, 3)** | Không tách | Ăn/uống/ánh sáng/nhiệt độ chung **không** tạo biến thiên lớn nhất |
| **Giới tính** | **PC2 chia đôi** Male / Female | PC2 **bị chi phối bởi giới tính** |
| **Dòng chuột** | Tách một phần, vài mẫu lệch vị trí | Nghi **swap / label nhầm** / thao tác nhầm ở bước giải trình tự |
| **PC3, PC4** | **PC3 chia đôi** thành 2 nhóm Treatment | **Chiều biến thiên thứ 3** mới là chiều của thuốc |

Diễn giải của lớp:

- Thuốc chỉ tác động **vài chục gene**, tham gia **1–2 pathway**.
- Khác biệt **đực/cái** về **hoá môn + chuyển hoá** → **vài trăm, vài ngàn gene** khác biệt → biến thiên **lớn hơn** thuốc → **chiếm** PC1/PC2.
- **Kiểm tra swap:** nếu đổi màu đỏ ↔ xanh thì dòng chuột trở thành chi phối PC1 → dấu hiệu **lộn nhãn giữa hai nhóm**.
- **Bài học:** **không mặc định** PC1/PC2 = điều mình muốn. PCA phụ thuộc mức độ biểu hiện của gene, nên PC1 bị yếu tố **chiếm nhiều gene hơn** dẫn trước.

> [!WARNING]
> **PC1/PC2 có thể là "yếu tố không mong muốn".** Khi PCA không cho cụm theo treatment, việc cần làm là **truy xuất nguyên nhân** (color-by từng factor) rồi quyết định: tiếp tục, đổi design, hay loại mẫu.

#### 11. Heatmap & hierarchical clustering: ngưỡng 0.8

Sau PCA, làm thêm **heatmap / hierarchical clustering** — so sánh **pairwise**, đọc rõ **khoảng cách giữa các mẫu**.

Quy tắc lớp nêu (thí nghiệm dùng **cùng một loài** — chuột, có thể nhiều dòng):

- Khoảng cách/tương quan giữa các mẫu **phải trên 0.8**.
- Một khi **chạm mức 0.8** (≈ khác biệt lớn) → khả năng cao đó là **mẫu bị nhiễm / mẫu bị lỗi** (mẫu khác loài, chuột đã chết, yếu tố nhiễu) → **loại mẫu đó ra**.
- Lý do: mọi con chuột dùng chung phần lớn gene cho mục tiêu "tồn tại như một con chuột", nên correlation giữa chúng phải cao, cho dù khác dòng/khác thuốc.

Heatmap không thay thế PCA: nó **bổ sung dẫn chứng** để ra quyết định **bỏ mẫu nhiễm**, và giải thích các bất thường khi đọc PCA.

#### 12. Loại biến thiên không mong muốn: linear regression

Câu hỏi lớp nêu: *đã biết giới tính là yếu tố chi phối mạnh nhất, làm sao loại nó ra để tìm signal của thuốc?* Trả lời: dùng **linear regression** (design `~ nuisance + treatment`) — R cho phép loại phần biến thiên không mong muốn và tập trung vào phần biến thiên do treatment tạo ra.

#### 13. Mini workflow và mục tiêu cuối

```
count matrix (raw)
   ├── NORMALIZE ──► phân tích DGE ──► gene table, volcano plot
   └── QC ──► data transformation (log2 / rlog / VST) ──► PCA (top 500 gene) ──► heatmap
              mục tiêu: ổn định dữ liệu, giảm noise do technical factor,
              loại tín hiệu sai khác không mong muốn, chọn dữ liệu sạch nhất
```

QC không tạo kết luận sinh học. QC **cho phép tin** kết luận sinh học.

---

### III. THỰC HÀNH & WORKFLOW MẪU (COLAB)

> [!NOTE]
> Code trong mục này lấy **nguyên văn từ notebook thực hành** của người trình bày: [`lecture-11/lecture-11_normalization_pca.ipynb`](./lecture-11_normalization_pca.ipynb) — R kernel (`ir`), 68 cell, **đã chạy và có output thật**. Bản trên Colab: [lecture-11_normalization_pca.ipynb](https://colab.research.google.com/drive/1E5RrfwmMMf7YuZyCfAm3VuXfy3OJL7OP?usp=sharing).

#### 1. Dataset thực hành

- **Dataset:** [NCBI GEO **GSE251845**](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE251845) — bulk RNA-seq **ung thư đại trực tràng**, **44 mẫu**, **22 cặp** tumor / adjacent normal. File count do nhóm nghiên cứu đưa trên GEO: `GSE251845_htseq_raw_counts.csv.gz` — **HTSeq raw counts**, không phải TPM/FPKM.
- **Ma trận đầy đủ:** `dim(ge_matrix)` = **60,610 hàng × 44 cột**. Hàng = Ensembl gene ID (`ENSG…`), cột = sample, giá trị = **số read HTSeq gán cho gene** ở mẫu đó (raw integer counts, chưa chia library size, chưa log, chưa transform).
- **5 hàng bắt đầu bằng `__`** (`__no_feature`, …) là thống kê read của HTSeq, **không phải gene** → bỏ trước khi phân tích. Sau khi bỏ: **60,605 × 6**.
- Notebook chọn **3 cặp bệnh nhân 30, 31, 32** → 6 mẫu `30N_htseq.out, 31N_htseq.out, 32N_htseq.out, 30C_htseq.out, 31C_htseq.out, 32C_htseq.out` (**`C` = tumor**, **`N` = adjacent normal**).
- Mẫu **Normal** là mô đại tràng **bình thường lân cận khối u**, **không phải** người healthy → 3 cặp là **paired trong cùng bệnh nhân** (biological replicate, không phải technical replicate).
- Preview `ge_matrix[1:5, 1:6]` hiện **6 cột đầu** (`24C, 24N, 27C, 27N, 29C, 29N`) — notebook ghi rõ: **6 cột đầu hiện ra chưa có nghĩa đã chọn 6 mẫu**.
- **Phạm vi buổi này:** exploratory analysis, **chưa kiểm định differential expression**; DEG thuộc buổi **BD1.2**.

#### 2. Cài package (~8 phút)

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager", repos = "https://cloud.r-project.org")

if (!requireNamespace("DESeq2", quietly = TRUE))
  BiocManager::install("DESeq2", ask = FALSE, update = FALSE)

library(DESeq2)
options(repr.plot.width = 9, repr.plot.height = 6)
```

Trên Colab: **Runtime → Change runtime type → R**, rồi **Runtime → Run all** (mọi cell trong notebook là **R**, cần Internet để tải dữ liệu từ NCBI và cài package lần đầu). Cell cài package chạy một lần, **~8 phút** — lớp khuyên chạy cùng nhau để được hỗ trợ khi gặp khó.

> [!NOTE]
> **HTSeq vs featureCounts:** cấu trúc file count gần giống nhau, kết quả gần giống nhau. HTSeq cung cấp thêm thông tin về **read map nhiều lần** (read alignment nhiều vị trí, không phải read độc lập). Cứ yên tâm dùng file nào đã có.

#### 3. Tải raw counts từ GEO và đọc count matrix

```r
url <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE251nnn/GSE251845/suppl/GSE251845_htseq_raw_counts.csv.gz"
download.file(url, "GSE251845_counts.csv.gz", mode = "wb")

ge_matrix <- read.csv(gzfile("GSE251845_counts.csv.gz"),
                      row.names = 1, check.names = FALSE)

dim(ge_matrix)          # 60610 x 44
ge_matrix[1:5, 1:6]     # Preview 5 genes and 6 samples
colnames(ge_matrix)     # All 44 sample names
```

`row.names = 1` dùng cột Gene ID làm tên hàng; `check.names = FALSE` giữ nguyên tên mẫu gốc từ GEO (R không đổi `30N_htseq.out` thành `X30N_htseq.out`).

#### 4. Chọn 3 Normal + 3 Tumor, bỏ dòng `__`

```r
samples <- c("30N_htseq.out", "31N_htseq.out", "32N_htseq.out",
             "30C_htseq.out", "31C_htseq.out", "32C_htseq.out")

ge_subset <- ge_matrix[, samples]
ge_subset <- ge_subset[!grepl("^__", rownames(ge_subset)), ]

dim(ge_subset)      # 60605 x 6
```

Notebook **giữ `ge_matrix` (44 mẫu)** và tạo `ge_subset` (6 mẫu) để sau này dễ đổi lựa chọn. Bộ 3 Normal + 3 Tumor mỗi nhóm là **biological replicate** (không phải technical replicate).

#### 5. Metadata và paired design

```r
pheno_matrix <- data.frame(
  condition = factor(c("Normal", "Normal", "Normal",
                       "Tumor", "Tumor", "Tumor"),
                     levels = c("Normal", "Tumor")),
  patient = factor(c("30", "31", "32", "30", "31", "32")),
  row.names = samples
)

identical(colnames(ge_subset), rownames(pheno_matrix))   # TRUE
```

**Tên hàng metadata phải theo đúng thứ tự tên cột của count matrix** — notebook kiểm tra bằng `identical()` trước khi đi tiếp.

```r
dds <- DESeqDataSetFromMatrix(
  countData = ge_subset,
  colData = pheno_matrix,
  design = ~ patient + condition
)
```

- `countData` là bảng gene × sample **raw integer counts** — **không** dùng TPM, FPKM hay counts đã log.
- `design = ~ patient + condition` là **paired design**: mỗi người có 1 mẫu normal lân cận u + 1 mẫu tumor, `patient` mang thông tin ghép cặp. Design này thích hợp để mô hình hóa ảnh hưởng bệnh nhân khi học differential expression ở **BD1.2**.
- **Quan trọng:** ghi `patient` vào design **không tự động loại** ảnh hưởng bệnh nhân khỏi PCA.

#### 6. Mổ xẻ raw count

```r
hist(log10(counts(dds)[, "30N_htseq.out"] + 1), breaks = 40,
     col = "lightblue", border = "white",
     main = "Raw count distribution: 30N",
     xlab = "log10(raw count + 1)",
     ylab = "Number of genes")
```

Histogram vẽ **một mẫu (30N)** trên thang `log10(count + 1)` **chỉ để dễ nhìn**: rất nhiều gene 0 read, gene count trung bình, và một số gene có **10^4 read** → phân bố không đồng đều → **không dùng được** mô hình áp dụng cho phân bố chuẩn. Notebook nhấn: đây là **biểu đồ mô tả**, không phải chuẩn hóa dữ liệu.

#### 7. Lọc gene không biểu hiện

Mục tiêu phân tích là **sự biểu hiện khác nhau của cùng một gene giữa các mẫu**, nên gene quá ít count bị bỏ:

```r
keep <- rowSums(counts(dds) >= 10) >= 2   # >= 10 count, toi thieu trong 2 mau
dds <- dds[keep, ]
dim(dds)                                    # 20108 x 6
```

> [!NOTE]
> **Ngưỡng lọc phụ thuộc dataset.** Notebook đi từ **60,605 gene** (sau khi bỏ 5 dòng `__`) xuống **20,108 gene**. Tiêu chí `≥ 10 count trong ≥ 2 mẫu` là ngưỡng **minh họa**, không phải tiêu chuẩn chung; mức lọc phải đổi theo mẫu/loại mô đang phân tích. Lọc gene giảm nhiễu và thời gian tính toán, **không thay đổi raw counts** của gene còn lại.

Ba thao tác rất dễ nhầm (bảng nguyên văn trong notebook):

| Thao tác | Thay đổi gì? |
|---|---|
| **Sample selection** | Từ 44 xuống 6 cột |
| **HTSeq row removal + gene filtering** | Giảm số hàng, giữ nguyên counts ở gene còn lại |
| **Normalization** | Tính size factors để đưa các mẫu về thang so sánh phù hợp |

#### 8. Tổng counts ở các gene còn lại — trước chuẩn hóa

```r
library_size <- colSums(counts(dds))
labels <- c("30N", "31N", "32N", "30C", "31C", "32C")
barplot(library_size / 1e6,
        names.arg = labels,
        col = rep(c("skyblue3", "salmon"), each = 3),
        ylab = "Retained gene counts (millions)",
        main = "Counts after gene filtering, before normalization",
        las = 1)
```

| Mẫu | Retained counts | Size factor | Median-of-ratios trước | Median-of-ratios sau |
|---|---:|---:|---:|---:|
| **30N** | 50,846,704 (50.8 M) | **0.861** | 0.861 | **1** |
| **31N** | 44,538,615 (44.5 M) | **1.032** | 1.032 | **1** |
| **32N** | 59,492,397 (59.5 M) | **1.040** | 1.040 | **1** |
| **30C** | 28,692,284 (28.7 M) | **0.716** | 0.716 | **1** |
| **31C** | 60,213,475 (60.2 M) | **1.432** | 1.432 | **1** |
| **32C** | 43,445,421 (43.4 M) | **1.037** | 1.037 | **1** |

Đây là **assigned counts ở các gene được giữ lại**, **không phải** tổng reads từ FASTQ. Các mẫu có tổng counts khác nhau **không** đủ để kết luận đó là khác biệt biểu hiện sinh học, vì chưa xét yếu tố kỹ thuật.

#### 9. Size factors — median-of-ratios của DESeq2

```r
dds <- estimateSizeFactors(dds)
sizeFactors(dds)
```

Size factor **không tỉ lệ với tổng counts**: **31C** có thư viện lớn nhất (60.2 M) và size factor **1.432** → counts của mẫu này bị **chia đi** khi chuẩn hóa; **30C** có thư viện nhỏ nhất (28.7 M) và size factor **0.716** → counts được **nhân lên**. `sizeFactors(dds)` **không đồng nghĩa** với `colSums(counts(dds))`.

#### 10. Median-of-ratios tính tay — ví dụ nguyên văn trong notebook

2 mẫu **A/B**, 4 gene, dữ liệu **minh họa** (không phải GSE251845):

| Gene | Raw A | Raw B | Geometric mean | A / GM | B / GM |
|:---|---:|---:|---:|---:|---:|
| G1 | 10 | 20 | 14.14 | 0.707 | 1.414 |
| G2 | 20 | 40 | 28.28 | 0.707 | 1.414 |
| G3 | 30 | 60 | 42.43 | 0.707 | 1.414 |
| G4 | 40 | 40 | 40.00 | 1.000 | 1.000 |

- **Size factor A** = median(0.707, 0.707, 0.707, 1.000) ≈ **0.707**; **size factor B** = median(1.414, 1.414, 1.414, 1.000) ≈ **1.414**.
- Với G1: normalized A = 10 / 0.707 ≈ **14.14**, normalized B = 20 / 1.414 ≈ **14.14** → cùng một nguyên lý như trường hợp raw **20 vs 6** trong bài giảng: khoảng cách ban đầu là **do depth**, không phải do thuốc.
- **Tại sao median?** Median chịu tốt hơn một nhóm gene đổi mạnh; phương pháp dựa vào giả định **đa số gene không thay đổi hệ thống theo cùng một chiều**.

#### 11. Kiểm chứng median-of-ratios bằng code — trước và sau

```r
positive_genes <- rowSums(raw_counts == 0) == 0                # gene co count > 0 ở cả 6 mau
pseudo_ref <- exp(rowMeans(log(raw_counts[positive_genes, ]))) # geometric mean = pseudo-reference
raw_ratios <- sweep(raw_counts[positive_genes, ], 1, pseudo_ref, "/")
normalized_ratios <- sweep(norm_counts[positive_genes, ], 1, pseudo_ref, "/")
median_before <- apply(raw_ratios, 2, median)
median_after  <- apply(normalized_ratios, 2, median)
```

Đọc bảng ở mục 8: median ratio **trước** chuẩn hóa **chính là size factor** (có thể >1 hoặc <1); sau khi chia counts cho size factor, median ratio bằng khoảng **1 theo công thức**. Đây là **kiểm tra lại định nghĩa**, **không phải** phép kiểm định thống kê, **không** phải bằng chứng đã loại batch effects. Pseudo-reference vẫn giữ cố định **từ raw counts** để hai cột so sánh trên cùng một thước đo.

Ba phép đối chiếu before/after notebook vẽ:

1. **Boxplot** `log2(count + 1)` của raw và normalized, hai panel **cùng trục Y**. Log chỉ **để dễ quan sát**, không biến đổi dữ liệu trong `dds`/`norm_counts`; đường ngang là **median của counts trên các gene**, **không phải** median-of-ratios. Phân bố có thể dịch chuyển sau normalization nhưng **không bắt buộc trùng nhau** → không dùng độ khớp boxplot làm bằng chứng normalization đúng/sai.
2. **Barplot median-of-ratios before vs after**, kẻ đường `h = 1` — median trước chính là size factor, median sau áp sát 1.
3. **Barplot tổng assigned counts trước/sau** — tổng sau chuẩn hóa **không giống hệt nhau**, vì median-of-ratios điều chỉnh theo **gene-level ratios**, khác *total-count scaling*.

#### 12. Normalized counts

```r
norm_counts <- counts(dds, normalized = TRUE)
counts(dds)[1:5, ]            # Raw counts (integer)
round(norm_counts[1:5, ], 1)  # Normalized counts (thập phân)
```

Gene `ENSG00000000003`: raw **6312 / 3558 / 8094 / 4846 / 16118 / 6336** → normalized **7331.0 / 3446.1 / 7786.1 / 6768.9 / 11257.8 / 6110.5**. normalized count ra **số thập phân** vì size factor là số thập phân; tổng counts và median của raw expression **không bắt buộc** giống nhau giữa các mẫu.

#### 13. CPM / TPM / FPKM / DESeq2 — bảng nguyên văn notebook

| Phương pháp | Thay đổi vì điều gì? | Có dùng làm đầu vào DESeq2? |
|---|---|---|
| **CPM** | Tổng library counts | Không thay thế raw counts |
| **RPKM / FPKM** | Library depth + gene/transcript length | **Không** |
| **TPM** | Gene/transcript length rồi chuẩn hóa tổng abundance | **Không** |
| **DESeq2 size factors** | Median-of-ratios dựa trên raw counts | **Có**, được tính bên trong DESeq2 |

**Thông điệp của notebook:** gene-level DESeq2 chạy với **raw integer counts**; **không** lấy TPM/FPKM làm count input. Notebook cảnh báo thêm: xem slide 26–34 của `Downstream_BulkRNA.pdf` được, nhưng **không sao chép nguyên phép tính ở slide 32** vì nhãn và phép nhân có chỗ sai.

#### 14. Data transformation: log₂, VST, rlog, `blind = TRUE`

```r
log_data <- normTransform(dds)                              # log2(normalized count + 1)
vsd <- varianceStabilizingTransformation(dds, blind = TRUE)
rld <- rlog(dds, blind = TRUE)
```

- `normTransform(dds)` = **log2(normalized counts + 1)** — **không phải VST**; pseudocount +1 làm `log2(0)` xác định.
- **Normalization** chỉnh một số khác biệt kỹ thuật về **thang counts** giữa mẫu. **Transformation** giảm sự phụ thuộc của variance vào mean để PCA và clustering ít bị gene rất giàu counts chi phối.
- **VST** dùng xu hướng mean–dispersion/mean–variance đã ước lượng → **nhanh**, làm được với **hàng trăm mẫu**. **rlog** shrinkage gene count thấp → **ổn định hơn**, hợp **10–20 mẫu**, chậm khi nhiều mẫu.
- **`blind = TRUE`:** biến đổi mà **không dùng** thông tin nhóm từ design để ước lượng trend dispersion → tránh bias, giữ tính công bằng khi trực quan. Nếu **rất nhiều gene thực sự đổi mạnh giữa nhóm**, `blind = FALSE` có thể phù hợp hơn cho một số phân tích downstream sau QC.
- **Quan trọng:** VST/rlog dùng để **khám phá dữ liệu, PCA, clustering, QC** — **không thay raw counts để chạy DEG**, và **không tự động loại batch effect**. DESeq2 ghi rõ: không có method nào đảm bảo SD hoàn toàn độc lập mean trong mọi dataset.

**Mean–SD plot** (`vsn::meanSdPlot()` cho log₂ và VST, cộng 4 panel base R trong notebook): **No transformation** → mean và SD tăng cùng nhau rõ rệt; **log₂** → nén dynamic range, vùng low counts vẫn còn xu hướng; **VST / rlog** → xu hướng phẳng hơn, giảm ảnh hưởng không cân đối của gene biểu hiện rất cao khi đo khoảng cách mẫu. Panel *No transformation* hiển thị mean/SD trên trục **log10 chỉ để nhìn rõ điểm**, **không** biến đổi dữ liệu đầu vào; **mỗi panel có thang đo riêng → không so sánh trực tiếp trị số SD giữa các panel**, chỉ so sánh **xu hướng**. Biến thiên sinh học thật giữa Normal/Tumor cũng góp vào SD, nên không bắt buộc đường đỏ nằm ngang tuyệt đối.

#### 15. PCA: condition / patient, 4 panel, scree plot

```r
plotPCA(vsd, intgroup = "condition")   # 500 gene variance cao nhất sau VST
plotPCA(vsd, intgroup = "patient")     # cung toa do, chi doi cach toi mau
```

- **Mặc định của `plotPCA()`: chọn 500 gene có phương sai cao nhất sau VST** (stream báo `using ntop=500 top features by variance`). Câu hỏi lớp nêu: *có tới 30,000 gene, sao chỉ lấy 500 — có đang bỏ đi phần lớn dữ liệu sinh học đã trả tiền?* Trả lời của bài: phần lớn gene còn lại là **gene nền** không đổi khi treatment/thuốc; **top 500 = bước lọc nhiễu**.
- **Mỗi điểm là một mẫu**, không phải gene. **Variance explained (%)** chỉ là phần phương sai của **500 gene được chọn cho PCA**, không phải "% ung thư". **PCA loadings** là đóng góp của gene vào PC, **không phải** danh sách DEG. PCA không xác nhận ý nghĩa thống kê, batch effects hay nguyên nhân sinh học.
- Notebook chạy `prcomp()` trên **mẫu × gene** và **không standardize từng gene** (`center = TRUE, scale. = FALSE`), tương đương cách dùng chính của `plotPCA()`.

Kết quả trên dataset bài:

- **PC1** nói chính xác là **sự khác biệt giữa tế bào bình thường và tế bào ung thư** → cluster rõ.
- Khi đổi sang tô màu theo **bệnh nhân**: PC1/PC2 **không** hiện phân nhóm theo bệnh nhân, vì hai mẫu paired **cùng một bệnh nhân** chỉ khác normal/tumor → không thể kỳ vọng cluster theo bệnh nhân trên PC1/PC2. Tọa độ PCA không đổi; **chỉ đổi cách tô màu**.
- Notebook so sánh **4 PCA trên cùng cố định 500 gene** (chọn theo variance của VST) cho no-transform / log₂ / VST / rlog, mỗi panel một thang đo riêng: **No transformation** có thể bị chi phối bởi vài gene có normalized counts rất lớn; **log₂/VST/rlog** làm thay đổi cấu trúc khoảng cách mẫu. **Không transform** có thể "ăn may" gom được nhóm tế bào u, nhưng **phân cụm không rõ ràng** và kém ổn định → dễ ra quyết định sai (bỏ/nhầm mẫu). **Có transform**: tín hiệu cụm rõ và ổn định hơn. Tỷ lệ explained variance **không so sánh được như một hiệu quả sinh học** giữa các phương pháp vì phép biến đổi làm đổi thang dữ liệu.
- **Scree plot:** notebook chỉ vẽ **5 PC đầu**, vì **6 mẫu có tối đa 5 PC mang phương sai khác 0** sau khi trừ mean.

#### 16. Heatmap khoảng cách giữa các mẫu

```r
sample_dist <- dist(t(assay(vsd)))
pheatmap(as.matrix(sample_dist),
         clustering_distance_rows = sample_dist,
         clustering_distance_cols = sample_dist,
         color = colorRampPalette(c("white", "steelblue4"))(50),
         legend = TRUE, border_color = NA, angle_col = 45)
```

Heatmap của notebook là **Euclidean distance trên toàn bộ gene VST** (toàn bộ gene sau lọc, **không phải** 500 gene của PCA): màu nhạt = khoảng cách nhỏ, màu đậm = khoảng cách lớn, có **color legend** và clustering dựng từ **đúng các khoảng cách đó**. Heatmap của bài để màu trắng nên **khó đọc**, nhưng nhiệm vụ vẫn đủ: bổ sung dẫn chứng để **quyết định bỏ mẫu nhiễm** và giải thích bất thường thấy ở PCA. Scatter plot cho xem **các chiều biến thiên từ lớn nhất đến nhỏ nhất** (PC1, PC2, PC3, PC4…), số chiều hiển thị có thể đổi. Đây là QC, **không phải** kiểm định DEG.

> [!NOTE]
> **Ngưỡng 0.8 là quy tắc QC của bài giảng, không phải code notebook.** Quy tắc bài giảng: cùng một loài (mouse) mà correlation giữa hai mẫu chạm **0.8** → khả năng cao **mẫu nhiễm/mẫu lỗi** (khác loài, chuột chết, yếu tố nhiễu) → có thể loại. Notebook L11 **không** đặt `cutoff = 0.8`; nó vẽ heatmap **distance** và đọc bằng **legend**.

#### 17. Bài nộp của notebook

**(a)** bảng size factors, **(b)** hình median-of-ratios before/after, **(c)** 4 mean–SD panels, **(d)** 4 PCA panels, **(e)** PCA theo condition/patient; kèm **5–8 câu giải thích**.

**Giới hạn notebook ghi rõ:** chỉ 3 cặp bệnh nhân 30–32, **không đại diện** cho 22 cặp của GSE251845; Normal là mô bình thường lân cận u; DEG thuộc **BD1.2**.

---

### IV. TỔNG HỢP HỎI - ĐÁP TRONG LỚP (Q&A SESSION)

**Q: "Tại sao dùng trung bình nhân mà không dùng trung bình cộng cho geometric mean reference?"**
> **A:** Thực tế có gene cho tới **10,000 read**, bật lên hẳn → gây **nhiễu cục bộ**. Trung bình cộng bị kéo tăng rất mạnh. Trung bình nhân giảm nhiễu cục bộ, tạo tham chiếu **cố định, ổn định hơn**, gần giá trị của **nhiều gene hơn**, không bị kéo bởi một gene biểu hiện quá mạnh.

**Q: "Normalized count ra số thập phân — có phải tính sai không? Read phải là số nguyên mà."**
> **A:** **Không sai.** DESeq2 **không** dùng con số đó để phân tích: nó dùng **raw count** đưa thẳng vào hệ Negative Binomial. Bốn bước tay làm là để người phân tích **nhìn thấy** bản chất và độ chính xác sau khi loại nhiễu, không phải để đưa vào kiểm định.

**Q: "Tại sao log2 phải cộng 1, không dùng log2 trần?"**
> **A:** `log2(0)` = -Inf, phải cộng pseudocount. **Tác dụng phụ:** gene biểu hiện quá thấp bị phóng đại — từ 1 lên 2 là tăng **100%**, tạo **tín hiệu significant giả** trong DGE.

**Q: "Vậy giải quyết vấn đề gene biểu hiện thấp bằng gì?"**
> **A:** **rlog (regularized log)** — log có shrinkage: kéo khoảng cách giữa giá trị riêng của gene thấp về giá trị trung bình của tập, làm phẳng và ổn định dữ liệu.

**Q: "rlog có nhược điểm gì?"**
> **A:** Tính **từng gene trên từng mẫu** → rất lâu. 10–20 mẫu tốt; **200 mẫu thì không còn tốt** → chuyển sang **VST**, mô phỏng quan hệ mean–variance, nhanh và làm trên tập lớn.

**Q: "Tại sao transform phải `blind = TRUE`?"**
> **A:** Không cung cấp metadata (mẫu nào thuộc nhóm nào) cho transform → tránh bias, đảm bảo tính ngẫu nhiên/công bằng. Transform chỉ giảm hỗn loạn giữa gene quá thấp và quá cao.

**Q: "Tại sao plotPCA chỉ lấy top 500 gene trong 30,000 gene — có đang bỏ dữ liệu sinh học đã trả tiền?"**
> **A:** Phần lớn gene còn lại là **gene nền**, không thay đổi khi tác động thuốc. Top 500 là **bước lọc nhiễu**, không mất dữ liệu có tín hiệu.

**Q: "PC1/PC2 không tách theo treatment thì làm gì? Làm sao truy xuất lỗi ở đâu?"**
> **A:** Tô màu PCA **lượt lượt theo từng factor** (treatment, chuồng, giới tính, dòng chuột). Yếu tố nào tạo cụm trên trục nào → trục đó bị yếu tố đó chi phối. Trong ví dụ 12 con chuột: PC2 bị **giới tính** chi phối, **PC3** mới là chiều của treatment. Thuốc chỉ chạm vài chục gene/1–2 pathway, còn giới tính chạm vài trăm–vài ngàn gene.

**Q: "PCA tách theo dòng chuột nhưng vài mẫu lệch chỗ — nghi gì?"**
> **A:** Nghi **labeled nhầm / swap** hoặc thao tác nhầm ở bước giải trình tự. Kiểm tra: nếu đổi màu đỏ ↔ xanh thì cụm dòng chuột khớp, thì gần như chắc chắn nhãn bị lộn giữa hai nhóm.

**Q: "Heatmap, ngưỡng bao nhiêu thì loại mẫu?"**
> **A:** Cùng một loài (mouse): correlation giữa hai mẫu phải **trên 0.8**. Một khi chạm **0.8** → khả năng cao **mẫu nhiễm/mẫu lỗi** (khác loài, chuột chết, yếu tố nhiễu) → loại. 0.8 là con số lớn, nhưng vì các mẫu chia phần lớn gene cho mục tiêu "tồn tại như một con chuột", nên không thể khác biệt hơn mức đó.

**Q: "Biết giới tính chi phối mạnh nhất, làm sao loại nó để tìm signal của thuốc?"**
> **A:** **Linear regression** (`design ~ nuisance + treatment`) — thuật toán trên R loại biến thiên không mong muốn, tập trung vào biến thiên do treatment.

**Q: "HTSeq và featureCounts khác nhau thế nào? Kết quả dùng chung được không?"**
> **A:** Cấu trúc file gần giống, kết quả gần giống. HTSeq cho thêm thông tin về **read map nhiều lần** (alignment lặp, không phải read độc lập). Cứ yên tâm làm.

**Q: "Sample normal lấy từ đâu?"**
> **A:** Mô **lân cận khối u**, không phải từ người healthy khác → normal/tumor **paired cùng bệnh nhân**. Nên khi tô màu PCA theo bệnh nhân, không kỳ vọng cluster theo bệnh nhân: PC1 đang chia theo tumor/normal.

**Q: "Không transform thì PCA khác gì transform?"**
> **A:** Không transform, có thể "ăn may" gom nhóm tế bào u, nhưng **phân cụm yếu** → dễ quyết định sai (bỏ mẫu/nhầm mẫu). Transform làm cụm **rõ và ổn định** hơn.

**Q (công tác lớp): "Kiểm tra khi nào, phạm vi gì?"**
> **A:** **Thứ tư**, từ **bài đầu tiên đến bài hôm nay**, nội dung không khó, **trắc nghiệm là chính** (thầy cho phép xin format trắc nghiệm).

**Q (công tác lớp): "Module I xong chưa, tiếp theo học gì?"**
> **A:** Module I (R, bash, thống kê, figure — "bây sít") đã xong → chuyển sang **single-cell RNA-seq**. Phần kiểm tra + dạy lý thuyết và scikit-learn được sắp qua **thứ tư**; bài của Đức chuyển sang **chủ nhật tuần sau**; phần "Sơn dạy" được **đôn lên thứ tư**.

**Q (công tác lớp): "Bài nộp nộp ở đâu?"**
> **A:** Nộp trên **GitHub**, hoặc nộp vào buổi kế tiếp; phần **bulk / co-expression** sẽ sửa cho lớp ở buổi chủ nhật.

**Q (công tác lớp): "Notebook Colab mở và sửa thế nào?"**
> **A:** Mở link trong chat → vào file → bấm **Copy** → mở file mới, sửa tùy ý. Cài DESeq2 khoảng **8 phút**, nên làm cùng để có nhìn rõ ràng và được hỗ trợ khi gặp khó.

---

### V. TỔNG KẾT CỐT LÕI & QUY TẮC THỰC HÀNH (KEY TAKEAWAYS)

1. **Raw count không phải dữ liệu phân tích.** Nó là số read thô, bị chi phối bởi depth, gene length, RNA composition. Bắt buộc normalize trước khi kết luận sinh học.
2. **Poisson chỉ đúng khi variance = mean.** Dữ liệu RNA-seq thực **variance ≫ mean** → dùng **Negative Binomial** với tham số α (dispersion). Mean của hai nhóm **không đủ** để kết luận: variance trong nhóm có thể bác bỏ kết luận.
3. **Median-of-ratios giải quyết depth + RNA composition.** CPM/TPM/FPKM không giải quyết RNA composition. Bốn bước: **geometric mean → ratio → median (size factor) → chia**.
4. **Geometric mean, không arithmetic mean.** Gene 10,000 read kéo trung bình cộng lên 2080; geometric mean giữ ở thang 251 — tham chiếu ổn định, đại diện cho nhiều gene.
5. **Normalized count là số thập phân — để nhìn, không để test.** DESeq2 kiểm định trên **raw count** với size factor. Con số decimal cho cảm quan về độ chính xác sau khi loại nhiễu.
6. **Phải transform trước khi trực quan.** log2 nén khoảng cách ở vùng cao; pseudocount +1 làm `log2(0)` xác định nhưng **phóng đại gene thấp** → significant giả. **rlog** shrink gene thấp (chậm, hợp 10–20 mẫu); **VST** mô hình mean–variance (nhanh, hợp hàng trăm mẫu).
7. **`blind = TRUE` khi transform** — không cho transform biết nhóm, giữ tính công bằng.
8. **PC1/PC2 không mặc nhiên là treatment.** PC1/PC2 là hướng **variance lớn nhất**, do yếu tố chạm **nhiều gene nhất**. Giới tính (vài trăm–vài ngàn gene) có thể chiếm PC2; thuốc (vài chục gene, 1–2 pathway) có thể nằm ở **PC3**.
9. **Đọc PCA bằng cách color-by từng factor:** treatment, chuồng, giới tính, dòng chuột. Cluster xuất hiện trên trục nào → trục đó do factor đó chi phối. Lệch vài mẫu theo dòng chuột → nghi **swap/label nhầm** ở bước giải trình tự.
10. **Top 500 gene không mất dữ liệu.** Phần lớn gene là gene nền không đổi khi treatment; top 500 là **bộ lọc nhiễu**.
11. **Heatmap + correlation 0.8 là hàng rào QC.** Cùng loài mà correlation chạm 0.8 → mẫu nhiễm/lỗi → **loại**. Heatmap là dẫn chứng bổ trợ, không thay PCA.
12. **Dùng linear regression để loại nuisance** (giới tính, lồng, batch) và giữ phần biến thiên do treatment.
13. **QC không kết luận sinh học — QC cho phép tin kết luận sinh học.** Làm normalize + transform + PCA + heatmap **trước** khi tin bất cứ tín hiệu nào.
14. **Normalization ≠ transformation (notebook phân biệt rõ).** Normalization (`estimateSizeFactors()`) chỉ đưa các mẫu về **thang counts** so sánh được; transformation (log₂/VST/rlog) mới làm **variance ít phụ thuộc mean** để PCA/heatmap không bị gene giàu counts chi phối. Dataset notebook là **GSE251845** (44 mẫu, 22 cặp tumor/adjacent normal), notebook chạy **3 cặp 30/31/32**; `design = ~ patient + condition` ghi thông tin ghép cặp cho **DEG ở BD1.2**, **không** tự động loại ảnh hưởng bệnh nhân khỏi PCA.

---

### VI. BÀI TẬP VỀ NHÀ & HƯỚNG DẪN GIẢI

**Bài 1 — Chạy notebook của bài** ([`lecture-11/lecture-11_normalization_pca.ipynb`](./lecture-11_normalization_pca.ipynb) — bản Colab: [Colab Notebook](https://colab.research.google.com/drive/1E5RrfwmMMf7YuZyCfAm3VuXfy3OJL7OP?usp=sharing) — mở **Copy** tạo bản riêng, **Runtime → Change runtime type → R**, **Run all**). Chạy theo thứ tự notebook: cài DESeq2 (~8 phút) → tải `GSE251845_htseq_raw_counts.csv.gz` → `dim()`/preview → chọn 6 mẫu + bỏ dòng `__` → metadata + `identical()` → histogram raw của một mẫu → lọc gene → `colSums` → `estimateSizeFactors()` → kiểm chứng median-of-ratios before/after → normalized counts → `normTransform()`/VST/rlog → mean–SD plot → 4 PCA panels → scree plot → PCA theo condition/patient → heatmap distance. **Bài nộp của notebook:** **(a)** bảng size factors, **(b)** hình median-of-ratios before/after, **(c)** 4 mean–SD panels, **(d)** 4 PCA panels, **(e)** PCA theo condition/patient — kèm **5–8 câu giải thích**. **Hướng dẫn giải:**
- Metadata chạy được khi **rownames theo đúng thứ tự tên cột** count matrix; notebook kiểm bằng `identical(colnames(ge_subset), rownames(pheno_matrix))` trước khi đi tiếp. Sai tên mẫu → DESeq2 báo lỗi "column names don't match rownames of colData".
- Lọc `rowSums(counts(dds) >= 10) >= 2` giảm **60,605 gene** (sau khi bỏ 5 dòng `__`) xuống **20,108 gene**. Số gene sau lọc thay đổi theo dataset và theo ngưỡng lọc là bình thường.
- `sizeFactors(dds)` cho **0.861 / 1.032 / 1.040 / 0.716 / 1.432 / 1.037** (30N/31N/32N/30C/31C/32C); `counts(dds, normalized = TRUE)` ra **số thập phân**; median-of-ratios trước = size factor, sau ≈ 1.
- `varianceStabilizingTransformation(dds, blind = TRUE)` → `plotPCA(vsd, intgroup = "condition")`: PC1 tách Normal/Tumor, cụm rõ. Vẽ PCA khi **chưa transform** → cụm mờ và kém ổn định.

**Bài 2 — Đổi intgroup.** `plotPCA(vsd, intgroup = "patient")` trên dữ liệu paired normal/tumor. **Hướng dẫn giải:** PC1/PC2 **không** tách theo bệnh nhân, vì mỗi bệnh nhân đóng góp cả normal và tumor → hai mẫu paired phải gần nhau nhưng bị PC1 chia theo tumor/normal. Đây chính là bài học "PC1 không mặc nhiên là điều mình muốn".

**Bài 3 — Color-by factor trên dataset giả lập 12 con chuột.** Tô màu theo treatment, cage, sex, strain, rồi xem PC3/PC4. **Hướng dẫn giải:** treatment không lên PC1/PC2; sex lên PC2; treatment lên PC3. Kết luận: luôn truy xuất bằng cách tô màu từng factor.

**Bài 4 — Heatmap với `cutoff = 0.8`.** **Hướng dẫn giải:** cặp mẫu nào correlation ≤ 0.8 → gọi nghi nhiễm/lỗi, kiểm tra lại label và QC FASTQC/alignment của mẫu đó trước khi quyết định loại.

**Bài 5 — Ôn cho kiểm tra thứ tư.** Phạm vi từ bài 1 đến bài 11, **trắc nghiệm là chính**. **Hướng dẫn giải:** đối chiếu mục V của notes L01–L11; đặc biệt các cặp: Poisson/NB, log2/rlog/VST, CPM/TPM/FPKM/median-of-ratios, PC1/PC2/PC3, ngưỡng 0.8.

---

> [!NOTE]
> **Disclaimer:** Tài liệu học tập này được tổng hợp và biên soạn bởi Antigravity dựa trên nội dung transcript của khóa học và đối chiếu với notebook thực hành [`lecture-11_normalization_pca.ipynb`](./lecture-11_normalization_pca.ipynb). Tài liệu phục vụ mục đích học tập và tham khảo.
> Nếu còn thiếu xót, xin anh/chị vui lòng **comment** tại tab **[Issue](https://github.com/luuloi/Fighting_Cancer_with_Transcriptomics/issues)** trong Github. Xin chân thành cảm ơn.
