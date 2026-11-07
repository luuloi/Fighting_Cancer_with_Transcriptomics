# TÀI LIỆU HỌC TẬP: KHÓA HỌC FIGHTING CANCER WITH TRANSCRIPTOMICS 2026

## BÀI 09: THỐNG KÊ CHO phiRNA-SEQ — MÔ TẢ DỮ LIỆU, PHÂN PHỐI, p-VALUE, CHỌN TEST, CORRELATION & REGRESSION

*(R Graphics and Statistics — Phần 1 & Phần 2)*

- **Link bài giảng (YouTube):**
  - [Part 1](https://www.youtube.com/live/yXkIzfEs1Ss)
  - [Part 2](https://www.youtube.com/live/S7BT0Wv4vig)
- **Giảng viên:** Đinh Chấn Phong — 07/11/2026

> [!TIP]
> **Phạm vi bài này:** Bài 08 kết thúc bằng **count matrix** (đầu vào của DESeq2/limma). Bài 09 trả lời câu hỏi căn bản hơn mọi con số: **con số này có ý nghĩa gì chưa, và ý nghĩa đến từ đâu**. Lộ trình: **Describe** (mean, median, quartiles, variance, SD) → **Observe shape** (Normal hay lệch) → **Chọn test** (t-test / Wilcoxon / paired / ANOVA / Kruskal–Wallis / chi-square / Fisher) → **Đọc p-value** → **P-adjust** (Bonferroni, Benjamini–Hochberg) → **Correlation & Regression**. Tuần sau sẽ là phần **vẽ figure** để biểu diễn đúng các kết quả này.

---

### I. TỪ VỰNG & THUẬT NGUYÊN CHUYÊN NGÀNH (GLOSSARY)

> ** Ghi chú:** các từ khóa được phiên âm tiếng Việt trong transcript là tiếng Anh chuyên ngành. Bảng dưới chuẩn hóa lại.

| Thuật ngữ | Nghĩa tiếng Việt | Ghi chú / Vai trò trong bài |
|---|---|---|
| **descriptive statistics** | thống kê mô tả | Bước 1: kể chuyện bằng con số trước khi kiểm định |
| **mean** | trung bình cộng | Nhạy cảm với outlier, kéo về phía đuôi của phân phối lệch |
| **median** | trung vị | Giá trị chính giữa khi sắp xếp; không bị outlier kéo |
| **quartile (Q1, Q2, Q3)** | tứ phân vị | Q2 = median; khoảng cách Q1→Q3 mô tả độ rộng dữ liệu |
| **IQR (interquartile range)** | khoảng tứ phân vị | Q3 − Q1; vùng chứa 50% dữ liệu giữa, dùng để phát hiện outlier |
| **variance** | phương sai | Trung bình bình phương độ lệch quanh mean; đơn vị là bình phương nên khó đọc |
| **standard deviation (SD)** | độ lệch chuẩn | √variance; đưa về đơn vị gốc, dùng để chỉ **khoảng giá trị điển hình** |
| **range** | khoảng giá trị | min → max, dễ bị outlier làm cho phóng to |
| **distribution** | phân phối | Hình dạng của dữ liệu khi vẽ ra: quyết định chọn test |
| **normal distribution** | phân phối chuẩn (dạng chuông) | Đối xứng, bell-shaped; mean ≈ median; điều kiện của test tham số |
| **skewed (right/left skew)** | lệch phải / lệch trái | Đuôi dài về một phía; mean ≠ median; dùng test phi tham số |
| **outlier** | giá trị ngoại lai | Quan sát nằm ngoài khoảng điển hình; làm mean nhảy, SD phình |
| **summary()** | hàm tóm tắt R | Trả về Min, Q1, Median, Mean, Q3, Max trong một lệnh |
| **p-value** | giá trị p | Xác suất quan sát dữ liệu **extreme** nếu giả thuyết null đúng — **không phải** xác suất giả thuyết đúng |
| **threshold (0.05)** | ngưỡng | Ngưỡng quy ước: p < 0.05 → kết luận có sự khác biệt |
| **null hypothesis** | giả thuyết null | Giả định "không có sự khác biệt" giữa các nhóm |
| **false positive** | dương tính giả | Kết luận "có khác biệt" khi thực tế không có; tăng theo số phép test |
| **multiple testing** | kiểm định nhiều lần | 20,000 gene × 1 test/gene → ~1,000 dương tính giả nếu không hiệu chỉnh |
| **Bonferroni correction** | hiệu chỉnh Bonferroni | α/n (0.05/20,000 = 2.5e-6); rất gắt, hay bỏ mất gene thật sự có tín hiệu |
| **Benjamini–Hochberg (BH / FDR)** | hiệu chỉnh BH | Kiểm soát **tỷ lệ** dương tính giả; chuẩn trong transcriptomics, giữ nhiều gene thật hơn |
| **parametric test** | test tham số | Assumption dữ liệu normal; so sánh dựa trên **mean** (t-test, ANOVA) |
| **non-parametric test** | test phi tham số | Không cần assumption normal; so sánh dựa trên **rank** (Wilcoxon, Kruskal–Wallis) |
| **paired test** | test cặp | Cùng một bệnh nhân đo trước–sau; loại bỏ phương sai giữa bệnh nhân |
| **post-hoc test** | kiểm định hậu kiểm | Sau ANOVA: tìm từng cặp nhóm khác nhau (P1–P3, P1–P5, P3–P5) |
| **Shapiro–Wilk test** | kiểm định Shapiro–Wilk | Test tính normal: p > 0.05 → normal, p ≤ 0.05 → không normal |
| **t.test** | kiểm định t | 2 nhóm; `paired = TRUE` khi dữ liệu cặp; cần dữ liệu gần normal |
| **Wilcoxon rank-sum / signed-rank** | Wilcoxon | Phi tham số cho 2 nhóm độc lập / 2 nhóm cặp |
| **ANOVA** | phân tích phương sai | ≥ 3 nhóm, tham số; dùng mean |
| **Kruskal–Wallis** | Kruskal–Wallis | ≥ 3 nhóm, phi tham số; dùng rank |
| **chi-square test** | kiểm định cà-vui | Dữ liệu **count/label** (nhóm lớn) |
| **Fisher's exact test** | Fisher chính xác | Dữ liệu count, nhóm nhỏ; thay chi-square khi expected count nhỏ |
| **correlation** | tương quan | Mức hai biến cùng tăng/giảm; **không chứng minh causation** |
| **Pearson correlation** | Pearson | Trên **giá trị**; nhạy outlier; đo quan hệ tuyến tính |
| **Spearman correlation** | Spearman | Trên **rank**; robust với outlier; bắt cả quan hệ monotonic phi tuyến |
| **regression** | hồi quy | Phương trình dự đoán Y từ X (`lm()` trong R), có slope và intercept |
| **causation** | nhân quả | Chỉ có được từ thiết kế thực nghiệm (control, randomized), không từ correlation |
| **spot** | điểm (phiRNA-seq) | Trong case study: 1 spot = phiRNA-seq = mini bulk RNA-seq |
| **pooled data** | dữ liệu gộp chung | Gộp mọi spot của mọi bệnh nhân vào một "group" → phá mất cấu trúc cặp |
| **bulk RNA-seq** | RNA-seq khối | Whole tissue; ở đây mỗi spot là phiên bản thu nhỏ |
| **immune cells** | tế bào miễn dịch | Nhóm count 2×2 trong ví dụ chi-square/Fisher |
| **effect size** | kích thước hiệu ứng | Độ lớn của khác biệt, không phải chỉ độ lớn p-value |
| **no evidence of difference** | không có bằng chứng khác biệt | Cách đọc đúng khi p lớn; **khác** với "hai nhóm giống nhau" |
| **Colab** | Google Colab | Môi trường chạy bài tập R ở cuối bài |

---

## PHẦN II: NỘI DUNG BÀI GIẢNG

> **Phân 1 & Phân 2 được hợp nhất trong một study note duy nhất** vì thầy dạy liên tục: Phân 1 dừng ở khái niệm **phân phối**, Phân 2 tiếp nối bằng **p-value → chọn test → correlation → regression**.

### II.1 Ba câu hỏi khởi động: đọc dữ liệu trong R

Trước khi nói về thống kê, thầy kiểm tra ba kỹ năng R nền tảng mà học viên hay sai:

**(a) Data frame — indexing theo `[row, col]`**

```r
df[2, 3]   # dong 2, cot 3 -> 1 phan tu
df[2, ]    # ca dong 2
df[, 3]    # ca cot 3
```

Data frame là **2 chiều**, nên luôn cần **hai index**. Quên một index (viết `df[3]`) sẽ trả về cột, không phải ô — đây là nguồn lỗi phổ biến khi lấy biểu hiện gene.

**Quiz của lớp:** data frame có gene, tumor, tumor columns; muốn lấy count của gene X ở **hàng thứ ba** → **đáp án B**. Bạn **Đinh T.** chọn C vì nghe nhầm là lấy **cột** số hai. Điểm cần nhớ: `[hàng, cột]`, `df[, 2]` = cả cột 2, `df[3, ]` = cả hàng 3.

**(b) List — `[[ ]]` lấy phần tử, `[ ]` lấy list con**

```r
my_list[[2]]   # lay phan tu thu 2 (noi dung)
my_list[2]     # lay mot list con chua phan tu thu 2
```

Quy tắc nhớ: **`[[ ]]` = nội dung, `[ ]` = cùng kiểu (list trả về list).** **Quiz của lớp: đáp án B** — hai dấu ngoặc vuông lấy **giá trị bên trong** list, một dấu ngoặc vuông chỉ lấy **thành phần của list**.

**(c) `na.rm = TRUE`**

```r
min(x)              # NA neu trong x co NA
min(x, na.rm = TRUE)
```

> [!IMPORTANT]
> **`NA` nhiễm cả phép tính.** Một `NA` trong vector 20,000 gene sẽ làm `mean()` trả về `NA`, và toàn bộ phân tích biến mất. Thói quen transcriptomics: viết `na.rm = TRUE` ngay từ đầu (hoặc lọc NA trước khi chạy).

**Quiz của lớp: đáp án B** — `min(x, na.rm = TRUE)` loại NA và min ra giá trị thật. Các đáp án còn lại: vẫn giữ NA, hoặc **sai cú pháp** (`min(x, TRUE)`, `min(..., na.rem = TRUE)`).

### II.2 Lộ trình 8 bước của bài

Thầy đặt khung làm việc cho toàn bài — mỗi bước trả lời một câu hỏi:

1. **Describe** — mean, median, quartiles, variance, SD: mô tả dữ liệu bằng con số.
2. **Observe** — vẽ phân phối ra: dữ liệu **normal** hay **lệch**?
3. **Normality** — kiểm định Shapiro–Wilk để trả lời formal.
4. **Select test** — số nhóm × kiểu dữ liệu × cặp/không cặp → chọn test.
5. **p-value** — đọc kết quả, hiểu p-value thực sự đo cái gì.
6. **Control** — Bonferroni / Benjamini–Hochberg khi chạy hàng nghìn test.
7. **Correlate** — Pearson / Spearman, correlation ≠ causation.
8. **Plot** — biểu diễn kết quả (tuần sau, bài figure).

### II.3 Mean, median — hai cách "trung tâm" khác nhau

Với vector `x = c(1, 2, 4, 6, 8, 20, 40)`:

```r
x <- c(1, 2, 4, 6, 8, 20, 40)
mean(x)   # 11.57143
median(x) # 6
min(x)    # 1   max(x)  # 40
```

- **mean** = (1+2+4+6+8+20+40)/7 = **11.57**
- **median** = giá trị chính giữa sau khi sắp xếp = **6**

Hai số này **khác nhau** vì phân phối lệch phải: hai giá trị lớn (20, 40) kéo mean về phía đuôi, median không bị kéo.

> [!NOTE]
> **median là giá trị "typical" tốt nhất khi dữ liệu lệch.** Thầy dùng ví dụ GDP thu nhập: trong phòng có 9 người mỗi người cầm 2–3 đồng, trung bình cả phòng chỉ 2–3 đồng; thêm 1 ông tỷ phú 1 tỷ đồng vào → **trung bình bị đẩy lên quá trời quá đất**, nhưng 9 người còn lại không giàu. Mean bình quân đầu người **không** đánh giá được trình độ phát triển của quốc gia. Thầy kết luận: **phải report cả mean và median**.

### II.4 Quartiles, IQR

```r
summary(x)
#  Min. 1st Qu.:  Median: Mean.: 3rd Qu.:   Max.
```

Với `x = c(1,2,4,6,8,20,40)`, cách lớp chia:

- **Q1** = median của phần dưới `c(1,2,4,6)` = **3**
- **Q2** = median toàn bộ = **6**
- **Q3** = median của phần trên `c(6,8,20,40)` = **14**
- **IQR** = Q3 − Q1 = 14 − 3 = **11** → vùng giữa chứa 50% dữ liệu

**Quy tắc outlier hay dùng:** giá trị nằm ngoài `[Q1 − 1.5·IQR, Q3 + 1.5·IQR]` là ứng viên outlier.

### II.5 Variance, SD và "khoảng giá trị điển hình"

```r
var(x)  # 197.2857
sd(x)   # 14.04581
```

- **variance** = trung bình của bình phương độ lệch quanh mean. Đơn vị là **bình phương** (gene²), nên không đọc trực tiếp được — chỉ dùng để tính tiếp. **Mục đích dùng variance:** t-test, differential model, **clustering / PCA** (bài kế tiếp của **Đức Anh**), và **chọn nhóm gene có variance cao nhất** để tính toán chính xác hơn.
- **SD** = √variance = **14.05**, đưa về đơn vị gốc, và cho biết dữ liệu dao động quanh mean bao xa.

Thầy dùng SD để chỉ **khoảng giá trị điển hình**:

```r
mean(x) - sd(x)   # -2.474
mean(x) + sd(x)   # 25.617
```

Lớp kết luận khoảng "**−2 tới 25**" — đúng bằng tính toán. Vì min là 1 và max là 40, khoảng "điển hình" **hẹp hơn** khoảng min–max: 40 nằm ngoài, nên nó là outlier.

> [!WARNING]
> **SD phình khi có outlier.** 40 cách mean 28 đơn vị, bình phương đóng góp rất lớn vào variance → SD 14. SD của một nhóm có outlier không mô tả "nhóm typical", chỉ mô tả "nhóm có một giá trị ngoại lai".

**Quiz (Mai Sam trả lời):** variance hay SD mô tả "vùng dữ liệu nằm typical"? — **Đáp án B**. Mai Sam ban đầu chọn variance, thầy sửa: **variance chỉ đo độ biến thiên so với mean** (đơn vị bình phương, khó đọc); **SD** mới là **vùng typical range** — điểm nằm trong vùng SD là bình thường, điểm nằm ngoài vùng SD là **khác biệt thống kê**. Hai công thức chỉ khác nhau một "căng" (căn): căng variance ra thì được SD.

**Quiz hai vector:** `c(9,10,11,12,13)` và `c(1,5,11,17,21)`:

```r
a <- c(9, 10, 11, 12, 13)
b <- c(1, 5, 11, 17, 21)
```

|  | median | length | sum | SD |
|---|---|---|---|---|
| a | 11 | 5 | 55 | **1.5811** |
| b | 11 | 5 | 55 | **8.2462** |

Mean, median, length, sum **giống nhau hết**, chỉ SD khác nhau → **đáp án là SD**: hai bộ dữ liệu có cùng "trung tâm" và cùng số lượng, nhưng b lan rộng hơn hẳn.

**Quiz outlier:** vector `c(2,3,4,5,6,7,8,9,10)` → mean **6**, median **6**. Thêm 500 vào:

```r
x <- c(2,3,4,5,6,7,8,9,10)
mean(x); median(x)              # 6 ; 6
mean(c(x, 500)); median(c(x, 500))   # 55.4 ; 6.5
```

**mean 6 → 55.4** (nhảy quá trời quá đất), **median 6 → 6.5** (gần như đứng yên — median chỉ lấy hai con số giữa cộng lại chia đôi, không đụng tới con 500). Đáp án lớp chọn: **mean đổi, median gần như không đổi** — median là thống kê **robust** với outlier. Thầy kết luận: **phải report cả mean lẫn median**.

### II.6 Shape của phân phối: normal hay lệch

Bước **Observe** của lộ trình: vẽ dữ liệu ra và nhìn hình dạng.

```r
hist(x)          # vẽ phan phoi
plot(density(x)) # duong cong mat do
```

| Hình dạng | Dấu hiệu mean/median | Ý nghĩa thống kê |
|---|---|---|
| **Normal (bell, đối xứng)** | mean ≈ median | Dùng được test **tham số** (t-test, ANOVA) |
| **Right skew (lệch phải)** | **mean > median** | Đuôi dài về phía giá trị lớn → test **phi tham số** |
| **Left skew (lệch trái)** | **mean < median** | Đuôi dài về phía giá trị nhỏ → test **phi tham số** |

Ví dụ `x = c(1,2,4,6,8,20,40)`: mean 11.57 > median 6 → **lệch phải**.

> [!NOTE]
> **Quy tắc nhanh của lớp:** nhìn mean vs median là đoán được hướng lệch mà không cần vẽ:
> - mean ≈ median → đối xứng / gần normal
> - mean > median → kéo về đuôi phải → lệch phải
> - mean < median → kéo về đuôi trái → lệch trái

Trong gene expression, **biểu hiện gene thường lệch phải mạnh** (nhiều gene thấp, ít gene rất cao) → giả thuyết normal hay bị vi phạm → Shapiro–Wilk là bước bắt buộc, không phải bước hình thức.

### II.7 Tóm tắt Phần 1 — 5 câu mang đi

1. Không có con số nào "tự nó" có ý nghĩa: mean, SD, p-value chỉ có nghĩa khi biết **phân phối** và **thiết kế**.
2. Mean kể chuyện trung tâm **có điều kiện**; median là trung tâm **an toàn** khi dữ liệu lệch/nhiều outlier.
3. SD là biến thể của variance đưa về đơn vị gốc; SD dùng để chỉ **khoảng giá trị điển hình**, không phải min–max.
4. **Hình dạng dữ liệu quyết định test**: normal → tham số, lệch → phi tham số.
5. `summary()` là lệnh một dòng trả về Min/Q1/Median/Mean/Q3/Max — điểm bắt đầu của mọi phân tích.

---

### II.8 p-value đo cái gì (Phần 2)

**Định nghĩa lớp dùng:** p-value = xác suất quan sát dữ liệu **extreme như đã thấy** (hoặc extreme hơn) **nếu giả thuyết null đúng**.

> [!IMPORTANT]
> p-value **KHÔNG PHẢI** xác suất giả thuyết đúng. Nó không nói "80% gene này khác biệt". Nó nói: *nếu không có khác biệt thật, thì dữ liệu này hiếm gặp tới mức nào*. p nhỏ = dữ liệu khó giải thích bằng "không có gì xảy ra"; p lớn = dữ liệu hoàn toàn bình thường dưới giả thuyết null.

Ngưỡng quy ước:

- **p < 0.05** → đủ bằng chứng để nói có khác biệt → reject null
- **p ≥ 0.05** → không đủ bằng chứng → **không có bằng chứng của sự khác biệt** (≠ chứng minh hai nhóm giống nhau)

### II.9 Multiple testing: 20,000 gene × 1 test

Nếu chạy test cho **20,000 gene** với ngưỡng 0.05, thì số dương tính giả kỳ vọng:

```
20,000 x 0.05 = 1,000 gene "co y nghia" chi vi may man
```

Đây là lý do không thể đọc p-value thô trong transcriptomics.

**(a) Bonferroni:**

```
0.05 / 20,000 = 2.5e-6   (1/400,000)
```

Rất gắt: chỉ giữ gene có p cực nhỏ. Lớp so sánh kết quả: Bonferroni giữ rất ít gene → nhiều gene thật sự có tín hiệu bị loại.

**(b) Benjamini–Hochberg (BH, kiểm soát FDR):**

Lớp dùng một kịch bản minh họa: trong 20,000 gene có **1,000 gene mạnh**, **2,000 gene trung bình**, **17,000 gene "boring"** (không có tín hiệu).

| Cách chỉnh | Số gene qua ngưỡng | Nhận xét của lớp |
|---|---|---|
| p raw < 0.05 | ~1,000 gene "có ý nghĩa" | Toàn bộ là **false** — do may mắn, không có giá trị |
| **Bonferroni** (p adj < 0.05 với ngưỡng 1/400,000) | **~1,000 gene** | Thuật toán đơn giản, ngưỡng quá thấp → **rất khó pass**, giữ được ít |
| **Benjamini–Hochberg** | **~3,000 gene** | **Nhiều hơn** → thuật toán quản lý FDR, là **standard trong transcriptomics** |

- Ý tưởng của BH: kiểm soát **tỷ lệ** dương tính giả trong danh sách gene được gọi là significant, thay vì chặn mọi dương tính giả như Bonferroni.
- Kết luận của lớp: **BH là chuẩn trong transcriptomics**, cứ xài BH để adjust p-value.

```r
p <- p.adjust(p_values, method = "BH")        # Benjamini-Hochberg
p_adj <- p.adjust(p_values, method = "bonferroni")
```

> [!NOTE]
> p-value **không có sẵn** — nó là **output của một test** (ví dụ Shapiro–Wilk phát ra p-value). Khi chạy test cho nhiều gene, gom các p-value lại rồi mới đưa qua BH/Bonferroni. Trong DESeq2 kết quả là `padj` (Benjamini–Hochberg), trong limma là `adj.P.Val`. Ngưỡng báo cáo là **padj < 0.05**, không phải raw p < 0.05.

### II.10 Case study: 4 bệnh nhân × 80 spot (phiRNA-seq)

Setup của lớp:

- **4 bệnh nhân (P1, P2, P3, P4)**; P1, P3 là **control**, P2, P4 là **tumor** (cách lớp đặt số: "1, 2 là control; 3, 4 là tumor" → trong ví dụ chạy thực tế nhóm control và nhóm tumor được gắn nhãn P1–P4).
- Mỗi bệnh nhân có **80 spot**.
- **1 spot = 1 phiRNA-seq = một mini bulk RNA-seq**: mỗi chấm trên slide là một lần đo biểu hiện gene riêng lẻ.
- Gene A có biểu hiện, ví dụ: spot 1 = 27, spot 2 = … → vector các giá trị per spot.

Câu hỏi: **gene này cao hơn ở control hay ở tumor?**

### II.11 Cái bẫy "pooled data": p = 1.7e-7 là sai

Chạy đại t-test bằng cách **gộp mọi spot của control vào một nhóm, mọi spot của tumor vào một nhóm**:

```r
t.test(control_pooled, tumor_pooled)   # p = 1.7e-7   <-- qua dat, qua dep
```

p = 1.7×10⁻⁷ → "quá trời quá đất", tưởng phát hiện lớn, tưởng viết được báo. Nhưng **thuật toán chọn sai**:

- Mean của từng bệnh nhân **gần như không khác nhau** (1.x vs 1.x) — control có bệnh nhân này, tumor có bệnh nhân kia.
- Chạy **đúng thuật toán** → p = **0.8** (không có ý nghĩa).

> [!WARNING]
> **Không được gộp (pool) các spot của nhiều bệnh nhân vào một nhóm.** Mỗi bệnh nhân là một đơn vị sinh học; các spot trong cùng một bệnh nhân không độc lập. Gộp tạo ra n artificially lớn → p-value nhỏ giả tạo. Kết quả p = 1.7e-7 thành bài báo, sau đó bị phát hiện sai. **Chọn đúng thuật toán là tối quan trọng.**

Thầy thêm khái niệm **spread** (độ tách biệt giữa hai nhóm): gap giữa P2 và P3 lớn → p đủ nhỏ; gap gần nhau → không có ý nghĩa thống kê.

### II.12 Bảng quyết định: câu hỏi + số nhóm + kiểu dữ liệu → test

Bảng lớp vẽ (tra trước khi chạy test):

| Câu hỏi / cấu trúc dữ liệu | Test (tham số) | Test (phi tham số) |
|---|---|---|
| **2 nhóm** độc lập | `t.test` | `wilcox.test` (rank-sum) |
| **2 nhóm cặp** (cùng bệnh nhân, trước–sau điều trị) | `t.test(..., paired = TRUE)` | `wilcox.test(..., paired = TRUE)` (signed-rank) |
| **≥ 3 nhóm** | `anova` | `kruskal-wallis` |
| **Đếm theo danh mục, nhóm lớn** | `chi-square` | — |
| **Đếm theo danh mục, count nhỏ** | `fisher` (thay chi-square) | — |
| Không biết hình dạng, không biết mục đích | dùng rank-based (phi tham số) là an toàn |

Quy tắc chọn tham số / phi tham số:

- **Parametric** (t-test, ANOVA) → làm việc với **mean**, cần dữ liệu **normal**.
- **Non-parametric** (Wilcoxon, Kruskal–Wallis) → làm việc với **rank**, không cần normal.

```r
# 2 nhom doc lap
t.test(a, b)                                   # a, b gan normal
wilcox.test(a, b)                              # a hoac b bi lech
# 2 nhom cap ( cung benh nhan, truoc/sau dieu tri)
t.test(before, after, paired = TRUE)
wilcox.test(before, after, paired = TRUE)
# >= 3 nhom
anova(lm(value ~ factor_group))
kruskal.test(value ~ factor_group)
# dem theo danh muc
matrix <- matrix(c(40, 160, X, Y), nrow = 2)
chisq.test(matrix)   # count lon
fisher.test(matrix)  # count nho
```

### II.13 Kiểm tra normality bằng Shapiro–Wilk trước khi chọn

```r
shapiro.test(x)
```

Quy tắc đọc kết quả lớp dùng:

- **p > 0.05** → **normal** (vượt qua kiểm định, dữ liệu hợp lệ với test tham số)
- **p ≤ 0.05** → **không normal** (bị lệch)

Kết quả trong case study:

| Nhóm | Kết quả Shapiro | Kết luận | Test dùng |
|---|---|---|---|
| P1 | p > 0.05 | normal | t-test được |
| P3 | p > 0.05 | normal | t-test được |
| P2 | p ≤ 0.05, **lệch rất mạnh** | không normal | Wilcoxon |
| P4 | p ≤ 0.05, lệch nhẹ hơn P2 | không normal | Wilcoxon |

Quiz của lớp: so sánh **P2 với P3** — chọn test nào? **Đáp án B: Wilcoxon**, vì P2 lệch, P3 normal → **không cả hai đều normal** → không được dùng t-test.

Quiz sau: hai vector đều Shapiro p = 0.9 và 0.8 → cả hai normal → **Đáp án A: t-test**.

### II.14 Kết quả so sánh cặp trong case study

| Cặp | Test | p | Kết luận |
|---|---|---|---|
| P1 vs P3 (control vs control) | t.test | **0.8** | không có ý nghĩa thống kê |
| P2 vs P4 (tumor vs tumor, hai nhóm lệch) | Wilcoxon | **< 2.2e-16** | có ý nghĩa |
| P2 vs P3 (lệch vs normal) | Wilcoxon | **< 2.2e-16** | có ý nghĩa — gap lớn tạo p nhỏ |
| P4 vs P2 | t.test | **0.164** | **không có bằng chứng** có khác biệt |
| 3+ nhóm | ANOVA | **< 2.2e-16** | có ý nghĩa overall |
| Post-hoc: P1 vs P3 | — | ns | không khác |
| Post-hoc: P1 vs P5, P3 vs P5 | — | significant | P5 là nhóm gây khác biệt |

Ba điểm rút ra:

1. **ANOVA p thấp chỉ nói "có nhóm nào đó khác"**, không nói nhóm nào → phải chạy **post-hoc** để tìm cặp.
2. **Kruskal–Wallis / Wilcoxon không quan tâm normal hay skew** → khi dữ liệu lệch, dùng nhóm test rank-based.
3. **Quên `paired = TRUE`**: dữ liệu cặp (cùng bệnh nhân trước/sau thuốc) mà chạy t-test thường → p ≈ **0.5**, mất hết ý nghĩa. Pairing loại bỏ **spot-to-spot spread giữa bệnh nhân** → tăng power.

> [!IMPORTANT]
> **Đọc p lớn đúng cách:** p = 0.164 → nói "**no evidence of difference**" (không có bằng chứng có sự khác biệt). **KHÔNG** nói "two data are the same / no difference". p cao không chứng minh hai nhóm giống nhau.

### II.15 Dữ liệu count: immune cells, 2×2

Bảng đếm (mỗi nhóm 200):

| | immune | other |
|---|---|---|
| **Control** | 40 | 160 |
| **Tumor** | X | Y |

```r
mat <- matrix(c(40, 160, x, y), nrow = 2)
chisq.test(mat)   # count lon
fisher.test(mat)  # count nho
```

Chi-square bị R **từ chối** khi count quá nhỏ (warning expected counts), phải chuyển sang **Fisher's exact test** → p < 0.05 → tỉ lệ immune thuộc control/tumor **khác biệt có ý nghĩa**.

### II.16 Correlation: gene A tăng thì gene B có tăng theo?

Câu hỏi chuyển từ "so sánh nhóm" sang "liên hệ giữa hai gene": gene A tăng có kéo gene B tăng theo không.

**(a) Pearson — tính theo giá trị**

```r
cor.test(gene_a, gene_b, method = "pearson")
```

- Trả về **r** (độ liên quan): r càng tiến về **1** → càng liên quan chặt; r âm → liên quan ngược.
- Kèm **p-value** cho biết liên quan có ý nghĩa thống kê không.
- A tăng thì B tăng theo tỉ lệ thuận → các điểm tạo thành **đường thẳng** → r cao.

**(b) Spearman — tính theo rank**

```r
cor.test(gene_a, gene_b, method = "spearman")
```

- Chỉ quan tâm **vị trí thứ tự** (rank): gene thấp nhất của A xếp hạng 1, gene thấp nhất của B cũng hạng 1 → điểm nằm gần nhau.
- Giá trị cao nhất nằm cuối rank → **outlier không làm văng Spearman**.

> [!WARNING]
> **Pearson nhạy outlier.** Một điểm nằm xa (outlier) ở vị trí cao sẽ kéo dữ liệu ra khỏi đường chuẩn → Pearson có thể **bị văng**, mất liên quan. **Spearman chỉ đếm thứ tự** → outlier ở rank cao nhất vẫn nằm cuối, không phá liên quan. **Phải chạy cả hai.**

**(c) Correlation ≠ causation**

> [!IMPORTANT]
> **"Correlation is not causation."** A tăng và B tăng **không** kết luận A gây B tăng. Ví dụ lớp kể: thấy con tê giác đứng trên hàng rào, hàng rào gãy — không có nghĩa con tê giác đủ nặng làm gãy rào. Liên quan chỉ là **quan sát đồng biến**; muốn có causation cần thiết kế thực nghiệm (control, can thiệp), không phải tính toán.

**(d) Regression — lượng hóa bao nhiêu**

Muốn biết "A tăng bao nhiêu thì B tăng bao nhiêu lần" → **hồi quy**:

```r
fit <- lm(gene_b ~ gene_a)   # B = slope * A + intercept
summary(fit)
```

- A = 1 → B = 2; A = 2 → B = 4 → tỉ lệ thuận, slope ≈ 2.
- Tỉ lệ lệch nhau → slope khác nhau → regression cho biết **mức tăng** (slope) và **điểm xuất phát** (intercept), không chỉ "có liên quan".

### II.17 Kết bài + phân công phần sau

- **Bài tập thống kê** upload lên **Google Colab**, làm trực tiếp với data:
  1. **So sánh giữa các nhóm** (chọn test theo cấu trúc nhóm).
  2. **Kiểm tra normality cho ~5,000 gene** (Shapiro–Wilk hàng loạt).
  3. **Rank** (Spearman / rank-based test).
  4. **Thống kê cơ bản** (mean, median, SD, summary).
- **Tuần sau**: cách **biểu diễn data trên figure** — cách viết/cách vẽ để reviewer và đồng nghiệp hiểu data.
- **Clustering + PCA** phần của **Đức Anh**.

---

## III. CODE R THỰC HÀNH (TÓM TẮT TOÀN BÀI)

```r
# ============ BUOC 1: MO TA ============
x <- c(1, 2, 4, 6, 8, 20, 40)
summary(x)          # Min Q1 Median Mean Q3 Max
mean(x); median(x)  # 11.57143 ; 6
var(x); sd(x)       # 197.2857 ; 14.04581
mean(x) - sd(x); mean(x) + sd(x)   # khoang gia tri dien hinh: -2.474 ; 25.617
IQR(x)              # 11

# ============ BUOC 2: QUAN SAT HINH DANG ============
hist(x)
plot(density(x))

# ============ BUOC 3: TINH NORMALITY ============
shapiro.test(x)     # p > 0.05 -> normal; p <= 0.05 -> lech
sapply(split(gene_expr, group), shapiro.test)   # kiem tra cho nhieu gene

# ============ BUOC 4: CHON TEST ============
t.test(a, b)                          # 2 nhom, gan normal
wilcox.test(a, b)                     # 2 nhom, bi lech
t.test(before, after, paired = TRUE)  # cung benh nhan, truoc/sau
wilcox.test(before, after, paired = TRUE)
anova(lm(value ~ factor_group))       # >= 3 nhom
kruskal.test(value ~ factor_group)    # >= 3 nhom, lech
chisq.test(mat)                       # dem, count lon
fisher.test(mat)                      # dem, count nho

# ============ BUOC 5: P-ADJUST ============
p_raw <- sapply(gene_list, function(g) t.test(g ~ group)$p.value)
padj  <- p.adjust(p_raw, method = "BH")       # chuan transcriptomics
sig   <- names(p_raw)[padj < 0.05]

# ============ BUOC 6: CORRELATION & REGRESSION ============
cor.test(gene_a, gene_b, method = "pearson")   # theo gia tri, nhay outlier
cor.test(gene_a, gene_b, method = "spearman")   # theo rank, robust
fit <- lm(gene_b ~ gene_a)
summary(fit)   # slope, intercept, R-squared, p
```

> [!TIP]
> **Thứ tự bắt buộc:** mô tả → xem hình dạng → kiểm định normality → chọn test → p-value → p-adjust → correlation/regression → figure. Đi ngược thứ tự (chạy test trước khi xem hình dạng) là nguồn p-value sai phổ biến nhất.

---

## IV. Q&A TRÊN LỚP (TRÍCH)

**Q: "Nếu chạy Shapiro test, nhìn kết quả thế nào để biết dữ liệu chuẩn?" (Mai Sam hỏi, thầy giảng lại)**
> **A:** Shapiro **p > 0.05** → xem như normal. Shapiro **p ≤ 0.05** → không normal. P2 lệch rất mạnh ("lệch quá trời luôn"), P4 lệch ít hơn P2 → không dùng t-test cho cặp có P2, dùng Wilcoxon.

**Q: "So sánh P2 và P3, dùng test nào?" (Quang Toàn, Ngự Ngọc trả lời)**
> **A: Wilcoxon.** P2 bị lệch, P3 normal → **không cả hai chuẩn** → không thể xài t-test.

**Q: "Hai vector, Shapiro ra 0.9 và 0.8, dùng test nào?"**
> **A: t-test (đáp án A)** — cả hai đều normal.

**Q: "Sao không được mean/pool tất cả giá trị rồi tính thống kê?"**
> **A:** Gộp control với tumor vào một nhóm là **không đúng**; mỗi bệnh nhân một đơn vị, phải giữ cấu trúc nhóm → p thật là 0.8, không phải 1.7e-7.

**Q: "TTest quên `paired = TRUE` thì sao?"**
> **A:** Ra p ≈ 0.5, mất hết ý nghĩa. Pairing bỏ được **spot-to-spot spread**, tăng ý nghĩa thống kê.

**Q: "Chi-square hay Fisher?"**
> **A:** Count lớn → chi-square; count nhỏ → chi-square bị R kêu ("không được nha"), phải xài **Fisher**.

**Q: "p = 0.164 thì kết luận P4 và P2 giống nhau hay không?"**
> **A:** "**No evidence of difference**" — không có bằng chứng có sự khác biệt. **Không** nói "hai data giống nhau". p cao không chứng minh không khác biệt.

---

## V. KEY TAKEAWAYS

1. **Con số không tự nó có ý nghĩa.** Mean, SD, p-value chỉ có nghĩa khi biết phân phối và thiết kế của dữ liệu.
2. **Median là trung tâm an toàn, mean là trung tâm có điều kiện.** Outlier làm mean nhảy (6 → 55.4), median gần như đứng yên (6 → 6.5) → **report cả hai**.
3. **SD = √variance, dùng để chỉ khoảng giá trị điển hình** — không phải min–max. Variance có đơn vị bình phương nên chỉ dùng để tính tiếp.
4. **Hình dạng dữ liệu quyết định test.** mean ≈ median → normal → t-test/ANOVA; mean ≠ median → lệch → Wilcoxon/Kruskal–Wallis.
5. **Shapiro–Wilk là bước bắt buộc:** p > 0.05 → normal, p ≤ 0.05 → không normal. Gene expression thường lệch phải.
6. **p-value = độ "surprising" của data dưới giả thuyết null** — không phải xác suất giả thuyết đúng. p < 0.05 → có bằng chứng; p ≥ 0.05 → **không có bằng chứng**, không phải "giống nhau".
7. **Multiple testing là bắt buộc phải kiểm soát:** 20,000 gene × 0.05 → 1,000 dương tính giả. Bonferroni (0.05/20,000 = 2.5e-6) quá gắt, giữ ~1,000; **BH là standard trong transcriptomics**, giữ ~3,000.
8. **Chọn đúng thuật toán là tối quan trọng.** Pooled data cho p = 1.7e-7 "quá đẹp" nhưng sai; đúng thuật toán ra p = 0.8.
9. **Giữ cấu trúc cặp.** Quên `paired = TRUE` với dữ liệu trước–sau cùng bệnh nhân → p ≈ 0.5.
10. **ANOVA chỉ nói "có nơi nào đó khác"** → chạy post-hoc; Kruskal–Wallis/Wilcoxon không cần normal.
11. **Count lớn → chi-square; count nhỏ → Fisher.**
12. **Pearson theo giá trị (nhạy outlier), Spearman theo rank (robust)** → luôn chạy cả hai.
13. **Correlation ≠ causation.** Tăng đồng biến không chứng minh A gây B.
14. **Regression (`lm()`) lượng hóa bao nhiêu**, không chỉ "có liên quan".
15. **Tuần sau: figure** — chuyển các kết quả này thành hình để reviewer hiểu.

---

## VI. BÀI TẬP (HOMEWORK)

Bài tập thống kê trên **Google Colab**, làm trực tiếp với data:

1. **So sánh giữa các nhóm** — dựng bảng quyết định: 2 nhóm / cặp / ≥3 nhóm / count, chọn t-test, Wilcoxon, paired, ANOVA, Kruskal–Wallis, chi-square, Fisher.
2. **Kiểm tra normality cho ~5,000 gene** — chạy Shapiro–Wilk hàng loạt, đếm gene normal vs gene lệch (`sapply`/`split`).
3. **Rank** — Spearman, rank-based test.
4. **Thống kê cơ bản** — `summary()`, mean, median, var, sd, khoảng giá trị điển hình.

Bài tuần tiếp theo: **vẽ figure** biểu diễn data; **clustering + PCA** là phần của **Đức Anh**.

> [!NOTE]
> **Cột mốc bài 08 → bài 09:** Bài 08 cho ra **count matrix**. Bài 09 dạy cách hỏi "con số này có ý nghĩa chưa". Bài 10 (tuần sau) dạy cách **vẽ** để người khác đọc được ý nghĩa đó.

---

> [!NOTE]
> **Disclaimer:** Tài liệu học tập này được tổng hợp và biên soạn bởi Antigravity dựa trên nội dung transcript của khóa học (Part 1 & Part 2). Tài liệu phục vụ mục đích học tập và tham khảo.
> Nếu còn thiếu xót, xin anh/chị vui lòng **comment** tại tab **[Issue](https://github.com/luuloi/Fighting_Cancer_with_Transcriptomics/issues)** trong Github. Xin chân thành cảm ơn.