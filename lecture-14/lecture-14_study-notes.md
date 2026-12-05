# FCWT 2026 — Lecture 14: Survival Analysis

- **Khóa học:** FROM BULK & scRNA-SEQ TO SPATIAL TRANSCRIPTOMICS for FIGHTING CANCER 2026
- **Module:** MODULE II — Introduction to Bulk RNA-seq
- **Giảng viên:** Như Quỳnh
- **Link bài giảng (YouTube):** [Live](https://www.youtube.com/live/AAiOpJZ9sK0?si=UfUY9ClrGnw1dlb1)

## Glossary (Bảng tra cứu thuật ngữ chuyên ngành)

| Thuật ngữ tiếng Anh | Ý nghĩa / Định nghĩa |
|---|---|
| Survival Analysis | Nhóm phương pháp thống kê nghiên cứu biến là thời gian cho đến khi một sự kiện (biến cố) xảy ra. |
| Event (biến cố) | Sự kiện quan tâm cần đo thời gian, ví dụ tử vong, tái phát bệnh, bung miếng trám răng. |
| Survival Time | Khoảng thời gian từ lúc bắt đầu theo dõi (t=0) đến khi xảy ra biến cố hoặc mất theo dõi. |
| Censored Data | Dữ liệu mà tại thời điểm kết thúc theo dõi, bệnh nhân vẫn còn sống/chưa xảy ra biến cố; ta chỉ biết thời gian sống ít nhất bằng giá trị quan sát được. |
| Right Censoring | Loại censoring phổ biến nhất: bệnh nhân rời nghiên cứu hoặc nghiên cứu kết thúc trước khi biến cố xảy ra; chỉ biết thời gian là "ít nhất là t". |
| Interval Censoring | Chỉ biết biến cố xảy ra trong một khoảng thời gian (ví dụ giữa hai lần tái khám/chụp CT), không biết chính xác thời điểm. |
| Left Censoring | Biến cố được cho là đã xảy ra trước thời điểm bắt đầu quan sát nhưng không xác định được chính xác. |
| Random Censoring | Thời điểm censoring thay đổi ngẫu nhiên giữa các cá nhân do tham gia/thời gian theo dõi nghiên cứu khác nhau. |
| Independent Censoring | Giả định: bệnh nhân bị censor tại thời điểm t có nguy cơ xảy ra biến cố giống những người vẫn còn trong nghiên cứu (censoring không liên quan đến tiên lượng). |
| Non-informative Censoring | Censoring không mang thông tin về biến cố; lý do censor không liên quan đến sức khỏe/nguy cơ của bệnh nhân. |
| Survival Function S(t) | Xác suất một cá nhân sống lâu hơn thời điểm t; S(0)=1, giảm dần về 0 khi t tăng. |
| Hazard Function h(t) | Nguy cơ xảy ra biến cố ngay tại thời điểm t, với điều kiện đã sống tới t; tính trên đơn vị thời gian. |
| Hazard Ratio (HR) | Tỷ số nguy cơ giữa hai nhóm; HR = 1 không liên kết, HR > 1 tiên lượng xấu hơn, HR < 1 yếu tố bảo vệ. |
| Kaplan-Meier Estimator | Phương pháp phi tham số ước lượng đường cong sinh tồn từ dữ liệu có censoring, vẽ thành đường bậc thang. |
| Log-rank Test | Kiểm định so sánh đường survival giữa hai hoặc nhiều nhóm; tương tự chi-square test, cho p-value nhưng không cho hướng ảnh hưởng. |
| Proportional Hazards | Giả định tỷ số nguy cơ (HR) giữa các nhóm không đổi theo thời gian. |
| Cox Regression (Cox Proportional Hazards Model) | Mô hình hồi quy cho phép đưa nhiều yếu tố (covariate) vào cùng lúc để đánh giá mức ảnh hưởng từng yếu tố lên survival. |
| Univariable / Multivariable Cox | Cox với một biến / Cox với nhiều biến; biến giữ significance trong multivariable được coi là yếu tố tiên lượng độc lập. |
| Confidence Interval (CI) 95% | Khoảng tin cậy của HR; nếu khoảng tin cậy chứa 1 thì kết quả thường không có ý nghĩa thống kê. |
| Semi-parametric Model | Mô hìnhcox: baseline hazard để tự do (unspecified), còn phần ảnh hưởng của covariate được ước lượng có tham số. |
| Time-dependent Covariate | Yếu tố thay đổi theo thời gian (ví dụ giai đoạn bệnh tiến triển), cần mô hình mở rộng. |
| TCGA (The Cancer Genome Atlas) | Cơ sở dữ liệu công khai gồm dữ liệu expression đã normalize và thông tin lâm sàng của nhiều bệnh nhân ung thư. |
| Prognostic Marker / Independent Prognostic Factor | Gen/yếu tố liên quan đến tiên lượng sống còn; "độc lập" nếu vẫn significant trong multivariable Cox. |
| Median Split | Chia bệnh nhân thành 2 nhóm high/low expression dựa trên giá trị median của TPM. |

## I. Tổng quan bài học (Overview & Objectives)

Lecture 14 nối tiếp chuỗi phân tích sinh học: sau khi có pathway enrichment (L13) và danh sách gene đặc hiệu cho các pathway, bước tiếp theo là đánh giá **giá trị tiên lượng** của các gene đó — chúng có liên quan đến thời gian sống còn của bệnh nhân hay không. Buổi học tập trung vào lý thuyết survival analysis, không có thực hành Colab (Colab sẽ phát hành tuần sau).

**Mục tiêu học tập:**

1. Giải thích được biến đo của survival analysis là thời gian đến khi biến cố xảy ra, và hiểu censoring là gì.
2. Phân biệt được các loại censoring (right, interval, left, random) và giả định quan trọng non-informative/independent censoring.
3. Nắm được survival function S(t), hazard function h(t), hazard ratio HR và cách đọc đường cong Kaplan-Meier.
4. Hiểu cách Kaplan-Meier estimator tính xác suất sống theo từng biến cố (bảng m, n, q và công thức lũy kế).
5. Hiểu log-rank test so sánh sinh tồn giữa các nhóm, giả định và cách đọc p-value.
6. Hiểu Cox regression: vì sao cần nó khi có nhiều yếu tố ảnh hưởng, cách đọc HR, CI, univariable vs multivariable, và khái niệm yếu tố tiên lượng độc lập.
7. Nắm quy trình áp dụng survival analysis vào data TCGA: lọc primary tumor, chia high/low theo median, vẽ KM, chạy Cox.

## II. Nội dung lý thuyết & Kỹ thuật chi tiết (Detailed Technical Content)

### 1. Vì sao dùng Survival Analysis?

Sau pathway enrichment, ta tìm được các gene đặc hiệu cho từng pathway. Câu hỏi tiếp theo: những gene đó có giá trị **tiên lượng** (prognostic) hay không — tức là liên quan đến thời gian sống còn của bệnh nhân. Survival analysis là nhóm phương pháp thống kê mà **biến đang được nghiên cứu là thời gian cho đến khi một sự kiện xảy ra**: thời gian bắt đầu → thời điểm biến cố. Đơn vị thời gian có thể là ngày, tuần, tháng hoặc năm (ung thư thường tính bằng năm).

**Ví dụ minh họa:**

- Thời gian từ lúc cai thuốc đến khi bệnh tái phát; câu hỏi: các loại điều trị khác nhau có ảnh hưởng đến thời gian tái phát không?
- Thời gian từ lúc bắt đầu bị bệnh đến khi qua đời.
- Trong kỹ thuật/nha khoa: một miếng trám răng tồn tại được bao lâu trước khi bung ra, các tham số khác nhau ảnh hưởng thế nào?

### 2. Censored Data — dữ liệu bị che lấp

Trong khảo sát có giới hạn thời gian (ví dụ 3 năm), một số bệnh nhân vẫn chưa xảy ra biến cố khi nghiên cứu kết thúc → gọi là **censored data**. Ta biết bệnh nhân đó **ít nhất** sống tới thời điểm quan sát cuối (lần tái khám gần nhất), nhưng không biết biến cố xảy ra khi nào. Censored data **không phải dữ liệu thiếu** — thông tin vẫn được ghi nhận nhưng bị "che lấp": không xác định được thời điểm chính xác của biến cố.

**Ba loại censoring:**

| Loại | Mô tả | Ví dụ trong bài |
|---|---|---|
| Right censoring | Biến cố chưa xảy ra khi theo dõi kết thúc; rời nghiên cứu sớm | Miếng trám còn nguyên sau 3 năm theo dõi; bệnh nhân chuyển bệnh viện khác |
| Interval censoring | Biến cố được biết xảy ra trong một khoảng, không đúng thời điểm | Miếng trám bung ra được phát hiện ở lần tái khám định kỳ kế tiếp |
| Left censoring / Random censoring | Left: biến cố được cho xảy ra trước khi quan sát bắt đầu nhưng không rõ thời điểm; Random: thời gian theo dõi thay đổi ngẫu nhiên giữa các bệnh nhân (A 12 tháng, B 18 tháng, C 20 tháng) do tham gia nghiên cứu không đồng thời | — |

**Giả định quan trọng — Independent/Non-informative Censoring:** tại mỗi thời điểm t, bệnh nhân bị censor phải có **nguy cơ xảy ra biến cố giống** những người còn trong nghiên cứu. Nếu những người rời đi có tình trạng bệnh nặng hơn (hoặc khỏe hơn), đường survival sẽ bị lệch. Ví dụ: bệnh nhân censor vì nghiên cứu kết thúc (thu thập dữ liệu) thì được gộp chung với nhóm theo dõi đầy đủ; nếu censor vì lý do sức khỏe thì mô hình bị sai lệch.

### 3. Mục đích của Survival Analysis

1. **Ước lượng** survival function S(t) và hazard function h(t) (qua Kaplan-Meier estimator).
2. **So sánh** survival giữa các nhóm khác nhau (ví dụ gene biểu hiện cao vs thấp) — bằng log-rank test.
3. **Đánh giá mối liên hệ** giữa các biến (covariate) và thời gian sống — bằng Cox regression.

### 4. Survival Function S(t) và Hazard Function h(t)

- **S(t):** xác suất một người sống lâu hơn thời điểm t. Tính chất: S(0) = 1; khi t càng tăng thì S(t) giảm dần về 0.
- **h(t):** nguy cơ xảy ra biến cố ngay tại thời điểm t (tính trên đơn vị thời gian), với điều kiện đã sống tới t.
- S(t) và h(t) liên hệ nhau: biết một trong hai là suy ra được cái còn lại. S(t) nằm trong [0, 1]; hazard ratio nằm trong [0, ∞).
- **Thực tế:** đường S(t) lý thuyết là đường cong mượt, nhưng với censored data thì Kaplan-Meier vẽ thành **đường bậc thang (step plot)**: giá trị bằng 1 trong những tháng đầu, giảm xuống tại các thời điểm có biến cố (ví dụ còn 90% ở tháng 3, 70% ở tháng 5–6...). Có đoạn đường đứng ngang vì không có biến cố nào trong khoảng đó (do censoring/khoảng trống dữ liệu).

**Hạn chế của Kaplan-Meier estimator:** ngay cả khi đủ dữ liệu vẫn có thể thiếu chính xác, do: (1) thời điểm biến cố không chính xác (interval censoring — tái phát chỉ phát hiện ở lần chụp CT định kỳ); (2) ghi nhận sai biến cố (ghi nhầm nguyên nhân tử vong, ví dụ ghi "ung thư" trong khi chết vì suy gan); (3) nhập liệu sai; (4) không theo dõi được hết bệnh nhân đến biến cố (còn sống khi nghiên cứu kết thúc, mất liên lạc).

### 5. Kaplan-Meier Estimator

**Nguyên tắc:** sắp xếp các thời điểm có biến cố, tại mỗi thời điểm tính xác suất sống sót tương đối rồi **nhân lũy kế** với xác suất trước đó.

**Ví dụ không có censoring (10 bệnh nhân, miếng trám bung ra ở các năm 3, 4 (2 người), 6, 7 (2 người), 13):**

- Cột thời gian: 0, 3, 4, 6, 7, 13.
- Cột m: số bệnh nhân có biến cố tại thời điểm đó (0, 1, 2, 1, 2, 1).
- Cột n: số bệnh nhân còn được theo dõi ngay trước thời điểm đó (10, 10, 9, 7, 6, 4...), tính bằng cách trừ dần số bệnh nhân đã xảy ra biến cố.
- Xác suất tại mỗi bước: (n − m)/n, ví dụ 9/10 = 0.9 tại năm 3; rồi nhân lũy kế: S(t) = S(t trước) × (n−m)/n, cho ra chuỗi 1 → 0.9 → 0.76 → 0.66 → ... → 0 ở năm 13.

**Ví dụ có right-censored data (13 bệnh nhân, một số ghi "cộng" ví dụ 2+ nghĩa là sống hơn 2 năm nhưng không biết chính xác):**

| Cột | Ý nghĩa |
|---|---|
| Thời gian | Thời điểm quan sát |
| Status | 1 = có biến cố (event), 0 = censored |
| m | Số người có biến cố tại thời điểm đó |
| q | Số người bị censor trong khoảng giữa thời điểm này và thời điểm kế |
| n | Số người còn được theo dõi trước thời điểm đó |

Công thức vẫn là (n − m)/n tại mỗi thời điểm biến cố, nhân lũy kế với xác suất trước đó (ví dụ 10/13 ≈ 0.77 tại năm 1, rồi 9/10 × 0.77 ≈ 0.69...). Kết quả vẽ thành đường bậc thang Kaplan-Meier.

### 6. Log-rank Test

Dùng để **so sánh survival giữa hai hoặc nhiều nhóm** (ví dụ miếng trám màu vàng vs màu xám). Cấu trúc bảng tính tương tự Kaplan-Meier nhưng làm cho từng nhóm (nhóm 1: m1, n1; nhóm 2: m2, n2).

**Các bước tính:**

1. Với mỗi thời điểm, tính cột **expected E** cho từng nhóm: E1 = n1/(n1+n2) × (m1+m2); E2 = n2/(n1+n2) × (m1+m2) — tức phân chia tổng biến cố theo tỷ lệ số người nguy cơ của mỗi nhóm.
2. Tính cột **obs − E** cho từng nhóm: m1 − E1 và m2 − E2.
3. Tính thống kê log-rank: (∑(O − E))² / ∑V (V là variance tính theo công thức tổng n1·n2·(n1+n2)... của từng thời điểm).
4. Từ giá trị thống kê, suy ra **p-value theo phân phối chi-square** với bậc tự do = số nhóm − 1.

Ví dụ trong bài: tổng obs−E = 1.15, V = 1.78 → thống kê = 1.15²/1.78 ≈ 0.74 → p-value > 0.05.

**Giả thuyết:**

- **H0 (null):** hai nhóm có cùng đường survival theo thời gian (các đường chồng lên nhau).
- **H1 (alternative):** các nhóm khác nhau (đường tách nhau).
- Nếu p-value < 0.05 → bác bỏ H0, kết luận các nhóm khác nhau. Lưu ý: p-value lớn **không** chứng minh hai nhóm giống nhau hoàn toàn (có thể do cỡ mẫu nhỏ).

**Giả định của log-rank test:**

1. **Độc lập:** survival time của mỗi cá nhân độc lập; mỗi người chỉ được tính một lần trong một nhóm. Ví dụ: một bệnh nhân có 4 miếng trám trong miệng — 4 miếng này KHÔNG độc lập với nhau (cùng bệnh nhân, cùng thói quen ăn uống, cùng nha sĩ), mẫu thật nhỏ hơn và p-value bị lệch so với 4 miếng ở 4 người khác nhau.
2. **Non-informative censoring:** lý do và thời điểm censor không liên quan đến biến cố; nếu cách censoring khác nhau giữa hai nhóm thì so sánh bị lệch.
3. **Proportional hazards:** test mạnh nhất khi hazard ratio giữa hai nhóm gần như không đổi theo thời gian (một nhóm luôn có nguy cơ cao hơn cùng một mức).

### 7. Cox Regression (Cox Proportional Hazards Model)

Log-rank test chỉ xét **một yếu tố** và chỉ cho p-value; nó không cho biết yếu tố khác (tuổi, giai đoạn bệnh, loại thuốc) ảnh hưởng thế nào. Ví dụ: hai người cùng dùng một loại thuốc nhưng người 80 tuổi và người 40 tuổi vẫn có tiên lượng khác nhau. **Cox regression** cho phép đưa nhiều yếu tố vào cùng một mô hình và cho biết mức độ ảnh hưởng (mạnh/yếu) của từng yếu tố lên survival rate.

**Cách đọc kết quả:**

- Biểu đồ kết quả thường có: cụm giữa là **hazard ratio**, hai đầu là **confidence interval 95%**.
- **HR = 1:** yếu tố không liên kết (không association) với survival.
- **HR > 1:** giá trị/lượng của yếu tố liên quan đến tiên lượng xấu hơn (tăng nguy cơ).
- **HR < 1:** yếu tố bảo vệ (bảo vệ/ngược lại), giảm nguy cơ.
- Covariate có thể là: tuổi, giai đoạn tiến triển (stage 2, stage 3...), mức biểu hiện gene...

**Univariable vs Multivariable:**

- **Univariable Cox:** chỉ một biến, cho một giá trị HR.
- **Multivariable Cox:** nhiều gene + clinical factor cùng lúc. Nếu một gene **vẫn giữ significance** trong multivariable → gene đó được coi là **yếu tố tiên lượng độc lập** (independent prognostic factor), mang thông tin riêng không bị giải thích bởi các yếu tố khác.

**Cox model là semi-parametric:** baseline hazard được để tự do (left unspecified), phần hệ số của covariate được ước lượng. Trong R có hàm sẵn (`coxph`, `survfit`) nên không cần tính tay.

**Mở rộng:** block/time-dependent cumulative hazard khi hazard giữa các nhóm chạy song song; thêm **time-dependent covariate** và **stratification** (phân tầng) khi có biến gây nhiễu, hoặc xét các mô hình thay thế (cộng tính). Kaplan-Meier cho biết **cái gì đang xảy ra** (mô tả đường cong); Cox model giải thích **tại sao** — hai công cụ thường đi chung với nhau.

### 8. Quy trình survival analysis với gene từ enrichment + data TCGA

1. Từ kết quả pathway enrichment, chọn các **gene đặc hiệu cho pathway** quan tâm (ví dụ 3 gene).
2. Tải data lâm sàng/expression đã normalize từ **TCGA database**: chọn bệnh (ví dụ ung thư phổi), bảng có cột: tên mẫu, sample type (primary tumor vs normal), trạng thái sống/mất (status), giới tính, độ tuổi, thời gian theo dõi.
3. **Data cleaning:** chỉ lấy `primary tumor`, bỏ mẫu normal; các mẫu thiếu thông tin bị loại (ví dụ từ 77+ người sạch còn lại sau lọc).
4. Với từng gene: lấy cột TPM/expression, **sắp xếp tăng dần, tìm median** làm mốc cắt; lớn hơn median → nhóm high expression, nhỏ hơn → nhóm low expression.
5. **Vẽ Kaplan-Meier** cho từng gene: high vs low expression. Ví dụ thực tế: gene A hai đường chập lại (p ≈ 0.54, không khác biệt); gene B hai đường tách hoàn toàn (nhóm low expression có S(t) cao hơn) — nhưng KM chỉ cho biết khác nhau, chưa cho biết nguyên nhân.
6. **Chạy Cox regression** để tìm yếu tố nào ảnh hưởng thật sự: độ tuổi, cách dùng thuốc, giai đoạn bệnh (1 vs 4)... Từ HR xác định được yếu tố nào là **tiên lượng độc lập**.

**Ứng dụng ý tưởng nghiên cứu (Q&A):** nếu một gene up-regulated trong DEG lại có tiên lượng xấu (HR cao) → mở hướng **knockdown** gene đó để xem tế bào ung thư bị bất hoạt/giảm biểu hiện hay không. Ngược lại, gene có vẻ up-regulated nhưng survival analysis cho thấy đường high/low không phân tách → cần đặt câu hỏi gene đó có thật sự ảnh hưởng hay không. Survival analysis **chỉ là công cụ thống kê**; muốn chắc chắn phải validate bằng wet lab.

## III. Thực hành & Workflow mẫu (Hands-on Practice / Pipeline Workflow)

Colab của buổi này chưa được chuẩn bị xong và sẽ phát hành tuần sau. Quy trình R minh họa theo nội dung giảng:

```r
# Giả sử có: expr (ma trận expression/TPM), clinical (bảng lâm sàng TCGA đã lọc)
library(survival)

# 1. Chỉ lấy primary tumor, loại mẫu thiếu thông tin
keep_samples <- clinical$sample_type == "Primary Tumor" &
  !is.na(clinical$status) & !is.na(clinical$os_time)
clinical <- clinical[keep_samples, ]

# 2. Chia high/low expression theo median của một gene
gene_tpm <- expr["GENE_X", ]
median_expr <- median(gene_tpm, na.rm = TRUE)
clinical$gene_group <- ifelse(gene_tpm[colnames(expr) %in% rownames(clinical)] > median_expr,
                              "high", "low")
clinical$gene_group <- factor(clinical$gene_group, levels = c("low", "high"))

# 3. Survival object: status (1=event/0=censored), thời gian
surv_obj <- with(clinical, Surv(os_time, status))

# 4. Kaplan-Meier: ước lượng S(t) và so sánh hai nhóm
km_fit <- survfit(surv_obj ~ gene_group, data = clinical)
plot(km_fit, conf.int = FALSE, xlab = "Thời gian (năm)", ylab = "S(t)")

# 5. Log-rank test: so sánh đường survival giữa high vs low
logrank <- survdiff(surv_obj ~ gene_group, data = clinical)
print(logrank)   # p-value lấy từ chi-square, df = số nhóm - 1

# 6. Univariable Cox: một biến
cox_uni <- coxph(surv_obj ~ gene_group, data = clinical)
summary(cox_uni)   # đọc HR và CI 95%

# 7. Multivariable Cox: nhiều yếu tố cùng lúc
cox_multi <- coxph(surv_obj ~ gene_group + age + stage + sex, data = clinical)
summary(cox_multi)
```

**Checklist đọc kết quả Cox:**

| Hiện tượng trên output | Ý nghĩa |
|---|---|
| HR ≈ 1, CI chứa 1 | Không có association với survival |
| HR > 1, CI dưới 1 (không chứa 1) | Yếu tố nguy cơ: tiên lượng xấu hơn |
| HR < 1, CI trên 1 (không chứa 1) | Yếu tố bảo vệ |
| gene giữ significance ở multivariable | Tiên lượng độc lập (independent prognostic factor) |

**Lưu ý:** nếu HR thay đổi theo thời gian (vi phạm proportional hazards) thì cần time-dependent covariate hoặc stratification; log-rank p-value lớn không kết luận "giống nhau", có thể do cỡ mẫu nhỏ.

## IV. Tổng hợp Hỏi - Đáp trong lớp (Q&A Session)

**Q1. Survival analysis dùng để làm gì nói đơn giản?**
- **A:** Tìm ra các marker/yếu tố có thể dự đoán tiên lượng sống còn, phục vụ hướng nghiên cứu lâm sàng (ví dụ nhắm mục tiêu điều trị vào các gen tăng trưởng/phân chia tế bào có tiên lượng xấu).

**Q2. Ví dụ thực tế: kết quả survival analysis dùng thế nào?**
- **A:** Giảng viên có tìm được một số marker với hazard ratio cao trong đề tài của mình (data nhạy cảm nên không chia sẻ được). Marker như vậy mở hướng trị liệu: **knockdown/inhibit** các gen đó và quan sát tế bào ung thư bất hoạt/giảm biểu hiện hay không. Đây chỉ là "đầu mối" — cần wet lab validate.

**Q3. Áp dụng survival analysis trên gene của DEG như thế nào?**
- **A:** Sau khi làm DEG có top up/down-regulated, lấy ví dụ gene TP53 (up-regulated ở nhóm ung thư): xét gene đó trên survival analysis. Nếu gene up-regulated mà tiên lượng xấu đi → mở ý tưởng knockdown gene đó. Ngược lại nếu một gene up-regulated trong DEG nhưng survival analysis cho thấy đường high/low không phân tách (không khác biệt) → cần đặt câu hỏi gene đó có thật sự ảnh hưởng lớn hay không.

**Q4. Vì sao KM cho hai nhóm khác nhau nhưng vẫn cần Cox regression?**
- **A:** KM chỉ cho biết hai đường khác nhau như thế nào (hình ảnh), không cho biết nguyên nhân: độ tuổi, thuốc (A vs B), giai đoạn bệnh (1 vs 4) có ảnh hưởng không. Cox regression đưa các yếu tố vào cùng lúc, từ HR xác định yếu tố nào ảnh hưởng và yếu tố nào là tiên lượng độc lập.

**Q5. Data survival lấy ở đâu?**
- **A:** Thường từ TCGA database — có bảng data cho từng bệnh ung thư với sample type, status (sống/mất), giới tính, độ tuổi, thời gian theo dõi, kèm expression đã normalize (TPM).

## V. Tổng kết cốt lõi & Quy tắc thực hành (Key Takeaways)

1. **Biến của survival analysis là thời gian đến biến cố**, không phải mức expression; censored data là thông tin "ít nhất bằng t", không phải dữ liệu thiếu.
2. **KM mô tả, Cox giải thích:** Kaplan-Meier cho biết cái đang xảy ra (đường cong), Cox model cho biết tại sao (yếu tố nào ảnh hưởng, mạnh/yếu).
3. **Log-rank chỉ trả lời "có khác nhau không"** (p-value), một yếu tố một lúc; muốn biết hướng và mức độ ảnh hưởng của nhiều yếu tố phải dùng Cox regression.
4. **HR là chìa khóa đọc kết quả:** HR = 1 không liên kết, HR > 1 nguy cơ/xấu hơn, HR < 1 bảo vệ; CI 95% chứa 1 → không ý nghĩa thống kê.
5. **Tuân thủ giả định:** independent/non-informative censoring, quan sát độc lập (một bệnh nhân nhiều đối tượng không độc lập), proportional hazards — vi phạm làm p-value và kết luận bị lệch.
6. **Survival analysis là công cụ thống kê, không phải bằng chứng cơ chế:** gene có HR cao chỉ là đầu mối nghiên cứu; bắt buộc validate bằng wet lab (knockdown, qPCR...) trước khi kết luận.

> [!NOTE]
> **Disclaimer:** Tài liệu học tập này được tổng hợp và biên soạn bởi Antigravity dựa trên nội dung transcript của khóa học. Tài liệu phục vụ mục đích học tập và tham khảo.
> Nếu còn thiếu xót, xin anh/chị vui lòng **comment** tại tab **[Issue](https://github.com/luuloi/Fighting_Cancer_with_Transcriptomics/issues)** trong Github. Xin chân thành cảm ơn.