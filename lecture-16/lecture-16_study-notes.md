# FCWT 2026 — Lecture 16: Literature Analysis & Biological Interpretation

- **Khóa học:** FROM BULK & scRNA-SEQ TO SPATIAL TRANSCRIPTOMICS for FIGHTING CANCER 2026
- **Module:** MODULE II — Introduction to Bulk RNA-seq
- **Giảng viên:** Phong
- **Link bài giảng (YouTube):** [Live](https://www.youtube.com/live/upGmv_rC3ds?si=-ZYi6vkOYrNeb_ej)

## Glossary (Bảng tra cứu thuật ngữ chuyên ngành)

| Thuật ngữ tiếng Anh | Ý nghĩa / Định nghĩa |
|---|---|
| Adenocarcinoma | Loại ung thư phổi chiếm tỷ lệ cao nhất; thường phát hiện ở giai đoạn muộn nên tỷ lệ sống sau 5 năm rất thấp. |
| EGFR (Epidermal Growth Factor Receptor) | Gen thụ thể đóng vai trò "công tắc" tăng trưởng tế bào; khi đột biến thì tự bật không cần yếu tố tăng trưởng, gây tăng sinh, giảm apoptosis, tăng angiogenesis và metastasis. |
| T790M mutation | Đột biến thay đổi 1 amino acid khiến thuốc erlotinib/apatinib bị chặn, khối u kháng thuốc; hay gặp ở bệnh nhân tái phát khi điều trị. |
| Apatinib | Thuốc ức chế VEGFR2 (receptor tạo mạch máu mới), được nhóm tác giả dùng để đánh vào dòng tế bào kháng thuốc. |
| Resistant cell line (PC9-GR) | Dòng tế bào ung thư được "luyện" (nuôi thuốc tăng dần nồng độ suốt ~1 năm) để tạo cơ chế kháng thuốc; GR = GR-resistant. |
| Parental line (PC9) | Dòng tế bào ung thư gốc, chưa kháng thuốc, dùng làm đối chứng. |
| IC50 (inhibitory concentration 50) | Nồng độ thuốc làm giảm dân số tế bào xuống 50%; IC50 càng cao nghĩa là dòng tế bào càng kháng thuốc. |
| Inhibition rate | Tỷ lệ bất hoạt tế bào ở mỗi nồng độ thuốc; đường cong dịch sang phải = kháng thuốc hơn. |
| Apoptosis | Chu trình chết theo chương trình của tế bào; thuốc gây apoptosis sẽ làm tế bào chết thực sự. |
| JC-1 staining | Thuốc nhuộm mitochondria: tế bào sống thì mitochondria nguyên vẹn (một màu), tế bào chết/sắp chết thì màng thay đổi → dùng phân biệt chết và bất hoạt. |
| CFSE assay | Thuốc nhuộm gắn vào tế bào, mỗi lần tế bào phân chia thì màu bị chia đôi/nhạt dần → theo dõi được tế bào còn phân chia hay không. |
| G1 arrest | Tế bào bị chặn ở pha G1 của chu trình tế bào, không vào S cũng không vào M → ngừng phân chia. |
| Volcano plot | Biểu đồ biểu thị khác biệt biểu hiện gene: trục x = log fold change, trục y = độ tin cậy (-log10 p); mỗi điểm là một gene. |
| DEG (differentially expressed genes) | Các gene biểu hiện khác biệt giữa hai nhóm so sánh. |
| Western blot | Kỹ thuật điện di + chuyển protein vào màng, dùng kháng thể phát hiện mức protein (cyclin E2, RB, p27...). |
| Cyclin E2 / p27 / RB | Các protein điều hòa chu trình tế bào: cyclin E2 thúc đẩy vào S; p27 và RB ức chế khi chu trình dừng — mức protein giảm khi thuốc chặn G1. |
| Xenograft | Mô hình in vivo: cấy tế bào ung thư vào chuột sống để xem khối u phát triển/trả lời với thuốc trong cơ thể có mạch máu. |
| VEGFR2 / CD31 | Receptor tạo mạch máu (đích của apatinib) và marker nội mô mạch máu dùng nhuộm mô. |
| In vivo / ex vivo / in vitro | In vivo: thí nghiệm trong nguyên một sinh vật sống; ex vivo: lấy cơ quan/mẫu ra khỏi cơ thể rồi gây tác dụng; in vitro: nuôi tế bào trong đĩa petri. |
| GSEA (Gene Set Enrichment Analysis) | Phân tích làm giàu theo tập gene/pathway, dùng trên toàn bộ bảng xếp hạng gene thay vì chỉ top gene. |

## I. Tổng quan bài học (Overview & Objectives)

Đây là buổi "đọc báo" thư giãn: thay vì phân tích data mới, lớp đọc một bài báo Trung Quốc về **ung thư phổi adenocarcinoma mang đột biến EGFR và tình trạng kháng thuốc**, dưới góc nhìn của một researcher. Mục tiêu là học cách **hiểu và suy luận từ các biểu đồ/thí nghiệm của người khác** — đọc IC50 curve, JC-1, CFSE, volcano plot, Western blot, xenograft — thay vì tự chạy pipeline.

**Mục tiêu học tập:**

1. Giải thích được vì sao chọn adenocarcinoma và gen EGFR làm mục tiêu (tỷ lệ đột biến cao ở châu Á, tiên lượng xấu).
2. Hiểu cơ chế kháng thuốc: đột biến T790M chặn tín hiệu thuốc, và cách tác giả tạo dòng kháng PC9-GR bằng cách luyện thuốc.
3. Đọc được biểu đồ IC50/inhibition rate để kết luận dòng nào kháng thuốc hơn.
4. Phân biệt được "thuốc giết tế bào" (apoptosis) và "thuốc bất hoạt tế bào" (cell cycle arrest) qua JC-1 và CFSE.
5. Đọc volcano plot DEG và suy luận pathway bị ảnh hưởng (cell cycle/DNA replication).
6. Hiểu kiểm chứng protein (Western blot: cyclin E2, RB, p27 giảm) và mô hình in vivo (xenograft chuột, nhuộm CD31).
7. Phân biệt in vivo / ex vivo / in vitro và biết bài tập tự lặp lại phân tích GSEA/WB trên data của mình.

## II. Nội dung lý thuyết & Kỹ thuật chi tiết (Detailed Technical Content)

### 1. Vì sao chọn ung thư phổi và gen EGFR?

- Ung thư phổi có nhiều loại (adenocarcinoma, squamous, small cell...); **adenocarcinoma chiếm tỷ lệ cao nhất**, thường được chẩn đoán ở **giai đoạn muộn** nên tỷ lệ sống sau 5 năm rất thấp → cấp thiết cần cơ chế và cách ngăn chặn mới.
- Trong các gen ung thư của phổi, **EGFR, KRAS, TP53** nằm trong top dễ đột biến. Theo data TCGA, khoảng **14% bệnh nhân ung thư phổi mang đột biến EGFR**, và đột biến này **phổ biến hơn nhiều ở người Đông Á/Châu Á** so với người phương Tây → nhóm tác giả Trung Quốc chọn hướng này là hợp lý về dân số nghiên cứu.
- **Cơ chế EGFR:** khi ligand gắn vào, EGFR tự phosphoryl hóa nhau tạo thành "công tắc bật" → tăng sinh, giảm apoptosis, tăng angiogenesis (mạch máu), tăng metastasis. Ở **mutant tumor**, EGFR tự bật liên tục **không cần yếu tố tăng trưởng** → tế bào tăng sinh không ngừng.
- Hệ quả điều trị: thuốc hướng trúng đích (ví dụ nhóm TKI) cố gắng **tắt công tắc** đó. Nếu mọi chuyện suôn sẻ, ~70–80% bệnh nhân đáp ứng và hiệu quả kéo dài 8–16 tháng.

### 2. Kháng thuốc: đột biến T790M và tạo dòng kháng

- Sau một thời gian, khối u **kháng thuốc**: ở những người tái phát xuất hiện **đột biến T790M** — chỉ thay đổi **một amino acid** nhưng khiến thuốc bị chặn, coi như hết tác dụng.
- Cơ chế kháng lúc đầu gần như không ai hiểu → các tác giả dùng RNA-seq + thí nghiệm để đối phó.
- **Cách tạo dòng kháng (in vitro):** lấy tế bào ung thư, **nuôi thuốc với nồng độ tăng dần từng chút** (không đủ để giết hết, đủ để tạo cơ chế kháng), nuôi liên tục suốt ~1 năm; dòng nào không kháng sẽ chết. Dòng kháng thu được đặt tên **PC9-GR** (GR = resistant), còn dòng gốc là **PC9** (parental).
- Câu hỏi then chốt: **làm sao biết nó đã kháng?** → nhìn biểu đồ inhibition rate theo nồng độ thuốc.

### 3. Đọc biểu đồ IC50 / inhibition rate

- Trục hoành: nồng độ thuốc; trục tung: **tỷ lệ bất hoạt** (0% = không bất hoạt, 100% = bất hoạt hoàn toàn).
- So sánh đường của dòng thường (đen) và dòng kháng (đỏ/cam): ở **cùng một nồng độ**, dòng kháng cho inhibition thấp hơn hẳn (ví dụ đã kháng >20% trong khi dòng thường chưa) → **dòng kháng chịu được nồng độ thuốc cao hơn = kháng thuốc thật**.
- Điểm đáng sợ: ngay cả nồng độ 64 µM vẫn còn ~20% tế bào sống → thuốc gần như không còn tác dụng lên dòng này.
- **IC50** = nồng độ thuốc làm dân số tế bào giảm 50%. IC50 càng thấp, tế bào càng nhạy thuốc. Tác giả ngạc nhiên: dòng kháng PC9-GR lại có IC50 với apatinib **thấp hơn** dòng thường PC9 → đặt câu hỏi phản biện (mục 4).

### 4. Thí nghiệm then chốt: apatinib lên PC9 vs PC9-GR

- Thiết kế so sánh từng cặp: (B vs A) = ảnh hưởng thuốc lên dòng thường; (D vs C) = ảnh hưởng thuốc lên dòng kháng; (C vs A) = khác biệt giữa hai dòng không xử thuốc. Tiêu chí đáng tin: **fold change > 2** và **p < 0.05**.
- **Vì sao chọn apatinib?** Nó ức chế **VEGFR2** — receptor tạo mạch máu mới. Nghịch lý: tế bào nuôi in vitro **không có mạch máu**, vậy thuốc đánh vào mạch máu thì ảnh hưởng gì? Lớp cùng đoán qua khung chat → đa số trả lời "không có gì xảy ra".
- Kết quả thực tế **ngược dự đoán**: PC9-GR (dòng kháng) nhạy với apatinib hơn hẳn PC9 (IC50 thấp hơn nhiều dù nuôi in vitro, không vessel) → cần kiểm chứng thêm vì nếu nuôi cùng nhau hai dòng phải inhibited giống nhau.

### 5. JC-1: bất hoạt hay là chết?

- So sánh PC9 vs PC9-GR sau xử thuốc: tế bào **không chết nhiều** (vùng nhuộm tương ứng mitochondria sống không đổi nhiều, chỉ từ 0.6% → 1.2%).
- Kết luận: apatinib **không gây apoptosis/cytotoxicity** — nó chỉ **bất hoạt** tế bào. Thí nghiệm apoptosis được coi như "thất bại" theo nghĩa thuốc không giết tế bào.
- Bất hoạt → hướng tiếp theo phải là **chu trình tế bào** (cell cycle).

### 6. CFSE và chu trình tế bào: arrest ở G1

- **CFSE** là thuốc nhuộm gắn vào tế bào; mỗi lần phân chia, màu bị chia đôi → tế bào càng **sáng** nghĩa là càng **không phân chia** (đứng yên), không phải chết.
- Biểu đồ CFSE: khi tăng nồng độ apatinib, tế bào di chuyển chậm hơn rồi **dựng đứng** = ngừng phân chia, không chết.
- Phân bố pha: PC9 thường có tỷ lệ G0/G1, S, G2/M **đồng đều**; còn PC9-GR khi thêm apatinib thì **~90% tế bào bị chặn ở G1** (G0/G1 tăng vọt).
- Điểm thú vị: thuốc **chỉ ảnh hưởng pha G1 và chỉ trên dòng kháng** — PC9 không thay đổi gì. Đây là bằng chứng đủ mạnh để đi giải trình tự tìm cơ chế.

### 7. RNA-seq: volcano plot và pathway

- So sánh các cặp (PC9-GR vs PC9; PC9-GR + apatinib vs PC9-GR; PC9 + apatinib vs PC9): **biểu đồ so sánh dòng kháng có nhiều màu sắc/điểm khác biệt nhất** → thuốc ảnh hưởng expression của **dòng kháng nhiều hơn** dòng thường.
- Enrichment cho thấy các term liên quan: **cell cycle, DNA replication, p53, microRNA, cytokine, receptor**...; FDR rất thấp → tín hiệu đáng tin.
- Lưu ý: **ngoại trừ CDKN1C** (một gene kìm hãm chu trình) lại **tăng** thay vì giảm — điểm cần lưu ý, không đào sâu ở đây.
- Vì sao dùng tập gene trên toàn transcriptome mà cỡ mẫu nhỏ: vì đây là bài báo, người ta enrich trên tập gene đã chọn liên quan cell cycle để trình bày, tránh lạc sang pathway khác; bài cơ chế sâu hơn sẽ báo ở paper sau.

### 8. Western blot kiểm chứng protein

- Chọn các protein liên quan chu trình: **CDK, cyclin E2, p27, RB**.
- Kết quả: khi cho **càng nhiều apatinib** vào, protein **cyclin E2 giảm**, **RB giảm**, **p27 cũng giảm** so với nhóm đối chứng untreated → củng cố kết luận: thuốc làm **giảm chu trình tế bào, ngừng ở pha G1** của dòng kháng.

### 9. Ba giả thuyết/kết luận chính của bài

1. ~189 gene **cell cycle** được enrich.
2. **p53 pathway** bị ảnh hưởng (tăng liên quan).
3. **G1 arrest**: cyclin E2 giảm → tế bào chặn ở G1.

Đó là đủ bằng chứng để báo cáo; cơ chế phân tử sâu hơn để dành cho paper tiếp theo (cũng có paper thứ hai làm về chi phí/trương hợp và sàng lọc thuốc cho các cancer khác).

### 10. Xenograft in vivo và các mô hình nuôi cấy

- Câu hỏi: VEGFR2 liên quan mạch máu, mà in vitro không có mạch máu → muốn thấy hiệu ứng lên mạch máu phải làm **in vivo**: cấy tế bào ung thư vào **chuột xenograft** (đến 12 con), đo **thể tích khối u** theo thời gian.
- Đọc biểu đồ: từ **ngày thứ 5**, đường đối chứng (control) tăng mạnh; dòng PC9-GR + apatinib khối u **tăng cực chậm**; PC9 thường + apatinib **không khác đối chứng** → thuốc chỉ hiệu quả trên dòng kháng.
- Nhuộm mô: apatinib (màu nâu) và marker mạch máu **CD31** giảm ở **cả hai nhóm như nhau** → thuốc vẫn đánh vào mạch máu đúng cơ chế dự kiến, chỉ là **mạnh nhất trên dòng kháng**.
- Tổng kết chuỗi bằng chứng: qPCR, Western blot, flow cytometry (CFSE), xenograft, IHC đều lặp đi lặp lại cùng một kết luận — **apatinib ảnh hưởng đúng cơ chế (mạch máu) nhưng chỉ mạnh nhất trên dòng PC9-GR**.

### 11. Phân biệt in vivo / ex vivo / in vitro (Q&A trong lớp)

- **In vivo:** thí nghiệm trên nguyên một sinh vật sống (nuôi, gây xử thuốc trong cơ thể).
- **Ex vivo:** lấy cơ quan/mẫu từ cơ thể ra ngoài rồi xử thuốc để xem phản ứng.
- **In vitro:** nuôi tế bào trong đĩa petri, ngoài cơ thể.
- Trường hợp xenograft chuột ở trên là **in vivo** vì cấy tế bào vào nguyên con chuột sống.

## III. Thực hành & Workflow mẫu (Hands-on Practice / Pipeline Workflow)

**Bài tập tuần này (tự lặp lại kết quả bài báo):**

1. Lấy dataset ung thư phổi EGFR của mình (data + slide được chia sẻ trên GitHub).
2. Từ kết quả DEG sẵn có, chạy tiếp:
   - **Gene Ontology / GSEA** trên tập gene đã có (lưu ý: trong bài báo, GSEA chưa được chạy — đây là phần mình làm thêm).
   - Kiểm tra các gene liên quan **p53, cyclin E2, cell cycle** xem có thật sự **giảm** như dự đoán không.
3. Đối chiếu kết quả với biểu đồ của bài báo: mình có ra đúng những gì tác giả báo cáo không?
4. Paper tiếp theo của nhóm tác giả làm kỹ hơn về **transcriptomics + chi phí/trương hợp thuốc** và sàng lọc target cho các cancer khác — tài liệu tham khảo khi đào sâu.

**Checklist đọc biểu đồ (áp cho cả lớp bài này):**

| Loại biểu đồ | Đọc gì trước tiên | Kết luận typical rút ra |
|---|---|---|
| IC50 / inhibition rate | Cùng một nồng độ, đường nào inhibition thấp hơn? | Đường thấp hơn/dịch phải = kháng thuốc hơn |
| JC-1 | Vùng nhuộm mitochondria sống có đổi không? | Không đổi = thuốc chỉ bất hoạt, không giết |
| CFSE | tế bào còn sáng/dựng đứng không? | Đứng yên = ngừng phân chia (không chết) |
| Phân bố pha chu trình | Pha nào chiếm tỷ lệ tăng vọt? | G1 tăng = G1 arrest |
| Volcano plot | Biểu đồ nào nhiều điểm khác biệt nhất? | Nhóm nào bị tác động expression mạnh nhất |
| Xenograft | Từ ngày nào hai đường tách ra? | Ngày 5 tách = thuốc bắt đầu kìm hãm khối u |

## IV. Tổng hợp Hỏi - Đáp trong lớp (Q&A Session)

**Q1. Vì sao người ta chọn EGFR mà không phải gene đột biến khác (TP53, KRAS...)?**
- **A:** Vì ở Đông Á/Châu Á, **đột biến EGFR phổ biến nhất** ở bệnh nhân ung thư phổi (≈14% theo TCGA, cao hơn nhiều ở người châu Á so với phương Tây) → thuốc hướng đích có đối tượng bệnh nhân lớn, đặc biệt với nhóm tác giả Trung Quốc.

**Q2. Enrichment đang xét trên tập gene nào? Số lượng tập này nhỏ như vậy có đáng tin không?**
- **A:** Trong bài báo, người ta enrich trên tập gene liên quan (đã chọn lọc, chủ yếu cell cycle) để trình bày đúng hướng, tránh lạc sang pathway không liên quan; còn GSEA trên toàn transcriptome sẽ được làm kỹ trong paper sau. Bài học: đọc báo phải biết tập gene nào đang được xét.

**Q3. Tại sao apatinib (đánh vào mạch máu) lại giết được/ức chế được tế bào nuôi in vitro không mạch máu, và sao dòng kháng lại nhạy hơn?**
- **A:** Đây chính là điểm bí ẩn của bài báo — về lý thuyết in vitro không có vessel thì apatinib nên không ảnh hưởng (đa số bạn trong lớp đoán "không"), nhưng thực nghiệm cho thấy PC9-GR nhạy hơn PC9. Tác giả phải kiểm chứng thêm bằng nhiều kỹ thuật (JC-1, CFSE, WB, xenograft) trước khi chốt cơ chế; xenograft sau đó giải thích phần in vivo: thuốc vẫn đánh mạch máu (CD31 giảm ở cả hai nhóm) nhưng chỉ mạnh trên dòng kháng.

**Q4. Apatinib có làm tế bào chết (apoptosis) không?**
- **A:** Không — JC-1 cho thấy tế bào không chết nhiều (thay đổi chỉ 0.6% → 1.2%). Thuốc chỉ **bất hoạt** tế bào; bằng chứng là CFSE: tế bào ngừng phân chia, chặn ~90% ở G1 trên dòng kháng.

**Q5. In vivo, ex vivo, in vitro khác nhau thế nào?**
- **A:** In vivo = trong nguyên sinh vật sống (xenograft chuột là ví dụ của bài); ex vivo = lấy cơ quan/mẫu ra khỏi cơ thể rồi xử lý; in vitro = nuôi tế bào trong đĩa. Bài này dùng in vitro (IC50, JC-1, CFSE) và in vivo (xenograft) bổ trợ nhau.

**Q6. Kết quả Western blot nói lên điều gì?**
- **A:** Khi tăng nồng độ apatinib, các protein điều hòa chu trình **cyclin E2, RB giảm** (p27 cũng giảm) so với untreated → xác nhận ở mức protein rằng thuốc chặn chu trình tế bào ở G1 của dòng kháng.

**Q7. Bài kiểm tra tuần sau có bắt buộc không, không có thì học tiếp được không?**
- **A:** Vẫn được học tiếp; kiểm tra để củng cố kiến thức. Tài liệu ôn tập (notes lý thuyết, điểm cần lưu ý) đã có trên GitHub; được dùng công cụ AI hỗ trợ ôn thi.

## V. Tổng kết cốt lõi & Quy tắc thực hành (Key Takeaways)

1. **Đọc báo = đọc biểu đồ:** mỗi loại biểu đồ (IC50, JC-1, CFSE, volcano, WB, xenograft) trả lời một câu hỏi cụ thể; xác định câu hỏi trước khi nhìn đường.
2. **Kháng thuốc không phải chuyện một dòng dữ liệu:** phải tạo dòng kháng có kiểm soát (luyện thuốc), có đối chứng song song, và tiêu chí rõ ràng (FC > 2, p < 0.05).
3. **Bất hoạt ≠ chết:** JC-1 phân biệt apoptosis với cell cycle arrest; apatinib chỉ gây G1 arrest trên dòng kháng, không gây cytotoxicity.
4. **Một phát hiện cần được lặp lại bằng nhiều kỹ thuật độc lập:** qPCR, WB, flow, xenograft, IHC đều phải cùng chiều; nếu mâu thuẫn (như IC50 của dòng kháng thấp bất ngờ) phải đặt câu hỏi phản biện trước khi kết luận.
5. **Chọn target phải có cơ sở dân số/sinh học:** EGFR được chọn vì đột biến phổ biến ở Đông Á + tiên lượng xấu; không chọn theo cảm tính.
6. **Học qua bài báo là học tư duy:** tự đặt câu hỏi "vì sao tác giả chọn cái này, kết quả này trái dự đoán thì sao?" — và tự lặp lại phân tích (GSEA/WB) trên data của mình để biến bài báo thành kỹ năng.

> [!NOTE]
> **Disclaimer:** Tài liệu học tập này được tổng hợp và biên soạn bởi Antigravity dựa trên nội dung transcript của khóa học. Tài liệu phục vụ mục đích học tập và tham khảo.
> Nếu còn thiếu xót, xin anh/chị vui lòng **comment** tại tab **[Issue](https://github.com/luuloi/Fighting_Cancer_with_Transcriptomics/issues)** trong Github. Xin chân thành cảm ơn.