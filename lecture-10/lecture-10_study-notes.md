# TÀI LIỆU HỌC TẬP: KHÓA HỌC FIGHTING CANCER WITH TRANSCRIPTOMICS 2026

## BÀI 10: THÓI QUEN CODE TỐT, VERSION CONTROL & MÔI TRƯỜNG — TỪ CODE LỘN XỘN TỚI CODE CHUYÊN NGHIỆP

*(Good Coding Practices, Version Control & Environments)*

- **Link bài giảng (YouTube):** [Part 1 — Live](https://www.youtube.com/live/-fpCatdm0I4?si=Cf4ynBtc0Lxp9_Ez)
- **Link slide:** [lecture-10_slides](https://mashxp.github.io/Spatial_Transcriptomics_Course/FCWT_2026/lecture-10/lecture-10_slides.html)
- **Link notebook thực hành (Colab):** [Colab Notebook](https://colab.research.google.com/drive/1cFqsV019-grnp-YLH4FH0pX4sUd6nf15?usp=sharing)
- **Demo project của bài:** [`lecture-10/demo`](https://github.com/mashxp/Spatial_Transcriptomics_Course/tree/master/FCWT_2026/lecture-10/demo) — 2 script, 1 pipeline
- **Giảng viên:** Đinh Chấn Phong — 11/11/2026

> [!TIP]
> **Phạm vi bài này:** Bài 10 là **phần cuối của Module I**. Sau 9 tuần học code (R, bash, thống kê, figure), bài này không dạy thêm phân tích sinh học mà dạy **cách làm việc**: lưu work thành **script** để không mất, viết code **sạch** (đặt tên, function, comment, defensive check), tổ chức project **gọn gàng**, quản lý thay đổi bằng **git**, và chạy code **reproducibly** bằng **environment**. Triết lý của bài: *"Keep the code boring so the science can be interesting"* — code càng ít drama thì thời gian càng dồn vào khoa học.

---

### I. TỪ VỰNG & THUẬT NGUYÊN (GLOSSARY)

> **Ghi chú:** transcript PhoWhisper phiên âm tiếng Anh sang tiếng Việt ("gút cốt in bắc tịt" = good coding practices, "vơ dừn cửc trôn" = version control, "en vơ ra mừn" = environment, "bia cốt" = VS Code, "cơ mít" = commit). Toàn bộ được chuẩn hóa trong tài liệu này.

| Thuật ngữ (Term) | Ý nghĩa (Definition) |
| :--- | :--- |
| **Good coding practices** | Thói quen code tốt | Tập quy tắc viết code để người khác (và chính mình sau 6 tháng) đọc được, chạy được, không đoán mò. |
| **Spaghetti code** | Code lộn xộn | Code rối, tên biến vô nghĩa, logic chằng chịt — mục tiêu cần sửa trong bài này. |
| **Script** | Kịch bản chạy | File lệnh viết sẵn, chạy theo trình tự cố định. Giống kịch bản phim: cảnh nào trước, cảnh nào sau. Hai loại trong bài: **bash script** (`.sh`) và **R script** (`.R`). |
| **Editor / VS Code** | Trình soạn thảo | Visual Studio Code — nơi làm việc chính: viết code, xem file, mở terminal. Mở project bằng `code .`. |
| **nano** | Editor trên terminal | Editor chạy thẳng trong terminal; chỉnh sửa file ngay trên SSH. VS Code "màu mè" hơn, có cú pháp, cây thư mục, terminal tích hợp. |
| **IDE (RStudio)** | Môi trường phát triển tích hợp | RStudio chỉ chạy **R**. VS Code hỗ trợ R (extension), bash (terminal riêng), Jupyter notebook, R Markdown → dùng VS Code làm nơi làm việc chung. |
| **Extension** | Tiện ích bổ sung | VS Code cần **R extension** để chạy R; PDF extension để xem PDF. |
| **Terminal tích hợp** | Terminal trong VS Code | Mở bằng `Ctrl + Shift + P` → Terminal, hoặc `Ctrl` + phím <kbd>`</kbd> (phím grave accent, cạnh phím 1). Chạy R, bash, FastQC ngay trong editor. |
| **Restricted mode** | Chế độ giới hạn | VS Code mở folder chưa tin tưởng ở chế độ hạn chế → cần **Trust** workspace để dùng đủ chức năng. |
| **`chmod +x`** | Cấp quyền thực thi | Script muốn chạy được phải được cấp quyền execute trước, rồi mới gọi được. |
| **Shebang (`#!/bin/bash`)** | Khai báo interpreter | Dòng đầu của bash script, nói "chạy bằng bash". |
| **`set -e`** | Dừng khi gặp lỗi | Dòng guard trong bash script: có lỗi thì dừng ngay, không chạy tiếp âm ỉ. |
| **snake_case** | Quy tắc đặt tên | Toàn bộ viết thường, các từ cách nhau bằng dấu gạch dưới: `raw_counts_12_52`, `calc_mean_tpm`. |
| **camelCase** | Quy tắc đặt tên kiểu Java | Viết thường từ đầu, các từ sau viết hoa: `rawCounts`. Vẫn dùng được, code trông lạ hơn. |
| **Function** | Hàm | Khối code lặp đi lặp lại được gom thành một lệnh gọi. Viết một lần, dùng nhiều lần. |
| **DRY (Don't Repeat Yourself)** | Nguyên tắc "đừng lặp lại" | Công thức xuất hiện 2 lần → viết function. Lặp công thức là nguồn bug kinh điển. |
| **Comment** | Ghi chú trong code | Dòng giải thích **ý định** của đoạn code. Comment dư (`# calculate avg` đứng trên code tính `avg`) là anti-pattern: code đã tự giải thích. |
| **Input / Output** | Đầu vào / đầu ra | Comment tốt nói dữ liệu nào vào, dữ liệu nào ra — không lặp lại tên biến. |
| **Defensive check** | Kiểm tra phòng thủ | Chặn trường hợp xấu **ngay từ đầu**: chia cho 0, total = 0 → `stop()`. |
| **`stop()`** | Dừng chương trình trong R | **Dừng lại và in ra lỗi** — vừa dừng, vừa báo. Không chỉ in. |
| **Inf** | Vô hạn | Kết quả của phép chia cho 0 trong R; không đưa vào phân tích được, phải chặn trước. |
| **Project layout** | Cấu trúc project | Tổ chức thư mục: `data/` (input, **read-only**), `results/` (output sinh ra), script đặt tên theo số thứ tự chạy, file môi trường, `.gitignore`. |
| **Read-only data** | Dữ liệu gốc không sửa | Thư mục `data/` chỉ được **thả dữ liệu vào**, không được sửa. Sửa input là "chết" — mất khả năng reproducible. |
| **Git** | Version control | Hệ thống quản lý phiên bản: lưu từng thay đổi thành **commit**, xem lại lịch sử, quay về bản cũ. |
| **Commit** | Điểm chốt | Một lần lưu xác nhận ("tôi chắc chắn đây là bản này"). **Commit = lưu; `git status` = chỉ báo cáo tình trạng.** |
| **Working directory** | Vùng làm việc local | Nơi đang sửa file trên máy. |
| **Staging area** | Vùng dàn dựng | Nơi chọn những thay đổi sẽ đưa vào commit (`git add`). |
| **Remote / Cloud** | Nơi lưu trên GitHub | Bản copy đồng bộ với GitHub; `git push` đẩy lên, `git pull` kéo về. |
| **Clone** | Nhân bản repo | Kéo toàn bộ repo GitHub về máy mới để làm việc. |
| **Branch** | Nhánh | Tạo nhánh mới để thêm chức năng mà không ảnh hưởng người khác. |
| **Merge conflict** | Xung đột khi gộp | Hai bên sửa cùng chỗ; git không tự quyết được. |
| **`.gitignore`** | File bỏ qua | Danh sách file/thư mục **không đẩy lên cloud**: data cá nhân, nháp, file giải trình tự, FASTA nặng. |
| **GitHub file limit** | Giới hạn dung lượng | Mỗi file push phải dưới ngưỡng (~50 MB); file GB phải **drop** ra khỏi git, không commit. |
| **Environment** | Môi trường công cụ | "Hộp công cụ" chứa đúng phiên bản R/Python + package, giống nhau trên mọi máy → chạy ra kết quả giống nhau, không lỗi phiên bản. |
| **Conda / Anaconda** | Trình quản lý môi trường | Gói phần mềm quản lý môi trường (logo con rắn); có thể cài bằng `sudo apt`. |
| **conda-forge** | Kênh package chính | Thư viện package cộng đồng cho Python, R, Julia. **Phải đặt đầu tiên** trong `channels`. |
| **bioconda** | Kênh package sinh tin | Package sinh học (FASTQC, STAR...). Đặt **sau** conda-forge. |
| **micromamba / mamba** | Conda bản nhẹ | Bản gọn của conda; lệnh `micromamba` dùng trong bài. Dùng **một** bản (micromamba hoặc miniconda), không xài cả hai. |
| **`environment.yml`** | File mô tả môi trường | Khai báo tên env, kênh, và **phiên bản pin** của từng package. Người sau tạo env "y chang" bằng một lệnh. |
| **Channel order** | Thứ tự kênh | `conda-forge` trước, `bioconda` sau. Đảo ordering → kéo package "latest" từ bioconda → môi trường mỗi người mỗi khác. |
| **Activate / Deactivate** | Bật / tắt môi trường | `micromamba activate demo` → terminal prompt hiện tên env; `micromamba deactivate` → quay về máy trần (máy không có R nên R chỉ chạy khi env đang bật). |
| **Colab vs local** | Môi trường cloud vs máy thật | Colab: môi trường chung, không lưu dài (runtime sập là mất), không quản lý phiên bản. Chuyển sang VS Code trên máy thật khi đã "trưởng thành". |

---

### II. NỘI DUNG LÝ THUYẾT & KỸ THUẬT CHI TIẾT

#### 1. Vấn đề của Colab: work biến mất, và lời giải "script"

Bài 09 kết thúc bằng notebook trên Colab. Vấn đề thầy demo ngay đầu bài:

- Viết code trong notebook, **ghi file ra** → runtime refresh → **file mất hết**.
- Mỗi lần mất phải gõ lại từ đầu. Không có gì được giữ.

**Lời giải: lưu work dưới dạng script.** Script là **kịch bản**: trình tự rõ ràng, cảnh nào chạy trước, cảnh nào chạy sau (ví dụ lớp dùng phim *Titanic*: không được để cảnh chìm tàu chạy trước cảnh Check and Load). Hai loại script trong khóa:

- **Bash script** (`.sh`) — chạy lệnh shell, FastQC, tar, mkdir.
- **R script** (`.R`) — chạy R từ dòng đầu tới dòng cuối.

Script chạy trên máy thật, không phụ thuộc runtime, và là thứ ** Commit được, chia sẻ được, rebuild được**.

#### 2. VS Code — nơi làm việc chính

**Ba vùng làm việc trong VS Code:**

| Vùng | Vai trò | Cách mở |
| :--- | :--- | :--- |
| **Editor** (giữa) | Viết code, xem file, xem hai file cùng lúc (split) | Mở file từ explorer |
| **File Explorer** (trái) | Cây thư mục project, thấy file nào là file nào | Sidebar trái |
| **Terminal** (dưới) | Chạy R, bash, FastQC ngay trong editor | `Ctrl + Shift + P` → Terminal, hoặc `Ctrl` + phím <kbd>`</kbd> |

**So với nano:** nano là editor chạy thẳng trong terminal (bài học `nano` đã học), sửa file trên SSH. VS Code là ứng dụng GUI: cây thư mục, cú pháp tô màu, terminal tích hợp → dễ nhìn hơn. **Nhược điểm của VS Code:** là ứng dụng, nên khi làm việc trên **remote (SSH)** nó không đủ chức năng — các kỹ thuật sâu (remote SSH) cần tool riêng.

**Mở VS Code tại thư mục project:**

```bash
code .          # mo VS Code ngay tai thu muc hien tai
code lecture-08 # mo VS Code trong lecture-08
```

**Cài đặt:** tải file `.deb` từ code.visualstudio.com, cài, mở, **Trust workspace** (thoát restricted mode), cài **R extension** (để chạy R), PDF extension (để xem PDF trong editor).

**Vì sao VS Code, không RStudio:**

| | RStudio | VS Code |
| :--- | :--- | :--- |
| Ngôn ngữ | **Chỉ R** | R (extension), bash (terminal riêng), Jupyter, R Markdown |
| Terminal | Trong RStudio | Terminal của máy, tích hợp |
| Multi-language project | Kém | Đủ extension là đủ |

Đây là **ý kiến cá nhân** — RStudio vẫn dùng được, nhưng bài này và các bài sau dùng VS Code.

#### 3. Script bash và script R, cách chạy

**Bash script** tạo trong VS Code (`touch script1.sh`, hoặc nút New File):

```bash
#!/bin/bash
# goal: run FastQC on the Lecture 8 reads
set -e

tar -xzf lecture-08-data.tar.gz
mkdir -p data/qc_raw
fastqc data/raw_fastq/*.fq -o data/qc_raw
```

Chạy:

```bash
chmod +x 01_raw_fastqc.sh   # cap quyen execute
./01_raw_fastqc.sh          # chay trong thu muc co script
```

**R script** (`02_analyse.R`):

```bash
Rscript 02_analyse.R        # chay bang R, hoac go Rscript trong terminal
```

Cả hai script phải nằm trong thư mục làm việc, đọc dữ liệu từ `data/`, ghi kết quả vào `results/`.

#### 4. Viết code sạch

**(a) Đặt tên dễ hiểu.** Tên biến phải đọc ra ý. Anti-pattern: `d`, `v`, `res` → người đọc phải hỏi "cái `d` này là gì, cái `res` là gì".

```bash
raw_counts_12_52    # snake_case, doc duoc: raw counts 12 x 52
calc_mean_tpm       # tinh trung binh TPM
filter_gt10        # loc gia tri lon hon 10
```

**(b) Function — quy tắc DRY.** Công thức xuất hiện lặp lại phải gom thành function. Ví dụ lớp dùng: đổi Fahrenheit → Celsius.

```r
f2c <- function(f) (f - 32) * 5 / 9

f2c(32)    # 0
f2c(212)   # 100
f2c(300)   # -1.111111
```

Một công thức, dùng nhiều lần → viết function. Cái gì lặp đi lặp lại thì phải có function.

**(c) Comment.** Comment ghi **ý định**, không ghi lại code. Anti-pattern lớp chỉ ra:

```r
# calculate avg
avg <- colSums(x) / n   # comment de thu: code da tu noi
```

Comment tốt cho **thông tin thêm**: dữ liệu nào vào, dữ liệu nào ra, đơn vị, lý do chọn. Comment nhiều trong code không có nghĩa code tốt.

**(d) Input / Output rõ ràng.** Mỗi script nói rõ: input là `data/…`, output là `results/…`.

**(e) Defensive check.** Chặn trường hợp xấu ngay từ đầu — ví dụ lớp dùng: chia trung bình cho **total = 0** → ra **Inf**, không phân tích được.

```r
total <- sum(counts)
if (total == 0) stop("total = 0: co samp le? Kiem tra lai input")
tpm <- counts / total * 1e6
```

`stop()` = **dừng lại và in ra lỗi** (quiz của lớp: đáp án B, không phải "chỉ in lỗi"). Điểm số lại script sau defensive check: code nhìn gọn hơn hẳn.

#### 5. Tổ chức project

Vấn đề lớp nêu: 15 script, 10 CSV, 100 plots, 1 figure, 1 table... **rải trong một folder** → không biết tìm đâu, trình bày cũng rối. Kết luận của lớp: project "nhìn rất là dơ" là thực tế phổ biến.

Chuẩn hóa:

| Thư mục | Nội dung | Luật |
| :--- | :--- | :--- |
| `data/` | Input: FASTQ, GTF, reference, counts | **Chỉ thả vào, không sửa.** Nói rõ với cộng sự: đừng đụng. |
| `results/` | Output sinh ra: QC report, CSV, figure | rebuilding được, không commit |
| Script gốc | `01_…`, `02_…` theo thứ tự chạy | một file một việc |
| Môi trường | `environment.yml` | pin phiên bản |
| Phân loại | `.gitignore`, docs | file nào nằm đâu ra đó |

> [!IMPORTANT]
> **`data/` không bao giờ được sửa.** Sửa input là mất khả năng giải thích kết quả ("reviewer / chirach hỏi, mình không trả lời được"). Quiz của lớp: folder nào không được edit → **đáp án A, `data/`**. `results/` thay đổi theo code, nên sửa code thì kết quả đổi là bình thường.

#### 6. Version control — git

**Motivation:** sửa file data (lấy 10,000 dòng thay vì 5,000), tới thứ hai chạy code → **lỗi**, không biết lỗi từ đâu. Code lần trước biết, nay quên — "hôm qua ăn gì hôm nay còn quên" → cần thứ **quản lý thay đổi**: **git**.

**Ba vùng làm việc:**

```
Working directory  →  Staging area  →  Remote (GitHub / "cloud")
   (sua tren may)      (git add)         (git commit + git push)
```

- `git status` — xem tình trạng: file nào đang sửa, file nào chưa lưu.
- `git add` — "dàn dựng": chọn thứ sẽ đưa vào commit.
- `git commit` — xác nhận đã lưu (cam kết, chắc chắn).
- `git push` — đẩy lên GitHub. `git pull` — kéo từ GitHub về.
- `git clone` — nhân bản repo về máy khác.
- **Không pull được khi đang sửa local**: pull sẽ ghi đè file đang sửa → phải commit/stash trước.

**Commit là checkpoint.** Course repo trên GitHub là ví dụ lớp mở cho cả lớp xem: mỗi bài học, mỗi commit hiện lịch sử ("add", "fix", thêm study note...) — biết ai thêm gì, lúc nào.

**Branch:** tạo nhánh mới để thêm chức năng mà không ảnh hưởng người khác. **Merge conflict:** hai bên sửa cùng chỗ. Hai khái niệm này ở mức advanced, lớp chỉ giới thiệu.

**`.gitignore`:** file khai danh sách thứ **không đẩy lên cloud**:

- data riêng, nháp cá nhân.
- file giải trình tự, FASTA nặng (GB).
- GitHub giới hạn dung lượng **mỗi file** (~50 MB cho mỗi lần push) → file lớn hơn phải drop ra khỏi git.

Quiz của lớp: `.gitignore` hay `environment.yml`? → **đáp án B**, và `.gitignore` dùng để **bỏ qua các file lớn**.

#### 7. Environment — chạy reproducer trên máy khác

**Bài toán lớp kể:** hai người trong nhóm.

| Người | Cài gì | Kết quả |
| :--- | :--- | :--- |
| **Người 1** | R + package, chạy FastQC, chạy STAR | Ra kết quả |
| **Người 2** | Cần R **3.3**, người 1 cần R **3.2** | **Chạy bị lỗi** |

Không ai đi cập nhật từng phiên bản một. Cần **một môi trường** — "một hộp công cụ" chứa đúng phiên bản R, package, kernel; môi trường **giống nhau** thì kết quả **giống nhau**, không lỗi.

**Nhà cung cấp:** **conda** (Anaconda, logo con rắn) — package manager, có thể cài qua `sudo apt`. **conda-forge** là thư viện package cho Python, R, Julia. **micromamba** (và mamba) là bản gọn của conda — lệnh dùng trong khóa là `micromamba`. Dùng **micromamba hoặc miniconda, một thôi** — "hai cái là một, làm chi xài cả hai".

**`environment.yml`** — file mô tả:

```yaml
name: demo
channels:
  - conda-forge
  - bioconda
  # - defaults
dependencies:
  - fastqc=0.12.1
  - r-base=4.4.1
  - r-ggplot2=4.0.3
```

> [!WARNING]
> **Thứ tự channel là bắt buộc.** `conda-forge` trước, `bioconda` sau. Để bioconda lên đầu → kéo package "latest" từ bioconda → **môi trường của mỗi người khác nhau**, và lỗi phiên bản quay lại. "Có tâm thì có tầm": viết `environment.yml` pin phiên bản là cách người sau tạo env y chang.

**Lệnh môi trường:**

```bash
micromamba create -f environment.yml      # tao env "demo" tu file
micromamba create -n R_tutorial           # tao env ten R_tutorial
micromamba activate demo                  # bat; prompt hien "demo"
micromamba deactivate                     # tat, ve may tran
micromamba update -f environment.yml      # nang cap env theo yml (them package)
micromamba prune                          # xoa package khong con dung
micromamba env list                       # liet ke moi env
micromamba install r python               # cai package vao env dang bat
micromamba env remove test                # xoa env thu
```

Máy trần (điện thoại, máy tính không cài R) không có R → **phải activate env** thì R mới chạy. Mỗi project một env riêng.

---

### III. THỰC HÀNH & WORKFLOW MẪU

Demo của bài: **2 script, 1 pipeline** trong `lecture-10/demo`.

#### 1. Cấu trúc thư mục

```
demo/
├── README.md
├── .gitignore
├── environment.yml
├── 01_raw_fastqc.sh
├── 02_analyse.R
├── lecture-08-data.tar.gz        # archive script 1 unpack, KHONG commit
└── data/
    ├── counts/counts.tsv         # 39,376 gene × 12 sample, tai tay, khong commit
    ├── raw_fastq/  gtf/  ref/    # sinh ra tu archive, read-only
    └── qc_raw/                   # FastQC reports, khong commit
└── results/
    ├── mean_tpm.csv              # 20 gene top
    └── mean_tpm.png              # bar chart
```

#### 2. Lấy dữ liệu (tải tay, không có script tải)

1. **Data Lecture 8:** [Google Drive](https://drive.google.com/file/d/1RCf4kJOXrEvZdOjLWc18GdRdHdcq6D2S/view?usp=drive_link) → giải nén, giữ `lecture-08-data.tar.gz` **cạnh hai script** (archive tự sinh `data/`, nên archive nằm **ngoài** `data/`).
2. **Counts:** mở [GSE129221](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE129221), lấy `GSE129221_raw_counts_GRCh38.p13_NCBI.tsv.gz` trong supplementary files, giải nén, đổi tên thành `data/counts/counts.tsv`.

> [!NOTE]
> **Không có script tải dữ liệu.** URL GEO có trang xác minh, script tải về nhận 0 bytes. Counts tải bằng tay rồi đặt tên — một bước, rõ ràng, không bí ẩn.

#### 3. Build môi trường + chạy

```bash
micromamba create -f environment.yml   # tao env "demo" (fastqc + R + ggplot2)
micromamba activate demo               # prompt hien (demo)
bash 01_raw_fastqc.sh
Rscript 02_analyse.R
```

Đầu ra kiểm chứng được: **4 FastQC report** trong `data/qc_raw/`, CSV 20 dòng trong `results/mean_tpm.csv`, một bar chart `results/mean_tpm.png`. Gene đứng đầu là `4512` với **28,176** mean TPM.

#### 4. Script 2 — R script hoàn chỉnh

```r
# goal: mean TPM per gene, then a bar
counts <- read.table("data/counts/counts.tsv", sep = "\t", header = TRUE)
mat <- as.matrix(counts[-1])
tpm <- mat / rep(colSums(mat), each = nrow(mat)) * 1e6
mean_tpm <- data.frame(gene = counts$GeneID, tpm = rowMeans(tpm))
top <- head(mean_tpm[order(-mean_tpm$tpm), ], 20)
write.csv(top, "results/mean_tpm.csv", row.names = FALSE)

library(ggplot2)
ggsave("results/mean_tpm.png",
  ggplot(top, aes(x = reorder(factor(gene), tpm), y = tpm)) +
    geom_col() + coord_flip() + theme_minimal(),
  width = 5.4, height = 3.4)
```

Đủ 5 quy tắc của bài: tên file/variable đọc được, comment nêu mục tiêu, input (`data/`) tách output (`results/`), một file một việc, thứ tự chạy là số thứ tự.

#### 5. Quiz của bài (5 câu, đáp án trong lớp)

| Câu | Nội dung | Đáp án |
| :--- | :--- | :--- |
| 1 | `git status` vs `git commit` khác nhau thế nào | **B** — commit là **lưu**; status chỉ **report** tình trạng |
| 2 | `data/` vs `results/`: folder nào không được sửa | **A** — `data/` (chỉ thả vào, không sửa) |
| 3 | File nào bỏ qua file lớn / data riêng | **B** — `.gitignore` |
| 4 | Quy tắc đặt tên `raw_counts` thuộc loại nào | **snake_case** (viết thường, cách bằng `_`); `rawCounts` là **camelCase** — vẫn dùng được |
| 5 | `stop()` dùng để làm gì | **B** — **dừng lại và in ra lỗi** |

---

### IV. TỔNG HỢP HỎI - ĐÁP TRONG LỚP (Q&A SESSION)

**Q: "Sao không dùng RStudio, RStudio cũng là IDE?"**
> **A:** RStudio chỉ chạy **R**; bash phải qua terminal riêng, Jupyter/R Markdown hỗ trợ kém. VS Code hỗ trợ all-in-one: cài R extension là có console R, xài terminal của máy, mở được notebook. Là **ý kiến cá nhân** — dùng RStudio vẫn được, khóa này dùng VS Code.

**Q: "Cài cả conda và miniconda có được không?"**
> **A:** Được, nhưng **không nên**: "hai cái là một" → xài **một** thôi. Khóa dùng micromamba.

**Q: "Câu quiz: status và commit khác nhau chỗ nào?" (bạn trả lời, chọn đáp án B)**
> **A:** `git status` là **xem** tình trạng. Commit (danh từ "commitment" = sự cam kết) là **xác nhận chắc chắn rồi lưu**. Chọn B là đúng.

**Q: "Quiz: folder data và folder results, folder nào không được chỉnh sửa?" (bạn Hùng, bạn Quỳnh Hương trả lời)**
> **A:** **Đáp án A — `data/`.** Chỉ được quăng dữ liệu vào. Sửa input là "chết": không defend được kết quả khi reviewer hỏi.

**Q: "Quiz: file `.gitignore` để làm gì?"**
> **A:** **Bỏ qua các file lớn** (và data riêng/nháp) — không đẩy lên cloud.

**Q: "Quiz: `stop()` in message hay dừng lại?"**
> **A:** **Dừng lại** rồi mới in lỗi. Không chỉ in.

**Q: "Vì sao thứ tự channel trong `environment.yml` quan trọng?"**
> **A:** Để bioconda trước → môi trường kéo package latest từ bioconda → mỗi người một môi trường → lỗi phiên bản R 3.2 / 3.3 quay lại.

**Q: "Máy không cài R thì chạy R sao?"**
> **A:** Phải `micromamba activate` environment — máy trần không có R, R chỉ tồn tại trong env.

> [!NOTE]
> **Bài sau:** **single-cell RNA-seq**. Phần code chuyên nghiệp (git, environment, coding practice) đã xong Module I.

---

### V. TỔNG KẾT CỐT LÕI & QUY TẮC THỰC HÀNH (KEY TAKEAWAYS)

1. **Lưu work thành script, không để trong notebook.** Notebook mất theo runtime. Script chạy trên máy thật, commit được, rebuild được.
2. **Script có trình tự.** Đặt tên `01_`, `02_` theo thứ tự chạy; một file một việc.
3. **VS Code là nơi làm việc chính**: editor + explorer + terminal, `code .`, R extension. RStudio chỉ chạy R.
4. **Tên biến phải đọc được.** snake_case (`raw_counts_12_52`), không dùng `d`, `v`, `res`. CamelCase dùng được, code trông lạ hơn.
5. **DRY:** công thức lặp lại → viết function. Một công thức, nhiều lần gọi.
6. **Comment nói ý định + input/output**, không lặp lại code. Comment dư là anti-pattern.
7. **Defensive check chặn từ đầu:** total = 0, chia 0 → `Inf`. `stop()` **dừng và báo lỗi**.
8. **`data/` read-only. `results/` sinh ra từ code.** Không bao giờ sửa input.
9. **Git quản lý thay đổi**: working dir → staging (`add`) → commit (lưu) → push (cloud). Không pull khi đang sửa local.
10. **`.gitignore` loại thứ không đẩy lên cloud**: data riêng, nháp, FASTA/FASTQ nặng; file quá ngưỡng dung lượng GitHub phải drop.
11. **Environment làm cho code chạy giống nhau trên mọi máy.** `environment.yml` + pin phiên bản + **conda-forge trước, bioconda sau**.
12. **Đọc code AI viết.** Nhờ AI được, nhưng phải biết từng dòng làm gì — "nó làm bậy thì mình cũng làm bậy, do quản lý kém".
13. **Keep the code boring so the science can be interesting** — code trôi, drama ít, thời gian dồn cho khoa học.

---

### VI. BÀI TẬP VỀ NHÀ & HƯỚNG DẪN GIẢI

**Bài 1 — Dựng lại demo từ số không.** Trên máy cá nhân (Debian/Ubuntu), tạo folder mới, chép `environment.yml`, `01_raw_fastqc.sh`, `02_analyse.R` và data, rồi chạy:

```bash
conda env create -f environment.yml
conda env activate demo
bash 01_raw_fastqc.sh
Rscript 02_analyse.R
```

**Hướng dẫn giải**:
- `conda env create` in tên env `demo` và danh sách package; máy không có `conda` → cài Miniforge trước.
- `01_raw_fastqc.sh` → 4 file `fastqc.html` + 4 file `fastqc.zip` trong `results/raw_qc/`; script dừng ngay nếu `data/raw/` thiếu file (defensive check hoạt động).
- `02_analyse.R` → in `RAW FASTQC: ...`, `MEAN TPM:`, `SAVED: results/mean_tpm.png`; mở PNG thấy 20 cột, gene `4512` cao nhất (28,176 TPM).
- `conda env activate demo` báo lỗi → `conda env list` kiểm tra tên env.

**Bài 2 — Sửa pipeline một dòng.** Đổi `top_n = 20L` thành `50L` trong `02_analyse.R`, chạy lại `Rscript 02_analyse.R`.

**Hướng dẫn giải**: `head results/mean_tpm.csv` cho nhiều dòng hơn; PNG có 50 cột, thứ tự gene từ cao xuống thấp không đổi — chứng minh pipeline deterministic.

**Bài 3 — Tiếp tục notebook Colab của Part 3** (giao từ L09): cao độ + cột, histogram + density, heatmap, volcano, `ggsave`. **Hướng dẫn giải**: xem mục VI của notes L09.

**Bài 4 — Tự kiểm tra:** trả lời lại 5 câu quiz mục III.6 và 6 câu Q&A mục IV. **Hướng dẫn giải**: đối chiếu đáp án trong notes; câu sai → đọc lại phần tương ứng.

---

> [!NOTE]
> **Disclaimer:** Tài liệu học tập này được tổng hợp và biên soạn bởi Antigravity dựa trên nội dung transcript của khóa học. Tài liệu phục vụ mục đích học tập và tham khảo.
> Nếu còn thiếu xót, xin anh/chị vui lòng **comment** tại tab **[Issue](https://github.com/luuloi/Fighting_Cancer_with_Transcriptomics/issues)** trong Github. Xin chân thành cảm ơn.
