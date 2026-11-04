# TÀI LIỆU HỌC TẬP: KHÓA HỌC FCWT 2026
## BÀI 04: XỬ LÝ LUỒNG VĂN BẢN & TỰ ĐỘNG HÓA QUY TRÌNH (TEXT STREAM PROCESSING & PIPELINE AUTOMATION)

---

### BẢNG TRA CỨU THUẬT NGỮ CHUYÊN NGÀNH (GLOSSARY)

| Thuật ngữ tiếng Anh | Ý nghĩa / Định nghĩa |
| :--- | :--- |
| **Stream Processing** | Xử lý dữ liệu dạng dòng văn bản liên tục mà không cần nạp toàn bộ tệp vào bộ nhớ |
| **Pipeline Automation** | Tự động hóa chuỗi xử lý dữ liệu bằng cách liên kết nhiều công cụ độc lập |
| **Plain Text Data** | Dữ liệu văn bản thuần không định dạng đồ họa, nền tảng của các định dạng tin sinh học |
| **Delimiter** | Ký tự phân cách giữa các cột/trường dữ liệu trong một dòng (ví dụ: Tab `\t`, phẩy `,`) |
| **Record & Field** | Record tương đương 1 dòng dữ liệu; Field tương đương 1 cột dữ liệu trong dòng |
| **Regex (Regular Expression)** | Biểu thức chính quy – chuỗi ký tự mẫu dùng để tìm kiếm và khớp quy luật văn bản |
| **Anchor (`^`, `$`)** | Ký tự neo vị trí trong Regex: `^` neo đầu dòng, `$` neo cuối dòng |
| **Quantifier (`*`, `+`, `?`)** | Bộ định lượng số lần xuất hiện trong Regex: `*` ($\ge 0$), `+` ($\ge 1$), `?` ($0$ hoặc $1$) |
| **Capture Group (`()`, `\1`)** | Nhóm bắt giữ trong Regex dùng để lưu trữ tạm chuỗi khớp và tái sử dụng khi thay thế |
| **Pipe (`\|`)** | Toán tử đường ống chuyển trực tiếp đầu ra (`stdout`) của lệnh trước thành đầu vào (`stdin`) lệnh sau |
| **Output Redirection (`>`, `>>`)** | Điều hướng luồng xuất: `>` ghi đè tệp, `>>` ghi nối tiếp vào cuối tệp |
| **`sed` (Stream Editor)** | Trình biên tập luồng văn bản dùng để tìm kiếm, xóa hoặc thay thế chuỗi tự động |
| **`awk`** | Ngôn ngữ lập trình xử lý văn bản có cấu trúc theo dòng/cột, hỗ trợ biến và tính toán số học |
| **Field Separator (`-F`)** | Tham số xác định ký tự phân cách cột cho lệnh `awk` |
| **Shebang (`#!/usr/bin/env bash`)** | Dòng đầu tiên trong script chỉ định trình thông dịch thực thi chương trình |
| **Strict Mode (`set -euo pipefail`)** | Chế độ an toàn trong Bash giúp dừng script ngay lập tức khi gặp biến chưa khai báo hoặc lệnh lỗi |
| **Positional Parameters (`$1`, `$2`)** | Các biến vị trí đại diện cho tham số truyền vào script khi thực thi từ dòng lệnh |
| **Executable Permission (`chmod +x`)** | Cấp quyền thực thi tệp tin kịch bản kẹp lệnh trong hệ điều hành Linux |
| **FASTA (`.fa`, `.fasta`)** | Định dạng tệp lưu trữ chuỗi nucleotide hoặc axit amin (dòng tiêu đề bắt đầu bằng `>`) |
| **FASTQ (`.fq`, `.fastq`)** | Định dạng tệp lưu trữ chuỗi đọc kèm chất lượng giải trình tự (gồm 4 dòng cho mỗi đoạn đọc) |
| **GTF/GFF (`.gtf`, `.gff`)** | Định dạng tệp chú giải vị trí tọa độ các đặc trưng hệ gen (gen, exon, transcript, CDS) |
| **BED (`.bed`)** | Định dạng tệp lưu tọa độ khoảng gen (Genomic Intervals: Chromosome, Start, End) |

---

### I. TỔNG QUAN BÀI HỌC

* **Khóa học:** Fighting Cancer with Transcriptomics 2026 (FCWT 2026).
* **Chủ đề:** Module 1 – Buổi 04: Xử lý luồng văn bản và tự động hóa quy trình phân tích dữ liệu (Gộp nội dung Buổi 04 & Buổi 06).
* **Người hướng dẫn:** TA Trần Hoàng.
* **Mục tiêu cốt lõi:**
  1. Nắm vững bản chất cấu trúc tệp dữ liệu phẳng (Plain text: Records, Fields, Delimiters) trong Tin sinh học.
  2. Thành thạo 5 công cụ dòng lệnh cơ bản: `find`, `grep`, `cut`, `sort`, `uniq` và ứng dụng Biểu thức chính quy (**Regex**).
  3. Làm chủ kỹ thuật điều hướng luồng dữ liệu (Piping `|`, Redirection `>`, `>>`) và gỡ lỗi đường ống lệnh (Pipeline debugging).
  4. Nắm vững hai công cụ xử lý văn bản nâng cao: **`sed`** (Stream Editor) và **`awk`** (ngôn ngữ xử lý văn bản cấu trúc cột).
  5. Xây dựng kịch bản Bash tự động (**Bash Script**) chuẩn mực, tái lập được (Reproducible), an toàn (`set -euo pipefail`).
  6. Áp dụng toàn bộ kiến thức để giải quyết bài toán thực tế: Xử lý, lọc và thống kê tệp chú giải hệ gen người GENCODE GTF dung lượng lớn (~4.7 GB).

---

### II. NỀN TẢNG DỮ LIỆU TIN SINH HỌC & 5 CÔNG CỤ DÒNG LỆNH CỐT LÕI

#### 1. Tại sao dữ liệu Tin sinh học tối ưu cho công cụ CLI?
* Đa số định dạng dữ liệu hệ gen học (Genomics/Transcriptomics) đều là tệp văn bản thuần (**Plain text**):
  * **FASTA:** Lưu chuỗi DNA/RNA/Protein.
  * **FASTQ:** Chuỗi đọc kèm điểm chất lượng Phred.
  * **GTF/GFF:** Tọa độ chú giải gen (Genomic Annotation).
  * **BED:** Tọa độ khoảng gen (Genomic intervals).
  * **TSV / CSV:** Ma trận đếm (Count matrix) và bảng metadata.
* **Cấu tạo giải phẫu của một tệp văn bản dạng bảng (Anatomy of Plain Text):**
  * **Dòng (Line / Record):** Mỗi dòng biểu diễn một bản ghi thực thể sinh học độc lập.
  * **Cột (Field):** Chứa từng thuộc tính riêng biệt (ví dụ: Chromosome, Feature type, Start, End, Gene ID).
  * **Ký tự phân cách (Delimiter):** Dấu Tab (`\t`), dấu phẩy (`,`), dấu hai chấm (`:`), hoặc khoảng trắng.

#### 2. Nhóm 5 công cụ dòng lệnh cơ bản

```
┌───────────┐      ┌───────────┐      ┌───────────┐      ┌───────────┐      ┌───────────┐
│   find    │ ───> │   grep    │ ───> │    cut    │ ───> │   sort    │ ───> │   uniq    │
│  (Tìm tệp) │      │ (Lọc dòng)│      │ (Cắt cột) │      │ (Sắp xếp) │      │ (Khử trùng)│
└───────────┘      └───────────┘      └───────────┘      └───────────┘      └───────────┘
```

1. **`find` (Tìm kiếm tệp tin trong cây thư mục):**
   * *Khác biệt cốt lõi với `grep`:* `find` tìm **tên tệp/đường dẫn** trên ổ đĩa; `grep` tìm **nội dung bên trong** tệp tin.
   * *Cú pháp chuẩn:*
     ```bash
     find <thư_mục> -type f -name "*.gtf"
     ```
2. **`grep` (Tìm kiếm và lọc dòng văn bản theo mẫu):**
   * *Cú pháp chuẩn:* `grep [flags] "pattern" <file>`
   * *Các cờ quan trọng:*
     * `-i`: Không phân biệt chữ hoa/thường (Case-insensitive).
     * `-v`: Đảo ngược kết quả (Lọc các dòng **không** chứa mẫu).
     * `-c`: Đếm số dòng khớp mẫu.
     * `-E`: Kích hoạt Extended Regular Expressions (hoặc dùng lệnh `egrep`).
3. **`cut` (Trích xuất các cột dữ liệu mong muốn):**
   * *Cú pháp chuẩn:* `cut -d '<delimiter>' -f <danh_sách_cột> <file>`
   * *Ví dụ:* `cut -f 1,4,5 sample.gtf` (Mặc định delimiter là Tab; lấy cột 1, 4 và 5).
4. **`sort` (Sắp xếp thứ tự các dòng dữ liệu):**
   * *Cảnh báo sắp xếp chữ (Alphabetical) vs Số (Numerical):* Mặc định `sort` so sánh ký tự đầu tiên $\Rightarrow$ số `10` sẽ đứng trước số `2`.
   * *Bắt buộc dùng cờ `-n` khi sắp xếp số:*
     * `-n`: Sắp xếp theo giá trị số học (Numerical sort).
     * `-r`: Sắp xếp đảo ngược (Reverse sort, giảm dần).
     * `-k`: Chỉ định sắp xếp theo cột cụ thể (ví dụ: `-k 1,1 -k 4,4n`).
5. **`uniq` (Phát hiện và khử trùng lặp các dòng kế tiếp nhau):**
   * *Điều kiện tiên quyết:* `uniq` **chỉ nhận diện các dòng trùng lặp đứng cạnh nhau**. Do đó, bắt buộc phải chạy qua lệnh `sort` trước khi đưa vào `uniq`.
   * *Cờ quan trọng:* `uniq -c` (Đếm số lần xuất hiện của từng giá trị duy nhất).

---

### III. BIỂU THỨC CHÍNH QUY (REGULAR EXPRESSIONS - REGEX)

Regex đóng vai trò là "đòn bẩy nhân lực" (Force Multiplier) giúp xác định các quy luật tìm kiếm phức tạp trong dữ liệu Tin sinh học lớn.

| Ký tự Regex | Ý nghĩa chức năng | Ví dụ minh họa | Kết quả khớp |
| :---: | :--- | :--- | :--- |
| `.` | Khớp chính xác 1 ký tự bất kỳ | `a.c` | Khớp `abc`, `a1c`, `a-c` |
| `^` | Neo đầu dòng (Beginning of line) | `^chr1` | Chỉ khớp các dòng bắt đầu bằng `chr1` |
| `$` | Neo cuối dòng (End of line) | `gene$` | Chỉ khớp các dòng kết thúc bằng chữ `gene` |
| `[...]` | Tập hợp/Lớp ký tự (Character Class) | `chr[XY]` | Khớp `chrX` hoặc `chrY` (không khớp `chr17`) |
| `[a-z]` | Khoảng ký tự (Character Range) | `[0-9]` | Khớp bất kỳ chữ số nào từ 0 đến 9 |
| `*` | Lặp lại $\ge 0$ lần ký tự trước nó | `ab*c` | Khớp `ac`, `abc`, `abbc`, `abbbc` |
| `+` | Lặp lại $\ge 1$ lần ký tự trước nó | `ab+c` | Khớp `abc`, `abbc` (không khớp `ac`) |
| `?` | Xuất hiện 0 hoặc 1 lần (Tùy chọn) | `chr[0-9]+?` | Xuất hiện tùy chọn |
| `\|` | Toán tử HOẶC (Logical OR) | `chrX\|chrY` | Khớp chuỗi `chrX` hoặc chuỗi `chrY` |

* **Ví dụ mẫu khớp toàn bộ nhiễm sắc thể thường (Autosomes chr1 – chr22):**
  ```regex
  ^chr([1-9]|1[0-9]|2[0-2])$
  ```

---

### IV. KỸ THUẬT ĐƯỜNG ỐNG (PIPING), ĐIỀU HƯỚNG & DÒ LỖI

#### 1. Đường ống lệnh (Piping `|`)
* Cho phép kết nối trực tiếp dòng dữ liệu đầu ra tiêu chuẩn (`stdout`) của chương trình này thành dòng dữ liệu đầu vào tiêu chuẩn (`stdin`) của chương trình tiếp theo.
* **Mô hình chuỗi phân tích chuẩn:**
  ```bash
  grep "gene" annotation.gtf | cut -f 3 | sort | uniq -c
  ```
  1. `grep "gene"`: Lọc giữ lại các dòng chứa đặc trưng gen.
  2. `cut -f 3`: Trích riêng cột phân loại đặc trưng (Feature type).
  3. `sort`: Gom nhóm các từ giống nhau đứng cạnh nhau.
  4. `uniq -c`: Đếm tổng số lượng bản ghi tương ứng cho từng loại.

#### 2. Kỹ thuật gỡ lỗi đường ống (Pipeline Debugging)
* Khi một chuỗi lệnh dài gồm nhiều ống pipe trả về kết quả rỗng hoặc báo lỗi:
  * **Quy tắc vàng:** **Không bao giờ viết một lần cả chuỗi lệnh dài.**
  * Phải thử nghiệm từng lệnh đơn lẻ từ trái sang phải: Chạy lệnh 1 $\rightarrow$ Kiểm tra output $\rightarrow$ Nối tiếp lệnh 2 $\rightarrow$ Nối tiếp lệnh 3.
  * Khi xuất hiện lỗi tại mắt xích nào, cô lập và sửa ngay mắt xích đó trước khi nối tiếp.

#### 3. Điều hướng luồng xuất (Output Redirection)
* `command > output.txt`: Tạo mới hoặc **ghi đè hoàn toàn** nội dung tệp. Cần hết sức cẩn thận để tránh mất dữ liệu gốc.
* `command >> output.txt`: **Ghi nối tiếp (Append)** kết quả mới vào cuối tệp mà không xóa dữ liệu cũ.

---

### V. XỬ LÝ VĂN BẢN NÂNG CAO: `sed` VÀ `awk`

#### 1. `sed` (Stream Editor) – Công cụ biến đổi văn bản dạng luồng
* **Mục đích:** Thay thế, xóa hoặc chỉnh sửa chuỗi ký tự tự động trên hàng triệu dòng dữ liệu.
* **Cú pháp thay thế cơ bản:**
  ```bash
  sed 's/<chuỗi_cũ>/<chuỗi_mới>/g' <file>
  ```
  * `s`: Thao tác thay thế (Substitute).
  * `g`: Toàn cục (Global) – thay thế toàn bộ các lần xuất hiện trên cùng một dòng, thay vì chỉ thay thế vị trí đầu tiên.
* **Các ứng dụng thực tiễn trong xử lý file Tin sinh học:**
  1. **Xóa tiền tố nhiễm sắc thể `chr`:**
     ```bash
     sed 's/^chr//' input.gtf > cleaned.gtf
     ```
  2. **Xóa các dòng chú thích header (bắt đầu bằng dấu `#`):**
     ```bash
     sed '/^#/d' input.gtf > no_header.gtf
     ```
  3. **Nhóm bắt giữ (Capture Groups `\(\)` & `\1`):**
     * Biến đổi chuỗi `chr17` thành `Chromosome 17`:
       ```bash
       sed 's/^chr\([0-9]\+\)/Chromosome \1/' input.gtf
       ```

#### 2. `awk` – Ngôn ngữ lập trình xử lý bảng dữ liệu
* `awk` không đơn thuần là một câu lệnh mà là một **ngôn ngữ lập trình độc lập** được tối ưu hóa cho cấu trúc dòng/cột.
* **Hệ thống biến định danh trong `awk`:**
  * `$0`: Toàn bộ nội dung của dòng hiện tại.
  * `$1, $2, ..., $n`: Cột thứ 1, cột thứ 2, ..., cột thứ $n$.
  * `NF` (Number of Fields): Tổng số lượng cột trên dòng hiện tại $\Rightarrow$ `$NF` là cột cuối cùng.
  * `NR` (Number of Records): Thứ tự dòng hiện tại trong tệp.
  * `-F`: Thiết lập ký tự phân cách cột (mặc định là khoảng trắng/tab).

#### 3. Bảng các mô hình xử lý dữ liệu kinh điển với `awk`

| Mục tiêu xử lý | Cú pháp câu lệnh `awk` | Giải thích cơ chế |
| :--- | :--- | :--- |
| **Lọc cột cơ bản** | `awk -F '\t' '{print $1, $3}' file.gtf` | Đọc tệp cách bởi tab, chỉ in ra cột 1 và cột 3 |
| **Lọc theo điều kiện logic** | `awk -F '\t' '$3 == "gene" {print $1, $4, $5}' file.gtf` | Nếu cột 3 chính xác là `"gene"` thì in tọa độ |
| **Tính toán số học** | `awk -F '\t' '{print $1, $5 - $4 + 1}' file.gtf` | Tính độ dài đoạn gen ($\text{End} - \text{Start} + 1$) |
| **Khối lệnh `END` (Tính tổng)** | `awk '{sum += ($5 - $4 + 1)} END {print "Total:", sum}' file.gtf` | Tích lũy tổng độ dài từng dòng và in kết quả duy nhất ở cuối |
| **Khớp biểu thức chính quy** | `awk -F '\t' '$1 ~ /^chr[0-9]+$/ {print $0}' file.gtf` | Toán tử `~`: Chỉ giữ lại các dòng có cột 1 khớp mẫu Regex |

---

### VI. MÔ HÌNH TƯ DUY CHỌN CÔNG CỤ (TOOL SELECTION MENTAL MODEL)

Khi đối diện với một bài toán xử lý dữ liệu dòng lệnh, áp dụng sơ đồ lựa chọn công cụ tối giản:

```
                                  [Bài toán cần giải quyết]
                                              │
         ┌──────────────────┬─────────────────┼──────────────────┬─────────────────┐
         ▼                  ▼                 ▼                  ▼                 ▼
   [Tìm vị trí tệp]   [Lọc dòng theo mẫu] [Trích xuất cột]  [Sắp xếp & Đếm]  [Biến đổi chuỗi]
         │                  │                 │                  │                 │
      `find`             `grep`             `cut`          `sort | uniq`        `sed`
                                              │                                    │
                                              └──────────────┬─────────────────────┘
                                                             ▼
                                                [Cần tính toán số học hoặc
                                                logic điều kiện phức tạp?]
                                                             │
                                                          `awk`
                                                             │
                                           [Quy trình quá lớn, phân tích thống kê?]
                                                             │
                                                        `Python / R`
```

* **Nguyên tắc kỹ thuật:** Luôn chọn công cụ đơn giản nhất có thể giải quyết dứt điểm vấn đề. Nếu chỉ cần cắt 1 cột, hãy dùng `cut`; chỉ chuyển sang `awk` khi cần lọc điều kiện hoặc tính toán.

---

### VII. TỰ ĐỘNG HÓA QUY TRÌNH VỚI BASH SCRIPT

#### 1. Cấu trúc kịch bản Bash chuẩn mực (Reproducible Boilerplate)

```bash
#!/usr/bin/env bash
# ==============================================================================
# Script: summarize_genes.sh
# Mục đích: Lọc và thống kê các gen protein-coding từ tệp chú giải GTF
# ==============================================================================

# Kích hoạt chế độ kiểm soát lỗi nghiêm ngặt
set -euo pipefail

# 1. Tiếp nhận và kiểm tra tham số dòng lệnh
INPUT_FILE="${1:-}"
OUTPUT_FILE="${2:-qc_report.txt}"

if [[ -z "$INPUT_FILE" || ! -f "$INPUT_FILE" ]]; then
    echo "Lỗi: Vui lòng cung cấp đường dẫn tệp GTF hợp lệ!" >&2
    echo "Cú pháp: $0 <input.gtf> [output_report.txt]" >&2
    exit 1
fi

# 2. Xử lý đường ống dữ liệu
echo "Đang xử lý tệp: $INPUT_FILE..."
awk -F '\t' '$3 == "gene" && $0 ~ /protein_coding/ {print $1, $4, $5, $5 - $4 + 1}' "$INPUT_FILE" \
    | sort -k1,1 -k2,2n > "$OUTPUT_FILE"

echo "Hoàn thành! Kết quả được lưu tại: $OUTPUT_FILE"
```

#### 2. Ba cờ sống còn trong `set -euo pipefail`
1. `-e` (Exit on error): Dừng script ngay lập tức nếu có bất kỳ câu lệnh đơn lẻ nào trả về mã lỗi khác 0.
2. `-u` (Unset variables): Báo lỗi và dừng script ngay lập tức nếu sử dụng một biến chưa từng được khai báo/gán giá trị (tránh nguy cơ xóa nhầm thư mục gốc).
3. `-o pipefail`: Nếu một mắt xích ở giữa đường ống `|` bị lỗi, toàn bộ đường ống sẽ được xem là lỗi (thay vì mặc định của Bash chỉ nhìn vào lệnh cuối cùng).

#### 3. Quy chuẩn thực thi
* **Bao bọc biến trong ngoặc kép:** Luôn viết `"$VAR"` thay vì `$VAR` để chống lỗi khi đường dẫn chứa khoảng trắng.
* **Cấp quyền thực thi:**
  ```bash
  chmod +x summarize_genes.sh
  ./summarize_genes.sh input.gtf output.txt
  ```

---

### VIII. THỰC HÀNH TỔNG HỢP: QUY TRÌNH XỬ LÝ TỆP CHÚ GIẢI GENCODE GTF

**Bài toán thực tế:** Tiếp nhận tệp chú giải hệ gen người `gencode.v44.annotation.gtf` (~4.7 GB thô). Cần trích xuất báo cáo kiểm định chất lượng đáp ứng các tiêu chí:
1. Chỉ lấy các bản ghi cấp độ gen (`feature == "gene"`).
2. Chỉ lấy các gen mã hóa protein (`gene_type "protein_coding"`).
3. Giới hạn trên nhiễm sắc thể thường (**Autosomes: chr1 đến chr22**), loại bỏ chrX, chrY, chrM.
4. Phát hiện các Gene ID bị trùng lặp.
5. Tính toán chiều dài từng gen và lưu báo cáo sạch.

#### Chuỗi lệnh thực thi:

```bash
# Bước 1: Lọc gen protein-coding trên nhiễm sắc thể thường chr1-22
awk -F '\t' '
    $3 == "gene" && 
    $1 ~ /^chr([1-9]|1[0-9]|2[0-2])$/ && 
    $0 ~ /gene_type "protein_coding"/ {
        len = $5 - $4 + 1;
        print $1, $4, $5, len
    }
' gencode_clean.gtf > autosome_protein_coding_genes.tsv

# Bước 2: Phát hiện Gene ID bị trùng lặp
cut -f 9 gencode_clean.gtf \
    | sed 's/.*gene_id "\([^"]*\)".*/\1/' \
    | sort \
    | uniq -c \
    | awk '$1 > 1 {print "Trùng lặp:", $2, "Số lần:", $1}'
```

---

### IX. TỔNG HỢP CÂU HỎI & TRẢ LỜI TRONG LỚP (Q&A SESSION)

#### Câu hỏi 1: Tại sao phải học cú pháp phức tạp của `awk` khi đã rất thành thạo Python hoặc R?
* **Trả lời:**
  * **Tốc độ và sự tiện dụng tại chỗ (Terminal-native):** `awk` chạy trực tiếp trên shell, không cần khởi tạo môi trường runtime ảo, không tốn thời gian đọc nạp toàn bộ dữ liệu vào RAM như Pandas hay R data.frame.
  * **Truyền luồng dữ liệu (Streaming):** `awk` có thể nhận dữ liệu ngay lập tức qua pipe `|` từ các công cụ khác (`samtools`, `bedtools`, `grep`).
  * **Quy tắc phân định:**
    * Thao tác nhanh gọn, lọc, cắt cột, thống kê sơ bộ trên máy chủ/terminal: Dùng `awk`.
    * Phân tích thống kê phức tạp, vẽ đồ thị, xây dựng thuật toán máy học hoặc pipeline quy mô lớn: Sử dụng **Python / R**.

#### Câu hỏi 2: Phân biệt sự khác nhau giữa các định dạng tệp FASTA, FASTQ, GTF, BED và TSV/CSV?
* **Trả lời:**
  * **FASTA:** Chỉ lưu trữ chuỗi nucleotide/axit amin trần, bắt đầu bằng dòng tiêu đề `>header`. Dùng làm hệ gen tham chiếu.
  * **FASTQ:** Lưu chuỗi đọc ngắn thô từ máy giải trình tự, gồm đúng **4 dòng/read** (Dòng 1: `@Header`, Dòng 2: Chuỗi Sequence, Dòng 3: `+`, Dòng 4: Điểm chất lượng Phred ASCII).
  * **GTF/GFF:** Tệp 9 cột chuẩn lưu trữ chú giải tính năng sinh học của hệ gen (Gene, Exon, CDS, UTR).
  * **BED:** Tệp tối thiểu 3 cột (`chr`, `start`, `end`) định vị tọa độ các vùng gen quan tâm.
  * **TSV / CSV:** Dữ liệu bảng dạng ma trận phân cách bởi Tab hoặc dấu phẩy.

#### Câu hỏi 3: Lệnh chạy trên Google Colab có khác gì so với terminal Linux Ubuntu thông thường?
* **Trả lời:**
  * Bản chất máy chủ Google Colab chạy trên nền tảng **hệ điều hành Linux Ubuntu**.
  * Trong cell code của Colab, ta phải thêm dấu chấm than (`!`) hoặc khai báo magic command `%%bash` ở đầu ô để chỉ thị chạy lệnh Bash.
  * Nếu mở giao diện Terminal trực tiếp của Colab (dành cho tài khoản Pro), môi trường hoàn toàn giống 100% với terminal trên Ubuntu native. Tuy nhiên, ổ đĩa Colab là môi trường tạm thời (**ephemeral**), toàn bộ dữ liệu sẽ biến mất khi tắt runtime.

---

### X. TỔNG KẾT CỐT LÕI (KEY TAKEAWAYS)

1. **Văn bản thuần là ngôn ngữ chung của Tin sinh học:** Nắm vững cấu trúc dòng, cột và ký tự phân cách giúp xử lý được hầu hết định dạng dữ liệu thô.
2. **Kỹ thuật đường ống là sức mạnh cốt lõi:** Kết hợp các công cụ nhỏ chuyên trách (`find`, `grep`, `cut`, `sort`, `uniq`, `sed`, `awk`) tạo nên các pipeline phân tích cực kỳ mạnh mẽ.
3. **Cẩn trọng với `sort`:** Luôn nhớ cờ `-n` khi sắp xếp số học để tránh lỗi sai vị trí nhiễm sắc thể và tọa độ.
4. **An toàn trong tự động hóa:** Mọi script viết ra phải có dòng shebang và `set -euo pipefail` để đảm bảo tính tái lập và phát hiện lỗi tức thì.
5. **Biết khi nào nên chuyển đổi công cụ:** Không lạm dụng `awk` cho các tác vụ phân tích đa biến phức tạp; biết dừng lại đúng lúc để chuyển giao cho Python hoặc R.

---

> [!NOTE]
> **Disclaimer:** Tài liệu học tập này được tổng hợp và biên soạn bởi Antigravity dựa trên nội dung transcript của khóa học. Tài liệu phục vụ mục đích học tập và tham khảo.
