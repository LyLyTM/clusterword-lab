# clusterword-lab

Phòng thí nghiệm nhỏ kiểm chứng **phân tích chuẩn (standard
factorization) của từ Lyndon clustering**: census chính xác trên bảng
chữ cái 2–4 ký tự, thứ tự khối của biến đổi Burrows–Wheeler (BWT),
tính duy nhất của cách tách, chiều ngược của phép nhân hai từ, và mối
liên hệ với từ perfectly clustering (tổng quát hoá từ Christoffel).

Nguồn cảm hứng: Myles Dugas, Mélodie Lapointe, *Standard factorization
of clustering words* (arXiv:2612.37639, nộp 22/12/2026). Lab **chỉ đọc
abstract**; định nghĩa dùng ở đây là định nghĩa chuẩn trong văn liệu
BWT, ghi tường minh: `bw(w)` là dãy chữ cuối của các liên hợp (phép
quay) của `w` xếp theo thứ tự từ điển; từ nguyên thuỷ `w` là
*clustering* nếu mỗi chữ cái xuất hiện trong đúng một khối của
`bw(w)` (thứ tự khối tuỳ ý), và *perfectly clustering* nếu `bw(w)`
giảm yếu (khối từ chữ lớn nhất xuống nhỏ nhất). Phân tích chuẩn của từ
Lyndon `w = u v` lấy `v` là hậu tố Lyndon dài nhất còn ngắn hơn `w`
(định nghĩa cổ điển). Lab không tái lập chứng minh rừng cây nhị phân
vô hạn của tác giả. Thư viện chuẩn Python thuần, không phụ thuộc
ngoài.

## Chạy

```bash
python3 -m unittest discover -s tests   # 21 test
python3 -m benchmarks.bench             # 8 bảng số liệu, ~8 giây
```

## Phát hiện chính (số liệu từ benchmark, seed cố định)

- **Phân tích chuẩn luôn giữ tính clustering — và là quy tắc chọn
  duy nhất đúng**: hậu tố Lyndon dài nhất cho hai thừa số clustering
  Lyndon ở **319/319** từ ba ký tự (độ dài 2–10) và **1018/1018** từ
  bốn ký tự (độ dài 2–8), khớp khẳng định trong abstract. Ba quy tắc
  chọn tự nhiên còn lại đều sụp: hậu tố Lyndon ngắn nhất 102/319 và
  413/1018, tiền tố Lyndon dài nhất 250/319 và 731/1018, tiền tố
  ngắn nhất 63/319 và 200/1018. Chi tiết "dài nhất" là chịu lực.
- **Nhưng cách tách không duy nhất nếu không cố định quy tắc**: `abc`
  tách được cả `a|bc` lẫn `ab|c`; phân phối số cách tách clustering
  trên ba ký tự là {1: 246, 2: 54, 3: 6, 4: 4, 5: 2, 6: 2, 7: 2, 8: 2,
  9: 1}, cực trị `abbbbbbbbc` tách được mọi vị trí. Riêng bảng chữ
  cái hai ký tự (từ Christoffel) cách tách là duy nhất ở mọi độ dài
  census, và số từ đúng bằng φ(n) (n = 2..12), clustering trùng
  perfectly clustering.
- **Thứ tự khối bị cấm rất nhiều**: từ ba ký tự dùng đủ ba chữ chỉ có
  đúng 3 trong 6 thứ tự khối khả thi — `bca`, `cab`, `cba` (77, 77,
  72 từ ở độ dài 3–10); `abc`, `acb`, `bac` không bao giờ xuất hiện.
  Bốn ký tự dùng đủ bốn chữ chỉ có 13/24 thứ tự, không thứ tự nào bắt
  đầu bằng `a`, thứ tự giảm dần `dcba` hiếm nhất (16 từ so với 53 của
  `bcda`/`dabc`). Perfectly clustering là thiểu số: ba ký tự độ dài
  10 có 36/68, bốn ký tự độ dài 8 chỉ 92/392.
- **Census không đơn điệu theo độ dài** (dấu vết φ): ba ký tự số từ
  clustering Lyndon theo n = 2..10 là 3, 8, 12, 26, 22, 54, 50, 76,
  68 — tụt ở n = 6, 8, 10 trong khi số từ Lyndon tăng đều
  (5880 ở n = 10). Bốn ký tự: 6, 20, 42, 104, 140, 314, 392.
- **Chiều ngược sai mạnh**: tích `uv` của hai từ clustering Lyndon
  với `u < v` luôn là Lyndon (cổ điển) nhưng chỉ clustering ở
  336/2701 cặp (12,4%, ba ký tự, thừa số độ dài ≤ 6) và 1521/15400
  (9,9%, bốn ký tự, ≤ 5); ví dụ tối thiểu `a · abb = aabb` có
  `bw = baba`. Rừng cây của tác giả vì thế không phải mọi cặp ghép
  được — điều kiện ghép là nội dung thật của định lý.
- **Vector Parikh**: từ ba ký tự dùng đủ ba chữ, mọi vector số đếm
  đều có gcd = 1, và mỗi vector được thực hiện bởi tối đa 3 từ —
  đúng số thứ tự khối cho phép (ở n = 9: 58 từ trên 27 vector, bội
  {1: 4, 2: 15, 3: 8}).
- **Palindrome nhận diện perfectly clustering**: trong tập từ
  clustering Lyndon, tập từ là tích của hai palindrome **trùng đúng**
  tập perfectly clustering ở mọi độ dài census (ba ký tự tới 9, bốn
  ký tự tới 8) — khớp đặc trưng Lapointe–Reutenauer được nhắc trong
  văn liệu, và cho thấy phần clustering-không-perfect là phần mới.
- **Clustering là cực hiếm ngoài census**: từ Lyndon ba ký tự độ dài
  9 có phân phối số run BWT trải 2–9 (đỉnh 6), chỉ 76/2184 đạt mức
  tối thiểu; từ nguyên thuỷ ngẫu nhiên độ dài 20 (4000 mẫu, seed cố
  định) không có từ clustering nào ở cả hai bảng chữ cái, số run BWT
  trung bình 13,35 (ba ký tự) và 15,05 (bốn ký tự). Độ sâu cây phân
  tích chuẩn tối đa bằng n − 1 và đạt được (22 từ ba ký tự sâu 9).

## Cấu trúc

- `clusterword/core.py` — BWT và nghịch đảo LF-mapping, Lyndon (hai
  định nghĩa đối chiếu), clustering/perfectly, census, các quy tắc
  chọn cách tách, phân tích chuẩn, độ sâu, Duval, tích hai từ.
- `tests/test_clusterword.py` — 21 test: oracle hai định nghĩa Lyndon,
  nghịch đảo BWT, census φ(n), thứ tự khối, palindrome, phân tích
  chuẩn, chiều ngược.
- `benchmarks/bench.py` — 8 bảng số liệu ở trên.

## English summary

Exact small-alphabet laboratory for clustering Lyndon words and their
standard factorization (inspired by arXiv:2612.37639, abstract only).
The longest-proper-Lyndon-suffix split always yields two clustering
Lyndon factors (319/319 ternary, 1018/1018 quaternary census words),
while the three other natural split rules fail often; splits are not
unique without fixing the rule (`abc = a|bc = ab|c`), except in the
binary Christoffel case where the count is φ(n). Only 3 of 6 block
orders occur for full ternary words and 13 of 24 for quaternary;
products of two clustering Lyndon words are clustering only ~10–12%
of the time; within clustering Lyndon words, being a product of two
palindromes coincides exactly with perfectly clustering in census
range. Pure standard library; 21 tests, 8 benchmark tables.
