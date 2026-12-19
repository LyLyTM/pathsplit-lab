# pathsplit-lab

Mô phỏng bài báo **"Longest paths in graphs can be split in half"**
(Jędrzej Hodor, Martin Milanič, arXiv:2612.24047, nộp 15/12/2026).
*Path number* `pn(G)` là số đỉnh tối đa của một đường đi trong `G`.
Bài báo chứng minh mọi đồ thị có `pn(G) = q` đều có phân hoạch đỉnh
thành hai phần, mỗi phần cảm sinh đồ thị con có path number tối đa
`ceil(q/2)` — trường hợp cân bằng của **Path Partition Conjecture**
(Lovász–Mihók 1981), cải thiện mốc tốt nhất trước đó `ceil(3q/5)`.
Dạng mạnh hơn được chứng minh: với `a <= b <= a+2` và `pn(G) <= a+b`,
`G` luôn có `(a,b)`-phân hoạch. Chứng minh (do GPT-6.2 Sol tìm,
theo bài báo) đi qua parity lớp BFS, chu trình độ `b`/`b-2` và
chu trình có ít đỉnh đính kèm.

> English summary: a toy-scale simulation of the theorem that every
> graph with path number q splits into two parts of path number at
> most ceil(q/2). Exact bitmask-DP oracle for pn of every subset and
> for the optimal split, exhaustive verification on all 32,768 graphs
> with 6 vertices (theorem, the a<=b<=a+2 strengthening, and the full
> (a,b) conjecture at a+b=q), the proof's constructions (BFS-layer
> parity, cycle-with-few-attachments, cycle b-2 layers, folklore
> min(a,b)<=2, the 2q/3 warm-up), heuristics (greedy insertion, local
> search, simulated annealing), and adversarial hill-climbing.

## Cài đặt những gì

- **Oracle chính xác**: DP Held–Karp tính `pn[mask]` cho mọi tập con
  (SOS DP trên các mask có đường Hamilton), từ đó phân hoạch tối ưu
  `min max(pn(A), pn(B))`, đếm số phân hoạch tối ưu, và kiểm tra
  `(a,b)`-phân hoạch cho mọi `a, b`.
- **Cấu trúc trong chứng minh**: parity khoảng cách từ một tập seed
  (mọi đường trong một phần nằm trong một lớp), cấu trúc
  Dunbar–Frick cho chu trình độ `>= b` với `<= b` đỉnh đính kèm
  (chọn `U` chứa mọi đỉnh đính kèm, `A = (C\U)` + lớp lẻ,
  `B = U` + lớp chẵn), chu trình `b-2` + parity lớp, folklore
  `min(a,b) <= 2` (tập độc lập cực đại / matching cảm sinh cực đại),
  và warm-up đường `2q/3` cho mốc `ceil(2q/3)`. `proof_search` thử
  mọi lựa chọn (mọi gốc BFS, mọi chu trình tới giới hạn) và đệ quy
  theo thành phần liên thông như chứng minh gốc.
- **Heuristic**: greedy chèn đỉnh, local search lật đỉnh + hoán đổi
  cặp, simulated annealing, phân hoạch ngẫu nhiên tốt nhất, xen kẽ
  theo thứ tự BFS.
- **Họ đồ thị**: đầy đủ, đường, chu trình, Petersen, lưới, thang,
  bánh xe, hai phía đầy đủ, hợp clique rời, windmill, book, cây nhị
  phân/ngẫu nhiên, circulant, `G(n,p)`, split graph, chordal ngẫu
  nhiên, đường trồng + dây cung + lá treo; hill-climbing đối kháng
  trên tập cạnh.

## Phát hiện chính (benchmark 15 bảng, ~109 giây)

- **Kiểm chứng toàn bộ n=6**: cả 32.768 đồ thị đều thỏa định lý,
  dạng mạnh `a<=b<=a+2` và cả giả thuyết `(a,b)` tổng quát tại
  `a+b=q` — 0 vi phạm. Chỉ 15,9% đồ thị *chặt* (`opt = ceil(q/2)`);
  đồ thị chặt dày hơn hẳn (mật độ TB 0,618 so với 0,478). Theo `q`:
  `opt` trung bình chỉ 2,10 khi `q=6` (mốc 3) — khoảng trống nằm ở
  đuôi dày/đối kháng, không phải đồ thị điển hình.
- **Chế độ tầm thường vs không tầm thường**: khi `q` gần `n`, chia
  theo kích thước đã đủ (`|A|<=a, |B|<=b`); định lý chỉ thật sự cần
  khi `n >> q`. Đồ thị hai phía luôn có `opt=1` (lưới, hypercube,
  `K_{4,9}`, cây). Ngược lại hợp clique rời là họ chặt thưa:
  `3xK5` (n=15, q=5) và `4xK4` (mật độ 0,20) đều có
  `opt = ceil(q/2)` — tính chặt không cần đồ thị đầy đủ.
- **Ngẫu nhiên `G(12,p)`**: tỉ số `opt/ceil(q/2)` đi 0,43 → 0,38 →
  0,44 → 0,58 → 0,71 → 0,95 → 1,00 khi `p` tăng 0,1→0,8; chặt
  0/50 ở `p<=0,4`, 36/50 ở `p=0,65`, 50/50 ở `p=0,8`. Chuyển pha
  chặt nằm quanh `p~0,6` tại n=12.
- **Cấu trúc chứng minh bao phủ hết**: `proof_search` tìm được
  `(a,a)`-phân hoạch trên mọi instance thử (7 họ × 25), kể cả dạng
  lệch `(a-1,a+1)`, `(a-1,a+2)`, `(a,a+2)`. Phương pháp thắng thế
  phụ thuộc họ: cây luôn `bfs-parity` (25/25), windmill luôn
  `cycle>=b` (25/25), planted+lá chia giữa `cycle>=b` 13,
  `bfs-parity` 9, `cycle-b-2-layers` 3. Khi chu trình độ `b` tồn
  tại, cấu trúc chu trình cho giá trị *đúng bằng* `a` (không bao
  giờ thấp hơn) trên mọi mẫu — nó chứng minh mốc, không tối ưu.
- **Giả thuyết `(a,b)` tổng quát còn rất lỏng trên ngẫu nhiên**:
  1.200 cặp `(a,b)` với `a+b=q` đều khả thi, và `b` tối thiểu khả
  thi thấp hơn `q-a` trung bình 3,2–4,1 — instance khó của giả
  thuyết không nằm ở đồ thị ngẫu nhiên/split/planted cỡ này.
- **Warm-up `ceil(2q/3)`** không bao giờ bị vi phạm nhưng lỏng:
  giá trị thực ~7,5–8,0 so với `opt` 1,8–5,3; folklore `a=1,2`
  còn lỏng hơn (slack TB 3,7–5,6). Các mốc cổ điển đều xa thực tế
  ngoài họ chặt.
- **Heuristic**: local search (seed greedy + BFS parity) chạm `opt`
  30/30 trên cả 5 họ khó ở T10, SA 27–30/30; greedy chèn đỉnh là
  bẫy (gap TB 0,8–1,3, chạm opt chỉ 3–14/30) trừ hợp clique rời
  nơi nó tối ưu 30/30 còn BFS parity tệ nhất (gap đúng 2). Xen kẽ
  thứ tự BFS tệ nhất nói chung (gap tới 2,8). Nhưng local search
  *kẹt* khi `opt=1`: trên `K_{4,9}`/cây nhị phân/book nó dừng ở
  5/2/3 — cao nguyên mục tiêu khiến lật từng đỉnh không thấy
  đường về phân hoạch hai phía.
- **Đối kháng**: hill-climbing săn đồ thị thưa mà chặt (q>=8/9)
  không vượt được hợp clique rời; săn gap BFS parity ép được gap
  2 (n=12) và 3 (n=14) với `opt=3`. Số phân hoạch tối ưu rất ít ở
  mật độ vừa (0,8% số mask ở `G(12,0,3)`) nhưng phình lên 10,6%
  ở `p=0,6`.
- **Oracle mũ rõ**: bảng `pn` + phân hoạch tối ưu tốn 0,3 ms
  (n=8) → 11 ms (n=12) → 176 ms (n=15).

## Chạy

```bash
python3 -m unittest discover -s tests        # 22 test
python3 benchmarks/bench_pathsplit.py        # 15 bảng, ~109 giây
```

## Hướng mở (v0.2)

- Cài đặt thuật toán chứng minh đúng nguyên văn (một gốc BFS, một
  chu trình) thay vì tìm kiếm trên mọi lựa chọn, đo tỉ lệ thành
  công theo từng trường hợp của chứng minh.
- Săn instance `(a,b)` khó cho giả thuyết tổng quát bằng
  hill-climbing trên `min_b - (q-a)` thay vì đồ thị ngẫu nhiên.
- Exhaustive n=7 theo lớp đẳng cấu; đặc trưng hóa họ chặt thưa
  ngoài hợp clique rời.
- Heuristic cho n lớn không cần bảng `pn` mũ (ước lượng pn bằng
  đường dài nhất heuristic + phạt số đường dài).
