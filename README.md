# tripartitefactor-lab

Census exact cho **factor đồ thị ba phía đầy đủ** `K_{r,s,t}` trên đồ
thị nhỏ: khi nào một đồ thị dày, số độc lập nhỏ, thật sự phân hoạch
được thành các bản sao `K_{3,3,3}`, và các họ cấu trúc nào chặn điều
đó ở quy mô hữu hạn.

Cảm hứng từ abstract của Jinze Hu, Zhen Liu, Menghan Ma, *Complete
tripartite factors in graphs with small independence number*
(arXiv:2612.38344, nộp 23/12/2026, https://arxiv.org/abs/2612.38344).
Chỉ đọc abstract: lab **không** tái lập chứng minh của tác giả.
Khẳng định của tác giả (chưa tái lập ở đây): với `3 ≤ r ≤ s ≤ t`,
`h = r+s+t`, mọi `ε > 0` đều có `α > 0` sao cho mọi đồ thị đủ lớn
`n` đỉnh, `h | n`, với `α(G) ≤ αn` và
`δ(G) ≥ (1/2 + (r-2)/(2h) + ε)n` đều có `K_{r,s,t}`-factor, và
ngưỡng này sắc. Với `(3,3,3)` ngưỡng là `5/9 ≈ 0,556`; `(3,3,4)` là
`11/20`; `(4,4,4)` là `7/12`; `(5,5,5)` là `3/5`.

Mô hình lab tự định nghĩa tường minh trong
`tripartitefactorlab/core.py`: đồ thị là tuple mặt nạ kề bitmask;
*block* là tập `h` đỉnh chia được thành ba phần cỡ `r, s, t` sao cho
mọi cặp khác phần đều là cạnh (bản sao `K_{r,s,t}` không nhất thiết
cảm sinh); *factor* là phân hoạch toàn bộ đỉnh thành các block.
Đặc trưng exact làm oracle chạy được: trong một block, mọi **phi
cạnh** phải nằm trong cùng một phần, nên mỗi thành phần liên thông
của đồ thị phi cạnh cảm sinh trên block phải vừa trong một phần —
và ngược lại, nếu các thành phần phi cạnh đóng gói được vào ba
thùng cỡ `r, s, t` thì block hợp lệ. Oracle thành phần này được đối
chiếu với kiểm tra phân hoạch vét cạn trên mọi tập 9 đỉnh của đồ thị
ngẫu nhiên `n = 12`. Đếm factor bằng DP trên mặt nạ, tồn tại factor
bằng backtracking, `α(G)` exact bằng clique cực đại của đồ thị bù.
Thư viện chuẩn thuần, số nguyên exact, ngưỡng là `Fraction`.

Lưu ý phạm vi: định lý của tác giả là tiệm cận (`n` đủ lớn,
`α(G) ≤ αn` với `α` đủ nhỏ). Các ví dụ hữu hạn dưới đây có
`δ` trên `5n/9` mà không có factor **không** mâu thuẫn định lý —
chúng đo hiệu ứng quy mô hữu hạn ở `n = 18–36`.

## Chạy

```bash
python3 -m unittest discover -s tests -v   # 18 test, ~11 giây
python3 -m benchmarks.bench                # 10 bảng census, ~60 giây
```

## Phát hiện (census exact, phạm vi ghi rõ)

- **Circulant chặn cứng ở `n = 18` dù `δ = 2n/3`, `α = 2`**:
  `C_18(1..6)` có `δ = 12 > 5·18/9 = 10` nhưng **không có nổi một
  block** `K_{3,3,3}` nào; phải tới `d = 7` (`δ = 14`) mới có 3.258
  block và 711 factor. Ở `n = 27` bức tranh đảo lại: `d = 6` vẫn
  không có block, nhưng `d = 7` (`δ = 14`, `14/27 < 5/9`, `α = 3`)
  đã có block — ngưỡng hữu hạn của họ circulant tụt xuống dưới
  ngưỡng tiệm cận khi `n` tăng. Cùng hiện tượng ở biến thể khác:
  circulant `n = 20, d = 6` (`δ = 12`, `α = 2`) không có block
  `K_{3,3,4}`; circulant `n = 24, d = 8` (`δ = 16 = 2n/3`, `α = 2`)
  không có block `K_{3,4,5}` lẫn `K_{4,4,4}`.
- **Hai clique: cân bằng là tất cả**. `n = 18`, hai clique `a + (18-a)`
  không cạnh chéo có `α = 2` và factor duy nhất khi `a = 9`
  (`δ = 8`, đúng 2 block, 1 factor); lệch một đỉnh (`8+10`) còn 10
  block nhưng 0 factor. Thêm cạnh chéo ngẫu nhiên `q = 0,3` (vẫn
  `α = 2` luôn): `a = 9` có factor 20/20, nhưng `a = 8` chỉ 3/20,
  `a = 10` 2/20, `a = 6` và `a = 12` 0/20 — dù `δ` chạm 9–10. Với
  `a = 8` cố định, tỉ lệ có factor theo `q` là 0/20 (`q ≤ 0,2`),
  3/20 (`0,3`), 8/20 (`0,4`), 17/20 (`0,5`), 20/20 (`0,7`): cạnh
  chéo phải đủ dày mới phá được tính chẵn lẻ của hai clique.
- **Join phá vỡ obstruction ngay ở `δ` thấp**: họ `S` clique nối mọi
  đỉnh, `R1, R2` clique không cạnh giữa chúng (`α = 2`) có factor ở
  mọi `S = 0..15` (`n = 18`), kể cả `S = 1, R = (8,9)` với `δ = 8`.
  Số factor tăng đều theo `S`: 1, 1, 2, 3, 6, 10, 20, 35, 70, 126,
  252, 462 tại `S = 0..11`. Cùng `α = 2` và `δ` tương đương, cấu
  trúc join dễ có factor hơn hẳn hai clique lệch.
- **Nhiều block không có nghĩa là có factor**: đồ thị ba phía đầy đủ
  `(5,6,7)` (`δ = 11`, `α = 7`) có 7.000 block, mỗi đỉnh nằm trong
  ít nhất 3.000 block, nhưng packing tối đa chỉ **1** block và 0
  factor; `(4,7,7)` tương tự (4.900 block, packing 1). Ngược lại
  `(6,6,6)` có 8.000 block và 4.000 factor. Tính dồi dào cục bộ
  (số block qua mỗi đỉnh) không dự đoán được factor — điều kiện
  đóng gói toàn cục mới quyết định.
- **Ngẫu nhiên `G(18,p)` chuyển pha muộn hơn ngưỡng**: factor xuất
  hiện 0/20 ở `p ≤ 0,65` (block trung bình mới 20,5 ở `p = 0,65`),
  1/20 ở `p = 0,7`, 8/20 ở `p = 0,75`, 16/20 ở `p = 0,8`. Ngay cả
  ở `p = 0,8` vẫn có đồ thị không factor với `δ = 10` đúng ngưỡng
  `5n/9`; `α` điển hình 3–4 ở vùng chuyển pha, không nhỏ như điều
  kiện tiệm cận yêu cầu.
- **Xóa cạnh khỏi `K_18`**: factor giữ nguyên 20/20 tới 27 cạnh bị
  xóa (`δ` còn 10–12, `α = 3`), tụt 14/20 ở 36 cạnh, và 0/20 từ 45
  cạnh — dù ở 45 cạnh vẫn còn trung bình 131 block. Ngưỡng sụp đổ
  của factor đến trước khi block biến mất hẳn (72 cạnh: 0 block).
- **Greedy hụt xa oracle**: trên các đồ thị chắc chắn có factor,
  greedy chọn block qua đỉnh thấp nhất thành công 3/16
  (`G(18,0,8)`, chiến lược lex), 0/14 (`K_18` xóa 36 cạnh, lex và
  max-edges), 1/14 (min-edges); random restart 20 lần nâng lên
  11/16 và 2/14 tương ứng. Ngay cả đồ thị cấu trúc join
  `S = 6, R = (6,6)` có 20 factor mà cả ba greedy xác định đều kẹt,
  chỉ random restart mới qua. Ngược lại họ hai-clique-chéo `a = 8,
  q = 0,3` thì greedy đúng bằng oracle (3/3) — khi factor hiếm,
  block đầu tiên gần như bị ép.

## Giới hạn

Census factor đầy đủ chỉ ở `n ≤ 20` (liệt kê tập con `h` đỉnh);
`n = 27–36` chỉ kiểm tra tồn tại một block bằng backtracking gán
phần. Đồ thị ngẫu nhiên là mẫu seed cố định 20 đồ thị mỗi cấu hình,
không phải census. Chưa đọc toàn văn nên chưa đối chiếu cấu trúc
cực trị chứng minh tính sắc của ngưỡng, cũng chưa kiểm chứng vùng
`α(G) ≤ αn` với `α` thật nhỏ ở `n` lớn — đó là nơi định lý sống,
và là hướng mở rộng tự nhiên (họ hai clique cộng đồ thị Erdős bên
trong, `n = 36–72`, oracle backtracking có cắt tỉa).

## English summary

Exact small-graph census for complete tripartite `K_{r,s,t}`-factors,
inspired by the abstract of arXiv:2612.38344 (abstract only; the
authors' proof is not reproduced). A block is valid iff the connected
components of its non-edge graph pack into bins of sizes `r, s, t`,
which gives an exact oracle cross-checked against brute-force
partition search. At `n = 18` the circulant `C_18(1..6)` has
`delta = 12 = 2n/3` and `alpha = 2` yet contains no `K_{3,3,3}` copy
at all, while at `n = 27` a copy already appears below the asymptotic
`5/9` threshold. Two cliques have a factor only at exact balance, and
random cross edges need density `q ~ 0.5` to repair an off-by-one
split; the join family has factors from `delta = 8`. Complete
3-partite `(5,6,7)` has 7,000 blocks but maximum packing 1, so local
abundance does not imply a factor. Greedy exact-cover succeeds far
less often than the oracle (0/14 vs 14/14 on `K_18` minus 36 edges).
Standard library only.

## Giấy phép

MIT — xem `LICENSE`.
