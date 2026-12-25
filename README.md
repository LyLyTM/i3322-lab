# i3322-lab

Bất đẳng thức Bell **I3322** và mốc lượng tử **1/4** ở chiều địa
phương thấp — phòng thí nghiệm số học **exact** bằng `Fraction` và
trường `Q(sqrt(3))` tự cài, thư viện chuẩn Python thuần.

> English summary: exact-arithmetic laboratory for the I3322 Bell
> inequality (inspired by the abstract of arXiv:2612.40716, which
> proves beta_3 = beta_4 = 1/4). Complete deterministic census
> (local bound 0, 20/64 maximizers), the maximally entangled qubit
> subclass reduced to S = |a1+a2+a3| + |a1+a2-a3| + |a1-a2| <= 5
> with an exact equality family (60-degree Bloch angle, value
> exactly 1/4, ||A1-A2|| = 1/2), a self-written interval-box
> certificate for the reduced two-parameter inequality, rational
> Bloch-sphere census, partially entangled states giving exactly
> I = lambda - 3/4, block embeddings into qutrits, white-noise and
> detector-efficiency thresholds, and coefficient ablations.

## Nguồn cảm hứng và phạm vi

Bài báo: *The maximum of the I_3322 Bell inequality up to local
dimension four is 1/4* (Maurizio Falconi, arXiv:2612.40716, nộp
24/12/2026). Lab này **chỉ đọc abstract**, không đọc ancillary files
của tác giả. Abstract khẳng định: `beta_2 = 1/4` (Pauwels), bài báo
chứng minh `beta_3 = beta_4 = 1/4` bằng chứng chỉ hộp kiểm exact
(904 hộp qutrit, 8.989 hộp chiều bốn); giá trị trên 1/4 chứng nhận
Schmidt number ít nhất 5; một chiến lược hữu tỉ chiều 12 vượt
`1/4 + 6e-5` nên `k` đầu tiên vượt 1/4 nằm trong `5..12`; chuỗi mở
tối đa 11 hệ số Schmidt có giá trị tối đa `1/4 - 1e-4`; và nếu
`||A1-A2|| <= 0,6196` (hoặc phía B) thì `I <= 1/4` ở mọi chiều hữu
hạn, trong khi chiến lược hai qubit có norm này bằng `1/2`. Đây là
khẳng định của tác giả; lab không tái lập chứng minh.

Hàm I3322 (Collins–Gisin), với `A_i, B_j` là projector:

```
I = -<A1> - 2<B1> - <B2>
    + <A1B1> + <A1B2> + <A1B3> + <A2B1> + <A2B2> - <A2B3>
    + <A3B1> - <A3B2>            <= 0   (địa phương)
```

## Phát hiện chính (exact trừ bảng census float)

- **Census deterministic đầy đủ**: 64 gán trị cho phân phối
  `{-3: 4, -2: 12, -1: 28, 0: 20}` — cận địa phương 0 đạt bởi
  20/64 đỉnh, không đỉnh nào dương.
- **Lớp qubit rối cực đại rút gọn trọn vẹn**: với trạng thái Phi+
  và projector hạng 1, marginal đều 1/2, joint `(1 + a_i.b~_j)/4`,
  nên `I = -1 + S/4` với
  `S = |a1+a2+a3| + |a1+a2-a3| + |a1-a2|`. Đặt `u = |a1+a2|^2`:
  `S <= 2sqrt(u+1) + sqrt(4-u) <= 5`, bất đẳng thức cuối rút gọn
  exact thành `(u-3)^2 >= 0` sau hai lần bình phương có kiểm dấu.
  Đẳng thức khi góc Bloch `(a1,a2)` bằng 60 độ và `a3` vuông góc
  `a1+a2`: một họ một tham số (hướng của `a3` trên vòng tròn vuông
  góc) cho `I = 1/4` **exact** trong `Q(sqrt(3))`, với
  `||A1-A2|| = ||B1-B2|| = 1/2` — khớp con số abstract nêu cho
  chiến lược hai qubit. Cực trị theo `u` rất phẳng quanh `u=3`
  nhưng sụp ở hai đầu: `a1=a2` cho `I <= 0,1180`, `a1=-a2` cho
  `I <= 0`.
- **Chứng chỉ hộp tự viết** cho hàm rút gọn hai tham số
  `g(u,w) = sqrt(u+1+2w) + sqrt(u+1-2w) + sqrt(4-u)`
  (`w = (a1+a2).a3`): chia hộp đều + chặn căn exact bằng
  `Fraction` chứng nhận `g <= 5 + eps` với 4.096 hộp (eps=1/10),
  16.384 hộp (1/20), 65.536 hộp (1/50) — cùng tinh thần chứng chỉ
  hộp của bài báo nhưng cho bài toán rút gọn của lab, không phải
  chứng chỉ của tác giả.
- **Census cầu Bloch hữu tỉ** (tham số hoá lập thể): lưới mẫu số 3
  (49 điểm, 117.649 bộ ba) đạt `S = 4,999921`, `I = 0,249980` —
  tiến tới 5 từ dưới, không vượt.
- **Rối một phần**: giữ nguyên hướng đo tối ưu, trạng thái
  `cos t|00> + sin t|11>` cho `I = lambda - 3/4` exact với
  `lambda = 2 sin t cos t` — hụt đúng `1 - lambda` so với 1/4,
  còn vi phạm địa phương iff `lambda > 3/4`. Bộ ba Pythagore
  `(delta, lambda) = (3/5, 4/5)` cho `I = 1/20`, `(7/25, 24/25)`
  cho `21/100`.
- **Nhúng khối vào qutrit**: chuyển trọng số hữu tỉ `eps` sang mức
  thứ ba nơi đo là bit deterministic `(alpha, beta)` cho
  `I = (1-eps)/4 + eps*D(alpha,beta)` với `D <= 0` — không bao giờ
  vượt 1/4 và pha loãng nghiêm ngặt khi `eps > 0` (eps=1/10: max
  `9/40`, min `-3/40`). Thêm chiều bằng cách nhúng khối không mua
  được gì; muốn vượt 1/4 cần cấu trúc chuỗi thật như bài báo mô tả.
- **Ngưỡng thực nghiệm exact**: nhiễu trắng cần visibility
  `p > 4/5` để còn vi phạm, và với giá trị chiều-12 của tác giả
  `1/4 + 6e-5` cần `p > 62500/62503 = 0,999952` để giá trị đo còn
  trên 1/4 mà chứng nhận Schmidt number >= 5 — cửa sổ chứng nhận
  mỏng hơn 5e-5 visibility. Hiệu suất detector (no-click gán 0):
  đối xứng cần `eta > 8/9`; bất đối xứng `eta_A=1` cần
  `eta_B > 2/3`, `eta_B=1` cần `eta_A > 6/7` — phía B đắt hơn vì
  hệ số marginal `-2<B1> - <B2>`.
- **Ablation hệ số**: hai hệ số joint âm `-<A2B3>`, `-<A3B2>` là
  chịu lực duy nhất — lật dấu một trong hai làm max deterministic
  nhảy 0 -> 2, xoá thành 1; mọi lật/xoá đơn lẻ còn lại giữ max 0.
- **Ngưỡng norm của tác giả** `0,6196` tương ứng góc Bloch
  `76,57` độ giữa hai phép đo đầu; chiến lược tối ưu ở 60 độ,
  còn cách ngưỡng một khoảng rộng.

## Chạy

```
python3 -m unittest discover -s tests -v
python3 -m benchmarks.bench
```

24 test, benchmark 10 bảng khoảng 6 giây, thư viện chuẩn thuần.

## Giới hạn

Lab chỉ chứng minh exact cho lớp qubit rối cực đại và các họ nhúng
khối tự định nghĩa; `beta_3 = beta_4 = 1/4`, chiến lược chuỗi chiều
12 và ngưỡng norm là khẳng định của tác giả từ abstract, chưa tái
lập. Muốn đối chiếu định nghĩa chuỗi mở/chứng chỉ hộp gốc cần toàn
văn (và lab chủ ý không dùng ancillary code của tác giả).

## Giấy phép

MIT.
