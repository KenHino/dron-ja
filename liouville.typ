#import "@preview/physica:0.9.7": ket, bra, braket, hbar
#import "@preview/fletcher:0.5.8" as fletcher: diagram, node, edge
#import "macro.typ": H1, N14, C13, F19, P31

#show quote.where(block: true): block.with(stroke: (left:2pt + gray, rest: none))

== ヒルベルト空間からリウヴィル空間へ <sec:liouville-space>

前節で述べた物理量の計算は基底状態の波動関数や, それに双極子演算子を作用させた状態を単一の初期状態として考えており, その一つの量子軌跡を考慮していました。有限温度における統計平均や多数の量子状態測定を必要とする場合などは, 複数の波動関数の軌跡を考慮する必要があります。このような計算においては, *純粋状態 (pure-state)* の波動関数ではなく, *混合状態 (mixed-state)* を表す*密度行列 (density matrix)* $rho$ を用います。密度行列は, 純粋状態 $ket(psi)$ に対して
$
  rho = ket(psi) bra(psi)
$
で与えられます。一方で, 混合状態は複数の純粋状態 $ket(psi_i)$ の統計的混合として
$
  rho = sum_i p_i ket(psi_i) bra(psi_i)
$
で与えられます。ここで, $p_i$ は各純粋状態の確率であり, $sum_i p_i = 1$ を満たします。例えば, 逆温度 $beta$ での熱平衡密度行列は
$
  rho = (exp(-beta hat(H))) / Z
  \
  Z = tr(exp(-beta hat(H)))
$
で与えられます。これは密度行列の基底として, ハミルトニアンのエネルギー固有状態を選べば, 
$
  rho prop sum_(i=1)^N exp(-beta E_i) ket(psi_i) bra(psi_i)
$
のようなボルツマン重み付きの密度行列になることからも確認できます。

密度行列の時間発展は, *フォンノイマン・リウヴィル (von Neumann--Liouville) 方程式*
$
  i hbar partial / (partial t) rho = [hat(H), rho]
$ <eq:von-neumann>
で与えられます。ここで, $[A, B] = A B - B A$ は交換子です。この方程式は, 時間依存シュレディンガー方程式
$
i hbar partial / (partial t) ket(psi) = hat(H) ket(psi)
$
から以下のように導出されます。
$
  i hbar partial / (partial t) rho
  &= i hbar partial / (partial t) (ket(psi) bra(psi)) \
  &= (i hbar partial / (partial t) ket(psi)) bra(psi) + ket(psi) (i hbar partial / (partial t) bra(psi)) \
  &= hat(H) ket(psi) bra(psi) - ket(psi) bra(psi) hat(H) \
  &= [hat(H), rho]
$
密度行列の時間発展は, *完全正値トレース保存写像 (completely positive trace-preserving map; CPTP map)* として表現されます。#footnote([密度行列がエルミート行列で固有値が非負であること, 対角和が保存することに加えてアフィン性 $rho(0) = p rho_1(0) + (1-p) rho_2(0) => rho(t)=p rho_1(t) + (1-p) rho_2(t)$ も成立します。*完全*正値とは, これに加えて任意の補助系を加えた合成系 $rho_(A B)$ において $Gamma_A times.o bb(1)_B$ のような写像を施しても固有値が非負であることを指します。])リウヴィル空間での数値計算は以下の関係式を用いることで, 密度行列をベクトル化し, ベクトル化した密度行列に対して交換子を線形演算子に変換することで行うことができます。
$
  "vec"(A rho B) = B^top times.o A "vec"(rho)
$ <eq:vec-rho>
例えば, 
$
  "vec"([hat(H), hat(rho)]) = (bb(1) times.o hat(H) - hat(H)^top times.o bb(1)) "vec"(hat(rho))
$
となりますから, 
$
  hat(hat(cal(L))) = bb(1) times.o hat(H) - hat(H)^top times.o bb(1)
$
と定義すると
$
  i hbar partial / (partial t) "vec"(rho) = hat(hat(cal(L))) "vec"(rho)
$
の形に帰着され, これは時間依存シュレディンガー方程式の形になっています。ここで
$
  "vec"(rho) = mat(delim: "[",
    rho_(11),
    rho_(12),
    dots.c,
    rho_(1 N),
    rho_(2 1),
    rho_(2 2),
    dots.c,
    rho_(2 N),
    dots.c,
    rho_(N 1),
    rho_(N 2),
    dots.c,
    rho_(N N)
  )^top
$
のように密度行列の要素を平坦化したものを $"vec"(rho)$ としました。ただし, ベクトル化された $rho$ の大きさは $psi$ の大きさの二乗ですから, 次元の呪いに対してさらに敏感になることに注意が必要です。

また演算子 $hat(O)$ の期待値は次のような関係式で与えられます。
$
  chevron.l hat(O) chevron.r (t)
  = sum_(i=1)^N p_i braket(psi_i (t), hat(O), psi_i (t))
  = tr(hat(rho)(t) hat(O))
$ <eq:expectation-value-rho>
これは $N$ 本の量子軌跡の重み付き平均期待値とみなせます。

実は, 純粋状態も熱浴と見做した自由度について*部分対角和 (partial trace)* をとることで混合状態として表現できます。すなわち, 熱浴自由度と系自由度をもつ純粋状態の波動関数
$
  ket(psi) = sum_(i,j) c_(i j) ket(S)_i ket(B)_j
$
の密度行列について, 熱浴の自由度に関して部分対角和をとると
$
  rho &= "tr"_(B) [
  sum_(i,j,k,l) c_(i j) c_(k l)^ast ket(S)_i ket(B)_j
  bra(S)_k bra(B)_l
  ] \
  &= sum_(i,k) p_(i k) ket(S)_i bra(S)_k
  \
  p_(i k) &= sum_j c_(i j) c_(k j)^ast
$ <eq:rdm-sys-bath>
となり, 混合状態として表現できます。特にこうした密度行列を縮約密度行列 (reduced density matrix; RDM) と呼びます。#footnote([電子状態計算ではクーロン積分や交換積分などの二電子積分を2RDMと呼ぶことがありますが, これは第二量子化演算子の作用しない軌道に関しては周辺化していることに由来します。])

#quote(block:true,
[*余談: 二準位系におけるブロッホ球と純粋状態と混合状態*\
二準位系の任意の密度行列, すなわち, トレースが1の $2 times 2$ のエルミート行列 $hat(rho)$ は三つの観測変数 $chevron.l sigma_x chevron.r, chevron.l sigma_y chevron.r, chevron.l sigma_z chevron.r$ を用いて
$
  hat(rho) = 1 / 2 (hat(bb(1)) + chevron.l sigma_x chevron.r hat(sigma)_x + chevron.l sigma_y chevron.r hat(sigma)_y + chevron.l sigma_z chevron.r hat(sigma)_z)
$
の形で表現できます。ここで, 純粋状態の場合
$
  chevron.l sigma_x chevron.r^2 + chevron.l sigma_y chevron.r^2 + chevron.l sigma_z chevron.r^2 = 1
$
となり, ブロッホ球の表面上にあり, 混合状態の場合は
$
  chevron.l sigma_x chevron.r^2 + chevron.l sigma_y chevron.r^2 + chevron.l sigma_z chevron.r^2 < 1
$
となり, ブロッホ球の内部にあることを確認します。例えば, $hat(rho)$ が
$
  hat(rho) = mat(delim: "[",
    p, 0;
    0, 1-p
  )
$
のように記述できる場合, 
$
  tr(hat(rho)^2) = p^2 + (1-p)^2 = 2p^2 - 2p + 1
$
となりますが, 一方で
$
  tr(hat(rho)^2) = 1/2(1 + chevron.l sigma_x chevron.r^2 + chevron.l sigma_y chevron.r^2 + chevron.l sigma_z chevron.r^2)
  \
  (because hat(sigma)_a hat(sigma)_b = delta_(a b) bb(1) + i epsilon_(a b c) hat(sigma)_c, tr(hat(sigma)_a) = 0, tr(hat(bb(1))) = 2)
$
とも記述できますから
$
  p^2 -p + 1 / 4 (1 - (chevron.l sigma_x chevron.r^2 + chevron.l sigma_y chevron.r^2 + chevron.l sigma_z chevron.r^2)) = 0
  \
  therefore
  p = (1 plus.minus sqrt(chevron.l sigma_x chevron.r^2 + chevron.l sigma_y chevron.r^2 + chevron.l sigma_z chevron.r^2))/2
$
より, 確かに $chevron.l sigma_x chevron.r^2 + chevron.l sigma_y chevron.r^2 + chevron.l sigma_z chevron.r^2 = 1$ のとき $p=0,1$ となり純粋状態になっていることが確認できます。よく混同されがちな波動関数の重ね合わせ状態について考えてみます。
$
  ket(psi) = e^(i delta/2)[cos(theta/2) e^(i phi/2) ket(arrow.t) + sin(theta/2) e^(-i phi/2) ket(arrow.b)]
$
に関する密度行列は
$
  hat(rho) = ket(psi) bra(psi)
  &= mat(delim: "[",
    cos^2(theta/2), cos(theta/2) sin(theta/2) e^(i (delta+phi));
    cos(theta/2) sin(theta/2) e^(-i phi), sin^2(theta/2)
    )
    \
  &= 1/2 mat(delim: "[",
    1 + cos(theta), sin(theta) e^(i phi);
    sin(theta) e^(-i phi), 1 - cos(theta)
  )
$
となります。
一方で
$
  hat(rho) = 1/2 mat(delim: "[",
    1 + chevron.l sigma_z chevron.r, chevron.l sigma_x chevron.r +i chevron.l sigma_y chevron.r;
    chevron.l sigma_x chevron.r -i chevron.l sigma_y chevron.r, 1 - chevron.l sigma_z chevron.r
  )
$
ですから
$
  chevron.l sigma_x chevron.r^2 + chevron.l sigma_y chevron.r^2 + chevron.l sigma_z chevron.r^2
  &=
  (sin(theta) cos(phi))^2
  +
  (sin(theta) sin(phi))^2
  +
  cos^2(theta)
  \
  &= 1
$
となり重ね合わせ状態 (純粋状態) がブロッホ球の表面上にあることが確認できます。この議論は $S=1/2$ のスピン系に限らず任意の二準位系について成り立ちます。
]
)
