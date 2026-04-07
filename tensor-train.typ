#import "macro.typ": substack
#import "@preview/fletcher:0.5.8" as fletcher: diagram, node, edge
#import "@preview/physica:0.9.7": ket, bra, braket

#show quote.where(block: true): block.with(stroke: (left:2pt + gray, rest: none))

== テンソルトレイン分解 <sec:ttd>

*テンソルトレイン (tensor train; TT)* は一次元テンソルネットワークで, $d$ 階テンソル $A$ を鎖状に並んだコアテンソル $G^(k)$ の縮約で表現します。
$
  A(i_1, i_2, dots.c, i_d)
  &= sum_(alpha_1, dots, alpha_(d-1)) G_1 (1, i_1, alpha_1) G_2 (alpha_1, i_2, alpha_2) dots.c G_d (alpha_(d-1) i_d, 1)
  \
  <=>
  A_(i_1, i_2, dots.c, i_d)
  &= sum_(alpha_1, dots, alpha_(d-1))
    substack(G, i_1, 1 alpha_1)
    substack(G, i_2, alpha_1 alpha_2)
    dots.c
    substack(G, i_d, alpha_(d-1) 1)
$
ここで $G_k=substack(G, i_k, alpha_(k-1) alpha_k)$ は $r_(k-1) times n_k times r_k$ の3階テンソルであり, $alpha_0 = alpha_d = 1$ とすることで鎖の端がスカラーに閉じています。仮想添字の最大値 $r_k = max{alpha_k}$ を*結合次元 (bond dimension)* あるいは*テンソルトレインランク (tensor train rank; TT rank)* と呼び, テンソルが保持できる相関の大きさを決める指標になります。

このネットワークでは各仮想添字 $alpha_k$ が隣接する二つのコアだけに現れるため, 局所的な結合次元を小さく保ちながら高次元テンソルを表現できます。$i_1$ と $i_d$ といった離れた添字に関するデータが強く相関している場合, 途中に現れる $alpha_k$ のすべてがその相関を記述するのに十分なランクを保持する必要があり, テンソルトレイン分解は適していません。一方で, $i_1$ と $i_2$ といった近接した添字に関するデータが強く相関している場合, $alpha_k (k>=2)$ はその相関を記述する必要はなく, 効率的な計算を実現することができます。また, すべての $r_k$ が1である場合, これはランク1分解に対応し, テンソルトレイン形式の波動関数は平均場近似波動関数になります。

=== 特異値分解による構築 <sec:tt-svd>
特異値分解を再帰的に繰り返すことで, 2次元配列に限らず, 一般の多次元配列からテンソルトレインを構築することができます。多次元配列の元データ $A(i_1, i_2, dots.c, i_d)$ が入手できていたと仮定しましょう。#footnote([このデータ準備には $n_1 n_2 dots.c n_d$ の計算量がかかります。])
この多次元配列を以下のように二次元配列に変換します。
$
  A(i_1, i_2, dots.c, i_d) -> A_1(i_1, i_2 times.o dots.c times.o i_d)
$
ここで行列 $A_1$ の形状は $n_1 times product_(k=2)^(d) n_k$ です。この行列 $A_1$ を特異値分解すると以下のように記述できます。
$
  A(i_1, i_2 times.o dots.c times.o i_d)
  &= sum_(alpha_1) U(i_1, alpha_1) Sigma(alpha_1, alpha_1) V^dagger (alpha_1, i_2 times.o dots.c times.o i_d) \
  &= sum_(alpha_1) G(1, i_1, alpha_1) A(alpha_1, i_2 times.o dots.c times.o i_d)
$ <eq:tt-svd>
ここで $G(1, i_1, alpha_1) = U(i_1, alpha_1)$, $A(alpha_1, i_2 times.o dots.c times.o i_d) = Sigma(alpha_1, alpha_1) V^dagger (alpha_1, i_2 times.o dots.c times.o i_d)$ としました。$alpha_1$ のとりうる最大値 $r_1$ を考えてみましょう。特異値分解は $n_1 times product_(k=2)^(d) n_k$ の行列に対して行われているため, $r_1$ は $"rank"(A_1) space (<= min(n_1, product_(k=2)^(d) n_k))$ です。#footnote([左端の場合, 大抵は $r_1 = n_1$ です。])
次に, $i_2$ の添字を列から行に移すような変形を考えてみましょう。
$
  A(alpha_1, i_2 times.o i_3 times.o dots.c times.o i_d) -> A_2(alpha_1 times.o i_2, i_3 times.o dots.c times.o i_d)
$
ここで行列 $A_2$ の形状は $r_1 n_1 times product_(k=3)^(d) n_k$ です。この行列を再び特異値分解します。
$
  A(alpha_1 times.o i_2, i_3 times.o dots.c times.o i_d)
  &= sum_(alpha_2) U(alpha_1 times.o i_2, alpha_2) Sigma(alpha_2, alpha_2) V^dagger (alpha_2, i_3 times.o dots.c times.o i_d) \
  &= sum_(alpha_2) G(alpha_1, i_2, alpha_2) A(alpha_2, i_3 times.o dots.c times.o i_d)
$
ここで $G(alpha_1, i_2, alpha_2) = U(alpha_1 times.o i_2, alpha_2)$, $A(alpha_2, i_3 times.o dots.c times.o i_d) = Sigma(alpha_2, alpha_2) V^dagger (alpha_2, i_3 times.o dots.c times.o i_d)$ としました。$alpha_2$ のとりうる最大値 $r_2$ は同様に $"rank"(A_2) (<= min(r_1 n_1, product_(k=3)^(d) n_k))$ です。この操作を右端まで再帰的に繰り返すとことで, テンソルトレインを構築することができます。この分解の最悪計算量は $cal(O)(r^3)$ です。ここで $r = max{min(product_(j=1)^(k) n_j, product _(j=k+1)^(d) n_j)| k=1,2,dots,d}$ です。その模式図を以下にします。
#align(center,
diagram(
  node-stroke: .2em,
  node-fill: blue.lighten(80%),
  spacing: 1.5em,
  edge-stroke: .2em,
  node(enclose: ((-5,0), (-2,0)), [$A$], corner-radius: 0.5em),
  edge((-5,0), "u", [$i_1$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((-4,0), "u", [$i_2$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((-3,0), "u", [$dots.c$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((-2,0), "u", [$i_d$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  node((-1,0), [$=$], radius: 1em, fill: none, stroke: 0em),
  node((0,0), [$G$], radius: 1em),
  edge((0,0), (1,0), [$alpha_1$], "-", label-pos: 20%),
  node(enclose: ((1,0), (3,0)), [$A$], corner-radius: 0.5em),
  edge((0,0), "u", [$i_1$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((1,0), "u", [$i_2$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((2,0), "u", [$dots.c$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((3,0), "u", [$i_d$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  node((-1, 2), [$=$], radius: 1em, fill: none, stroke: 0em),
  node((0,2), [$G$], radius: 1em),
  edge((0,2), (1,2), [$alpha_1$], "-"),
  edge((0,2), "u", [$i_1$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  node((1,2), [$G$], radius: 1em),
  edge((1,2), "u", [$i_2$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((1,2), (2,2), [$alpha_2$], "-", label-pos: 20%),
  node(enclose: ((2,2), (3,2)), [$A$], corner-radius: 0.5em),
  edge((2,2), "u", [$dots.c$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((3,2), "u", [$i_d$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  node((-1,4), [$dots.v$], radius: 1em, fill: none, stroke: 0em),
  node((-1,5), [$=$], radius: 1em, fill: none, stroke: 0em),
  node((0,5), [$G$], radius: 1em),
  edge((0,5), (1,5), [$alpha_1$], "-"),
  edge((0,5), (0,4.3), [$i_1$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  node((1,5), [$G$], radius: 1em),
  edge((1,5), (2,5), [$alpha_2$], "-"),
  edge((1,5), (1,4.3), [$i_2$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  node((2,5), [$dots.c$], radius: 1em, fill: none, stroke: 0em),
  edge((2,5), (3,5), [$alpha_(d-1)$], "-"),
  node((3,5), [$G$], radius: 1em),
  edge((3,5), (3,4.3), [$i_d$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
)
)
さて, この分解では特異値分解を $d-1$ 回行う必要があります。そしてそれぞれの分解でフロベニウスノルムの誤差が $epsilon_k$ となる特異値の寄与率まで考慮した場合, 最終的なテンソルトレイン分解ともとの多次元配列のフロベニウスノルムの誤差は $sqrt(sum_(k=1)^(d-1) epsilon_k^2)$ と見積もれます。したがって, 最終的なフロベニウスノルムの誤差を $epsilon$ に抑えたければ, 各特異値分解では誤差が $epsilon_k = epsilon / sqrt(d-1)$ 以下となるように特異値を選べばよいことがわかります。この方法については参考文献 @oseledets2011oseledets が詳しいです。

=== テンソル交差内挿による構築 <sec:tt-tci>
本書では応用例を示しませんが, *テンソル交差内挿 (tensor cross interpolation; TCI)* と呼ばれるテンソル分解法もあります。この分解は特異値分解による構築とは異なり, 元の多次元配列のデータすべてを事前に用意する必要がありません。まず, 2次元の行列交差内挿 (matrix cross interpolation; MCI) を考えてみます。#footnote([文献によっては骨格近似 (skeleton approximation) と呼ばれることもあります。])
$bb(I) = {1, 2, dots.c, M}$, $bb(J) = {1, 2, dots.c, N}$ をそれぞれ行と列の添字とするような行列 $A(bb(I), bb(J))$ と, $cal(I) subset bb(I)$, $cal(J) subset bb(J)$ をそれぞれ行と列とするような行列 $A(cal(I), cal(J))$ が与えられたとします。このとき元の行列は
$
  A(bb(I), bb(J)) approx A(bb(I), cal(J)) A(cal(I), cal(J))^(-1)  A(cal(I), bb(J))
$
と近似できます。この $A(cal(I), cal(J))$ を枢軸 (pivot) 行列と呼びます。行列要素を可視化するならば以下のようになります。ここで, #text(fill: navy, size: 1.1em)[$■$] の要素は用意する必要はありません。
// --- colors ---
#let navy  = rgb(0x0b,0x2b,0x5b)
#let lime  = rgb(0xc9,0xd4,0x2a)
#let orange = rgb(0xf5,0x9f,0x0b)
#let red   = rgb(0xd4,0x3d,0x3d)

// 小さな▲を打つヘルパ
#let tri(p, c, sz: 5pt) = {
  if c == navy{
    node(p, [#text(fill: c, size: sz)[■]], stroke: none, fill: none)
  } else if c == lime {
    node(p, [#text(fill: c, size: sz)[▲]], stroke: none, fill: none)
  } else if c == red {
    node(p, [#text(fill: c, size: sz)[●]], stroke: none, fill: none)
  } else {
    node(p, [#text(fill: c, size: sz)[▼]], stroke: none, fill: none)
  }
};

// scale
#let S = 1/2
#let I = (2, 5, 8)
#let J = (2, 4, 7)
#let c = navy
// ======= 図全体 =======
#diagram(
  cell-size: 1em,
  spacing: 0.05em,

  // ---- 左：10x10 グリッド ----
  for x in range(10) {
    for y in range(10) {
      if (x in I) and (y in J) {
        c = red
      } else if (x in I) {
        c = lime
      } else if (y in J) {
        c = orange
      } else {
        c = navy
      }
      tri((x*S, y*S), c)
    }
  },
  // 括弧 (左ブロック)
  edge((-0.5*S,-1.3*S), (-0.5*S,10*S), "-", bend: -5deg, stroke: 0.18em),
  edge(( 9.5*S,-1.3*S), ( 9.5*S,10*S), "-", bend:  5deg, stroke: 0.18em),

  // i, j ラベル
  node((-1.4*S, 2.0*S), [$i_1$], fill: none, stroke: none),
  node((-1.4*S, 4.0*S), [$i_2$], fill: none, stroke: none),
  node((-1.4*S, 7.0*S), [$i_3$], fill: none, stroke: none),
  node(( 2.0*S,10*S), [$j_1$], fill: none, stroke: none),
  node(( 5.0*S,10*S), [$j_2$], fill: none, stroke: none),
  node(( 8.0*S,10*S), [$j_3$], fill: none, stroke: none),

  // ---- 中央の "≈"（左ブロック直後に寄せる）
  node((10.5*S, 5.0*S), [#text(size: 1.1em)[$approx$]], fill: none, stroke: none),

  for x in range(12, 15) {
    for y in range(10) {
      if (y in J) {
        c = red
      } else {
        c = lime
      }
      tri((x*S, y*S), c)
    }
  },
  // ---- 中央：縦ベクトル（位置を全体に左寄せ）
  edge((11.5*S,-1.3*S), (11.5*S,10*S), "-", bend: -5deg, stroke: 0.16em),
  edge((14.5*S,-1.3*S), (14.5*S,10*S), "-", bend:  5deg, stroke: 0.16em),

  // ---- 右：小行列⁻¹ · 横ベクトル（密に詰める）
  // 小行列 (3x3, 赤)
  for x in range(16, 19) {
    for y in range(4, 7) {
      c = red
      tri((x*S, y*S), c)
    }
  },
  edge((15.5*S,3*S), (15.5*S,7*S), "-", bend: -10deg, stroke: 0.14em),
  edge((18.5*S,3*S), (18.5*S,7*S), "-", bend:  10deg, stroke: 0.14em),
  node((20*S, 3.0*S), [#text(size: 1.0em)[-1]], fill: none, stroke: none),

  for x in range(22, 32) {
    for y in range(4, 7) {
      if (x - 22 in I) {
        c = red
      } else {
        c = orange
      }
      tri((x*S, y*S), c)
    }
  },
  edge((21.5*S,3*S), (21.5*S,7*S), "-", bend: -10deg, stroke: 0.14em),
  edge((31.5*S,3*S), (31.5*S,7*S), "-", bend:  10deg, stroke: 0.14em),
)

部分集合 $cal(I), cal(J)$ の選び方を総当たりで探すのは現実的ではありません。そこで, 枢軸行列 $U:=A(cal(I), cal(J))$ の体積 $|det U|$ を最大化する* 最大体積原理 (maximal volume principle; maxvol)* にしたがってヒューリスティックに枢軸を選ぶ方法を用います。厳密な誤差ノルムの評価については例えば参考文献 @goreinov2011tyrtyshnikov @savostyanov2014savostyanov
を参照してください。直観的には, $|det U|$ が小さいとき, $cal(I)$ の行や $cal(J)$ の列のあいだに強い線形従属があり, $U^(-1)$ のノルムが大きくなります。逆に $|det U|$ を大きくする選び方は, 枢軸となる行・列を互いに強く独立（直交に近い）に保つことに対応し, 少ない基底で情報を効率よく張る内挿につながります。主成分分析が分散の大きい方向を基底に選ぶのと同じ趣旨です。また, この近似では行列の $cal(I), cal(J)$ の添字, すなわち上の図表の #text(fill: navy, size: 1.1em)[$■$] 以外の要素に関しては完全にもとのデータを再現できます。画像圧縮の例を#text([@fig:mci-compression])に示します。

#figure(
  grid(
    columns: 3,
    gutter: 0pt,
    image("figures/mci_maxvol_image_with_selected_rows_cols.pdf", width: 100%),
    image("figures/mci_maxvol_image_reconstruction.pdf", width: 100%),
    image("figures/mci_maxvol_multiseed_frob_inf_color_detABS.pdf", width: 100%),
  ),
  caption: [行列交差内挿による画像圧縮 (左: 元画像と選択された行・列, 中央: 交差内挿による再構成, 右: ノルム誤差と体積の関係)],
  placement: top,
) <fig:mci-compression>

これを多次元配列に拡張してみましょう。まず最初に思い浮かぶのが特異値分解による近似と同様に, 多次元配列 $A(i_1, i_2, dots.c, i_N)$ を行列 $A(i_1, i_2 times.o dots.c times.o i_N) = A_1(bb(I)_1, bb(J)_2)$ に変形し, 交差内挿をして, 
$
  A(i_1, i_2, dots.c, i_N)
  &approx A_1(bb(I)_1, cal(J)_2) A_1(cal(I)_1, cal(J)_2)^(-1) A_1(cal(I)_1, bb(J)_2)
  \
  &=:
  T_1 (bb(I)_1, cal(J)_2) P_1^(-1) (cal(J)_2, cal(I)_1) A_1(cal(I)_1, bb(J)_2)
$
とします。ここで, $i_2$ の添字を $bb(J)_2$ から $cal(I)_1$ に移動するような変形をし, $bb(I)_2 = cal(I)_1 times.o {i_2}$, $bb(J)_3 = {i_3} times.o {i_4} times.o dots.c times.o {i_N}$ とします。つまり
$
  A_1 (cal(I)_1, bb(J)_2) = A_2 (bb(I)_2, bb(J)_3)
$
のように変形します。すると $A_2$ の交差内挿により
$
  A_2 (bb(I)_2, bb(J)_3)
  &approx
  T_2 (bb(I)_2, cal(J)_3) P_2^(-1) (cal(J)_3, cal(I)_2) A_2 (cal(I)_2, bb(J)_3)
$
近似できます。$A_k$ を $A_(k+1)$ へ変形し交差内挿を繰り返す再帰的に左端から右端へと繰り返していくことで, 多次元配列 $A(i_1, i_2, dots.c, i_N)$ のテンソルトレイン形式を構成できます。数式および図表表現は以下の通りです。
$
  &A(i_1, i_2, dots.c, i_N)
  \
  & approx
  T_1 ({i_1}, cal(J_2)) P_1^(-1) (cal(J_2), cal(I)_1) T_2 (cal(I)_1, {i_2}, cal(J)_3) P_2^(-1) (cal(J)_3, cal(I)_2) dots.c T_N (cal(I)_(N-1), {i_N})
  \
  &#diagram(
  node-stroke: .2em,
  node-fill: blue.lighten(80%),
  spacing: 1.5em,
  edge-stroke: .2em,
  node((-1,0), [$=$], radius: 1em, fill: none, stroke: 0em),
  node((0,0), [$T_1$], radius: 1em),
  edge((0,0), (1,0), [$cal(J)_2$], "-"),
  edge((0,0), "u", [$i_1$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  node((1,0), [$P_1^(-1)$], corner-radius: 0.5em),
  edge((1,0), (2,0), [$cal(I)_1$], "-"),
  node((2,0), [$T_2$], radius: 1em),
  edge((2,0), (3,0), [$cal(J)_3$], "-"),
  edge((2,0), "u", [$i_2$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  node((3,0), [$P_2^(-1)$], corner-radius: 0.5em),
  edge((3,0), (4,0), [$cal(I)_2$], "-"),
  node((4,0), [$dots.c$], radius: 1em, fill: none, stroke: 0em),
  edge((4,0), (5,0), [$cal(I)_(N-1)$], "-"),
  node((5,0), [$T_N$], radius: 1em),
  edge((5,0), "u", [$i_N$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
)
$
ここで上の図表の $cal(I)_k$ および $cal(J)_k$ は添字の集合であって, 先の節で導入した図表表現の記法とは異なることに注意してください。
$cal(I)_k$ と $cal(J)_k$ は以下の再帰構造を有します。
$
  cal(I)_k subset bb(I)_k = cal(I)_(k-1) times.o {i_k}
  \
  cal(J)_k subset bb(J)_k = {i_k} times.o cal(J)_(k+1)
  \
  bb(I)_1 = {i_1}\
  bb(J)_N = {i_N}
$
$N=4$, $d=3$, $r=3$ の具体例を以下の表に示します。ランクが $r=3=|cal(I)_k| = |cal(J)_(k)|$ となるように選ばれています。
#table(
    columns: (0.4fr, 1.2fr, 2.5fr, 1.9fr, 2.4fr, 2.0fr),
    align: left,
    table.header([$k$], [${i_k}$], [$bb(I)_k$], [$cal(I)_k$], [$bb(J)_k$], [$cal(J)_k$]),
    [1], [${1,2,3}$], [${i_1}$], [${1,2,3}$], [$-$], [$-$],
    [2], [${A, B, C}$],[${1,2,3} times.o {i_2}$], [${1A,2A,3B}$], [${i_2}times.o {a alpha,b beta, b gamma}$], [${C a alpha, A b beta, B b gamma}$],
    [3], [${a, b, c}$], [${1A,2A,3C} times.o {i_3}$], [${1A b,2A b,3C c}$], [${i_3} times.o {alpha, beta, gamma}$], [${a alpha, b beta, b gamma}$],
    [4], [${alpha, beta, gamma}$], [$-$], [$-$], [${i_4}$], [${alpha, beta, gamma}$],
)

実用的には, 適当な少数の添字の集合から始めて枢軸行列を選ぶときに段階的に添字の集合を取捨選択しながら, 左右の掃引を閾値以下になるまで繰り返すことになりますが, 特異値分解の場合とは異なり, 初期添字集合の用意の仕方, 掃引の回数, 最大体積原理のアルゴリズム, テンソル要素の並列評価などヒューリスティックな項目が多数あり, 構築すべき多次元配列の性質によって様々な工夫が必要になります。この構成方法の恩恵は先にも述べた通り, 最大体積原理に基づいてテンソル要素の一部を臨機応変に選択することで, 指数関数的に大きな多次元配列の要素を事前にすべて用意することなくテンソルトレイン形式で近似できることです。テンソル交差内挿に関してもIvan Oseledets の文献 @oseledets2010tyrtyshnikov が起源ですが, 最近の総説論文 @nunezfernandez2025waintal が最大体積原理の選択や実装なども含めて詳しく解説しています。また, 多次元データをいくつかの「断面」から外層しているとも解釈できて, @eq:cut-hdmr で示した多次元ポテンシャルの切断高次元模型表現との共通点も見出せそうです。

#quote(block:true,
[*余談: 2電子積分の恒等分解 (resolution of the identity; RI) 近似と行列交差内挿の関係*\
@eq:second-quantized-hamiltonian に示したように量子化学計算には二電子積分という4次元配列のデータが頻出します。このデータを準備するには $cal(O)(N^4)$ の計算量がかかりますから, 平均場近似計算の計算量が $cal(O)(N^3)$ 程度であっても, この二電子積分の準備の方がボトルネックになってしまいます。恒等分解近似または密度フィッテング (density fitting) と呼ばれるアプローチにより二電子積分を以下のように記述します。
$
 braket(i j, k l) approx sum_(K, L) braket(i j, K) V_(K L)^(-1) braket(L, k l)
$
ここで $K,L$ は補助基底と呼ばれます。もし, $K,L$ の大きさが他の原子基底と同程度であれば, この近似は $cal(O)(N^3)$ に削減されます。通常は原子基底ごとに事前にフィッテングされた補助基底を用いますが, 行列交差内挿 (この文脈では特に半正定値行列であるため, 枢軸コレスキー (pivoted Cholesky) 分解 @aquilante2007bondopedersen @pedersen2009lindh @harbrecht2012schneider)
を用いて構築してもよいわけです。
]
)

=== 交互最小二乗法による構築 <sec:als>
テンソルネットワークを, 事前に用意した学習データ集合から構築する方法として, *交互最小二乗 (alternating least squares; ALS) 法*があります。この方法も交差内装と同様に, すべてのテンソル要素を用意しなくても構築できます。(すべての要素を用意していても大丈夫です。) まず, 通常の最小二乗法から考えてみましょう。通常の最小二乗法は学習データ
$cal(D) = { (bold(x)_n, y_n) | bold(x)_n in bb(R)^M, y_n in bb(R), n = 1, dots, N }$
が与えられたとき, 以下のような最小二乗誤差関数を最小化するパラメータ $hat(bold(w)) in bb(R)^(M)$ を求めます。
$
  E(hat(bold(w))) = sum_(n=1)^N |y_n - hat(bold(w)) dot.c bold(x)_n|^2
  = (Y - X hat(bold(w)))^top (Y - X hat(bold(w)))
  \
  X = mat(delim: "[",
    bold(x)_1, bold(x)_2, dots.c, bold(x)_N
  )^top in bb(R)^(N times M),
  space
  Y = mat(delim: "[",
    y_1, y_2, dots.c, y_N
  )^top in bb(R)^(N times 1),
$
二次関数の最小化は凸最適化問題であり, 解析的に解くことができます。
$
  nabla_(hat(bold(w))) E(hat(bold(w))) = 0
  <=>
  -2X^top Y + 2 X^top X hat(bold(w)) = 0
  <=>
  X^top X hat(bold(w)) = X^top Y
$
このとき, 最適な $hat(bold(w))$ は以下のように求められます。
$
  hat(bold(w)) = (X^top X)^(-1) X^top Y
$
ここで $X^plus := (X^top X)^(-1) X^top$ は $X$ の*ムーア・ペンローズ (Moore-Penrose) の擬逆行列 (pseudo-inverse matrix)* です。#footnote([逆行列 $(X^top X)^(-1)$ を明示的に求めて行列積を計算すると数値的に不安定になることがあるので, 通常は $A=X^top X, bold(b)=X^top Y$ として線形方程式 $A hat(bold(w))=bold(b)$ を共役勾配 (conjugate gradient; CG) 法などの反復法で解きます。])

交互最小二乗法は以下のような問題を考えます。入力添字 $bold(I)_n$ と出力データ $y_n$ の組 $cal(D) = {(bold(I)_n, y_n)_(n=1)^N}$ が学習データとして与えられているとします。このとき, 以下のような最小二乗誤差関数を最小化するテンソルトレイン $hat(A)$ を求めます。
$
  E(hat(A)) = sum_(n=1)^N |y_n - hat(A)(bold(I)_n)|^2
$
ここでテンソルトレインの添字 $bold(I)_n$ の評価値は
$
  hat(A)(bold(I)_n) = sum_(alpha_1, dots, alpha_(d-1)) G_1 (1, i_1^((n)), alpha_1) G_2 (alpha_1, i_2^((n)), alpha_2) dots.c G_d (alpha_(d-1), i_d^((n)), 1)
$
と書けます。ここで $G_k (alpha_(k-1), i_k, alpha_k)$ を残して, 他の左右部分を以下のように縮約を取ります。
$
  L_k (i_1, i_2, dots.c, i_(k-1), alpha_(k-1)) &:= sum_(alpha_1, dots, alpha_(k-1)) G_1 (1, i_1^((n)), alpha_1) dots.c G_(k-1) (alpha_(k-2), i_(k-1)^((n)), alpha_(k-1))
  \
  R_k (alpha_k, i_(k+1), i_(k+2), dots.c, i_d) &:= sum_(alpha_(k+1), dots, alpha_d) G_(k+1) (alpha_k, i_(k+1)^((n)), alpha_(k+1)) dots.c G_d (alpha_(d-1), i_d^((n)), 1)
$
さらに
$
  G_k (alpha_(k-1), i_k^((n)), alpha_k) =: w_k (alpha_(k-1) times.o alpha_k; i_k^((n)))
$
$
  x_k (bold(I)_n \\ {i_k^((n))}, alpha_(k-1) times.o alpha_k)
  :=  L_k (i_1^((n)), dots.c, i_(k-1)^((n)), alpha_(k-1)) R_k (alpha_k, i_(k+1)^((n)), dots.c, i_d^((n)))
$
とおけば, テンソルトレインの添字 $bold(I)_n$ の評価値は
$
  hat(A)(bold(I)_n) = sum_(alpha_(k-1), alpha_k)
  w_k (alpha_(k-1) times.o alpha_k; i_k^((n))) x_k (bold(I)_n \\ {i_k^((n))}, alpha_(k-1) times.o alpha_k)
$
と書けます。いま, 学習データのうち $k$ 番目の添字が $i_k$ になるような部分集合を $cal(D)_(i_k)$ として以下のように定義します。
$
  cal(D) = union_(i_k =1)^(d_k) cal(D)_(i_k)
  \
  cal(D)_(i_k) = { (bold(I)_n, y_n^(i_k)) | i_k^((n)) = i_k }
$
ここで, $k$ 番目以外のコアテンソル ${G_l}_{l != k}$ をすべて定数として固定すると, $w_k (alpha_(k-1) times.o alpha_k; i_k)$ (すなわち $G_k (alpha_(k-1), i_k, alpha_k)$) の最適化問題は以下の二乗和誤差関数
$
  sum_((bold(I)_n, y_n^(i_k)) in cal(D)_(i_k)) abs(y_n^(i_k) - w_k (alpha_(k-1) times.o alpha_k; i_k^((n))) x_k (bold(I)_n \\ {i_k^((n))}, alpha_(k-1) times.o alpha_k))^2
$
を最小化する問題になります。$w_k$ の解析解は擬似逆行列を用いて
$
  w_k = (X_k^top X_k)^(-1) X_k^top Y_k
$
と書けます。ここで
$
  X_k = [X_k (bold(I)_n \\ {i_k^((n))}, alpha_(k-1) times.o alpha_k)]_(n =1)^(|cal(D)_(i_k)|)
  \
  Y_k = [y_n^(i_k)]_(n =1)^(|cal(D)_(i_k)|)
$
としました。

さて, 計算量について考えてみましょう。いま, $alpha_(k-1) times.o alpha_k$ のとりうる範囲は $r_(k-1) r_k$ ですから, $X_k$ の大きさは $|cal(D)_(i_k)| times r_(k-1) r_k$ です。したがって行列--ベクトル積 $X_k^top Y_k$ の計算量は $cal(O)(|cal(D)_(i_k)| r_(k-1) r_k)$ , 行列--行列積 $X_k^top X_k$ の計算量は $cal(O)(r_(k-1)^2 r_k^2 |cal(D)_(i_k)|)$ です。さらに逆行列 $(X_k^top X_k)^(-1)$ の計算量は $cal(O)(r_(k-1)^3 r_k^3)$ です。この効率化を考えます。まず, $X_k^top X_k$ の評価について再考します。
$
X_k^top X_k = sum_(I_n \\ {i_k^((n))}) {
&L_k^prime (i_1^((n)), dots.c, i_(k-1)^((n)), alpha_(k-1)^prime) R_k^prime (alpha_k^prime, i_(k+1)^((n)), dots.c, i_d^((n)))
\
&L_k (i_1^((n)), dots.c, i_(k-1)^((n)), alpha_(k-1)) R_k (alpha_k, i_(k+1)^((n)), dots.c, i_d^((n)))
}
$
いま, @eq:tt-svd のような特異値分解で左右のテンソルトレインが以下の直交条件を満たしていたとします。#footnote([QR分解でも同じことができます。])
$
sum_(alpha_(j-1)) sum_(i_j) G_j (alpha_(j-1), i_j, alpha_j^prime) G_j (alpha_(j-1), i_j, alpha_(j)) = delta_(alpha_j^prime alpha_j) quad "for" j < k
\
sum_(alpha_(j)) sum_(i_j) G_j (alpha_(j-1), i_j, alpha_j^prime) G_j (alpha_(j-1), i_j, alpha_(j)) = delta_(alpha_(j-1)^prime alpha_(j-1)) quad "for" j > k
$
このとき, 学習データ数が偏りなく十分あり $I_n \\ {i_k^((n))}$ の添字集合を単にすべての ${i_j}_(j != k)$ の組み合わせとして置換すれば, 
$
X_k^top X_k approx sum_(i_1, dots.c, i_(k-1), i_(k+1), dots.c, i_d) {
 product_(j != k) G_j^prime (alpha_(j-1)^prime, i_j, alpha_j^prime) G_j (alpha_(j-1), i_j, alpha_j)
}
= product_(j != k) delta_(alpha_j^prime alpha_j)
$
のように単位行列に近似できます。したがって, $X_k^top X_k$ の逆行列は $cal(O)(1)$ で評価できます。すると
$
  W_k approx X_k^top Y_k
$
となり, 計算量は $cal(O)(|cal(D)_(i_k)| r_(k-1) r_k)$ に削減されます。もしこの近似を用いない場合でも
$
  X_k^top X_k W_k = X_k^top Y_k
$
を反復法で解くことでも計算量を抑えられます。例えば, 作用素 $X_k^top X_k$ の $W_k$ への $m$ 回の作用は $cal(O) (m |cal(D)_(i_k)| r_(k-1) r_k)$ ですから, $m$ を少なくとれるような問題であれば愚直な方法よりも効率的です。

このようにして一度ある $k$ に対してコアテンソル $G_k$ を更新したら, 次に $k+1$ に進み, 同様の手続きを繰り返します。そして, $k=d$ まで進んだら, また $k->k-1->dots->1$ と逆方向に進みます。その際にQR分解や特異値分解を用いて直交条件を保ちながら進めば, 先ほどの近似も有効に働きます。この操作を*掃引 (sweeping)*と呼びます。掃引回数を $N_"sweep"$ とすれば, 全体の計算量は $cal(O)(N_"sweep" (|cal(D)| r^2 + d r^3))$ となります。ここで $d r^3$ は $G_k$ をQR分解により直交条件を保ちながら更新する計算量に対応します。交互最小二乗法は#text([@sec:dmrg])で説明する密度行列繰り込み群と目的関数は違いますが, 最適化の共通点も多いです。この構築方法を部分的に用いた応用例を#text([@sec:nnmpo])で紹介します。

=== リーマン多様体上の最適化による構築 <sec:riemannian-tt-optimisation>
本節は#text([@sec:tdvp])で説明する射影演算子と@eq:sum-of-mpo で示すようなテンソルトレインの和に関する知識が必要になるのであとで読むことを推奨します。NovikovとOseledetsらにより提案されたリーマン多様体上の最適化によるテンソルトレインの構築方法を紹介します。@novikov2017oseledets

特徴量 $bold(x)^((n))$ と出力 $y^((n))$ の組がデータ集合として
$
cal(D) = { (bold(x)^((n)), y^((n))) | bold(x)^((n)) in bb(R)^N, y^((n)) in bb(R), n = 1, dots,|cal(D)| }
$
と与えられたとき, 損失関数
$
  cal(L) = sum_(n=1)^(|cal(D)|) 1/2|| bold(Phi)(bold(x)^((n))) bold(W) - y^((n)) ||^2
$
を最小化するようなランク $r$ のテンソルトレイン
$
  bold(W) = W_1^(rho_1) W_2^(rho_2) dots.c W_N^(rho_N)
$
を求めます。ここで $bold(Phi): RR^N -> RR^(d^N)$ はテンソル積で与えられる関数です。
$
  bold(Phi)_(rho_1 rho_2 dots.c rho_f)(bold(x)^((n))) = {phi.alt_(rho_1)(x_1^((n)))} times.o {phi.alt_(rho_2)(x_2^((n)))} times.o dots times.o {phi.alt_(rho_f)(x_f^((n)))}
$
ここで, $phi.alt_(rho_i)(x_i^((n))):RR->RR^d$ は適当な関数で例えば#text([@sec:als])のような離散化添字を考えるならば, 
$
  phi.alt_(rho_i)(x_i^((n))) = mat(delim: "[", delta(x_i^((n))-1); delta(x_i^((n))-2); dots.v; delta(x_i^((n))-d)) 
$
のように $x_i in NN$ 番目の添字を1にしたようなワンホットベクトルでもよいですし, 多項式のように
$
  phi.alt_(rho_i)(x_i^((n))) = mat(delim: "[", 1; x_i^((n)); (x_i^((n)))^2; dots.c; (x_i^((n)))^(d-1)) in RR^(d)
$ 
としてもよいです。すると, これらのテンソル積は $bold(Phi)(bold(x)^((n))) in RR^(d^N)$ となります。ここで損失勾配は
$
  (partial cal(L)) / (partial bold(W)) = sum_(n=1)^(|cal(D)|) (bold(Phi)(bold(x)^((n))) bold(W) - y^((n))) bold(Phi)(bold(x)^((n))) = sum_(n=1)^(|cal(D)|) c_n bold(Phi)(bold(x)^((n)))
$
となります。ここで, 右辺の前半の項 $bold(Phi)(bold(x)^((n))) bold(W) - y^((n))$ はスカラー量ですから, $c_n$ とおきました。すると右辺はCP分解の形で表せます (#text([@sec:cpd])参照)。
このCP分解は $|cal(D)|$ 個のランク1のテンソルトレインの和ですから, #text([@sec:svd-qr-mpo])で説明するような方法でランク $|cal(D)|$ のテンソルトレインに表現しなおせます。
$
(partial cal(L)) / (partial bold(W)) &= 
  mat(delim: "[",
    c_1 phi.alt_(rho_1)^((1)),
    c_2 phi.alt_(rho_1)^((2)),
    dots.c,
    c_(|cal(D)|) phi.alt_(rho_1)^((|cal(D)|)),
  )
  mat(delim: "[",
    phi.alt_(rho_2)^((1)), 0, dots.c, 0;
    0, phi.alt_(rho_2)^((2)), dots.down, dots.v;
    dots.v, dots.down, dots.down, 0;
    0, dots.c, 0, phi.alt_(rho_2)^((|cal(D)|));
  )
  dots.c
  mat(delim: "[",
    phi.alt_(rho_N)^((1));
    phi.alt_(rho_N)^((2));
    dots.v;
    phi.alt_(rho_N)^((|cal(D)|));
  )\
  &=: C_1^(rho_1) C_2^(rho_2) dots.c C_N^(rho_N)
$ <eq:tt-grad-cpd>
ここで $phi.alt_(rho_i)^((n)) =: phi.alt_(rho_i)(x_i^((n)))$ です。愚直にステップ幅 $eta$ で勾配降下法を行うと
$
  bold(W) <- bold(W) - eta (partial cal(L)) / (partial bold(W))
$
となりますが, テンソルネットワークにはゲージ自由度があるのでこのままでは不安定になりやすいです。(#text([@sec:nnmpo])参照)
また, $bold(W)-eta (partial cal(L)) / (partial bold(W))$ の結合次元は $|cal(D)| + r$ に達してしまい #text([@sec:schmidt-decomposition])で説明するような特異値分解による圧縮するために左右正準系にするには $cal(O)(N(|cal(D)|+r)^3)$ の計算量がかかり非現実的です。そこで, @eq:tt-grad-cpd を@eq:projection-operator-tensor-train の射影演算子 $hat(cal(P))_(T_bold(W) cal(M)_r)$ を用いてランク $r$ のテンソルトレインの多様体の $bold(W)$ における接空間に射影します。事前にテンソルトレイン $bold(W)$ を掃引して左右正準系 (#text([@sec:mps-schmidt])参照) にしておきます。
$
  bold(W) = A_1^(rho_1) dots.c A_(j-1)^(rho_(j-1)) Psi_j^(rho_j) B_(j+1)^(rho_(j+1)) dots.c B_N^(rho_N) = A_1^(rho_1) dots.c A_(j)^(rho_j) lambda_j B_(j+1)^(rho_(j+1)) dots.c B_N^(rho_N)
$
これをすべての $j$ について行い保存しておきます。すると, 
$
  &hat(cal(P))_(T_bold(W) cal(M)_r) [(partial cal(L)) / (partial bold(W))] 
  \
  &=
  (sum_(j=1)^(N) hat(cal(P))_L^[1:j-1] times.o hat(bb(1))_j times.o hat(cal(P))_R^[j+1:N]
  - sum_(j=1)^(N-1) hat(cal(P))_L^[1:j] times.o hat(cal(P))_R^[j+1:N])[(partial cal(L)) / (partial bold(W))]
  \
  &=
  sum_(j=1)^(N) A_1^(rho_1) dots.c A_(j-1)^(rho_(j-1)) 
  underbrace(tilde(C)_j^(rho_j), := sum_(rho_1, ..., rho_(j-1),\ rho_(j+1), ..., rho_N) (product_(i=1)^(j-1) A_i^(rho_i) C_i^(rho_i)) (product_(i=j+1)^(N) B_i^(rho_i) C_i^(rho_i)) C_(j)^(rho_j)
  )
  B_(j+1)^(rho_(j+1)) dots.c B_N^(rho_N)
  \
  &quad- sum_(j=1)^(N-1) A_1^(rho_1) dots.c A_(j)^(rho_j) 
  underbrace(tilde(Sigma)_j, := sum_(rho_1, rho_2, ..., rho_N) (product_(i=1)^(j) A_i^(rho_i) C_i^(rho_i)) (product_(i=j+1)^(N) B_i^(rho_i) C_i^(rho_i))
  )
  B_(j+1)^(rho_(j+1)) dots.c B_N^(rho_N)
  \
  &= 
  underbrace(
  mat(delim: "[",
    A_(1)^(rho_1)
    tilde(C)_1^(rho_1),
  )
  mat(delim: "[",
    bb(1), -tilde(Sigma)_1;
    0, bb(1)
  ),
  := tilde(W)_1^(rho_1)
  )
  underbrace(
  mat(delim: "[",
    A_(2)^(rho_2), tilde(C)_2^(rho_2);
    0, B_(2)^(rho_2);
  ) 
  mat(delim: "[",
    bb(1), -tilde(Sigma)_2;
    0, bb(1)
  ),
  := tilde(W)_2^(rho_2)
  )
  underbrace(
  mat(delim: "[",
    A_(3)^(rho_3), tilde(C)_3^(rho_3);
    0, B_(3)^(rho_3);
  ) 
  mat(delim: "[",
    bb(1), -tilde(Sigma)_3;
    0, bb(1)
  ),
  := tilde(W)_3^(rho_3)
  )
  dots.c
  underbrace(
  mat(delim: "[",
    tilde(C)_N^(rho_N);
    B_(N)^(rho_N);
  ),
  := tilde(W)_N^(rho_N)
  )
$
のような結合次元 $2r$ のテンソルトレイン $tilde(bold(W))$ になります。なお, 射影により $tilde(C)_j^(rho_j)$ や $tilde(Sigma)_j$ を評価する計算量は $cal(O)(N(|cal(D)|+r) r^2)$ です。これをステップ幅 $eta$ で勾配降下法を行うと
$
  bold(W) <- bold(W) - eta hat(cal(P))_(T_bold(W) cal(M)_r) [(partial cal(L)) / (partial bold(W))]
  = bold(W) - eta tilde(bold(W))
  \
  =
  mat(delim: "[",
    A_(1)^(rho_1)
    tilde(C)_1^(rho_1),
  )
  mat(delim: "[",
    bb(1), -tilde(Sigma)_1;
    0, bb(1)
  )
  mat(delim: "[",
    A_(2)^(rho_2), tilde(C)_2^(rho_2);
    0, B_(2)^(rho_2);
  ) 
  mat(delim: "[",
    bb(1), -tilde(Sigma)_2;
    0, bb(1)
  )
  dots.c
  mat(delim: "[",
    Psi_N^(rho_N) -eta tilde(C)_N^(rho_N);
    -eta B_(N)^(rho_N);
  )
$
のような結合次元 $2r$ のテンソルトレインになります。これをステップ毎に結合次元が $r$ となるように特異値分解で切り捨てれば, 結合次元が $r$ のテンソルトレインの多様体上で最適化を行うことができます。


=== 多重積分への応用
情報科学分野におけるテンソルトレインの最もよく知られた応用例は多重積分の効率化です。以下の多重積分を考えてみましょう。
$
  integral_(cal(D)) "d" x_1 "d" x_2 dots.c "d" x_N f(x_1, x_2, dots.c, x_N)
$
ここで, $cal(D) subset bb(R)^N$ は積分領域です。この積分をテンソルトレイン形式で効率よく評価する方法を考えてみましょう。いま, 仮に関数 $f(x_1, x_2, dots.c, x_N)$ が数値積分に必要なグリッドを脚とするテンソルトレインとして記述できていたと仮定しましょう。すなわち
$
  f(i_1, i_2, dots.c, i_N) = sum_(alpha_0,alpha_1,dots.c,alpha_N) G_1 (alpha_0, i_1, alpha_1) G_2 (alpha_1, i_2, alpha_2) dots.c G_N (alpha_N, i_N, alpha_N)
$
とします。さらに, グリッド $i_k$ の体積要素を $w_k (i_k)$ とすれば, 積分は
$
  sum_(i_1, i_2, dots.c, i_N) f(i_1, i_2, dots.c, i_N) w_1 (i_1) w_2 (i_2) dots.c w_N (i_N)
$
の形で離散化されます。この計算量は $i_k=1,2,dots,d$ の反復計算をすべての $k$ について行うことになりますから $cal(O)(d^N)$ で指数関数的に増大します。ですから, 多重積分を近似的に扱う場面ではモンテカルロ積分で代用されることが多いです。テンソルトレイン形式はこの場面において効率化を実現します。離散化された多重積分の式にテンソルトレインを代入すれば
$
  sum_(i_1, i_2, dots.c, i_N \ alpha_0,alpha_1,dots.c,alpha_N) G_1 (alpha_0, i_1, alpha_1) G_2 (alpha_1, i_2, alpha_2) dots.c G_N (alpha_N, i_N, alpha_N) w_1(i_1) dots.c w_N (i_N)
$
となります。すべての $k$ について
$
  sum_(i_k) G_k (alpha_k, i_k, alpha_(k+1)) w_k (i_k) =: H_k (alpha_k, alpha_(k+1))
$
と縮約する計算量は $cal(O)(N d r^2)$ です。ここで, $alpha_k = 1,2,dots,r$ としました。すると多重積分の離散化は
$
  sum_(alpha_0,alpha_1,dots.c,alpha_N) H_1 (alpha_0, alpha_1) H_2 (alpha_1, alpha_2) dots.c H_N (alpha_N-1, alpha_N)
$
の形で記述できます。左から順番に行列--行列積を評価する計算量は $cal(O)(N r^3)$ ですから, 多重積分の計算量は $cal(O)(N (r^3 + d r^2))$ となり, ランク $r$ が定数に抑えられるように被積分関数を再現できれば多重積分を線形の計算量で評価できます。この本質が量子多体計算にも応用されていきます。


#quote(block:true,
[*余談: テンソルトレインからの多項式時間サンプリング*\
テンソルトレイン形式が多重積分を効率よく評価できることから, 多次元の分布関数をテンソルトレイン形式で近似することで, 多項式時間でサンプリングを行うことができます。例えば, 参考文献 @han2018zhang では手書き文字の画像データの生成模型をテンソルトレイン形式で構築しています。基本的な発想はベイズの定理 $p(x,y) = p(x|y) p(y)$ と左右正準系 (#text([@sec:mps-schmidt])参照) のゲージの直交条件を利用することです。多次元の分布関数 $p(sigma_1, sigma_2, dots.c, sigma_N)$ がテンソルトレインで表されているとします。このとき, $p(sigma_1)$ は $sigma_2, sigma_3, dots.c, sigma_N$ について周辺化した分布関数です。テンソルトレインが左端の $sigma_1$ に直交中心をもつとき, $sigma_2, sigma_3, dots.c, sigma_N$ について周辺化すると直交関係@eq:ortho-condition より, $p(sigma_1) = tr((Psi_1^sigma_1)^dagger Psi_1^sigma_1)$ のような形で表現できます。一変数分布関数からのサンプリングは一様乱数からのサンプリングと同じように容易に行えます。次に, $p(sigma_1, sigma_2) = p(sigma_2|sigma_1) p(sigma_1)$ からのサンプリングを実行します。ある $sigma_1^prime$ に対して, $p(sigma_2|sigma_1^prime)$ はふたたび直交条件を利用して, $tr((B_2^sigma_2)^dagger (Psi_1^(sigma_1^prime))^dagger Psi_1^(sigma_1^prime) B_2^(sigma_2))$ のような形で表現できます。この一変数分布関数からのサンプリングもまた一様乱数からのサンプリングと同じように容易に行えます。以降これを右端まで繰り返せば, 多項式時間で $(sigma_1^prime, sigma_2^prime, dots.c, sigma_N^prime) tilde p(sigma_1, sigma_2, dots.c, sigma_N)$ を用意できます。これにより混合ガウス模型に頼らずとも, より複雑な分布関数を解析的にサンプリングできる形で模型化できるようになります。さらに化学系においては, 
$exp(-beta E(bold(R)))$ をテンソルトレインで近似できれば有限温度の構造を生成できるようになりますし, 自由エネルギー 
$F =  integral "d" bold(R) exp(-beta E(bold(R)))$ 
も推定できるようになります。また $Psi(bold(R))$ をテンソルトレイン形式で表現できれば, 波動関数の分布関数から臨機応変に構造点をサンプリングできるようになります。すると, テンソルトレインポテンシャルを機械学習で構築する方法と組み合わせて, 波動関数が到達しうる周辺領域のみポテンシャル面の値を評価するいわゆるon-the-flyシミュレーション @richings2018habershon @vacher2016robb も可能になります。
]
)

