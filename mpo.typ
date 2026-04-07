#import "macro.typ": substack
#import "@preview/fletcher:0.5.8" as fletcher: diagram, node, edge
#import "@preview/physica:0.9.7": ket, bra, braket

#show quote.where(block: true): block.with(stroke: (left:2pt + gray, rest: none))

#let Ashape = fletcher.shapes.chevron.with(dir: right, fit: 0.2)
#let Bshape = fletcher.shapes.chevron.with(dir: left, fit: 0.2)
#let Lshape = fletcher.shapes.diamond.with(fit: 0.1)

== 行列積演算子 <sec:mpo>
量子力学で現れる大抵の演算子は一体の演算子の*積の和 (sum of products; SOP)* の形式で記述されます。一体の演算子とは, 例えば, 位置演算子 $hat(Q)$, 第二量子化演算子 $hat(a)$ そして恒等演算子 $hat(bb(1))$ などです。例として, 4スピンからなる横磁場イジング模型のハミルトニアン
$
  hat(H) = sum_(i<j)^(4) -J_(i j) hat(sigma)_i^z hat(sigma)_j^z -h sum_(i=1)^(4) hat(sigma)_i^x
$ <eq:heisenberg-hamiltonian>
の期待値を行列積状態に対して計算することを考えてみましょう。積の演算子 $hat(o)_1 times.o hat(o)_2 times.o dots.c times.o hat(o)_N$ の期待値は@eq:mps-expectation-value に示したような縮約で評価できますから, 
$
  braket(Psi, hat(H), Psi) = sum_(i<j)^(4) -J_(i j) braket(Psi, hat(sigma)_i^z hat(sigma)_j^z, Psi) -h sum_(i=1)^(4) braket(Psi, hat(sigma)_i^x, Psi) 
$
のように $binom(4, 2) + 4 = 10$ つの期待値の和を評価してもよいです。さて, @eq:heisenberg-hamiltonian を次のように変形してみましょう。
$
  hat(H) 
  &= 
  (hat(bb(1)))(-h hat(sigma)_3^x-h hat(sigma)_4^x - J_(3 4) hat(sigma)_3^z hat(sigma)_4^z)
  \
  &+
  (hat(sigma)_1^z)(-J_(1 3) hat(sigma)_3^z - J_(1 4) hat(sigma)_4^z)
  \
  &+
  (hat(sigma)_2^z)(-J_(2 3) hat(sigma)_3^z - J_(2 4) hat(sigma)_4^z)
  \
  &+
  (-h hat(sigma)_1^x -h hat(sigma)_2^x-J_(1 2)hat(sigma)_1^z hat(sigma)_2^z)(hat(bb(1)))
$ <eq:heisenberg-hamiltonian-factorized>
すると, いくつかの演算子の対して, 共通する局所的な演算子を因数分解のようにして取り出すことができます。もし共通する演算子があるならば, その部分の縮約は使いまわせます。例えば, 第二項 $ (hat(sigma)_1^z)(-J_(1 3) hat(sigma)_3^z - J_(1 4) hat(sigma)_4^z)$ の評価を考えてみましょう。図表では次のような縮約になるはずです。
$
#block(
diagram(
  node-stroke: .2em,
  node-fill: green.lighten(80%),
  node-shape: fletcher.shapes.circle,
  spacing: 1.0em,
  edge-stroke: .2em,
  node((0,0), [$C$], radius: 1em),
  edge((0,0), (1,0), [$alpha_1$], "-", label-side: right),
  edge((0,0), "u", [$sigma_1$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
  node((1,0), [$C$], radius: 1em),
  edge((1,0), (2,0), [$alpha_2$], "-", label-side: right),
  edge((1,0), "u,u", [$sigma_2$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
  node((2,0), [$C$], radius: 1em),
  edge((2,0), (3,0), [$alpha_3$], "-", label-side: right),
  edge((2,0), "u", [$sigma_3$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
  node((3,0), [$C$], radius: 1em),
  edge((3,0), "u,u", [$sigma_4$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
  node((0,-1), [$hat(sigma)_1^z$], radius: 1em, fill: rgb(255, 100, 100)),
  node((-0.8,-1), [$-J_(1 3)$], fill: none, stroke: 0em),
  node((2,-1), [$hat(sigma)_3^z$], radius: 1em, fill: rgb(100, 255, 100)),
  node((0,-2), [$C^ast$], radius: 1em),
  edge((0,-2), (1,-2), [$alpha_1^prime$], "-"),
  edge((0,-2), "d", [$sigma_1^prime$], "-", label-pos: 50%, label-side: right, label-sep: 0em),
  node((1,-2), [$C^ast$], radius: 1em),
  edge((1,-2), (2,-2), [$alpha_2^prime$], "-"),
  node((2,-2), [$C^ast$], radius: 1em),
  edge((2,-2), (3,-2), [$alpha_3^prime$], "-"),
  edge((2,-2), "d", [$sigma_3^prime$], "-", label-pos: 50%, label-side: right, label-sep: 0em),
  node((3,-2), [$C^ast$], radius: 1em),
  
  node((5,0), [$C$], radius: 1em),
  edge((5,0), (6,0), [$alpha_1$], "-", label-side: right),
  edge((5,0), "u", [$sigma_1$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
  node((6,0), [$C$], radius: 1em),
  edge((6,0), (7,0), [$alpha_2$], "-", label-side: right),
  edge((6,0), "u,u", [$sigma_2$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
  node((7,0), [$C$], radius: 1em),
  edge((7,0), (8,0), [$alpha_3$], "-", label-side: right),
  edge((7,0), "u,u", [$sigma_3$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
  node((8,0), [$C$], radius: 1em),
  edge((8,0), "u", [$sigma_4$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
  node((5,-1), [$hat(sigma)_1^z$], radius: 1em, fill: rgb(255, 100, 100)),
  node((4.2,-1), [$-J_(1 4)$], fill: none, stroke: 0em),
  node((8,-1), [$hat(sigma)_4^z$], radius: 1em, fill: rgb(100, 100, 255)),
  node((5,-2), [$C^ast$], radius: 1em),
  edge((5,-2), (6,-2), [$alpha_1^prime$], "-"),
  edge((5,-2), "d", [$sigma_1^prime$], "-", label-pos: 50%, label-side: right, label-sep: 0em),
  node((6,-2), [$C^ast$], radius: 1em),
  edge((6,-2), (7,-2), [$alpha_2^prime$], "-"),
  node((7,-2), [$C^ast$], radius: 1em),
  edge((7,-2), (8,-2), [$alpha_3^prime$], "-"),
  node((8,-2), [$C^ast$], radius: 1em),
  edge((8,-2), "d", [$sigma_4^prime$], "-", label-pos: 50%, label-side: right, label-sep: 0em),

  node((-1,3), [$=$], radius: 1em, fill: none, stroke: 0em),
  node((0,4), [$C$], radius: 1em),
  edge((0,4), (1,4), [$alpha_1$], "-", label-side: right),
  edge((0,4), "u", [$sigma_1$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
  node((1,4), [$C$], radius: 1em),
  edge((1,4), (2,4), [$alpha_2$], "-", label-side: right),
  edge((1,4), "u,u", [$sigma_2$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
  node((0,3), [$hat(sigma)_1^z$], radius: 1em, fill: rgb(255, 100, 100)),
  node((0,2), [$C^ast$], radius: 1em),
  edge((0,2), (1,2), [$alpha_1^prime$], "-"),
  edge((0,2), "d", [$sigma_1^prime$], "-", label-pos: 50%, label-side: right, label-sep: 0em),
  node((1,2), [$C^ast$], radius: 1em),
  edge((1,2), (2,2), [$alpha_2^prime$], "-"),

  edge((2.4,1.5), (2.4,4.5), "-", bend: -5deg, stroke: 0.18em),
  edge((9.4,1.5), (9.4,4.5), "-", bend:  5deg, stroke: 0.18em),
  
  node((3.1,3), [$-J_(1 3)$], fill: none, stroke: 0em),
  node((4,3), [$hat(sigma)_3^z$], radius: 1em, fill: rgb(100, 255, 100)),
  edge((3.1,2), (4,2), [$alpha_2^prime$], "-"),
  node((4,2), [$C^ast$], radius: 1em),
  edge((4,2), (5,2), [$alpha_3^prime$], "-"),
  edge((4,2), "d", [$sigma_3^prime$], "-", label-pos: 50%, label-side: right, label-sep: 0em),
  node((5,2), [$C^ast$], radius: 1em),
  edge((3.1,4), (4,4), [$alpha_2$], "-", label-side: right),
  node((4,4), [$C$], radius: 1em),
  edge((4,4), (5,4), [$alpha_3$], "-", label-side: right),
  edge((4,4), "u", [$sigma_3$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
  node((5,4), [$C$], radius: 1em),
  edge((5,4), "u,u", [$sigma_4$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
  node((6.1,3), [$-J_(1 4)$], fill: none, stroke: 0em),
  edge((6.1,2), (7,2), [$alpha_2^prime$], "-"),
  node((7,2), [$C^ast$], radius: 1em),
  edge((7,2), (8,2), [$alpha_3^prime$], "-"),
  node((8,2), [$C^ast$], radius: 1em),
  edge((8,2), "d", [$sigma_4^prime$], "-", label-pos: 50%, label-side: right, label-sep: 0em),
  node((8,3), [$hat(sigma)_4^z$], radius: 1em, fill: rgb(100, 100, 255)),
  edge((6.1,4), (7,4), [$alpha_2$], "-", label-side: right),
  node((7,4), [$C$], radius: 1em),
  edge((7,4), (8,4), [$alpha_3$], "-", label-side: right),
  edge((7,4), "u,u", [$sigma_3$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
  node((8,4), [$C$], radius: 1em),
  edge((8,4), "u", [$sigma_4$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
)
)
$
ここで左側の部分は共通していますから, まず右側の $r_2 times r_2$ のテンソルの和を計算してから, 左側の $r_2 times r_2$ のテンソルとの内積を計算することで計算量を削減できます。他の項に関しても共通ブロックを括り出すことで計算量を削減できます。

しかしながら, これまでみてきたように量子多体系は多様です。ハミルトニアンごとにこのような最適な共通因子を見出して, 一から実装するのは現実的ではありませんし, GPUをはじめとする高速化に際して特段の苦労を要することになります。#footnote([例えば@eq:second-quantized-hamiltonian に示した電子状態の計算のみに興味がある場合など, 汎用性を犠牲にしても問題ない場合であれば, この方法の方が愚直で簡単でしょう。このような共通する演算子を補助演算子 (complementary operator) として扱う実装も昔は使われていました。@xiang1996xiang])

*行列積演算子 (matrix product operator; MPO)* は任意の演算子に対して, 行列積状態との積を効率よく実装したもので, 多体演算子の表現行列は次式で表現されます。
$
substack(O, sigma_1^prime sigma_2^prime dots.c sigma_N^prime, sigma_1 sigma_2 dots.c sigma_N) 
&=
sum_(beta_1=1)^(M_1) sum_(beta_2=1)^(M_2) dots.c sum_(beta_(N-1)=1)^(M_(N-1))
substack(W, sigma_1^prime, 1 beta_1, sigma_1)
substack(W, sigma_2^prime, beta_1 beta_2, sigma_2)
dots.c
substack(W, sigma_N^prime, beta_(N-1) 1, sigma_N)
\
&
=
#block(
diagram(
  node-stroke: .2em,
  node-fill: red.lighten(80%),
  node-shape: fletcher.shapes.rect,
  spacing: 1.3em,
  edge-stroke: .2em,
  node((0,0), [$W_1$], corner-radius: 0.5em),
  edge((0,0), (1,0), [$beta_1$], "-"),
  edge((0,0), "u", [$sigma_1^prime$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((0,0), "d", [$sigma_1$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  node((1,0), [$W_2$], corner-radius: 0.5em),
  edge((1,0), (2,0), [$beta_2$], "-"),
  edge((1,0), "u", [$sigma_2^prime$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((1,0), "d", [$sigma_2$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  node((2,0), [$W_3$], corner-radius: 0.5em),
  edge((2,0), (3,0), [$beta_3$], "-"),
  edge((2,0), "u", [$sigma_3^prime$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((2,0), "d", [$sigma_3$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  node((3,0), [$W_4$], corner-radius: 0.5em),
  edge((3,0), (4,0), [$beta_4$], "-"),
  edge((3,0), "u", [$sigma_4^prime$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((3,0), "d", [$sigma_4$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  node((4,0), [$W_5$], corner-radius: 0.5em),
  edge((4,0), "u", [$sigma_5^prime$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((4,0), "d", [$sigma_5$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
)
)
$ <eq:mpo>
ここで, 行列積状態のときと同じように, 仮装添字の取りうる範囲を $beta_i = 1, 2, dots, M_i$ として, $M_i$ は行列積演算子の結合次元とよびます。行列積演算子の期待値は次式で表現されます。
$
braket(Psi, hat(O), Psi) =
#block(
diagram(
  node-stroke: .2em,
  node-fill: green.lighten(80%),
  spacing: 1.5em,
  edge-stroke: .2em,
  node((0,0), [$C$], radius: 1em),
  edge((0,0), (1,0), [$alpha_1$], "-"),
  edge((0,0), "u", [$sigma_1$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
  node((1,0), [$C$], radius: 1em),
  edge((1,0), (2,0), [$alpha_2$], "-"),
  edge((1,0), "u", [$sigma_2$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
  node((2,0), [$C$], radius: 1em),
  edge((2,0), (3,0), [$alpha_3$], "-"),
  edge((2,0), "u", [$sigma_3$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
  node((3,0), [$C$], radius: 1em),
  edge((3,0), (4,0), [$alpha_4$], "-"),
  edge((3,0), "u", [$sigma_4$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
  node((4,0), [$C$], radius: 1em),
  edge((4,0), "u", [$sigma_5$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
  node((0,-1), [$W_1$], corner-radius: 0.5em, fill: red.lighten(80%)),
  edge((0,-1), "r", [$beta_1$], "-"),
  node((1,-1), [$W_2$], corner-radius: 0.5em, fill: red.lighten(80%)),
  edge((1,-1), "r", [$beta_2$], "-"),
  node((2,-1), [$W_3$], corner-radius: 0.5em, fill: red.lighten(80%)),
  edge((2,-1), "r", [$beta_3$], "-"),
  node((3,-1), [$W_4$], corner-radius: 0.5em, fill: red.lighten(80%)),
  edge((3,-1), "r", [$beta_4$], "-"),
  node((4,-1), [$W_5$], corner-radius: 0.5em, fill: red.lighten(80%)),
  node((0,-2), [$C^ast$], radius: 1em),
  edge((0,-2), (1,-2), [$alpha_1^prime$], "-"),
  edge((0,-2), "d", [$sigma_1^prime$], "-", label-pos: 50%, label-side: right, label-sep: 0em),
  node((1,-2), [$C^ast$], radius: 1em),
  edge((1,-2), (2,-2), [$alpha_2^prime$], "-"),
  edge((1,-2), "d", [$sigma_2^prime$], "-", label-pos: 50%, label-side: right, label-sep: 0em),
  node((2,-2), [$C^ast$], radius: 1em),
  edge((2,-2), (3,-2), [$alpha_3^prime$], "-"),
  edge((2,-2), "d", [$sigma_3^prime$], "-", label-pos: 50%, label-side: right, label-sep: 0em),
  node((3,-2), [$C^ast$], radius: 1em),
  edge((3,-2), (4,-2), [$alpha_4^prime$], "-"),
  edge((3,-2), "d", [$sigma_4^prime$], "-", label-pos: 50%, label-side: right, label-sep: 0em),
  node((4,-2), [$C^ast$], radius: 1em),
  edge((4,-2), "d", [$sigma_5^prime$], "-", label-pos: 50%, label-side: right, label-sep: 0em),
)
)
$ <eq:mps-mpo-expectation-value>
この縮約は左右端から順に縮約していけばよいので, 演算子ごとに特別な式変形は不要です。したがって, 何らかの方法で多体演算子を, 行列積演算子に変換できれば, 共通した実装を使い回すことができ, 高速化も実現しやすいです。問題は, 積和演算子をどのようにして行列積演算子に変換するかです。以下に二つの方法を紹介します。

=== 特異値分解/QR分解に基づく行列積演算子の構成 <sec:svd-qr-mpo>
積の和の演算子を行列積演算子に変換する方法を考えるまえに, 行列積演算子の和を一つの行列積演算子で表す方法を考えます。すなわち, 
$
substack(W, sigma_1^prime, 1 beta_1, sigma_1)
substack(W, sigma_2^prime, beta_1 beta_2, sigma_2)
dots.c
substack(W, sigma_N^prime, beta_(N-1) 1, sigma_N)
=
substack(V, sigma_1^prime, 1 v_1, sigma_1)
substack(V, sigma_2^prime, v_1 v_2, sigma_2)
dots.c
substack(V, sigma_N^prime, v_(N-1) 1, sigma_N)
+ 
substack(U, sigma_1^prime, 1 u_1, sigma_1)
substack(U, sigma_2^prime, u_1 u_2, sigma_2)
dots.c
substack(U, sigma_N^prime, u_(N-1) 1, sigma_N)
$
を考えてみます。$hat(W)_i = substack(W, sigma_i^prime, beta_(i-1) beta_i, sigma_i) in bb(C)^(M_(i-1) times d_i times d_i times M_i)$, $hat(V)_i = substack(V, sigma_i^prime, v_(i-1) v_i, sigma_i) in bb(C)^(M_(i-1)^V times d_i times d_i times M_i^V)$, $hat(U)_i = substack(U, sigma_i^prime, u_(i-1) u_i, sigma_i) in bb(C)^(M_(i-1)^U times d_i times d_i times M_i^U)$ として, 
$
  product_(i=1)^N hat(W)_i = product_(i=1)^N hat(V)_i + product_(i=1)^N hat(U)_i
$ <eq:sum-of-mpo>
と書き直せます。実は
$
  hat(W)_i = 
  cases(delim: "{",
    mat(delim: "[", hat(V)_1, hat(U)_1;) "for" i = 1,
    mat(delim: "[", hat(V)_i, 0; 0, hat(U)_(i);) "for" 2 <= i <= N-1,
    mat(delim: "[", hat(V)_N; hat(U)_N;) "for" i = N,
  )
$ <eq:sum-of-mpo-code-def>
とおくことで, @eq:sum-of-mpo が成り立ちます。ここで, $hat(W)_i$ の結合次元について考えてみましょう。$i=1$ のとき左端のランクは $M_0=1$ のままです。これは $mat(delim: "[", hat(V)_1, hat(U)_1;)$ の行方向のランクが1であることからきています。次に, $M_1$ について考えてみましょう。$mat(delim: "[", hat(V)_1, hat(U)_1;)$ の列方向のランクおよび, $mat(delim: "[", hat(V)_2, 0; 0, hat(U)_2;)$ の行方向のランクが $M_1^V + M_1^U$ であることから, $M_1 = M_1^V + M_1^U$ です。同様にして $2<=i<=N-1$ まで, $M_i = M_i^V + M_i^U$ です。$i=N$ のとき右端のランクは $M_N=1$ のままです。これは $mat(delim: "[", hat(V)_N; hat(U)_N;)$ の列方向のランクが1であることからきています。

@eq:sum-of-mpo-code-def の定義を見ると, その要素の大半はゼロ埋めされており, ゼロ成分の演算は冗長です。また, $hat(V)_i$ と $hat(U)_i$ にも何かしら共通因子があり, 実際には $M_i < M_i^V + M_i^U$ で表せるかもしれません。#text([@sec:tt-svd])や#text([@sec:mps-schmidt])で説明したように, 左右端から直交条件を満たすように前処理をしておけば, 局所的な直交中心の圧縮と大域的な圧縮が一致します。ですから, @eq:sum-of-mpo-code-def によって, 行列積演算子を構築したあとに, $"vec"(hat(W)_i) = W(beta_(i-1), sigma_i^prime times.o sigma_i, beta_i)$ とみなして行列積状態と同じように, 左右端からQR分解/LQ分解を行い, 正準系にすることで冗長なランクを削ぎ落とすことができます。ただし, 特異値分解により, 近似的な行列積演算子を得る場合には, 低ランク多様体の中で最適な近似を得ているのであって, エルミート行列の多様体の中で最適化していないため, 物理的に望ましい結果が得られない場合があります。

さて, 積の和の演算子を行列積演算子に変換する方法を考えてみます。@eq:mps-expectation-value と@eq:mps-mpo-expectation-value を見比べると違いは仮想添字 $beta_i$ の有無のみです。したがって, 直積で与えられるランク1の演算子 $hat(o)_1 times.o hat(o)_2 times.o dots.c times.o hat(o)_N$ は, 結合次元 $M=1$ の行列積演算子とみなせます。ですから, これまでの行列積演算子の和の取り扱いと同じような処理で一つの行列積演算子に変換できます。

例として, @eq:heisenberg-hamiltonian のハミルトニアンを行列積演算子に変換してみましょう。まず, 脚をもたないサイトは $hat(bb(1))$ で埋めます。例えば
$
  hat(sigma)_x^1 hat(sigma)_x^3 => hat(sigma)_x^1 times.o hat(bb(1))^2 times.o hat(sigma)_x^3 times.o hat(bb(1))^4
$
のように変換しておきます。このハミルトニアンは10個の項からなるので, @eq:sum-of-mpo-code-def に基づいて, $hat(W)_i$ を埋めていくと以下のような $M_i = 10 quad (1<i<4)$ の形に変換できます。#footnote([実際に $hat(W)_1hat(W)_2hat(W)_3hat(W)_4$ を計算して@eq:heisenberg-hamiltonian と一致することを確認してください。])
$
  hat(W)_1 &= mat(delim: "[", -h hat(sigma)_x^1, hat(bb(1)), hat(bb(1)), hat(bb(1)), -J_(1 2) hat(sigma)_z^1, -J_(1 3) hat(sigma)_z^1, -J_(1 4) hat(sigma)_z^1, hat(bb(1)), hat(bb(1)), hat(bb(1));),
  \
  hat(W)_2 &= mat(delim: "[", 
  hat(bb(1)), 0, 0, 0, 0, 0, 0, 0, 0, 0;
  0, -h hat(sigma)_x^2, 0, 0, 0, 0, 0, 0, 0, 0;
  0, 0, hat(bb(1)), 0, 0, 0, 0, 0, 0, 0;
  0, 0, 0, hat(bb(1)), 0, 0, 0, 0, 0, 0;
  0, 0, 0, 0, hat(sigma)_z^2, 0, 0, 0, 0, 0;
  0, 0, 0, 0, 0, hat(bb(1)), 0, 0, 0, 0;
  0, 0, 0, 0, 0, 0, hat(bb(1)), 0, 0, 0;
  0, 0, 0, 0, 0, 0, 0, -J_(2 3) hat(sigma)_z^2, 0, 0;
  0, 0, 0, 0, 0, 0, 0, 0, -J_(2 4) hat(sigma)_z^2, 0;
  0, 0, 0, 0, 0, 0, 0, 0, 0, hat(bb(1));
  ),
  \
  hat(W)_3 &= mat(delim: "[", 
  hat(bb(1)), 0, 0, 0, 0, 0, 0, 0, 0, 0;
  0, hat(bb(1)), 0, 0, 0, 0, 0, 0, 0, 0;
  0, 0, -h hat(sigma)_x^3, 0, 0, 0, 0, 0, 0, 0;
  0, 0, 0, hat(bb(1)), 0, 0, 0, 0, 0, 0;
  0, 0, 0, 0, 0, hat(bb(1)), 0, 0, 0, 0;
  0, 0, 0, 0, 0, 0, hat(bb(1)), 0, 0, 0;
  0, 0, 0, 0, 0, 0, 0, hat(sigma)_z^3, 0, 0;
  0, 0, 0, 0, 0, 0, 0, 0, hat(bb(1)), 0;
  0, 0, 0, 0, 0, 0, 0, 0, 0, -J_(3 4) hat(sigma)_z^3;
  ),
  \
  hat(W)_4 &= mat(delim: "[", 
  hat(bb(1)), hat(bb(1)), hat(bb(1)), -h hat(sigma)_x^4, hat(bb(1)), hat(bb(1)), hat(bb(1)), hat(bb(1)), hat(bb(1)), hat(sigma)_z^4;)^top
$ <eq:naive-mpo-construction-example>
この愚直な変換法では, 多数の0や共通する $hat(bb(1))$ などを含みますから, QR分解/LQ分解/特異値分解を左右端から順に実行することで冗長なランクを削ぎ落とし, 実は, このハミルトニアンの場合 $M_1 = M_3 = 3, M_2 = 4$ で正確に記述できます。量子多体計算において, 試行波動関数とハミルトニアンの積は反復法で何度も評価されるため, ハミルトニアンをコンパクトな形式に事前に変換しておくことで, 計算量を大幅に削減できます。

=== グラフ理論に基づく行列積演算子の構成 <sec:graph-mpo>
前節で説明したQR分解に基づく方式は, どんな形式の演算子に対してもテンソルトレイン形式で最適な形式を与え, 実装が素直という点で歴史的には長く用いられてきました。@hubig2017schollwock
しかしながら, 以下のような問題を抱えます。
- 特異値分解/QR分解により構築に際して数値誤差を含む。
- 演算子を構成する和の数が膨大なときに特異値分解/QR分解が律速になる。
- 時間依存演算子を考える際に, 時間ステップ毎に特異値分解/QR分解を行う必要がある。
- 演算子の疎性を最大限活かせない。

任 (Ren) らは, 二部グラフ (bipartite graph) 理論を用いて, 行列積演算子を記号的 (symbolic) に構築する方法を考案しました。@ren2020shuai
この方法はQR分解/LQ分解/特異値分解を用いず, @eq:heisenberg-hamiltonian-factorized のように, 最適な演算子の共通因子を記号的に括り出すことで, 上記の問題を回避できます。ここでは@eq:heisenberg-hamiltonian のハミルトニアンを例にして, 二部グラフ理論による行列積演算子の構成方法を説明します。まず結論から示すと, @eq:naive-mpo-construction-example は二部グラフ理論により次のようなコンパクトな形で表せます。
$
underbrace(mat(delim: "[", hat(bb(1)), hat(sigma)_z^1, hat(sigma)_x^1;), hat(W)_1)
underbrace(mat(delim: "[", hat(bb(1)), hat(sigma)_z^2, 0, -h hat(sigma)_x^2;
0, 0, hat(bb(1)), -J_(1 2) hat(sigma)_z^2;
0, 0, 0, -h hat(bb(1));
),
hat(W)_2)
underbrace(mat(delim: "[", -J_(3 4) hat(sigma)_z^3, -h hat(sigma)_x^3, hat(bb(1));
-J_(2 4) hat(bb(1)), -J_(2 3) hat(sigma)_z^3, 0;
-J_(1 4) hat(bb(1)), -J_(1 3) hat(sigma)_z^3, 0;
0, hat(bb(1)), 0;
),
hat(W)_3)
underbrace(mat(delim: "[", hat(sigma)_z^4; hat(bb(1)); -h hat(sigma)_x^4;), hat(W)_4)
$ <eq:optimal-mpo-construction-example>
この構築方法について順に説明します。

1. $hat(W)_1$ と $hat(W)_2 hat(W)_3 hat(W_4)$ の間の二部グラフを考えます。

二部グラフ $G=(U union V, E)$ は頂点集合 $U$ と $V$, 辺集合 $E subset U times V$ で与えられます。ここで@eq:heisenberg-hamiltonian-factorized のハミルトニアンを構成する演算子のうち, サイト1に作用する演算子を $U$ に, サイト2, 3, 4に作用する演算子を $V$ に割り当て, ハミルトニアンを構成するように辺で結びます。ここでは, 系数 $J_(i j), h$ については辺がその情報をもつと認識して, ここでは無視して大丈夫です。すると10項からなる演算子は以下のような10本の辺をもつ二部グラフを構成します。
$
  #block(
  diagram(
  node-stroke: .2em,
  node-fill: none,
  spacing: 0.4em,
  edge-stroke: .2em,
  node((0,0), [$hat(sigma)_x^1$], radius: 1.2em),
  node((0,-1), [$hat(sigma)_z^1$], radius: 1.2em),
  node((0,-2), [$hat(bb(1))$], radius: 1.2em),
  edge((0,0), (8, 0), "..", stroke: white.darken(30%)),
  node((8, 0), [$hat(bb(1))$], radius: 1.2em),
  edge((0,-1), (8, -1), "..", stroke: white.darken(30%)),
  node((8, -1), [$hat(sigma)_z^2$], radius: 1.2em),
  edge((0,-1), (8, -2), "..", stroke: white.darken(30%)),
  node((8, -2), [$hat(sigma)_z^3$], radius: 1.2em),
  edge((0,-1), (8, -3), "..", stroke: white.darken(30%)),
  node((8, -3), [$hat(sigma)_z^4$], radius: 1.2em),
  edge((0,-2), (8, -4), "..", stroke: white.darken(30%)),
  node((8, -4), [$hat(sigma)_x^2$], radius: 1.2em),
  edge((0,-2), (8, -5), "..", stroke: white.darken(30%)),
  node((8, -5), [$hat(sigma)_x^2$], radius: 1.2em),
  edge((0,-2), (8, -6), "..", stroke: white.darken(30%)),
  node((8, -6), [$hat(sigma)_x^3$], radius: 1.2em),
  edge((0,-2), (8, -7), "..", stroke: white.darken(30%)),
  node((8, -7), [$hat(sigma)_z^2 hat(sigma)_z^3$], radius: 1.2em),
  edge((0,-2), (8, -8), "..", stroke: white.darken(30%)),
  node((8, -8), [$hat(sigma)_z^2 hat(sigma)_z^4$], radius: 1.2em),
  edge((0,-2), (8, -9), "..", stroke: white.darken(30%)),
  node((8, -9), [$hat(sigma)_z^3 hat(sigma)_z^4$], radius: 1.2em),
  )
  )
$ <eq:bipartite-graph-example>
このグラフに対して, 最大マッチング $M subset.eq E$ を求めます。最大マッチングとは, どの頂点も $M$ の中で高々1本の辺にしか含まれないようなものです。#footnote([$U$ を男, $V$ を女とすると, $M$ は一夫一妻制の中で, マッチングの数が最大となるものと考えると理解しやすいかもしれません。そして, $M$ は一意ではありません。])
ホップクロフト--カープ (Hopcroft-Karp) アルゴリズム @hopcroft1973karp などによって, このグラフは3本のマッチングがとれて, 以下の黒字実線で示した辺によって構成されます。#footnote([Python言語なら, SciPyライブラリの`scipy.sparse.csgraph.maximum_bipartite_matching`やNetworkXライブラリの`networkx.algorithms.bipartite.matching.hopcroft_karp_matching`などで計算できます。])
最大マッチングが求まると, 同じ数の最小点被覆 (minimum vertex cover) が求まります。#footnote([`https://github.com/KenHino/PyMPO/blob/v0.1.8/src/lib.rs` にRust言語での実装をおきました。再帰計算を含むため, Python言語で実装すると, この箇所が律速になりやすいです。])
最小点被覆とは, グラフのすべての辺が少なくとも一方の端点を含むような点集合のうち, 要素数が最小のものです。このグラフに対して, 最小点被覆は以下のような三つの点 (グレーで塗りつぶした点) によって構成されます。
$
  #block(
  diagram(
  node-stroke: .2em,
  node-fill: none,
  spacing: 0.4em,
  edge-stroke: .2em,
  node((0,0), [$hat(sigma)_x^1$], radius: 1.2em, fill: white.darken(30%)),
  node((0,-1), [$hat(sigma)_z^1$], radius: 1.2em, fill: white.darken(30%)),
  node((0,-2), [$hat(bb(1))$], radius: 1.2em, fill: white.darken(30%)),
  edge((0,0), (8, 0), "-", stroke: black),
  node((8, 0), [$hat(bb(1))$], radius: 1.2em),
  edge((0,-1), (8, -1), "..", stroke: white.darken(30%)),
  node((8, -1), [$hat(sigma)_z^2$], radius: 1.2em),
  edge((0,-1), (8, -2), "-", stroke: black),
  node((8, -2), [$hat(sigma)_z^3$], radius: 1.2em),
  edge((0,-1), (8, -3), "..", stroke: white.darken(30%)),
  node((8, -3), [$hat(sigma)_z^4$], radius: 1.2em),
  edge((0,-2), (8, -4), "..", stroke: white.darken(30%)),
  node((8, -4), [$hat(sigma)_x^2$], radius: 1.2em),
  edge((0,-2), (8, -5), "..", stroke: white.darken(30%)),
  node((8, -5), [$hat(sigma)_x^2$], radius: 1.2em),
  edge((0,-2), (8, -6), "..", stroke: white.darken(30%)),
  node((8, -6), [$hat(sigma)_x^3$], radius: 1.2em),
  edge((0,-2), (8, -7), "-", stroke: black),
  node((8, -7), [$hat(sigma)_z^2 hat(sigma)_z^3$], radius: 1.2em),
  edge((0,-2), (8, -8), "..", stroke: white.darken(30%)),
  node((8, -8), [$hat(sigma)_z^2 hat(sigma)_z^4$], radius: 1.2em),
  edge((0,-2), (8, -9), "..", stroke: white.darken(30%)),
  node((8, -9), [$hat(sigma)_z^3 hat(sigma)_z^4$], radius: 1.2em),
  )
  )
$ <eq:bipartite-graph-example>
いま, 最小点被覆がすべて左側 ($U$) の点にあるため, すべての左側の演算子をそのまま $hat(W)_1$ の列として採用します。すなわち, @eq:naive-mpo-construction-example を
$
  underbrace(mat(delim: "[", hat(bb(1)), hat(sigma)_z^1, hat(sigma)_x^1;), hat(W)_1)
  underbrace(
  mat(delim: "[", 
  0, -h, -h, -h, 0,0,0, -J_(2 3), -J_(2 4), -J_(3 4);
  0, 0, 0,0, -J_(1 2), -J_(1 3), -J_(1 4), 0, 0, 0;
  -h, 0, 0, 0, 0, 0, 0, 0, 0, 0;
  )
  mat(delim: "[", 
  hat(bb(1)); 
  hat(sigma)_x^2; hat(sigma)_x^3; hat(sigma)_x^4; 
  hat(sigma)_z^2; hat(sigma)_z^3; hat(sigma)_z^4; 
  hat(sigma)_z^2 hat(sigma)_z^3; hat(sigma)_z^2 hat(sigma)_z^4; hat(sigma)_z^3 hat(sigma)_z^4
  ),
  hat(W)_2 hat(W)_3 hat(W)_4
  )
$ <eq:bipartite-W1-W234>
としました。

2. $hat(W)_1 hat(W)_2$ と $hat(W)_3 hat(W)_4$ の間の二部グラフを考えます。
$U$ をサイト1と2に作用する演算子, $V$ をサイト3と4に作用する演算子として, 先と同じように最大マッチング (黒実線) と最小点被覆 (グレーで塗りつぶした点) を求めます。
$
  #block(
  diagram(
  node-stroke: .2em,
  node-fill: none,
  spacing: 0.4em,
  edge-stroke: .2em,
  node((0,0), [$hat(sigma)_x^1$], radius: 1.2em),
  node((0,-1), [$hat(sigma)_z^1$], radius: 1.2em, fill: white.darken(30%)),
  node((0,-2), [$hat(bb(1))$], radius: 1.2em, fill: white.darken(30%)),
  node((0,-3), [$hat(sigma)_x^2$], radius: 1.2em),
  node((0,-4), [$hat(sigma)_z^1 hat(sigma)_z^2$], radius: 1.2em),
  node((0,-5), [$hat(sigma)_z^2$], radius: 1.2em, fill: white.darken(30%)),
  edge((0,0), (8, -2), "..", stroke: white.darken(30%)),
  edge((0,-1), (8, -1), "-", stroke: black),
  edge((0,-1), (8, -5), "..", stroke: white.darken(30%)),
  edge((0,-2), (8, 0), "..", stroke: white.darken(30%)),
  edge((0,-2), (8, -3), "..", stroke: white.darken(30%)),
  edge((0,-2), (8, -4), "-", stroke: black),
  edge((0,-3), (8, -2), "..", stroke: white.darken(30%)),
  edge((0,-4), (8, -2), "-", stroke: black),
  edge((0,-5), (8, -1), "..", stroke: white.darken(30%)),
  edge((0,-5), (8, -5), "-", stroke: black),

  node((8, 0), [$hat(sigma)_x^3$], radius: 1.2em),
  node((8, -1), [$hat(sigma)_z^4$], radius: 1.2em),
  node((8, -2), [$hat(bb(1))$], radius: 1.2em, fill: white.darken(30%)),
  node((8, -3), [$hat(sigma)_x^4$], radius: 1.2em),
  node((8, -4), [$hat(sigma)_z^3 hat(sigma)_z^4$], radius: 1.2em),
  node((8, -5), [$hat(sigma)_z^3$], radius: 1.2em),
  )
  )
$ 
左側の最小点被覆 $hat(bb(1)), hat(sigma)_z^2, hat(sigma)_z^1$ についてはそのまま $hat(W)_1hat(W)_2$ の列として採用します。一方で右側の最小点被覆 $hat(bb(1))$ については, 接続前に系数を含んだ線形結合 $-h hat(sigma)_x^1 - h hat(sigma)_x^2 - J_(1 2) hat(sigma)_z^1 hat(sigma)_z^2$ となるようにします。すなわち, 
$
  underbrace(
  mat(delim: "[", hat(bb(1)), hat(sigma)_z^2, hat(sigma)_z^1, -h hat(sigma)_x^1 - h hat(sigma)_x^2 - J_(1 2) hat(sigma)_z^1 hat(sigma)_z^2;
  ),
  hat(W)_1 hat(W)_2
  )
  underbrace(
  mat(delim: "[", 
  0,-h,-h, 0,0,-J_(3 4);
  0,0,0, -J_(2 3),-J_(2 4),0;
  0,0,0, -J_(1 3),-J_(1 4),0;
  1,0,0, 0,0,0;
  )
  mat(delim: "[", hat(bb(1)); hat(sigma)_x^3; hat(sigma)_x^4; hat(sigma)_z^3; hat(sigma)_z^4; hat(sigma)_z^3 hat(sigma)_z^4; ),
  hat(W)_3 hat(W)_4
  )
$ <eq:bipartite-W12-W34>
のようにマッチングできます。@eq:bipartite-W1-W234 と@eq:bipartite-W12-W34 から
$
  underbrace(mat(delim: "[", hat(bb(1)), hat(sigma)_z^1, hat(sigma)_x^1;), hat(W)_1)
  underbrace(mat(delim: "[", 
  hat(bb(1)), hat(sigma)_z^2, 0, -h hat(sigma)_x^2;
  0, 0, hat(bb(1)), -J_(1 2) hat(sigma)_z^2;
  0, 0, 0, -h hat(bb(1));
  ), hat(W)_2)
  =
  underbrace(
  mat(delim: "[", hat(bb(1)), hat(sigma)_z^2, hat(sigma)_z^1, -h hat(sigma)_x^1 - h hat(sigma)_x^2 - J_(1 2) hat(sigma)_z^1 hat(sigma)_z^2;
  ),
  hat(W)_1 hat(W)_2
  )
$
として $hat(W)_2$ を定義すると一貫します。

3. $hat(W)_1 hat(W)_2 hat(W)_3$ と $hat(W)_4$ の間の二部グラフを考えます。
$U$ をサイト1, 2, 3に作用する演算子, $V$ をサイト4に作用する演算子として, 先と同じように最大マッチング (黒実線)と最小点被覆 (グレーで塗りつぶした点) を求めます。ただし, 先ほど線形結合をとった部分 $-h hat(sigma)_x^1 - h hat(sigma)_x^2 - J_(1 2) hat(sigma)_z^1 hat(sigma)_z^2$ に起因する項は一つの頂点として扱います。正確には, 左側の頂点の集合 $U$ は ${hat(W)_1 hat(W)_2$の列$} times.o {$3番目のサイトに作用する一体演算子$}$ のうち, 右側の頂点の集合 $V$ と辺を共有するものです。#footnote([これまでの定義もその定義にしたがっています。])
$
  #block(
  diagram(
  node-stroke: .2em,
  node-fill: none,
  spacing: 0.4em,
  edge-stroke: .2em,
  node((0,0), [$hat(sigma)_x^3$], radius: 1.2em),
  node((0,-1), [$hat(sigma)_z^1$], radius: 1.2em),
  node((0,-2), [$hat(sigma)_z^2 hat(sigma)_z^3$], radius: 1.2em),
  node((0,-3), [$hat(bb(1))$], radius: 1.2em, fill: white.darken(30%)),
  node((0,-4), [$hat(sigma)_z^3$], radius: 1.2em),
  node((0,-5), [$hat(sigma)_z^1 hat(sigma)_z^3$], radius: 1.2em),
  node((0,-6), [$hat(sigma)_z^2$], radius: 1.2em),
  node((0,-7), [$-J_(1 2) hat(sigma)_z^1 hat(sigma)_z^2 -h hat(sigma)_x^1 -h hat(sigma)_x^2$], corner-radius: 0.5em),
  edge((0,0), (8, -2), "..", stroke: white.darken(30%)),
  edge((0,-1), (8, -1), "-", stroke: black),
  edge((0,-2), (8, -2), "-", stroke: black),
  edge((0,-3), (8, 0), "-", stroke: black),
  edge((0,-4), (8, -1), "..", stroke: white.darken(30%)),
  edge((0,-5), (8, -2), "..", stroke: white.darken(30%)),
  edge((0,-6), (8, -1), "..", stroke: white.darken(30%)),
  edge((0,-7), (8, -2), "..", stroke: white.darken(30%)),

  node((8, 0), [$hat(sigma)_x^4$], radius: 1.2em),
  node((8, -1), [$hat(sigma)_z^4$], radius: 1.2em, fill: white.darken(30%)),
  node((8, -2), [$hat(bb(1))$], radius: 1.2em, fill: white.darken(30%)),
  )
  )
$ 
先と同じように, 左側にある最小点被覆 $hat(bb(1))$ は $hat(W)_1 hat(W)_2 hat(W)_3$ の列としてそのまま採用し, 右側にある最小点被覆 $hat(bb(1))$ と $hat(sigma)_z^4$ については, それぞれにつながる演算子の系数を含んだ線形結合を列として採用します。すると以下のようになります。
$
  underbrace(
  mat(delim: "[", 
  -J_(1 4) hat(sigma)_z^1 - J_(2 4) hat(sigma)_z^2 - J_(3 4) hat(sigma)_z^3,
  hat(sigma)_z^1, -h hat(sigma)_x^1 - h hat(sigma)_x^2 - J_(1 2) hat(sigma)_z^1 hat(sigma)_z^2 -J_(1 3) hat(sigma)_z^1 hat(sigma)_z^3 -h hat(sigma)_x^3,
  hat(bb(1));
  ),
  hat(W)_1 hat(W)_2 hat(W)_3
  )
  \
  times
  underbrace(
  mat(delim: "[", 
  1,0,0 ;
  0,1,0;
  0,0,-h;
  )
  mat(delim: "[", hat(sigma)_z^4; hat(bb(1)); hat(sigma)_x^4; ),
  hat(W)_4
  )
$ <eq:bipartite-W123-W4>
@eq:bipartite-W12-W34 と@eq:bipartite-W123-W4 を比較すると, 
$
  underbrace(
  mat(delim: "[", 
  -J_(1 4) hat(sigma)_z^1 - J_(2 4) hat(sigma)_z^2 - J_(3 4) hat(sigma)_z^3,
  hat(sigma)_z^1, -h hat(sigma)_x^1 - h hat(sigma)_x^2 - J_(1 2) hat(sigma)_z^1 hat(sigma)_z^2 -J_(1 3) hat(sigma)_z^1 hat(sigma)_z^3 -h hat(sigma)_x^3,
  hat(bb(1));
  ),
  hat(W)_1 hat(W)_2 hat(W)_3
  )
  \
  =
  underbrace(
  mat(delim: "[", hat(bb(1)), hat(sigma)_z^2, hat(sigma)_z^1, -h hat(sigma)_x^1 - h hat(sigma)_x^2 - J_(1 2) hat(sigma)_z^1 hat(sigma)_z^2;
  ),
  hat(W)_1 hat(W)_2
  )
underbrace(mat(delim: "[", -J_(3 4) hat(sigma)_z^3, -h hat(sigma)_x^3, hat(bb(1));
-J_(2 4) hat(bb(1)), -J_(2 3) hat(sigma)_z^3, 0;
-J_(1 4) hat(bb(1)), -J_(1 3) hat(sigma)_z^3, 0;
0, hat(bb(1)), 0;
),
hat(W)_3)
$
として, $hat(W)_3$ を定義すると一貫します。$hat(W)_4$ については, @eq:bipartite-W123-W4 のものをそのまま採用すればよいでしょう。結果的に, @eq:naive-mpo-construction-example は@eq:optimal-mpo-construction-example のような形式で数値誤差なしに表せます。この方式は一般の演算子に対しても容易に一般化できます。#footnote(
  [
    参考文献 @li2024shuai では, このグラフ理論を木テンソルネットワーク形式に一般化しています。
  ]
  )
Python言語による実装を #link("https://github.com/KenHino/PyMPO/")[`https://github.com/KenHino/PyMPO`] に公開しています。

// === 行列積演算子の指数関数
