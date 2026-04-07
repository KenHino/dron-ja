#import "macro.typ": substack
#import "@preview/fletcher:0.5.8" as fletcher: diagram, node, edge
#import "@preview/physica:0.9.7": ket, bra, braket

#show quote.where(block: true): block.with(stroke: (left:2pt + gray, rest: none))
#let Ashape = fletcher.shapes.chevron.with(dir: right, fit: 0.2)
#let Bshape = fletcher.shapes.chevron.with(dir: left, fit: 0.2)
#let Lshape = fletcher.shapes.diamond.with(fit: 0.1)

== 行列積状態 <sec:mps>

=== 行列積状態の図表表現
*行列積状態 (matrix product state; MPS)* はテンソルトレインの多体波動関数であり, @eq:manybody を次式で表現したものです。
$
ket(Psi) =
sum_(sigma_1 sigma_2 dots.c sigma_N)
sum_(alpha_1 alpha_2 dots.c alpha_(N-1))
substack(C, sigma_1, 1 alpha_1)
substack(C, sigma_2, alpha_1 alpha_2)
dots.c
substack(C, sigma_N, alpha_(N-1) 1)
ket(sigma_1 sigma_2 dots.c sigma_N)
$ <eq:mps>
図表では
$
#diagram(
  node-stroke: .2em,
  node-fill: green.lighten(80%),
  node-shape: fletcher.shapes.circle,
  spacing: 1.5em,
  edge-stroke: .2em,
  node((0,0), [$C$], radius: 1em),
  edge((0,0), "r", [$alpha_1$], "-"),
  edge((0,0), "u", [$sigma_1$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  node((1,0), [$C$], radius: 1em),
  edge((1,0), "r", [$alpha_2$], "-"),
  edge((1,0), "u", [$sigma_2$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  node((2,0), [$C$], radius: 1em),
  edge((2,0), "r", [$alpha_3$], "-"),
  edge((2,0), "u", [$sigma_3$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  node((3,0), [$C$], radius: 1em),
  edge((3,0), "r", [$alpha_4$], "-"),
  edge((3,0), "u", [$sigma_4$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  node((4,0), [$C$], radius: 1em),
  edge((4,0), "r", [$alpha_5$], "-"),
  edge((4,0), "u", [$sigma_5$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  node((5,0), [$C$], radius: 1em),
  edge((5,0), "u", [$sigma_6$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
)
$
のように記述できます。特に, $alpha_i$ のとりうる最大値を*結合次元 (bond dimension)* と呼び, $m$ と表記することにします。一般に, $sigma_i$ のとりうる最大値が $d$ ならば, $m=d^(floor(N/2))$ です。これは左右からテンソルトレイン分解をしたときに, ランクが端から, $d, d^2, dots.c, d^(floor(N/2))$ となるためです。@eq:mps における総和 $Sigma$ は明示的に評価すると指数関数的なメモリ容量が必要になることに注意してください。必要に応じて期待値や内積, 縮約密度行列などより具体的な低次元量を計算する際に, テンソルネットワークの縮約演算を用いて評価するのが定石です。例えば, $N=5$ の場合, 演算子 $hat(O) = hat(o)_1 times.o hat(o)_2 times.o dots.c times.o hat(o)_5$ の期待値は以下のような図表表現の縮約で与えられます。
$
  braket(Psi, hat(O), Psi)
  &=
  sum_(sigma_1 sigma_2 dots.c sigma_5 \
  alpha_1 alpha_2 dots.c alpha_4)
  sum_(
  sigma_1^prime sigma_2^prime dots.c sigma_5^prime \
  alpha_1^prime alpha_2^prime dots.c alpha_4^prime)
  product_(i=1)^5 (substack(C, sigma_i^prime, alpha_(i-1)^prime alpha_i^prime))^ast braket(sigma_i^prime, hat(o)_i, sigma_i) substack(C, sigma_i, alpha_(i-1) alpha_i)
  \
  &#text([$=$], baseline: -4em)
#diagram(
  node-stroke: .2em,
  node-fill: green.lighten(80%),
  node-shape: fletcher.shapes.circle,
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
  node((0,-1), [$hat(o)_1$], radius: 1em, fill: rgb(255, 100, 100)),
  node((1,-1), [$hat(o)_2$], radius: 1em, fill: rgb(255, 100, 100)),
  node((2,-1), [$hat(o)_3$], radius: 1em, fill: rgb(255, 100, 100)),
  node((3,-1), [$hat(o)_4$], radius: 1em, fill: rgb(255, 100, 100)),
  node((4,-1), [$hat(o)_5$], radius: 1em, fill: rgb(255, 100, 100)),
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
$ <eq:mps-expectation-value>
また重なり積分 $braket(Phi, Psi)$ は以下のような図表の縮約で与えられます。
$
  braket(Phi, Psi)
  &=
  sum_(sigma_1 sigma_2 dots.c sigma_5 \
  alpha_1 alpha_2 dots.c alpha_4)
  sum_(
  sigma_1^prime sigma_2^prime dots.c sigma_5^prime)
  product_(i=1)^5 (substack(D, sigma_i^prime, alpha_(i-1) alpha_i^prime))^ast substack(C, sigma_i, alpha_(i-1) alpha_i)
  \
  &#text([$=$], baseline: -2em)
#diagram(
  node-stroke: .2em,
  node-fill: green.lighten(80%),
  node-shape: fletcher.shapes.circle,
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
  node((0,-1), [$D^ast$], radius: 1em),
  edge((0,-1), (1,-1), [$alpha_1^prime$], "-"),
  node((1,-1), [$D^ast$], radius: 1em),
  edge((1,-1), (2,-1), [$alpha_2^prime$], "-"),
  node((2,-1), [$D^ast$], radius: 1em),
  edge((2,-1), (3,-1), [$alpha_3^prime$], "-"),
  node((3,-1), [$D^ast$], radius: 1em),
  edge((3,-1), (4,-1), [$alpha_4^prime$], "-"),
  node((4,-1), [$D^ast$], radius: 1em),
)
$
$sigma_3$ に関する縮約密度行列すなわち, $sigma_k (k != 3)$ に関する部分対角和は
$
  rho_(sigma_3, sigma_3^prime) &= tr_({sigma_1, sigma_2, sigma_4, sigma_5}) ket(Psi) bra(Psi)
  \
  &#text([$=$], baseline: -3em)
#diagram(
  node-stroke: .2em,
  node-fill: green.lighten(80%),
  node-shape: fletcher.shapes.circle,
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
  edge((2,0), "d", [$sigma_3$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
  node((3,0), [$C$], radius: 1em),
  edge((3,0), (4,0), [$alpha_4$], "-"),
  edge((3,0), "u", [$sigma_4$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
  node((4,0), [$C$], radius: 1em),
  edge((4,0), "u", [$sigma_5$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
  node((0,-1), [$C^ast$], radius: 1em),
  edge((0,-1), (1,-1), [$alpha_1^prime$], "-"),
  node((1,-1), [$C^ast$], radius: 1em),
  edge((1,-1), (2,-1), [$alpha_2^prime$], "-"),
  node((2,-1), [$C^ast$], radius: 1em),
  edge((2,-1), "u", [$sigma_3^prime$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
  edge((2,-1), (3,-1), [$alpha_3^prime$], "-"),
  node((3,-1), [$C^ast$], radius: 1em),
  edge((3,-1), (4,-1), [$alpha_4^prime$], "-"),
  node((4,-1), [$C^ast$], radius: 1em),
)
$
で与えられます。

=== シュミット分解による左右正準形 ($A$-$B$ 形式) <sec:mps-schmidt>

$C=A B$ という関係があるとき, 行列 $C$ を与えるような行列 $A,B$ の組み合わせは無数に存在します。#footnote([例えば, $A$ が正則なら $B=A^(-1) C$ として無数に存在します。])
このようなゲージ自由度はテンソルネットワークにも存在します。ただし, 物理計算をするにあたって都合のよいゲージがいくつか存在するため, それらを紹介します。まず行列積状態の仮想添字 $alpha_k$ を省略した式
$
  ket(Psi) = sum_(sigma_1 sigma_2 dots.c sigma_N) C_1^(sigma_1) C_2^(sigma_2) dots.c C_N^(sigma_N) ket(sigma_1 sigma_2 dots.c sigma_N)
$
を用いることにします。ここで $C_k^(sigma_k)$ は, $sigma_k$ を定数とみなしたとき $r_(k-1) times r_k$ の行列です。

以下のようなゲージを, *左右正準形 (left-right canonical form)* と呼びます。
$
  ket(Psi) &= sum_(sigma_1 sigma_2 dots.c sigma_N) A_1^(sigma_1) dots.c A_j^(sigma_j) Lambda_j B_(j+1)^(sigma_(j+1)) dots.c B_N^(sigma_N) ket(sigma_1 sigma_2 dots.c sigma_N)
  \
  &=
#block(diagram(
  node-stroke: .1em,
  spacing: 1.2em,
  edge-stroke: .1em,
  node((0,0), [$A$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((0,0), "r", [$alpha_1$], "-", label-pos: 20%, label-sep: 0.3em),
  edge((0,0), "u", [$sigma_1$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  node((1,0), [$A$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((1,0), "r", [$alpha_2$], "-", label-pos: 20%, label-sep: 0.3em),
  edge((1,0), "u", [$sigma_2$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  node((2,0), [$A$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((2,0), "r", [$alpha_3$], "-", label-pos: 50%, label-sep: 0.3em),
  edge((2,0), "u", [$sigma_3$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  node((3,0), [$Lambda$], radius: 1em, shape: Lshape, fill: yellow),
  edge((3,0), "r", [$alpha_3$], "-", label-pos: 50%, label-sep: 0.3em),
  node((4,0), [$B$], radius: 1em, shape: Bshape, fill: red),
  edge((4,0), "r", [$alpha_4$], "-", label-pos: 80%, label-sep: 0.3em),
  edge((4,0), "u", [$sigma_4$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  node((5,0), [$B$], radius: 1em, shape: Bshape, fill: red),
  edge((5,0), "u", [$sigma_5$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
))
$ <eq:A-lambda-B-gauge>
ここでテンソル $A$, $B$ は以下のような直交条件を満たします。
$
  #diagram(
    node-stroke: .1em,
    spacing: 1.2em,
    edge-stroke: .1em,
    node((-6,-0.5), [$sum_(sigma_k) (A_k^(sigma_k))^dagger A_k^(sigma_k) =$], radius: 1em, fill: none, stroke: 0em),
    node((0,0), [$A$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
    edge((0,0), "r", [$alpha_k$], "-", label-pos: 50%, label-sep: 0.3em),
    edge((0,0), "l,u,r", [$alpha_(k-1)$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
    edge((0,0), "u", [$sigma_k$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
    node((0,-1), [$A^ast$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
    edge((0,-1), "r", [$alpha_(k)^prime$], "-", label-pos: 50%, label-sep: 0.3em),
    node((1.5,-0.5), [$=$], fill: none, stroke: 0em),
    edge((3,0), "l,u,r"),
    node((3, 0), [$alpha_k$], fill: none, stroke: 0em),
    node((3, -1), [$alpha_k^prime$], fill: none, stroke: 0em),
    node((4,-0.5), [$=delta_(alpha_k,alpha_k^prime)=bb(1)_(r_(k))$], fill: none, stroke: 0em),
  )
  \
  #diagram(
    node-stroke: .1em,
    spacing: 1.2em,
    edge-stroke: .1em,
    node((-6,-0.5), [$
sum_(sigma_k) B_k^(sigma_k) (B_k^(sigma_k))^dagger
=$], radius: 1em, fill: none, stroke: 0em),
    node((0,0), [$B$], radius: 1em, shape: Bshape, fill: red),
    edge((0,0), "l", [$alpha_(k-1)$], "-", label-pos: 90%, label-sep: 0.3em),
    edge((0,0), "r,u,l", [$alpha_(k)$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
    edge((0,0), "u", [$sigma_k$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
    node((0,-1), [$B^ast$], radius: 1em, shape: Bshape, fill: red),
    edge((0,-1), "l", [$alpha_(k-1)^prime$], "-", label-pos: 90%, label-sep: 0.3em),
    node((1.5,-0.5), [$=$], fill: none, stroke: 0em),
    edge((2,0), "r,u,l"),
    node((2, 0), [$alpha_(k-1)$], fill: none, stroke: 0em),
    node((2, -1), [$alpha_(k-1)^prime$], fill: none, stroke: 0em),
    node((4,-0.5), [$=delta_(alpha_(k-1),alpha_(k-1)^prime)=bb(1)_(r_(k-1))$], fill: none, stroke: 0em),
  )
$ <eq:ortho-condition>
このような直交条件を満たすようなテンソル $A$, $B$ はQR/LQ分解や特異値分解を端のサイトから順番に適用することで構成できます。例えば, QR分解では
$
  C_k^sigma_k &= C(alpha_(k-1), sigma_k, alpha_k) \
  &= C(alpha_(k-1) times.o sigma_k, alpha_k) \
  &=: Q(alpha_(k-1) times.o sigma_k, tau_k) R(tau_k, alpha_k) \
  &=: Q_k^sigma_k R_k
$
と変形することで, 
$
  sum_(sigma_k) (Q_k^(sigma_k))^dagger Q_k^(sigma_k)
  = sum_(sigma_k, alpha_(k-1)) Q^ast (tau_k^prime, alpha_(k-1) times.o sigma_k) Q(alpha_(k-1) times.o sigma_k, tau_k)
  = bb(1)_(tau_k, tau_k^prime)
$
を満たします。よって, $A_k^(sigma_k) = Q_k^(sigma_k)$ とすればよいことがわかります。残った $R_k$ は右隣の $C_(k+1)^(sigma_(k+1))$ と積をとり, 
$
  Psi_(k+1)^(sigma_(k+1)) := R_k C_(k+1)^(sigma_(k+1))
$
として $C_(k+1)^(sigma_(k+1))$ を更新すればよいです。そして同じ操作を $Psi_(k+1)^(sigma_(k+1))$ に対して行います。これを再帰的に繰り返すことで, $A_k^(sigma_k)$ を構成できます。図表表現では#text([@fig:qr-decomposition])のような操作に対応します。同じように LQ分解を右端から実行すれば $B_k^(sigma_k)$ も構築できます。QR分解による方法では $R$ は上三角行列となりますが, 特異値分解を用いた場合は中心を対角行列にすることもできます。その図表を#text([@fig:svd-decomposition])に示します。

#figure(
  caption: [QR分解による行列積状態の直交化],
  diagram(
  node-stroke: .1em,
  spacing: 1.2em,
  edge-stroke: .1em,
  node((0,0), [$C$], radius: 1em, fill: green.lighten(80%)),
  edge((0,0), "l", [$alpha_(k-1)$], "-", label-pos: 80%, label-sep: 0.3em),
  edge((0,0), "r", [$alpha_k$], "-", label-pos: 50%, label-sep: 0.3em),
  edge((0,0), "u", [$sigma_k$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  node((1,0), [$C$], radius: 1em, fill: green.lighten(80%)),
  edge((1,0), "r", [$alpha_(k+1)$], "-", label-pos: 50%, label-sep: 0.3em),
  edge((1,0), "u", [$sigma_(k+1)$], "-", label-pos: 170%, label-side: left, label-sep: -1em),
  edge((3.5,0), "r", "=>", [$C$を変形], label-side: right),
  node((7,0), [$C$], radius: 1em, fill: green.lighten(80%)),
  edge((7,0), "l", [$alpha_(k-1) times.o sigma_k$], "=", label-pos: 150%, label-sep: 0.5em),
  edge((7,0), "r", [$alpha_k$], "-", label-pos: 50%, label-sep: 0.3em),
  node((8,0), [$C$], radius: 1em, fill: green.lighten(80%)),
  edge((8,0), "r", [$alpha_(k+1)$], "-", label-pos: 50%, label-sep: 0.3em),
  edge((8,0), "u", [$sigma_(k+1)$], "-", label-pos: 170%, label-side: left, label-sep: -1em),
  edge((-4.5,3), "r", "=>", [QR分解], label-side: right),
  node((0,3), [$Q$], radius: 1em, fill: blue.lighten(20%)),
  edge((0,3), "l", [$alpha_(k-1) times.o sigma_k$], "=", label-pos: 150%, label-sep: 0.5em),
  edge((0,3), "r", [$tau_k$], "-", label-pos: 50%, label-sep: 0.3em),
  node((1,3), [$R$], radius: 1em, fill: yellow),
  edge((2,3), "l", [$alpha_k$], "-", label-pos: 50%, label-sep: 0.3em),
  node((2,3), [$C$], radius: 1em, fill: green.lighten(80%)),
  edge((2,3), "r", [$alpha_(k+1)$], "-", label-pos: 50%, label-sep: 0.3em),
  edge((2,3), "u", [$sigma_(k+1)$], "-", label-pos: 170%, label-side: left, label-sep: -1em),
  edge((3.5,3), "r", "=>", [$Q$を変形], label-side: right),
  node((7,3), [$A$], shape: Ashape, fill: blue.lighten(20%)),
  edge((7,3), "l", [$alpha_(k-1)$], "-", label-pos: 100%, label-sep: 0.3em),
  edge((7,3), "u", [$sigma_k$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  edge((7,3), "r", [$tau_k$], "-", label-pos: 50%, label-sep: 0.3em),
  node((8,3), [$R$], radius: 1em, fill: yellow),
  node((9,3), [$C$], radius: 1em, fill: green.lighten(80%)),
  edge((9,3), "l", [$alpha_k$], "-", label-pos: 50%, label-sep: 0.3em),
  edge((9,3), "r", [$alpha_(k+1)$], "-", label-pos: 50%, label-sep: 0.3em),
  edge((9,3), "u", [$sigma_(k+1)$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  edge((-4.5,6), "r", "=>", [$alpha_k$を縮約], label-side: right),
  node((0,6), [$A$], shape: Ashape, fill: blue.lighten(20%)),
  edge((0,6), "l", [$alpha_(k-1)$], "-", label-pos: 100%, label-sep: 0.3em),
  edge((0,6), "u", [$sigma_k$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  edge((0,6), "r", [$tau_k$], "-", label-pos: 50%, label-sep: 0.3em),
  node((1,6), [$Psi$], radius: 1em, fill: yellow),
  edge((1,6), "r", [$alpha_(k+1)$], "-", label-pos: 50%, label-sep: 0.3em),
  edge((1,6), "u", [$sigma_(k+1)$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
)
) <fig:qr-decomposition>
#figure(
  caption: [特異値分解による行列積状態の直交化],
  diagram(
  node-stroke: .1em,
  spacing: 1.2em,
  edge-stroke: .1em,
  node((0,0), [$C$], radius: 1em, fill: green.lighten(80%)),
  edge((0,0), "l", [$alpha_(k-1)$], "-", label-pos: 80%, label-sep: 0.3em),
  edge((0,0), "r", [$alpha_k$], "-", label-pos: 50%, label-sep: 0.3em),
  edge((0,0), "u", [$sigma_k$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  node((1,0), [$C$], radius: 1em, fill: green.lighten(80%)),
  edge((1,0), "r", [$alpha_(k+1)$], "-", label-pos: 50%, label-sep: 0.3em),
  edge((1,0), "u", [$sigma_(k+1)$], "-", label-pos: 170%, label-side: left, label-sep: -1em),
  edge((5,0), "r", "=>", [$alpha_k$ を縮約], label-side: right),
  node(enclose: ((9,0), (10,0)), [$C$], corner-radius: 0.5em, fill: green.lighten(80%)),
  edge((9,0), "l", [$alpha_k$], "-", label-pos: 70%, label-sep: 0.5em),
  edge((9,0), "u", [$sigma_k$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  edge((10,0), "r", [$alpha_(k+1)$], "-", label-pos: 50%, label-sep: 0.3em),
  edge((10,0), "u", [$sigma_(k+1)$], "-", label-pos: 170%, label-side: left, label-sep: -1em),
  edge((-4.5,3), "r", "=>", [$C$を変形], label-side: right),
  node(enclose: ((0,3), (1,3)), [$C$], corner-radius: 0.5em, fill: green.lighten(80%)),
  edge((0,3), "l", [$alpha_(k-1) times.o sigma_k$], "=", label-pos: 150%, label-sep: 0.5em),
  edge((1,3), "r", [$alpha_(k+1) times.o sigma_(k+1)$], "=", label-pos: 100%, label-sep: 0.5em),
  edge((5,3), "r", "=>", [特異値分解], label-side: right),
  node((9,3), [$U$], shape: Ashape, fill: blue.lighten(20%)),
  edge((9,3), "l", [$alpha_(k-1) times.o sigma_k$], "=", label-pos: 170%, label-sep: 0.5em),
  edge((9,3), "r", [$alpha_(k)$], "-", label-pos: 70%, label-sep: 0.5em),
  node((10,3), [$Lambda$], shape: fletcher.shapes.diamond.with(fit: 0.1), fill: yellow),
  node((11,3), [$V^dagger$], shape: fletcher.shapes.chevron.with(dir: left, fit: 0.2), fill: red),
  edge((11,3), "l", [$alpha_(k)$], "-", label-pos: 70%, label-sep: 0.5em),
  edge((11,3), "r", [$alpha_(k+1) times.o sigma_(k+1)$], "=", label-pos: 200%, label-sep: 0.5em),
  edge((-4.5,6), "r", "=>", [$U, V^dagger$を変形], label-side: right),
  node((0,6), [$A$], shape: Ashape, fill: blue.lighten(20%)),
  edge((0,6), "l", [$alpha_(k-1)$], "-", label-pos: 100%, label-sep: 0.3em),
  edge((0,6), "u", [$sigma_k$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  edge((0,6), "r", [$alpha_(k)$], "-", label-pos: 70%, label-sep: 0.5em),
  node((1,6), [$Lambda$], shape: fletcher.shapes.diamond.with(fit: 0.1), fill: yellow),
  node((2,6), [$B$], shape: fletcher.shapes.chevron.with(dir: left, fit: 0.2), fill: red),
  edge((2,6), "l", [$alpha_(k)$], "-", label-pos: 70%, label-sep: 0.5em),
  edge((2,6), "u", [$sigma_(k+1)$], "-", label-pos: 170%, label-side: left, label-sep: -1em),
  edge((2,6), "r", [$alpha_(k+1)$], "-", label-pos: 100%, label-sep: 0.3em),
  )
) <fig:svd-decomposition>

@eq:A-lambda-B-gauge のゲージは, 左系を $ket(i)_L = A_1 A_2 dots.c A_j ket(sigma_1 sigma_2 dots.c sigma_(j))$, 右系を $ket(j)_R = B_(j+1) B_(j+2) dots.c B_N ket(sigma_(j+1) sigma_(j+2) dots.c sigma_N)$としたとき, $ket(Psi) = sum_(i=1)^(m) sum_(j=1)^(n) M_(i j) ket(i)_L ket(j)_R$ のシュミット分解に対応しています。詳しくは#text([@sec:schmidt-decomposition])を参照してください。また, $Psi_j^(sigma_j) = A_j^(sigma_j) Lambda_j = Lambda_(j-1) B_j^(sigma_j)$ として
$
  ket(Psi) &= sum_(sigma_1 sigma_2 dots.c sigma_N) A_1^(sigma_1) dots.c A_(j-1)^(sigma_(j-1)) Psi_j^(sigma_j) B_(j+1)^(sigma_(j+1)) dots.c B_N^(sigma_N) ket(sigma_1 sigma_2 dots.c sigma_N)
  \
&=
#block(diagram(
  node-stroke: .1em,
  spacing: 1.2em,
  edge-stroke: .1em,
  node((0,0), [$A$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((0,0), "r", [$alpha_1$], "-", label-pos: 20%, label-sep: 0.3em),
  edge((0,0), "u", [$sigma_1$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  node((1,0), [$A$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((1,0), "r", [$alpha_2$], "-", label-pos: 20%, label-sep: 0.3em),
  edge((1,0), "u", [$sigma_2$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  node((2,0), [$Psi$], radius: 1em, fill: yellow),
  edge((2,0), "u", [$sigma_3$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  edge((2,0), "r", [$alpha_3$], "-", label-pos: 50%, label-sep: 0.3em),
  node((3,0), [$B$], radius: 1em, shape: Bshape, fill: red),
  edge((3,0), "r", [$alpha_4$], "-", label-pos: 80%, label-sep: 0.3em),
  edge((3,0), "u", [$sigma_4$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  node((4,0), [$B$], radius: 1em, shape: Bshape, fill: red),
  edge((4,0), "u", [$sigma_5$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
))
$ <eq:ortho-centre-onedot>
というゲージや $Phi_(j,j+1)^(sigma_j sigma_(j+1)) = A_j^(sigma_j) Lambda_j B_(j+1)^(sigma_(j+1))$ を導入することで, 
$
  ket(Psi) &= sum_(sigma_1 sigma_2 dots.c sigma_N) A_1^(sigma_1) dots.c A_(j-1)^(sigma_(j-1)) Phi_(j,j+1)^(sigma_j sigma_(j+1)) B_(j+1)^(sigma_(j+1)) dots.c B_N^(sigma_N) ket(sigma_1 sigma_2 dots.c sigma_N)
  \
  &#text(
    [$=
    $],
    baseline: -1em,
  )
#diagram(
  node-stroke: .1em,
  spacing: 1.2em,
  edge-stroke: .1em,
  node((0,0), [$A$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((0,0), "r", [$alpha_1$], "-", label-pos: 20%, label-sep: 0.3em),
  edge((0,0), "u", [$sigma_1$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  node((1,0), [$A$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((1,0), "r", [$alpha_2$], "-", label-pos: 20%, label-sep: 0.3em),
  edge((1,0), "u", [$sigma_2$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  node(enclose: ((2,0), (3,0)), [$Psi$], corner-radius: 0.5em, fill: yellow),
  edge((2,0), "u", [$sigma_3$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  edge((3,0), "r", [$alpha_4$], "-", label-pos: 80%, label-sep: 0.3em),
  edge((3,0), "u", [$sigma_4$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  node((4,0), [$B$], radius: 1em, shape: Bshape, fill: red),
  edge((4,0), "u", [$sigma_5$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
)
$ <eq:ortho-centre-twodot>
といったゲージもよく用いられます。左右がすべて@eq:ortho-condition の直交条件を満たすとき, その中心のテンソル $Lambda_j$, $Psi_j^(sigma_j)$, $Phi_(j,j+1)^(sigma_j sigma_(j+1))$ は*直交中心 (orthogonal centre)* と呼ばれ, 掃引アルゴリズムの更新は基本的に直交中心に対して行われます。#footnote([QR分解の例で見たように, $Lambda_j$ が直交中心となるには必ずしも対角行列である必要はないです。左右のテンソルが直交条件を満たすことが直交中心であるための条件です。])
直交中心に対する縮約密度行列を考えてみましょう。まず, @eq:A-lambda-B-gauge について, 直交中心は物理脚 $sigma_j$ をもちませんから, すべての物理脚 $sigma_j$ について縮約をとってみましょう。
$
  &tr_({sigma_1,sigma_2 dots.c sigma_N})
  ket(Psi)bra(Psi)
  = braket(Psi, Psi)
  \
  &#text(
    [$
    =
    $],
    baseline: -3em,
  )
#diagram(
  node-stroke: .1em,
  spacing: 1.2em,
  edge-stroke: .1em,
  node((0,0), [$A$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((0,0), "r,r", [$alpha_1$], "-", label-pos: 20%, label-sep: 0.3em),
  node((2,0), [$A$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((2,0), "r,r", [$alpha_2$], "-", label-pos: 20%, label-sep: 0.3em),
  node((4,0), [$A$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((4,0), "r,r", [$alpha_3$], "-", label-pos: 50%, label-sep: 0.3em),
  node((6,0), [$Lambda$], radius: 1em, shape: Lshape, fill: yellow),
  edge((6,0), "r,r", [$alpha_3$], "-", label-pos: 50%, label-sep: 0.3em),
  node((8,0), [$B$], radius: 1em, shape: Bshape, fill: red),
  edge((8,0), "r,r", [$alpha_4$], "-", label-pos: 80%, label-sep: 0.3em),
  node((10,0), [$B$], radius: 1em, shape: Bshape, fill: red),
  node((0,1), [$A^ast$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((0,1), "r,r", [$alpha_1^prime$], "-", label-pos: 20%, label-sep: 0.3em),
  edge((0,1), "d,l,u,u,u,r,d", [$sigma_1$], "-", label-pos: 140%, label-side: right, label-sep: 0.8em),
  node((2,1), [$A^ast$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((2,1), "r,r", [$alpha_2^prime$], "-", label-pos: 20%, label-sep: 0.3em),
  edge((2,1), "d,l,u,u,u,r,d", [$sigma_2$], "-", label-pos: 140%, label-side: right, label-sep: 0.8em),
  node((4,1), [$A^ast$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((4,1), "r,r", [$alpha_3^prime$], "-", label-pos: 50%, label-sep: 0.3em),
  edge((4,1), "d,l,u,u,u,r,d", [$sigma_3$], "-", label-pos: 140%, label-side: right, label-sep: 0.8em),
  node((6,1), [$Lambda^ast$], radius: 1em, shape: Lshape, fill: yellow),
  edge((6,1), "r,r", [$alpha_3^prime$], "-", label-pos: 50%, label-sep: 0.3em),
  node((8,1), [$B^ast$], radius: 1em, shape: Bshape, fill: red),
  edge((8,1), "r,r", [$alpha_4^prime$], "-", label-pos: 80%, label-sep: 0.3em),
  edge((8,1), "d,r,u,u,u,l,d", [$sigma_5$], "-", label-pos: 140%, label-side: left, label-sep: 0.8em),
  node((10,1), [$B^ast$], radius: 1em, shape: Bshape, fill: red),
  edge((10,1), "d,r,u,u,u,l,d", [$sigma_5$], "-", label-pos: 140%, label-side: left, label-sep: 0.8em),
)
$ <eq:partial-trace-A-lambda-B>
ここで, @eq:ortho-condition の直交条件を用いると, 
$
#diagram(
  node-stroke: .1em,
  spacing: 1.2em,
  edge-stroke: .1em,
  edge((1,0), "l,d,r", [$alpha_3$], "-", label-pos: 50%, label-sep: 0.3em),
  node((1,0), [$Lambda$], radius: 1em, shape: Lshape, fill: yellow),
  edge((1,0), "r,d,l", [$alpha_3^prime$], "-", label-pos: 50%, label-sep: 0.3em, label-side: left),
  node((1,1), [$Lambda^ast$], radius: 1em, shape: Lshape, fill: yellow),
  node((3,0.5), [$=tr_(alpha_j^prime)(Lambda_j Lambda^dagger_j) = sum_(i=1)^(d_j) lambda_j^2_i$], fill: none, stroke: 0em),
)
$ <eq:mps-norm-squared>
となりますから, 直交中心の特異値の2乗和が波動関数のノルムの2乗に対応しています。次に, @eq:ortho-centre-onedot について, 直交中心の物理脚 $sigma_j$ 以外について縮約をとってみましょう。
$
  &rho_(sigma_j, sigma_j^prime) := tr_({sigma_1,dots.c,sigma_(j-1),sigma_(j+1),dots.c, sigma_N})
  ket(Psi)bra(Psi)
  \
  &#text(
    [$
    =
    $],
    baseline: -5em,
  )
#diagram(
  node-stroke: .1em,
  spacing: 1.2em,
  edge-stroke: .1em,
  node((0,0), [$A$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((0,0), "r,r", [$alpha_1$], "-", label-pos: 20%, label-sep: 0.3em),
  node((2,0), [$A$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((2,0), "r,r", [$alpha_2$], "-", label-pos: 20%, label-sep: 0.3em),
  node((4,0), [$Psi$], radius: 1em, fill: yellow),
  edge((4,0), "u", [$sigma_3$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  edge((4,0), "r,r", [$alpha_3$], "-", label-pos: 50%, label-sep: 0.3em),
  node((6,0), [$B$], radius: 1em, shape: Bshape, fill: red),
  edge((6,0), "r,r", [$alpha_4$], "-", label-pos: 80%, label-sep: 0.3em),
  node((8,0), [$B$], radius: 1em, shape: Bshape, fill: red),
  node((0,1), [$A^ast$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((0,1), "r,r", [$alpha_1^prime$], "-", label-pos: 20%, label-sep: 0.3em),
  edge((0,1), "d,l,u,u,u,r,d", [$sigma_1$], "-", label-pos: 140%, label-side: right, label-sep: 0.8em),
  node((2,1), [$A^ast$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((2,1), "r,r", [$alpha_2^prime$], "-", label-pos: 20%, label-sep: 0.3em),
  edge((2,1), "d,l,u,u,u,r,d", [$sigma_2$], "-", label-pos: 140%, label-side: right, label-sep: 0.8em),
  node((4,1), [$Psi^ast$], radius: 1em, fill: yellow),
  edge((4,1), "d", [$sigma_3^prime$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  edge((4,1), "r,r", [$alpha_3^prime$], "-", label-pos: 50%, label-sep: 0.3em),
  node((6,1), [$B^ast$], radius: 1em, shape: Bshape, fill: red),
  edge((6,1), "r,r", [$alpha_4^prime$], "-", label-pos: 80%, label-sep: 0.3em),
  edge((6,1), "d,r,u,u,u,l,d", [$sigma_5$], "-", label-pos: 140%, label-side: left, label-sep: 0.8em),
  node((8,1), [$B^ast$], radius: 1em, shape: Bshape, fill: red),
  edge((8,1), "d,r,u,u,u,l,d", [$sigma_6$], "-", label-pos: 140%, label-side: left, label-sep: 0.8em),
  node((9.5,0.5), [$=$], fill: none, stroke: 0em),
  node((11,0), [$Psi$], radius: 1em, fill: yellow),
  node((11,1), [$Psi^ast$], radius: 1em, fill: yellow),
  edge((11,0), "u", [$sigma_3$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  edge((11,1), "d", [$sigma_3^prime$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  edge((11,0), "r,d,l", [$alpha_3$], "-", label-pos: 50%, label-sep: 0.3em),
  edge((11,0), "l,d,r", [$alpha_2$], "-", label-pos: 50%, label-sep: 0.3em, label-side: left),
)
$ <eq:1rdm-tn>
これは縮約密度行列を与えます。例えば, @eq:rdm-sys-bath において, $sigma_j$ を系, それ以外の物理脚を熱浴自由度として解釈することで, 系の密度行列を@eq:1rdm-tn のような縮約で求めることができます。最後に, @eq:ortho-centre-twodot について, 直交中心の物理脚 $sigma_j,sigma_(j+1)$ 以外について縮約をとってみましょう。
$
  &rho_(sigma_j sigma_(j+1), sigma_j^prime sigma_(j+1)^prime) := tr_({sigma_1,dots.c,sigma_(j-1),sigma_(j+2),dots.c, sigma_N})
  ket(Psi)bra(Psi)
  \
  &#text(
    [$
    =
    $],
    baseline: -5em,
  )
#diagram(
  node-stroke: .1em,
  spacing: 1.2em,
  edge-stroke: .1em,
  node((0,0), [$A$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((0,0), "r,r", [$alpha_1$], "-", label-pos: 20%, label-sep: 0.3em),
  node((2,0), [$A$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((2,0), "r,r", [$alpha_2$], "-", label-pos: 20%, label-sep: 0.3em),
  node(enclose: ((4,0), (6,0)), [$Psi$], corner-radius: 0.5em, fill: yellow),
  edge((4,0), "u", [$sigma_3$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  edge((6,0), "u", [$sigma_4$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  edge((6,0), "r,r", [$alpha_4$], "-", label-pos: 80%, label-sep: 0.3em),
  node((8,0), [$B$], radius: 1em, shape: Bshape, fill: red),
  node((0,1), [$A^ast$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((0,1), "r,r", [$alpha_1^prime$], "-", label-pos: 20%, label-sep: 0.3em),
  edge((0,1), "d,l,u,u,u,r,d", [$sigma_1$], "-", label-pos: 140%, label-side: right, label-sep: 0.8em),
  node((2,1), [$A^ast$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((2,1), "r,r", [$alpha_2^prime$], "-", label-pos: 20%, label-sep: 0.3em),
  edge((2,1), "d,l,u,u,u,r,d", [$sigma_2$], "-", label-pos: 140%, label-side: right, label-sep: 0.8em),
  node(enclose: ((4,1), (6,1)), [$Psi^ast$], corner-radius: 0.5em, fill: yellow),
  edge((4,1), "d", [$sigma_3^prime$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  edge((6,1), "d", [$sigma_4^prime$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  edge((6,1), "r,r", [$alpha_4^prime$], "-", label-pos: 80%, label-sep: 0.3em),
  node((8,1), [$B^ast$], radius: 1em, shape: Bshape, fill: red),
  edge((8,1), "d,r,u,u,u,l,d", [$sigma_6$], "-", label-pos: 140%, label-side: left, label-sep: 0.8em),
  node((9.5,0.5), [$=$], fill: none, stroke: 0em),
  node(enclose: ((11,0), (12,0)), [$Psi$], corner-radius: 0.5em, fill: yellow),
  node(enclose: ((11,1), (12,1)), [$Psi^ast$], corner-radius: 0.5em, fill: yellow),
  edge((11,0), "u", [$sigma_3$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  edge((11,1), "d", [$sigma_3^prime$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  edge((12,0), "u", [$sigma_4$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  edge((12,1), "d", [$sigma_4^prime$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  edge((12,0), "r,d,l", [$alpha_3$], "-", label-pos: 50%, label-sep: 0.3em),
  edge((11,0), "l,d,r", [$alpha_2$], "-", label-pos: 50%, label-sep: 0.3em, label-side: left),
)
$ <eq:2rdm-tn>

さて, いま2サイト直交中心が何らかの更新式で更新され $f(Psi^(sigma_j sigma_(j+1))_(j,j+1)) = Phi^(sigma_j sigma_(j+1))_(j,j+1)$ になったとします。このとき, $Phi(alpha_(j-1) times.o sigma_j, alpha_(j+1) times.o sigma_(j+1))$ を特異値分解してみましょう。
$
  Phi^(sigma_j sigma_(j+1))_(j,j+1)
  = A_j^(sigma_j)
  Lambda_j
  B_(j+1)^(sigma_(j+1))
$ <eq:svd-2dot>
ここで $Lambda_j$ は $min(r_(j-1)d_j, r_(j+1)d_(j+1))$ 個の特異値を対角成分にもつ対角行列です。ここで低ランク近似により, $Lambda_j$ を $r_j$ 個の特異値を保持して残りをゼロ埋めしたものを $tilde(Lambda)_j$ としましょう。そして対応する波動関数を $ket(tilde(Phi))$ とします。このとき, 全体の波動関数のフロベニウスノルムの誤差の2乗は以下のようになります。
$
 ||ket(Phi) - ket(tilde(Phi))||_F^2
 &= 1 - braket(Phi, tilde(Phi)) - braket(tilde(Phi), Phi) + braket(tilde(Phi), tilde(Phi))
 \
 &= 1 - tr(ket(tilde(Phi))bra(Phi))
 - tr(ket(Phi)bra(tilde(Phi)))
 + tr(ket(tilde(Phi))bra(tilde(Phi)))
 \
 &= 1 - 2||Lambda_j - tilde(Lambda)_j||_F^2 + ||tilde(Lambda)_j||_F^2
$ <eq:frobenius-error-wavefunction>
特異値切り捨て後の波動関数のノルムに由来する項 $||tilde(Lambda)_j||_F^2$ を一旦無視すれば, 直交中心の特異値の切り捨てによるフロベニウス誤差と全体の波動関数のフロベニウスノルム誤差が一致しています。この特性を利用して直交中心の特異値を切り捨てることで, 全体の密度行列のフロベニウスノルム誤差を最小化しながら圧縮していく操作を密度行列の*繰り込み (renormalisation)* と呼びます。#footnote(
  [ノルム項 $||phi||_F$ を無視すれば, $||psi-phi||_F$ の最小化は, $|braket(psi, phi)|$ の最大化や,  $||ket(psi)bra(psi)-ket(phi)bra(phi)||_F$ の最小化と等価です。]
)

=== 並列計算のためのゲージ ($Gamma$-$Lambda$ 形式と $Psi$-$V$ 形式) <sec:psi-v-form>
行列積状態に対して以下のような三つの脚をもつテンソル $Gamma_j^(sigma_j)$ を導入します。
$
  A_j^(sigma_j) = Lambda_(j-1) Gamma_j^(sigma_j),quad B_j^(sigma_j) = Gamma_j^(sigma_j) Lambda_j
  \
  <=>
  Gamma_j^(sigma_j) = (Lambda_(j-1))^(-1) A_j^(sigma_j) = B_j^(sigma_j) (Lambda_j)^(-1)
$
このとき, $A$-$B$ 形式の@eq:A-lambda-B-gauge は以下のように書き直せます。
$
  &#text([$A_1^(sigma_1) A_2^(sigma_2) dots.c A_j^(sigma_j)$], fill: blue.lighten(20%))
  #text([$Lambda_j$], fill: yellow.darken(50%))
  #text([$B_(j+1)^(sigma_(j+1)) dots.c B_N^(sigma_N)$], fill: red)
  \
  =
  &#text([$A_1^(sigma_1)  dots.c A_(j-1)^(sigma_(j-1))$], fill: blue.lighten(20%))
  #text([$Lambda_(j-1)$], fill: yellow.darken(50%))
  #text([$Gamma_j^(sigma_j)$], fill: green)
  #text([$Lambda_(j)$], fill: yellow.darken(50%))
  #text([$B_(j+1)^(sigma_(j+1)) dots.c B_N^(sigma_N)$], fill: red)
  \
  =
  &#text([$A_1^(sigma_1)  dots.c A_(j-1)^(sigma_(j-1))$], fill: blue.lighten(20%))
  #text([$Lambda_(j-1)$], fill: yellow.darken(50%))
  #text([$B_(j)^(sigma_(j)) dots.c B_N^(sigma_N)$], fill: red)
  \
  dots.v
  \
  =
  &#text([$Gamma_1^(sigma_1)$], fill: green) #text([$Lambda_1$], fill: yellow.darken(50%)) #text([$Gamma_2^(sigma_2)$], fill: green) #text([$Lambda_2$], fill: yellow.darken(50%)) dots.c #text([$Lambda_(N-1)$], fill: yellow.darken(50%)) #text([$Gamma_N^(sigma_N)$], fill: green)
  \
  #text([$=$], baseline: -2em)
  &#diagram(
    node-stroke: .1em,
    spacing: 1.2em,
    edge-stroke: .1em,
    node((0,0), [$Gamma_1$], radius: 1em, fill: green),
    edge((0,0), "r", [$alpha_1$], "-", label-pos: 50%, label-sep: 0.3em),
    edge((0,0), "u", [$sigma_1$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
    node((1,0), [$Lambda_1$], radius: 1em, shape: Lshape, fill: yellow),
    edge((1,0), "r", [$alpha_1$], "-", label-pos: 50%, label-sep: 0.3em),
    node((2,0), [$Gamma_2$], radius: 1em, fill: green),
    edge((2,0), "r", [$alpha_2$], "-", label-pos: 50%, label-sep: 0.3em),
    edge((2,0), "u", [$sigma_2$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
    node((3,0), [$Lambda_2$], radius: 1em, shape: Lshape, fill: yellow),
    edge((3,0), "r", [$alpha_2$], "-", label-pos: 20%, label-sep: 0.3em),
    node((4,0), [$dots.c$], radius: 1em, fill: none, stroke: 0em),
    edge((4,0), "r", text([$alpha_(N-1)$], size: 6pt), "-", label-pos: 50%, label-sep: 0.3em),
    node((5,0), text([$Lambda_(N-1)$], size: 6pt), radius: 1em, shape: Lshape, fill: yellow),
    edge((5,0), "r", text([$alpha_(N-1)$], size: 6pt), "-", label-pos: 50%, label-sep: 0.3em),
    node((6,0), [$Gamma_N$], radius: 1em, fill: green),
    edge((6,0), "u", [$sigma_N$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  )
$ <eq:Vidal-standard-form>
すると, すべての直交中心 $Lambda_j$ を形式的に出すことができます。ここで $Lambda_0$ と $Lambda_N$ は $1 times 1$ の単位行列となるので省略しました。この形式を*Vidalの標準形*と呼びます。 @vidal2003vidal @vidal2004vidal

Vidalの標準形から始めて, 以下のような行列
$
  V_j = Lambda_j^(plus)
$
ここで, $Lambda_j^(plus)$ は $Lambda_j$ の擬似逆行列です。#footnote(
  [ランク $r$ の対角行列 $Lambda = "diag"[lambda_1, lambda_2, dots.c, lambda_r, 0, dots.c, 0]$ の疑似逆行列は特に, $Lambda^(plus) = "diag"[1 / lambda_1, 1 / lambda_2, dots.c, 1 / lambda_r, 0, dots.c, 0]$ として計算できます。]
)
したがって, 
$
  Lambda_j = Lambda_j V_j Lambda_j
$ <eq:Lambda-V-Lambda>
が成立します。Vidalの標準形に@eq:Lambda-V-Lambda を代入すると, 
$
  &#text([$Gamma_1^(sigma_1)$], fill: green) #text([$Lambda_1$], fill: yellow.darken(50%)) #text([$Gamma_2^(sigma_2)$], fill: green) #text([$Lambda_2$], fill: yellow.darken(50%)) dots.c #text([$Lambda_(N-1)$], fill: yellow.darken(50%)) #text([$Gamma_N^(sigma_N)$], fill: green)
  \
  =
  &#text([$Gamma_1^(sigma_1)$], fill: green)
  #text([$Lambda_1$], fill: yellow.darken(50%))
  #text([$V_1$], fill: purple)
  #text([$Lambda_1$], fill: yellow.darken(50%))
  #text([$Gamma_2^(sigma_2)$], fill: green)
  #text([$Lambda_2$], fill: yellow.darken(50%))
  #text([$V_2$], fill: purple)
  #text([$Lambda_2$], fill: yellow.darken(50%))
  dots.c
  #text([$Lambda_(N-1)$], fill: yellow.darken(50%))
  #text([$V_(N-1)$], fill: purple)
  #text([$Lambda_(N-1)$], fill: yellow.darken(50%))
  #text([$Gamma_N^(sigma_N)$], fill: green)
  \
  =
  &#text([$Psi_1^(sigma_1)$], fill: yellow.darken(50%))
  #text([$V_1$], fill: purple)
  #text([$Psi_2^(sigma_2)$], fill: yellow.darken(50%))
  #text([$V_2$], fill: purple)
  dots.c
  #text([$Psi_(N-1)^(sigma_(N-1))$], fill: yellow.darken(50%))
  #text([$V_(N-1)$], fill: purple)
  #text([$Psi_N^(sigma_N)$], fill: yellow.darken(50%))
$ <eq:Stoudenmire-inverse-standard-form>
が得られます。本書で, この形式は*Stoudenmireの逆標準形*と呼ぶことにします。ただし, この形式はVidalの標準形とほぼ同じ形式ですから, 基本的な発想は変わりません。ここで現れる
$
Psi_j^(sigma_j) = Lambda_(j-1) Gamma_j^(sigma_j) Lambda_j = A_j^(sigma_j) Lambda_j = Lambda_(j-1) B_j^(sigma_j)
$ <eq:Psi-def>
は@eq:ortho-centre-onedot のゲージで現れる直交中心 $Psi_j^(sigma_j)$ にほかなりません。この形式の最大の利点は, 密度行列の繰り込みを並列的に計算できることです。例として, $U = U_(1,2) + U_(2,3) + U_(3,4)$ という演算子を行列積状態に作用させて $U ket(Psi)$ を得ることを考えます。ここで, 簡単のため, $[U_(1,2), U_(2,3)] = 0, [U_(2,3), U_(3,4)] = 0$ とします。
$
  &#block(
    diagram(
    node-stroke: .1em,
    spacing: 1.2em,
    edge-stroke: .1em,
    node((0,0), [$Psi_1$], radius: 1em, fill: yellow),
    edge((0,0), "r", [$alpha_1$], "-", label-pos: 50%, label-sep: 0.3em),
    edge((0,0), "u", "-"),
    node((1,0), [$V_1$], radius: 1em, shape: Lshape, fill: purple),
    edge((1,0), "r", [$alpha_1$], "-", label-pos: 50%, label-sep: 0.3em),
    node((2,0), [$Psi_2$], radius: 1em, fill: yellow),
    edge((2,0), "r", [$alpha_2$], "-", label-pos: 50%, label-sep: 0.3em),
    edge((2,0), "u", "-"),
    node((3,0), [$V_2$], radius: 1em, shape: Lshape, fill: purple),
    edge((3,0), "r", [$alpha_2$], "-", label-pos: 50%, label-sep: 0.3em),
    edge((4,0), "r", [$alpha_3$], "-", label-pos: 50%, label-sep: 0.3em),
    node((4,0), [$Psi_3$], radius: 1em, fill: yellow),
    edge((4,0), "u", "-"),
    node((5,0), [$V_3$], radius: 1em, shape: Lshape, fill: purple),
    edge((5,0), "r", $alpha_3$, "-", label-pos: 50%, label-sep: 0.3em),
    node((6,0), [$Psi_4$], radius: 1em, fill: yellow),
    edge((6,0), "u", "-"),
    node(enclose: ((0, -1), (2, -1)), [$U_(1,2)$], corner-radius: 0.5em),
    edge((0,-1), "u,u", [$sigma_1$], "-", label-pos: 120%, label-side: left, label-sep: -0.5em),
    edge((2,-1), "u"),
    node(enclose: ((4, -1), (6, -1)), [$U_(3,4)$], corner-radius: 0.5em),
    edge((6,-1), "u,u", [$sigma_4$], "-", label-pos: 120%, label-side: left, label-sep: -0.5em),
    edge((4,-1), "u"),
    node(enclose: ((2, -2), (4, -2)), [$U_(2,3)$], corner-radius: 0.5em),
    edge((2,-2), "u", [$sigma_2$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
    edge((4,-2), "u", [$sigma_3$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  )
  )
  \
  =
  &#block(
  diagram(
    node-stroke: .1em,
    spacing: 1.2em,
    edge-stroke: .1em,
    edge((2,0), "r", [$alpha_2$], "-", label-pos: 50%, label-sep: 0.3em),
    node((3,0), [$V_2$], radius: 1em, shape: Lshape, fill: purple),
    edge((3,0), "r", [$alpha_2$], "-", label-pos: 50%, label-sep: 0.3em),
    node(enclose: ((0, 0), (2, 0)), [$Psi_(1,2)$], corner-radius: 0.5em, fill: yellow),
    edge((0,0), "u,u", [$sigma_1$], "-", label-pos: 120%, label-side: left, label-sep: -0.5em),
    edge((2,0), "u"),
    node(enclose: ((4, 0), (6, 0)), [$Psi_(3,4)$], corner-radius: 0.5em, fill: yellow),
    edge((6,0), "u,u", [$sigma_4$], "-", label-pos: 120%, label-side: left, label-sep: -0.5em),
    edge((4,0), "u"),
    node(enclose: ((2, -1), (4, -1)), [$U_(2,3)$], corner-radius: 0.5em),
    edge((2,-1), "u", [$sigma_2$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
    edge((4,-1), "u", [$sigma_3$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  )
  )
$ <eq:apply-nearest-neighbour>
ここで, $U_(1,2)$ と $U_(3,4)$ をはじめに縮約して $Psi_(1,2)$ と $Psi_(3,4)$ を得ました。作用前に $Psi_(2)$ が直交中心であったことから, $Psi_(1,2)$ の右側のテンソルは $B_3^(sigma_3) B_4^(sigma_4)$ であり, $Psi_(1,2)$ も直交中心です。同様に, 作用前の $Psi_3$ も直交中心でしたから, その左側のテンソルは$A_1^(sigma_1) A_2^(sigma_2)$ であり, $Psi_(3,4)$ も直交中心です。したがって, $Psi_(1,2)$ と $Psi_(3,4)$ の特異値分解による圧縮によるフロベニウスノルム誤差は, 全体の圧縮後のフロベニウスノルム誤差と一致します。したがって, 特異値分解によって
$
 #block(
    diagram(
  node-stroke: .1em,
  spacing: 1.2em,
  edge-stroke: .1em,
    node((0,0), [$tilde(A)_1$], shape: Ashape, fill: blue.lighten(20%)),
    edge((0,0), "r", [$alpha_1$], "-", label-pos: 50%, label-sep: 0.3em),
    edge((0,0), "u,u", [$sigma_1$], "-", label-pos: 120%, label-side: left, label-sep: -0.5em),
    node((1,0), [$tilde(Lambda)_1$], radius: 1em, shape: Lshape, fill: yellow),
    edge((1,0), "r", [$alpha_1$], "-", label-pos: 50%, label-sep: 0.3em),
    node((2,0), [$tilde(B)_2$], shape: Bshape, fill: red),
    edge((2,0), "r", [$alpha_2$], "-", label-pos: 80%, label-sep: 0.3em),
    edge((2,0), "u", "-"),
    node((3,0), [$V_2$], radius: 1em, shape: Lshape, fill: purple),
    edge((3,0), "r", [$alpha_2$], "-", label-pos: 20%, label-sep: 0.3em),
    edge((4,0), "r", [$alpha_3$], "-", label-pos: 50%, label-sep: 0.3em),
    node((4,0), [$tilde(A)_3$], shape: Ashape, fill: blue.lighten(20%)),
    edge((4,0), "u", "-"),
    node((5,0), [$tilde(Lambda)_3$], radius: 1em, shape: Lshape, fill: yellow),
    edge((5,0), "r", $alpha_3$, "-", label-pos: 50%, label-sep: 0.3em),
    node((6,0), [$tilde(B)_4$], shape: Bshape, fill: red),
    edge((6,0), "u,u", [$sigma_4$], "-", label-pos: 120%, label-side: left, label-sep: -0.5em),
    node(enclose: ((2, -1), (4, -1)), [$U_(2,3)$], corner-radius: 0.5em),
    edge((2,-1), "u", [$sigma_2$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
    edge((4,-1), "u", [$sigma_3$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
 )
 )
 \
  =
 #block(
  diagram(
  node-stroke: .1em,
  spacing: 1.2em,
  edge-stroke: .1em,
    node((0,0), [$tilde(Psi)_1$], radius: 1em, fill: yellow),
    edge((0,0), "r", [$alpha_1$], "-", label-pos: 50%, label-sep: 0.3em),
    edge((0,0), "u,u", [$sigma_1$], "-", label-pos: 120%, label-side: left, label-sep: -0.5em),
    node((1,0), [$tilde(V)_1$], radius: 1em, shape: Lshape, fill: purple),
    edge((1,0), "r", [$alpha_1$], "-", label-pos: 50%, label-sep: 0.3em),
    node((2,0), [$tilde(Psi)_2$], radius: 1em, fill: yellow),
    edge((2,0), "r", [$alpha_2$], "-", label-pos: 80%, label-sep: 0.3em),
    edge((2,0), "u", "-"),
    node((3,0), [$V_2$], radius: 1em, shape: Lshape, fill: purple),
    edge((3,0), "r", [$alpha_2$], "-", label-pos: 20%, label-sep: 0.3em),
    edge((4,0), "r", [$alpha_3$], "-", label-pos: 50%, label-sep: 0.3em),
    node((4,0), [$tilde(Psi)_3$], radius: 1em, fill: yellow),
    edge((4,0), "u", "-"),
    node((5,0), [$tilde(V)_3$], radius: 1em, shape: Lshape, fill: purple),
    edge((5,0), "r", $alpha_3$, "-", label-pos: 50%, label-sep: 0.3em),
    node((6,0), [$tilde(Psi)_4$], radius: 1em, fill: yellow),
    edge((6,0), "u,u", [$sigma_4$], "-", label-pos: 120%, label-side: left, label-sep: -0.5em),
    node(enclose: ((2, -1), (4, -1)), [$U_(2,3)$], corner-radius: 0.5em),
    edge((2,-1), "u", [$sigma_2$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
    edge((4,-1), "u", [$sigma_3$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
 )
 )
$
となります。ここで@eq:Lambda-V-Lambda と@eq:Psi-def を用いました。さらに, $U_(2,3)$ を縮約して $Psi_(2,3)$ を得ると, 
$
 #diagram(
  node-stroke: .1em,
  spacing: 1.2em,
  edge-stroke: .1em,
    node((0,0), [$tilde(Psi)_1$], radius: 1em, fill: yellow),
    edge((0,0), "r", [$alpha_1$], "-", label-pos: 50%, label-sep: 0.3em),
    edge((0,0), "u", [$sigma_1$], "-", label-pos: 180%, label-side: left, label-sep: -0.5em),
    node((1,0), [$tilde(V)_1$], radius: 1em, shape: Lshape, fill: purple),
    edge((1,0), "r", [$alpha_1$], "-", label-pos: 0%, label-sep: 0.3em),
    node(enclose: ((2,0), (4,0)), [$tilde(Psi)_(2,3)$], corner-radius: 0.5em, fill: yellow),
    edge((2,0), "u", [$sigma_2$], "-", label-pos: 180%, label-side: left, label-sep: -0.5em),
    edge((4,0), "u", [$sigma_3$], "-", label-pos: 180%, label-side: left, label-sep: -0.5em),
    edge((2,0), "u", "-"),
    edge((4,0), "u", "-"),
    edge((4,0), "r", [$alpha_3$], "-", label-pos: 100%, label-sep: 0.3em),
    node((5,0), [$tilde(V)_3$], radius: 1em, shape: Lshape, fill: purple),
    edge((5,0), "r", $alpha_3$, "-", label-pos: 50%, label-sep: 0.3em),
    node((6,0), [$tilde(Psi)_4$], radius: 1em, fill: yellow),
    edge((6,0), "u", [$sigma_4$], "-", label-pos: 180%, label-side: left, label-sep: -0.5em),
 )
$
を得ます。$tilde(Psi)_(2,3)$ も先と同じ論理で直交中心ですから, 特異値分解で圧縮できて
$
 #diagram(
  node-stroke: .1em,
  spacing: 1.2em,
  edge-stroke: .1em,
    node((0,0), [$tilde(Psi)_1$], radius: 1em, fill: yellow),
    edge((0,0), "r", [$alpha_1$], "-", label-pos: 50%, label-sep: 0.3em),
    edge((0,0), "u", [$sigma_1$], "-", label-pos: 180%, label-side: left, label-sep: -0.5em),
    node((1,0), [$tilde(V)_1$], radius: 1em, shape: Lshape, fill: purple),
    edge((1,0), "r", [$alpha_1$], "-", label-pos: 20%, label-sep: 0.3em),
    node((2,0), [$tilde(A)_2$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
    edge((2,0), "r", [$alpha_2$], "-", label-pos: 80%, label-sep: 0.3em),
    edge((2,0), "u", [$sigma_2$], "-", label-pos: 180%, label-side: left, label-sep: -0.5em),
    node((3,0), [$tilde(Lambda)_2$], radius: 1em, shape: Lshape, fill: yellow),
    edge((3,0), "r", [$alpha_2$], "-", label-pos: 20%, label-sep: 0.3em),
    edge((4,0), "r", [$alpha_3$], "-", label-pos: 80%, label-sep: 0.3em),
    node((4,0), [$tilde(B)_3$], radius: 1em, shape: Bshape, fill: red),
    edge((4,0), "u", [$sigma_3$], "-", label-pos: 180%, label-side: left, label-sep: -0.5em),
    node((5,0), [$tilde(V)_3$], radius: 1em, shape: Lshape, fill: purple),
    edge((5,0), "r", $alpha_3$, "-", label-pos: 50%, label-sep: 0.3em),
    node((6,0), [$tilde(Psi)_4$], radius: 1em, fill: yellow),
    edge((6,0), "u", [$sigma_4$], "-", label-pos: 180%, label-side: left, label-sep: -0.5em),
 )
 \
 #text([$=$], baseline: -2em)
 #diagram(
  node-stroke: .1em,
  spacing: 1.2em,
  edge-stroke: .1em,
    node((0,0), [$tilde(Psi)_1$], radius: 1em, fill: yellow),
    edge((0,0), "r", [$alpha_1$], "-", label-pos: 50%, label-sep: 0.3em),
    edge((0,0), "u", [$sigma_1$], "-", label-pos: 180%, label-side: left, label-sep: -0.5em),
    node((1,0), [$tilde(V)_1$], radius: 1em, shape: Lshape, fill: purple),
    edge((1,0), "r", [$alpha_1$], "-", label-pos: 50%, label-sep: 0.3em),
    node((2,0), [$tilde(tilde(Psi))_(2)$], radius: 1em, fill: yellow),
    edge((2,0), "r", [$alpha_2$], "-", label-pos: 80%, label-sep: 0.3em),
    edge((2,0), "u", [$sigma_2$], "-", label-pos: 180%, label-side: left, label-sep: -0.5em),
    node((3,0), [$tilde(V)_2$], radius: 1em, shape: Lshape, fill: purple),
    edge((3,0), "r", [$alpha_2$], "-", label-pos: 20%, label-sep: 0.3em),
    edge((4,0), "r", [$alpha_3$], "-", label-pos: 50%, label-sep: 0.3em),
    node((4,0), [$tilde(tilde(Psi))_(3)$], radius: 1em, fill: yellow),
    edge((4,0), "u", [$sigma_3$], "-", label-pos: 180%, label-side: left, label-sep: -0.5em),
    node((5,0), [$tilde(V)_3$], radius: 1em, shape: Lshape, fill: purple),
    edge((5,0), "r", $alpha_3$, "-", label-pos: 50%, label-sep: 0.3em),
    node((6,0), [$tilde(Psi)_4$], radius: 1em, fill: yellow),
    edge((6,0), "u", [$sigma_4$], "-", label-pos: 180%, label-side: left, label-sep: -0.5em),
 )
$
のような元のゲージに戻ります。さて, いま直交中心が全体に存在するという特性を活かして, $U_(1,2)$ と $U_(3,4)$ を縮約して $Psi_(1,2)$ と $Psi_(3,4)$ を更新, 繰り込みする操作は独立ですから, 並列に行うことができました。Vidalは*時間発展ブロック縮約法 (time-evolving block decimation; TEBD)* と呼ばれる@eq:Vidal-standard-form のゲージを用いた時間発展手法を提案しました。@vidal2003vidal @vidal2004vidal
この方法は最近接 (nearest-neighbour) 相互作用のハミルトニアン
$
  hat(H) = sum_(i=1)^(N-1) hat(h)_(i, i+1)
$
の時間発展を計算する際に, 時間推進演算子をトロッター分解し
$
  hat(U)(t) = exp(-i hat(H) t) approx product_(i=1)^(N-1) exp(-i hat(h)_(i, i+1) t)
$
$exp(-i hat(h)_(i, i+1) t)$ を並列的に作用させたあと, 繰り込みを行うことで効率的な時間発展を実現します。また, Stoudenmire と Whiteは $Psi$-$V$ 形式のゲージを導入して, 一般のハミルトニアンに対する変分最適化の並列化手法を提案しています。@stoudenmire2013white
また, 近接相互作用に限らない一般の時間推進演算子に対しても $Psi$-$V$ 形式のゲージを導入して並列化を実現しています。@secular2020jaksch #footnote([著者もこの時間発展の並列化手法を改良したものを導出し実装しましたが, トロッター分解誤差により時間ステップ幅を大きく取れないことや, 変分最適化とは異なり波動関数を連続的に変化させる必要があり, $V$ に現れる擬似逆行列の数値不安定性が課題であり, 必ずしもどんなハミルトニアンで実現できるという訳ではなさそうです。])
