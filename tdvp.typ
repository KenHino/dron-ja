#import "macro.typ": substack
#import "@preview/fletcher:0.5.8" as fletcher: diagram, node, edge
#import "@preview/physica:0.9.7": ket, bra, braket, hbar

#show quote.where(block: true): block.with(stroke: (left:2pt + gray, rest: none))
#let Ashape = fletcher.shapes.chevron.with(dir: right, fit: 0.2)
#let Bshape = fletcher.shapes.chevron.with(dir: left, fit: 0.2)
#let Lshape = fletcher.shapes.diamond.with(fit: 0.1)

== 時間依存変分原理 <sec:tdvp>

テンソルネットワーク状態を時間発展させる方法として歴史的には#text([@sec:operator-action])で示したように時間推進演算子 $hat(U)(Delta t) = exp(hat(H)/(i hbar) Delta t)$ の行列積演算子を行列積状態 $ket(Psi(Delta t)) = hat(U)(Delta t) ket(Psi(0))$
に作用させる方法が主流でした。例えば, #text([@sec:psi-v-form])で示したようにVidalによる時間発展ブロック縮約法 (time-evolving block decimation; TEBD) もこの一種です。しかしながら, #text([@sec:operator-action])で示したような時間推進演算子を作用させる方法は, 長距離相互作用を含むハミルトニアンの場合は次のような問題を抱えます。#footnote([ここでいう「長距離」とは行列積状態において, 離れたサイト同士の相互作用を含むことを指します。])
- 正確な時間推進演算子 $hat(U)(Delta t)$ を用意するのが難しい。実用的には, $exp(hat(H)/(i hbar) Delta t)$ をテイラー展開で近似するときに, 行列積演算子の冪乗や和の評価 $sum_(n=0)^(infinity) 1 / n! (hat(H)/(i hbar) Delta t)^n$ が必要になる。
- $hat(U)(Delta t)$ の結合次元 $D$ が $hat(H)$ の結合次元 $M$ に比べて膨大になる。このため, $hat(U)(Delta t) ket(Psi)$ の計算量, 繰り込み計算量が高くなる。
- (変分的に作用させる方法では) 時間ステップ毎に変分最適化を行う必要がある。
- $hat(U)(Delta t) ket(Psi)$ の結合次元を繰り込む際に, $ket(Psi)$ が時間に対して滑らかに接続することや, エネルギー期待値を保存することの保証がない。

こうした問題を解決すべくJ Haegeman, C Lubich, I Oseledets, B Vandereycken, F Verstraete は時間依存変分原理@eq:tdvp に基づいて, 行列積状態/テンソルトレインの多様体への射影演算子を用いた時間発展方法を提案しました。
@haegeman2016verstraete #footnote([ちなみに, LubichとOseledetsとVandereyckenは応用数理学の研究者です。彼らが応用数理の言葉で説明した文献 @lubich2015vandereycken も参考になります。物理学では行列積状態として知られますが, 応用数理学ではテンソルトレインの多様体として知られ, 二つの分野が密接に関連しています。])

=== 2自由度系
まず, 2自由度系の時間発展について考えましょう。すなわち行列 $A in bb(C)^(m times n)$ が写像 $cal(F): bb(C)^(m times n) -> bb(C)^(m times n)$ によって次のような運動方程式を満たすとします。
$
  ("d" A) / ("d" t) = cal(F)(A)
$
例えば, $F in bb(C)^(m n times m n)$ を用いて, $cal(F)(A) = "mat"(F "vec"(A))$ のように書ける場合, 
$
  A(t) = "mat"(exp(F t)"vec"(A(0))
$ <eq:eom-A>
と解けます。さて, $Y$ がランク $r$ の多様体 $cal(M)_r$ 上にあるとします。
$
  Y in cal(M)_r = {X in bb(C)^(m times n) | "rank"(X) = r}
$
$Y$ も $A$ と同じ運動方程式にしたがうとき, $Y(t)$ をどのようにして求めればよいでしょうか。最も愚直な方法は@eq:eom-A で得た $A(t)$ を特異値分解により最適なランク $r$ の行列に圧縮することですが, これは多次元のシュレディンガー方程式に拡張しようとすると先に述べたような問題点を抱えます。そこで多様体の運動方程式を導出する方法を考えます。

=== 変分法からの導出
$Y$ は $cal(M)_r$ 上にあるので, 特異値分解により
$
  Y = U Sigma V^dagger
$ <eq:svd-Y>
の形で表現できるはずです。ここで $U in "St"(r, m; bb(C))$, $Sigma in bb(C)^(r times r)$, $V in "St"(r, n; bb(C))$ です。この式の時間微分は
$
  dot(Y) = dot(U) Sigma V^dagger + U dot(Sigma) V^dagger + U Sigma dot(V)^dagger
$
です。行列積はゲージ自由度があるので, 
$
  U^dagger dot(U) = 0, V^dagger dot(V) = 0
$
を要請しておきます。つまり, $U$ や $V$ に平行な成分の時間発展は, 特異値分解で, $dot(Sigma)$ に委ねます。また, $cal(M)_r$ の $Y$ における接空間 (tangent space) $T_Y cal(M)_r$ の要素は
$
  delta Y = delta U Sigma V^dagger + U delta Sigma V^dagger + U Sigma delta V^dagger in T_Y cal(M)_r
$
と書けます。ここでもゲージ自由度があるので, 
$
  U^dagger delta U = 0, V^dagger delta V = 0
$
を要請しておきます。目標は運動方程式の (左辺)-(右辺) のフロベニウスノルム
$
  ||dot(Y) - cal(F)(Y)||
  =
  ||
  (dot(U) Sigma V^dagger + U dot(Sigma) V^dagger + U Sigma dot(V)^dagger) - cal(F)(Y)
  ||
$
を最小化することです。これを最小化するには, 接空間 $T_Y cal(M)_r$ の任意の元 $delta Y$ と $dot(Y)- cal(F)(Y)$ が直交すればよいので (ディラク--フレンケルの変分原理), 
$
  braket(delta Y, dot(Y)- cal(F)(Y)) = 0 quad forall delta Y in T_Y cal(M)_r
$ <eq:dirac-frenkel-two-degree>
を解けばよいです。はじめに, 
$
  braket(U delta Sigma V^dagger, dot(U) Sigma V^dagger + U dot(Sigma) V^dagger + U Sigma dot(V)^dagger - cal(F)(Y)) = 0
  \
  <=>
  braket(delta Sigma, 0 Sigma bb(1) + bb(1 )dot(Sigma) bb(1) + bb(1) Sigma 0 - U^dagger cal(F)(Y) V) = 0
  \
  <=>
  dot(Sigma) = U^dagger cal(F)(Y) V
$
として $Sigma(t)$ の運動方程式を得ます。次に, 
$
  braket(delta U Sigma V^dagger, dot(U) Sigma V^dagger + U dot(Sigma) V^dagger + U Sigma dot(V)^dagger - cal(F)(Y)) = 0
  \
  <=>
  braket(delta U, dot(U)  - cal(F)(Y) V Sigma^(-1)) = 0 quad (because V^dagger V = bb(1), delta U U^dagger = 0)
  \
  <=>
  dot(U) = (bb(1) - U U^dagger) cal(F)(Y) V Sigma^(-1) quad (because delta U, dot(U) perp U)
$
$
  braket(U Sigma delta V^dagger, dot(U) Sigma V^dagger + U dot(Sigma) V^dagger + U Sigma dot(V)^dagger - cal(F)(Y)) = 0
  \
  <=>
  braket(delta V^dagger, dot(V)^dagger - Sigma^(-1) U^dagger cal(F)(Y) V) = 0
  \
  <=>
  dot(V)^dagger = Sigma^(-1) U^dagger cal(F)(Y) (bb(1)-V^dagger V)\
  <=>
  dot(V) = (bb(1)-V V^dagger) (cal(F)(Y))^dagger U (Sigma^(-1))^dagger
$
として $U(t), V(t)$ の運動方程式を得ます。これらの運動方程式は数値的に解けますが, $Sigma$ の逆行列を含むため, 正則化をしないと小さな特異値が出るような場面で不安定になります。#footnote([タッカー形式の多配置時間依存ハートリー (MCTDH) 法の時間発展では, まさにディラク--フレンケルの変分原理からタッカー形式の波動関数の時間発展方程式を導出しますが, 同様に逆行列を含むため正則化が必要になります。@wang2018meyer @meyer2018wang
参考文献 @bonfanti2018burghardt では, MCTDH波動関数の時間発展を射影演算子を用いて再考しています。
また, 階層タッカー形式の波動関数についても参考文献 @bauernfeind2020aichhorn で射影演算子を用いた時間発展方法を提案しています。
MCTDH波動関数の運動方程式の導出は参考文献 @hdmeyer2011hdmeyer が丁寧です。
])

=== 射影演算子を用いた導出 <sec:projection-operator-two-degree>

#figure(
  caption: [多様体 $cal(M)_"TT" subset cal(M)_"Hilbert"$ の要素 $Y in cal(M)_"TT"$ における接空間 $T_Y cal(M)_"TT"$ へ $cal(F)(Y)$ を射影する演算子 $hat(cal(P))_(T_Y cal(M)_"TT")$ の模式図。ここで $gamma(t)$ は $t=0$ で $Y$ を通る $cal(M)_"TT"$ 上の滑らかな軌跡とします。$cal(F)(Y)$ 方向に $Y$ を変化させると多様体 $cal(M)_"TT"$ 上で滑らかに接続できなくなるので, $hat(cal(P))_(T_Y cal(M)_"TT")$ によって $cal(F)(Y)$ を接空間 $T_Y cal(M)_"TT"$ 上に戻します。これとは別に, 速度ベクトルを保ったまま $T_Y cal(M) -> cal(M)$ へ移す操作はレトラクションと呼ばれます。],
  image("figures/manifold.pdf", width: 80%),
)

逆行列を含まない形式の時間発展方法を導出してみましょう。ディラク--フレンケルの変分原理@eq:dirac-frenkel-two-degree は射影演算子 $hat(cal(P))_(T_Y cal(M)_r): CC^(m times n) -> T_Y cal(M)_r$ を用いて
$
  dot(Y) = hat(cal(P))_(T_Y cal(M)_r) [cal(F)(Y)]
$
と定義しているとも解釈できます。接空間 $T_Y cal(M)_r$ と射影演算子 $hat(cal(P))_(T_Y cal(M)_r)$ の意味を考えてみましょう。接空間 $T_Y cal(M)_r$ は, $Y$ を通る滑らかな曲線
$gamma: (-epsilon, epsilon) -> cal(M)_r$ の速度ベクトル $dot(gamma)(0)$ 全体からなる空間として定義されます。したがって, $Y$ がパラメータ $t$ によって $cal(M)_r$ の中を滑らかに動くとき, その微小変位 $delta Y = dot(gamma)(0) delta t$ は接空間 $T_Y cal(M)_r$ の要素になっています。この意味で, $cal(M)_r$ の中にとどまるような微小変位は, すべて $T_Y cal(M)_r$ に属すると言うことができます。一方, $hat(cal(P))_(T_Y cal(M)_r)$ は周囲の線形空間の任意の変位ベクトルを接空間 $T_Y cal(M)_r$ へ射影する線形演算子です。
したがって, 任意の変位 $delta Z$ に対して, その多様体に沿った成分は $hat(cal(P))_(T_Y cal(M)_r) delta Z$ と書けます。

いま, $Y$ が $cal(M)_r$ の中にいるとき, @eq:svd-Y のように特異値分解できるとします。ここで, どんな行列 $Z in CC^(m times n)$ でも, 
$
  Z = (U U^dagger + U_(perp) U_(perp)^dagger) Z (V V^dagger + V_(perp) V_(perp)^dagger)
$
と記述できます。ここで $U_(perp), V_(perp)$ は $Y$ の特異値分解で使われなかった左右特異ベクトルを並べた行列です。この式の右辺を展開すると, 4つの項が出てきます。

- $U U^dagger Z V V^dagger$ は $Y$ と左右特異ベクトルを共有する高々ランク $r$ の行列です。
- $U_(perp) U_(perp)^dagger Z V V^dagger$ は $Y$ と右特異ベクトルを共有する高々ランク $r$ の行列です。
- $U U^dagger Z V_(perp) V_(perp)^dagger$ は $Y$ と左特異ベクトルを共有する高々ランク $r$ の行列です。
- $U_(perp) U_(perp)^dagger Z V_(perp) V_(perp)^dagger$ は $Y$ と左右どちらも特異ベクトルを共有しません。

したがって, $U_(perp) U_(perp)^dagger delta Y V_(perp) V_(perp)^dagger = 0$ が $delta Y in T_Y cal(M)_r$ となる条件です。ですから, 射影演算子は
$
  hat(cal(P))_(T_Y cal(M)_r)[Z]
  &= U U^dagger Z V V^dagger + U_(perp) U_(perp)^dagger Z V V^dagger + U U^dagger Z V_(perp) V_(perp)^dagger
  \
  &= Z V V^dagger - U U^dagger Z V V^dagger + U U^dagger Z
  \
$ <eq:projection-operator-two-degree>
と定めれば, $cal(F)(Y)$ を射影演算子で $T_Y cal(M)_r$ 上に戻せます。この射影は次のようにも記述できます。
$
  hat(cal(P))_(T_Y cal(M)_r)[Z] = 
  U_(perp) U_(perp)^dagger Z V V^dagger
  + U U^dagger Z hat(bb(1))
$ <eq:projection-operator-2>
いま, $Y = (U Sigma) V^dagger = K V^dagger = K L$ の変分について
$
  delta Y = delta K L + K delta L
$
であり, ゲージ自由度に対して $tr[delta K^prime U^dagger]=0$ と制約を課します。すると, 
$
  delta Y 
  &= delta K V^dagger + U Sigma delta L \
  &= (delta K^prime + U delta C) V^dagger + U Sigma delta L \
  &= delta K^prime V^dagger + U (delta C V^dagger + Sigma delta L) \
  &= delta K^prime V^dagger + U delta L^prime
$
となります。$Z in CC^(m times n)$ を $delta Y in T_Y cal(M)_r$ と同じような形式にするための射影演算子を考えればよく, $tr[delta K^prime U^dagger] = 0$ という制約から
$delta K^prime V^dagger$ の変分を与える射影は $U_(perp) U_(perp)^dagger Z V V^dagger$ です。また, $U delta L^prime$ の変分を与える射影は $U U^dagger Z hat(bb(1))$ です。ここで $hat(bb(1))$ が出てくるのは, 一番右端の変分 $delta L^prime$ にはゲージ制約を課さないためです。よって@eq:projection-operator-2 が $tr[delta K^prime U^dagger] = 0$ を満たすようなゲージの元で, 低ランク多様体の接空間に射影するようなものになっていることがわかります。2自由度系については, 参考文献 @lubich2014oseledets を参照してください。

=== 行列積状態への拡張
@eq:projection-operator-two-degree を行列積状態に拡張してみましょう。目標は
$
  i hbar partial / (partial t) ket(Psi(t)) = hat(cal(P))_(T_ket(Psi) cal(M)_m) hat(H) ket(Psi(t))
$
の時間発展を導くことです。ここで, $ket(Psi(t)) in cal(M)_m$ は結合次元 $m$ の行列積状態, $cal(M)_m$ は結合次元 $m$ の行列積状態の多様体, $T_ket(Psi) cal(M)_m$ は $ket(Psi)$ における $cal(M)_m$ の接空間, $hat(cal(P))_(T_ket(Psi) cal(M)_m)$ は $ket(Psi)$ における $cal(M)_m$ の接空間の射影演算子です。また, $hat(H)$ は行列積演算子で表されたハミルトニアンです。

まず, 2自由度系を図表表現にして書いてみましょう。
$
  ket(Psi) &= Psi_1^(sigma_1) B_2^(sigma_2) ket(sigma_1 sigma_2) = A_1^(sigma_1) Lambda_1 B_2^(sigma_2) ket(sigma_1 sigma_2) = A_1^(sigma_1) Psi_2^(sigma_2) ket(sigma_1 sigma_2)
  \
  &=
#block(
diagram(
  node-stroke: .1em,
  spacing: 1.2em,
  edge-stroke: .1em,
  node((0,0), [$Psi$], radius: 1em, fill: yellow),
  edge((0,0), "r", [$alpha_1$], "-", label-pos: 50%, label-sep: 0.3em),
  edge((0,0), "u", [$sigma_1$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  node((1,0), [$B$], radius: 1em, shape: Bshape, fill: red),
  edge((1,0), "u", [$sigma_2$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
)
)
  =
#block(
diagram(
  node-stroke: .1em,
  spacing: 1.2em,
  edge-stroke: .1em,
  node((0,0), [$A$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((0,0), "r", [$alpha_1$], "-", label-pos: 50%, label-sep: 0.3em),
  edge((0,0), "u", [$sigma_1$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  node((1,0), [$Lambda$], radius: 1em, shape: Lshape, fill: yellow),
  edge((1,0), "r", [$alpha_1$], "-", label-pos: 50%, label-sep: 0.3em),
  node((2,0), [$B$], radius: 1em, shape: Bshape, fill: red),
  edge((2,0), "u", [$sigma_2$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
)
)
  =
#block(
diagram(
  node-stroke: .1em,
  spacing: 1.2em,
  edge-stroke: .1em,
  node((0,0), [$A$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((0,0), "r", [$alpha_1$], "-", label-pos: 50%, label-sep: 0.3em),
  edge((0,0), "u", [$sigma_1$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  node((1,0), [$Psi$], radius: 1em, fill: yellow),
  edge((1,0), "u", [$sigma_2$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
)
)

$
のような左右正準形で書いてみます。このとき, 射影演算子は
$
  hat(cal(P))_(T_ket(Psi) cal(M)_m)
  &= ket(sigma_1) bra(sigma_1) times.o B_2^(sigma_2) ket(sigma_2) bra(sigma_2) (B_2^sigma_2)^dagger
  \
  &quad - A_1^(sigma_1) ket(sigma_1) bra(sigma_1) (A_1^(sigma_1))^dagger times.o B_2^(sigma_2) ket(sigma_2) bra(sigma_2) (B_2^sigma_2)^dagger
  \
  &quad + A_1^(sigma_1) ket(sigma_1) bra(sigma_1) (A_1^(sigma_1))^dagger times.o ket(sigma_2) bra(sigma_2)
  \
  &=: hat(bb(1))_L times.o hat(cal(P))_R - hat(cal(P))_L times.o hat(cal(P))_R + hat(cal(P))_L times.o hat(bb(1))_R
  \
  &=
#block(
diagram(
  node-stroke: .1em,
  spacing: 0.6em,
  edge-stroke: .1em,
  node((-1,-1), [$sigma_1$], radius: 1em, fill: none, stroke: 0em),
  edge((-1,-1), "d,d,d"),
  node((-1,2), [$sigma_1^prime$], radius: 1em, fill: none, stroke: 0em),
  node((1,0), [$B$], radius: 1em, shape: Bshape, fill: red),
  edge((1,0), "l,d,r", [$alpha_1$], "-", label-pos: 50%, label-sep: -0.2em, label-side: left),
  edge((1,0), "u"),
  node((1,2), [$sigma_2^prime$], radius: 1em, fill: none, stroke: 0em),
  node((1,1), [$B^ast$], radius: 1em, shape: Bshape, fill: red),
  edge((1,1), "d"),
  node((1,-1), [$sigma_2$], radius: 1em, fill: none, stroke: 0em),
  node((2,0.5), [$-$], fill: none, stroke: 0em),
  node((3,0), [$A$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((3,0), "r,d,l", [$alpha_1$], "-", label-pos: 50%, label-sep: -0.2em, label-side: right),
  edge((3,0), "u"),
  node((3,2), [$sigma_1^prime$], radius: 1em, fill: none, stroke: 0em),
  node((3,1), [$A^ast$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((3,1), "d"),
  node((3,-1), [$sigma_1$], radius: 1em, fill: none, stroke: 0em),
  node((6,0), [$B$], radius: 1em, shape: Bshape, fill: red),
  edge((6,0), "l,d,r", [$alpha_1$], "-", label-pos: 50%, label-sep: -0.2em, label-side: left),
  edge((6,0), "u"),
  node((6,2), [$sigma_2^prime$], radius: 1em, fill: none, stroke: 0em),
  node((6,1), [$B^ast$], radius: 1em, shape: Bshape, fill: red),
  edge((6,1), "d"),
  node((6,-1), [$sigma_2$], radius: 1em, fill: none, stroke: 0em),
  node((7,0.5), [$-$], fill: none, stroke: 0em),
  node((8,0), [$A$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((8,0), "r,d,l", [$alpha_1$], "-", label-pos: 50%, label-sep: -0.2em, label-side: right),
  edge((8,0), "u"),
  node((8,2), [$sigma_1^prime$], radius: 1em, fill: none, stroke: 0em),
  node((8,1), [$A^ast$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((8,1), "d"),
  node((8,-1), [$sigma_1$], radius: 1em, fill: none, stroke: 0em),
  node((10,-1), [$sigma_2$], radius: 1em, fill: none, stroke: 0em),
  edge((10,-1), "d,d,d"),
  node((10,2), [$sigma_2^prime$], radius: 1em, fill: none, stroke: 0em),
)
)
$
と書けます。よって時間発展は
$
  &ket(Psi(t+Delta t)) \
  &= exp(hat(cal(P))_(T_ket(Psi(t)) cal(M)_m) hat(H)/(i hbar) Delta t) ket(Psi(t))
  \
  &=
  exp(hat(bb(1))_L times.o hat(cal(P))_R hat(H)/(i hbar) (Delta t)/2)
  exp(-hat(cal(P))_L times.o hat(cal(P))_R hat(H)/(i hbar) (Delta t)/2)
  exp(hat(cal(P))_L times.o hat(bb(1))_R hat(H)/(i hbar) Delta t)
  \
  &quad
  exp(-hat(cal(P))_L times.o hat(cal(P))_R hat(H)/(i hbar) (Delta t)/2)
  exp(hat(bb(1))_L times.o hat(cal(P))_R hat(H)/(i hbar) (Delta t)/2)
  ket(Psi(t))
  + cal(O)(Delta t^3)
$
のようにトロッター分解で評価できます。#footnote([通常のトロッター分解 $exp((A+B)h) approx exp(A h) exp(B h)$ では, 局所誤差は $cal(O)(h^2)$ ですが, $exp(A h/2) exp(B h) exp(A h/2)$ では, 局所誤差を $cal(O)(h^3)$ に抑えることができます。最終的には, 総ステップ $N prop 1/h$ をとるので, $cal(O)(h^2)$ の誤差になります。])

1. 初期状態の用意

  はじめに初期状態を
  $
    ket(Psi) = Psi_1^(sigma_1) B_2^(sigma_2) ket(sigma_1 sigma_2) =
    #block(
diagram(
  node-stroke: .1em,
  spacing: 1.2em,
  edge-stroke: .1em,
  node((0,0), [$Psi$], radius: 1em, fill: yellow),
  edge((0,0), "r", [$alpha_1$], "-", label-pos: 50%, label-sep: 0.3em),
  edge((0,0), "u", [$sigma_1$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  node((1,0), [$B$], radius: 1em, shape: Bshape, fill: red),
  edge((1,0), "u", [$sigma_2$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
)
)
  $
  とします。

2. 左端の $(Delta t)/2$ 順伝搬
  $
    exp(hat(bb(1))_L times.o hat(cal(P))_R hat(H)/(i hbar) (Delta t)/2)
    ket(Psi(t))
  $
  の時間発展を考えてみましょう。
  $
    hat(bb(1))_L times.o hat(cal(P))_R hat(H) ket(Psi) =
    #block(
diagram(
  node-stroke: .1em,
  spacing: 1.2em,
  edge-stroke: .1em,
  node((-1,0), [$Psi$], radius: 1em, fill: yellow),
  edge((-1,0), "r,r"),
  edge((-1,0), "u"),
  node((-1,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%)),
  edge((-1,-1), "r,r"),
  edge((-1,-1), "u,u,u"),
  node((1,0), [$B$], radius: 1em, shape: Bshape, fill: red),
  edge((1,0), "u"),
  node((1,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%)),
  node((1,-3), [$B$], radius: 1em, shape: Bshape, fill: red),
  edge((1,-3), "l,d,r"),
  edge((1,-3), "u"),
  node((1,-2), [$B^ast$], radius: 1em, shape: Bshape, fill: red),
  edge((1,-1), "u"),
  node(enclose:((-1,0), (1, -2)), fill: orange.lighten(80%), corner-radius: 0.5em),
)
)
  =
  #block(
diagram(
  node-stroke: .1em,
  spacing: 1.2em,
  edge-stroke: .1em,
  node((-1,0), [$Psi^prime$], radius: 1em, fill: yellow),
  node(enclose:((-1,0), (-1,0)), fill: orange.lighten(80%), corner-radius: 0.5em),
  edge((-1,0), "r,r"),
  edge((-1,0), "u"),
  node((1,0), [$B$], radius: 1em, shape: Bshape, fill: red),
  edge((1,0), "u"),
)
)
  $
  となりますから, これは直交中心 $Psi_1^(sigma_1)$ を有効ハミルトニアン
  $
    hat(H)_"eff" = sum_(sigma_2, sigma_2^prime)
    W_1^(sigma_1, sigma_1^prime)
    (B_2^(sigma_2^prime))^ast
    W_2^(sigma_2, sigma_2^prime)
    B_2^(sigma_2)
    =
    #block(
diagram(
  node-stroke: .1em,
  spacing: 1.2em,
  edge-stroke: .1em,
  node((-1,0), [], radius: 1em, fill: none, stroke: 0em),
  node((-1,-2), [], radius: 1em, fill: none, stroke: 0em),
  edge((-1,0), "r,r"),
  edge((-1,0), "u"),
  node((-1,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%)),
  edge((-1,-1), "r,r"),
  edge((-1,-1), "u"),
  node((1,0), [$B$], radius: 1em, shape: Bshape, fill: red),
  edge((1,0), "u"),
  node((1,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%)),
  edge((1,-1), "u"),
  node((1,-2), [$B^ast$], radius: 1em, shape: Bshape, fill: red),
  edge((1,-2), "l,l"),
)
    )
  $
  で時間発展させることに対応します。密度行列繰り込み群法の変分最適化のときと同じように, 有効ハミルトニアンの行列要素をすべて用意して#text([@sec:exact-diagonalization])のように対角化して時間発展させてもよいですし, 大きさが大きい場合は#text([@sec:lanczos-time-evolution])のように有効ハミルトニアンを直交中心に対する作用素として, クリロフ部分空間法で時間発展させてもよいです。後者の場合, すべての行列要素を用意する必要がないので, 計算量が低くなります。最終的に $Psi_1^(sigma_1)$ を有効ハミルトニアンで $+ (Delta t)/2$ だけ時間発展させた結果が $tilde(Psi)_1^(sigma_1)$ になったとします。#footnote([$tilde$ の本数が $+(Delta t)/2$ の時間発展を意味するようにとりました。])

3. 中心の $(Delta t)/2$ 逆伝搬

  次にQR分解で直交中心を移動します。
  $
    tilde(Psi)_1^(sigma_1) B_2^(sigma_2) = Q_1^(sigma_1) R_1 B_2^(sigma_2) := tilde(A)_1^(sigma_1) tilde(Sigma)_1 B_2^(sigma_2)
  $
  そして
  $
    exp(-hat(cal(P))_L times.o hat(cal(P))_R hat(H)/(i hbar) (Delta t)/2)
    ket(Psi(t))
  $
  による逆伝搬を行います。
  $
    hat(cal(P))_L times.o hat(cal(P))_R hat(H) ket(Psi) =
    #block(
diagram(
  node-stroke: .1em,
  spacing: 0.8em,
  edge-stroke: .1em,
  node((-2,0), [$tilde(A)$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((-2,0), "r,r"),
  edge((-2,0), "u"),
  node((-2,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%)),
  edge((-2,-1), "r,r"),
  edge((-2,-1), "u"),
  node((-2,-2), [$tilde(A)^ast$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((-2,-2), "r,u,l"),
  node((-2,-3), [$tilde(A)$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((-2,-3), "u"),
  node((0,0), [$tilde(Sigma)$], width: 1.5em, height: 1.5em, fill: yellow, corner-radius: 0.5em),
  edge((0,0), "r,r"),
  edge((0,-1), "r,r"),
  node((2,0), [$B$], radius: 1em, shape: Bshape, fill: red),
  edge((2,0), "u"),
  node((2,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%)),
  node((2,-3), [$B$], radius: 1em, shape: Bshape, fill: red),
  edge((2,-3), "l,d,r"),
  edge((2,-3), "u"),
  node((2,-2), [$B^ast$], radius: 1em, shape: Bshape, fill: red),
  edge((2,-1), "u"),
  node(enclose:((-2,0), (2, -2)), fill: orange.lighten(80%), corner-radius: 0.5em),
)
)
  =
    #block(
diagram(
  node-stroke: .1em,
  spacing: 1.0em,
  edge-stroke: .1em,
  node((-1,0), [$tilde(A)$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((-1,0), "r"),
  edge((-1,0), "u"),
  node((0,0), [$tilde(Sigma)^prime$], width: 1.5em, height: 1.5em, fill: yellow, corner-radius: 0.5em),
  edge((0,0), "r"),
  node((1,0), [$B$], radius: 1em, shape: Bshape, fill: red),
  edge((1,0), "u"),
  node(enclose:((0,0), (0, 0)), fill: orange.lighten(80%), corner-radius: 0.5em),
)
)
  $
  となりますから, これは直交中心 $Sigma_1$ を有効ハミルトニアン
  $
    hat(H)_"eff" &= sum_(sigma_1, sigma_1^prime, \ sigma_2, sigma_2^prime)
    tilde(A)_1^(sigma_1)
    W_1^(sigma_1, sigma_1^prime)
    (tilde(A)_1^(sigma_1^prime))^ast
    B_2^(sigma_2)
    W_2^(sigma_2, sigma_2^prime)
     (B_2^(sigma_2^prime))^ast
     \
    &=
    #block(
diagram(
  node-stroke: .1em,
  spacing: 0.4em,
  edge-stroke: .1em,
  node((-0,0), [], radius: 1em, fill: none, stroke: 0em),
  node((-0,-2), [], radius: 1em, fill: none, stroke: 0em),
  node((-1,0), [$tilde(A)$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((-1,0), "r"),
  edge((-1,-2), "r"),
  edge((-1,0), "u"),
  node((-1,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%)),
  edge((-1,-1), "r,r"),
  edge((-1,-1), "u"),
  node((-1,-2), [$tilde(A)^ast$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((1,0), "l"),
  node((1,0), [$B$], radius: 1em, shape: Bshape, fill: red),
  edge((1,0), "u"),
  node((1,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%)),
  edge((1,-1), "u"),
  node((1,-2), [$B^ast$], radius: 1em, shape: Bshape, fill: red),
  edge((1,-2), "l"),
)
    )
  $
  で時間発展させることに対応します。$tilde(Sigma)_1$ が有効ハミルトニアンで $- (Delta t)/2$ だけ時間発展させた結果が $Sigma_1$ になったとします。

4. 右端の順伝搬

  さらに, $ket(Psi)$ の直交中心を右端に移動します。
  $
    tilde(A)_1^(sigma_1) Sigma_1 B_2^(sigma_2) = tilde(A)_1^(sigma_1) Psi_2^(sigma_2)
  $
  これまでと同じように, 
  $
    exp(hat(cal(P))_L times.o hat(bb(1))_R hat(H)/(i hbar) Delta t)
    ket(Psi(t))
  $
  による伝搬を行います。
  $
    hat(cal(P))_L times.o hat(bb(1))_R hat(H) ket(Psi) =
    #block(
diagram(
  node-stroke: .1em,
  spacing: 1.2em,
  edge-stroke: .1em,
  node((-1,0), [$tilde(A)$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((-1,0), "r,r"),
  edge((-1,0), "u"),
  node((-1,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%)),
  edge((-1,-1), "r,r"),
  edge((-1,-1), "u,u,u"),
  node((1,0), [$Psi$], radius: 1em, fill: yellow),
  edge((1,0), "u"),
  node((1,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%)),
  node((-1,-3), [$tilde(A)$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((-1,-3), "r,d,l"),
  edge((-1,-3), "u"),
  node((-1,-2), [$tilde(A)^ast$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((-1,-1), "u"),
  node(enclose:((-1,-2), (1, 0)), fill: orange.lighten(80%), corner-radius: 0.5em),
)
)
  =
  #block(
diagram(
  node-stroke: .1em,
  spacing: 1.2em,
  edge-stroke: .1em,
  node((-1,0), [$tilde(A)$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((-1,0), "r,r"),
  edge((-1,0), "u"),
  node((1,0), [$Psi^prime$], radius: 1em, fill: yellow),
  edge((1,0), "u"),
  node(enclose:((1,0), (1,0)), fill: orange.lighten(80%), corner-radius: 0.5em),
)
)
  $
  となりますから, これは直交中心 $Psi_2^(sigma_2)$ を有効ハミルトニアン
  $
    hat(H)_"eff" = sum_(sigma_1, sigma_1^prime)
    (tilde(A)_1^(sigma_1))^ast
    W_1^(sigma_1, sigma_1^prime)
    tilde(A)_1^(sigma_1^prime)
    W_2^(sigma_2, sigma_2^prime)
    =
    #block(
diagram(
  node-stroke: .1em,
  spacing: 1.2em,
  edge-stroke: .1em,
  node((1,0), [], radius: 1em, fill: none, stroke: 0em),
  node((1,-2), [], radius: 1em, fill: none, stroke: 0em),
  edge((-1,0), "r,r"),
  edge((-1,0), "u"),
  node((-1,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%)),
  edge((-1,-1), "r,r"),
  edge((-1,-1), "u"),
  node((-1,0), [$tilde(A)$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((1,0), "u"),
  node((1,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%)),
  edge((1,-1), "u"),
  node((-1,-2), [$tilde(A)^ast$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((1,-2), "l,l"),
)
    )
  $
  で時間発展させることに対応します。
  $Psi_2^(sigma_2)$ が有効ハミルトニアンで $+ Delta t$ だけ時間発展させた結果が $tilde(tilde(Psi))_2^(sigma_2)$ になったとします。

5. 中心の逆伝搬

  3. のときと同じ操作を行います。まず
  $
    tilde(A)_1^(sigma_1) tilde(tilde(Psi))_2^(sigma_2) = tilde(A)_1^(sigma_1) L Q_2^(sigma_2) = tilde(A)_1^(sigma_1) tilde(tilde(Sigma))_1 tilde(tilde(B))_2^(sigma_2)
  $
  とゲージ変換を行います。直交中心 $tilde(tilde(Sigma))_1$ を $tilde(A)_1^(sigma_1), tilde(tilde(B))_2^(sigma_2)$ からなる環境テンソルの有効ハミルトニアンで $- (Delta t)/2$ だけ時間発展させて, $tilde(Sigma)_1$ を得ます。

6. 左端の順伝搬

  2. のときと同じ操作を行います。まず
  $
    tilde(A)_1^(sigma_1) tilde(Sigma)_1 tilde(tilde(B))_2^(sigma_2) = tilde(Psi)_1^(sigma_1) tilde(tilde(B))_2^(sigma_2)
  $
  とゲージ変換を行います。直交中心 $tilde(Psi)_1^(sigma_1)$ を $tilde(tilde(B))_2^(sigma_2)$ からなる環境テンソルの有効ハミルトニアンで $+ (Delta t)/2$ だけ時間発展させて, $tilde(tilde(Psi))_1^(sigma_1)$ を得ます。


これにより, $ket(Psi(t+Delta t)) = tilde(tilde(Psi))_1^(sigma_1) tilde(tilde(B))_2^(sigma_2) ket(sigma_1 sigma_2)$ が得られました。

ここまでくると多自由度系に拡張するのも難しくありません。行列積状態は
$
   ket(Psi) = A_1^(sigma_1) dots.c A_(j-1)^(sigma_(j-1)) Psi_j^(sigma_j) B_(j+1)^(sigma_(j+1)) dots.c B_N^(sigma_N) ket(sigma_1 dots.c sigma_j dots.c sigma_N)
$
と表せますから, @sec:projection-operator-two-degree の最後に述べた, ゲージ固定のアイディアを用います。つまり変分
$
  ket(delta Psi) = sum_(j=1)^(N) {
  [product_(n=1)^(j-1) A_(n)^(sigma_n)] 
  delta Psi_j^(sigma_j) 
  [product_(n=j+1)^(N) B_(n)^(sigma_n)]
  } ket(sigma_1 dots.c sigma_j dots.c sigma_N)
$
を考えるには, $j=1,2,...,N-1$ の直交中心の変分はゲージ自由度を
$
  tr[delta Psi_j^(sigma_j) (A_(j)^(sigma_j))^dagger] = 0 quad forall j=1,2,...,N-1
$
と制約を課します。一番最後の $N$ 番目のサイトの直交中心の変分にはゲージ制約を課しません。すると, 
$
  hat(cal(P))_(T_ket(Psi(t)) cal(M)_m) [Z] 
  &=
  sum_(j=1)^(N-1) {[product_(n=1)^(j-1) A_(n)^(sigma_n) (A_(n)^(sigma_n))^dagger] 
  A_(j,perp)^(sigma_j) (A_(j,perp)^(sigma_j))^dagger
  Z [product_(n=j+1)^(N) B_(n)^(sigma_n) (B_(n)^(sigma_n))^dagger]
  }
  \
  &quad + [product_(n=1)^(N-1) 
  A_(n)^(sigma_n)(A_(n)^(sigma_n))^dagger] Z 
  \
  &=
  sum_(j=1)^N {
  [product_(n=1)^(j-1) A_(n)^(sigma_n) (A_(n)^(sigma_n))^dagger] 
  Z [product_(n=j+1)^(N) B_(n)^(sigma_n) (B_(n)^(sigma_n))^dagger]
  }
  \
  &quad
  - sum_(j=1)^(N-1) {
  [product_(n=1)^(j) A_(n)^(sigma_n) (A_(n)^(sigma_n))^dagger] 
  Z
  [product_(n=j+1)^(N) B_(n)^(sigma_n) (B_(n)^(sigma_n))^dagger]
  } 
  \
  &quad (because A_(j,perp)^(sigma_j) (A_(j,perp)^(sigma_j))^dagger = bb(1) - A_(j)^(sigma_j) (A_(j)^(sigma_j))^dagger)
$ <eq:projection-operator-tensor-train>
と表せます。射影演算子を正確にかけば, 
$
  hat(cal(P))_(T_ket(Psi(t)) cal(M)_m) = 
  sum_(j=1)^(N) hat(cal(P))_L^[1:j-1] times.o hat(bb(1))_j times.o hat(cal(P))_R^[j+1:N]
  - sum_(j=1)^(N-1) hat(cal(P))_L^[1:j] times.o hat(cal(P))_R^[j+1:N]
  \
  hat(cal(P))_L^[1:j] = A_1^(sigma_1) dots.c A_(j)^(sigma_(j)) ket(sigma_1 dots.c sigma_(j)) bra(sigma_1 dots.c sigma_(j)) (A_1^(sigma_1))^dagger dots.c (A_(j)^(sigma_j))^dagger
  \
  hat(cal(P))_R^[j+1:N] = B_(j+1)^(sigma_(j+1)) dots.c B_N^(sigma_N) ket(sigma_(j+1) dots.c sigma_N) bra(sigma_(j+1) dots.c sigma_N) (B_(j+1)^(sigma_(j+1)))^dagger dots.c (B_N^(sigma_N))^dagger
$
と表現できます。@haegeman2016verstraete
$hat(cal(P))_L^[1:j-1] times.o hat(bb(1))_j times.o hat(cal(P))_R^[j+1:N]$ と $hat(cal(P))_L^[1:j] times.o hat(cal(P))_R^[j+1:N]$ は, それぞれ以下のような図表で表現できます。
$
hat(cal(P))_L^[1:j-1] times.o hat(bb(1))_j times.o hat(cal(P))_R^[j+1:N]
\
=
#block(
diagram(
  node-stroke: .1em,
  spacing: 1em,
  edge-stroke: .1em,
  node((0,0), [$A$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((0,0), "r", [$alpha_(1)$], "-", label-pos: 50%, label-sep: -0.2em, label-side: right),
  edge((0,0), "u"),
  node((0,2), [$sigma_(1)^prime$], radius: 1em, fill: none, stroke: 0em),
  node((0,1), [$A^ast$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((0,1), "r", [$alpha_(1)$], "-", label-pos: 50%, label-sep: -0.2em, label-side: right),
  edge((0,1), "d"),
  node((0,-1), [$sigma_(1)$], radius: 1em, fill: none, stroke: 0em),
  node((1,0), [$dots.c$], fill: none, stroke: 0em),
  node((1,1), [$dots.c$], fill: none, stroke: 0em),
  edge((1,1), "r"),
  edge((1,0), "r"),
  node((2,0), [$A$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((2,0), "r,d,l", [$alpha_(j-1)$], "-", label-pos: 50%, label-sep: -0.2em, label-side: right),
  edge((2,0), "u"),
  node((2,2), [$sigma_(j-1)^prime$], radius: 1em, fill: none, stroke: 0em),
  node((2,1), [$A^ast$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((2,1), "d"),
  node((2,-1), [$sigma_(j-1)$], radius: 1em, fill: none, stroke: 0em),
  node((4,2), [$sigma_j^prime$], radius: 1em, fill: none, stroke: 0em),
  edge((4,2), "u,u,u"),
  node((4,-1), [$sigma_(j)$], radius: 1em, fill: none, stroke: 0em),
  node((6,0), [$B$], radius: 1em, shape: Bshape, fill: red),
  edge((6,0), "l,d,r", [$alpha_(j+1)$], "-", label-pos: 50%, label-sep: -0.2em, label-side: left),
  edge((6,0), "u"),
  node((6,2), [$sigma_(j+1)^prime$], radius: 1em, fill: none, stroke: 0em),
  node((6,1), [$B^ast$], radius: 1em, shape: Bshape, fill: red),
  edge((6,1), "d"),
  node((6,-1), [$sigma_(j+1)$], radius: 1em, fill: none, stroke: 0em),
  edge((7,0), "l"),
  edge((7,1), "l"),
  node((7,0), [$dots.c$], fill: none, stroke: 0em),
  node((7,1), [$dots.c$], fill: none, stroke: 0em),
  edge((7,0), "r"),
  edge((7,1), "r"),
  node((8,0), [$B$], radius: 1em, shape: Bshape, fill: red),
  edge((8,0), "u"),
  node((8,2), [$sigma_(N)^prime$], radius: 1em, fill: none, stroke: 0em),
  node((8,1), [$B^ast$], radius: 1em, shape: Bshape, fill: red),
  edge((8,1), "d"),
  node((8,-1), [$sigma_(j+1)$], radius: 1em, fill: none, stroke: 0em),
)
)
$
$
hat(cal(P))_L^[1:j] times.o hat(cal(P))_R^[j+1:N]
=
#block(
diagram(
  node-stroke: .1em,
  spacing: 1em,
  edge-stroke: .1em,
  node((0,0), [$A$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((0,0), "r", [$alpha_(1)$], "-", label-pos: 50%, label-sep: -0.2em, label-side: right),
  edge((0,0), "u"),
  node((0,2), [$sigma_(1)^prime$], radius: 1em, fill: none, stroke: 0em),
  node((0,1), [$A^ast$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((0,1), "r", [$alpha_(1)$], "-", label-pos: 50%, label-sep: -0.2em, label-side: right),
  edge((0,1), "d"),
  node((0,-1), [$sigma_(1)$], radius: 1em, fill: none, stroke: 0em),
  node((1,0), [$dots.c$], fill: none, stroke: 0em),
  node((1,1), [$dots.c$], fill: none, stroke: 0em),
  edge((1,1), "r"),
  edge((1,0), "r"),
  node((2,0), [$A$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((2,0), "r,d,l", [$alpha_(j)$], "-", label-pos: 50%, label-sep: -0.2em, label-side: right),
  edge((2,0), "u"),
  node((2,2), [$sigma_(j)^prime$], radius: 1em, fill: none, stroke: 0em),
  node((2,1), [$A^ast$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((2,1), "d"),
  node((2,-1), [$sigma_(j)$], radius: 1em, fill: none, stroke: 0em),
  node((5,0), [$B$], radius: 1em, shape: Bshape, fill: red),
  edge((5,0), "l,d,r", [$alpha_(j+1)$], "-", label-pos: 50%, label-sep: -0.2em, label-side: left),
  edge((5,0), "u"),
  node((5,2), [$sigma_(j+1)^prime$], radius: 1em, fill: none, stroke: 0em),
  node((5,1), [$B^ast$], radius: 1em, shape: Bshape, fill: red),
  edge((5,1), "d"),
  node((5,-1), [$sigma_(j+1)$], radius: 1em, fill: none, stroke: 0em),
  edge((6,0), "l"),
  edge((6,1), "l"),
  node((6,0), [$dots.c$], fill: none, stroke: 0em),
  node((6,1), [$dots.c$], fill: none, stroke: 0em),
  edge((6,0), "r"),
  edge((6,1), "r"),
  node((7,0), [$B$], radius: 1em, shape: Bshape, fill: red),
  edge((7,0), "u"),
  node((7,2), [$sigma_(N)^prime$], radius: 1em, fill: none, stroke: 0em),
  node((7,1), [$B^ast$], radius: 1em, shape: Bshape, fill: red),
  edge((7,1), "d"),
  node((7,-1), [$sigma_(j+1)$], radius: 1em, fill: none, stroke: 0em),
)
)
$
よって2自由度のときと同じ議論でトロッター分解に基づいて時間発展を掃引アルゴリズムで評価することができます。このとき, 直交中心 $Psi_j^(sigma_j)$ を時間発展させる有効ハミルトニアンは以下のような図表です。
$
    #block(
diagram(
  node-stroke: .1em,
  spacing: 0.4em,
  edge-stroke: .1em,
  node((-3,0), [$A$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((-3,0), "r"),
  edge((-3,-2), "r"),
  edge((-3,0), "u"),
  node((-3,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%)),
  edge((-3,-1), "r"),
  edge((-3,-1), "u"),
  node((-3,-2), [$A^ast$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  node((-2,0), [$dots.c$], fill: none, stroke: 0em),
  node((-2,-1), [$dots.c$], fill: none, stroke: 0em),
  node((-2,-2), [$dots.c$], fill: none, stroke: 0em),
  edge((-2,0), "r"),
  edge((-2,-1), "r"),
  edge((-2,-2), "r"),
  node((-1,0), [$A$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((-1,0), "r"),
  edge((-1,-2), "r"),
  edge((-1,0), "u"),
  node((-1,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%)),
  edge((-1,-1), "r,r"),
  edge((-1,-1), "u"),
  node((-1,-2), [$A^ast$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  node((-0,0), [], radius: 1em, fill: none, stroke: 0em),
  node((-0,-2), [], radius: 1em, fill: none, stroke: 0em),
  node((0,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%)),
  edge((0,-1), "u"),
  edge((0,-1), "d"),
  edge((1,0), "l"),
  node((1,0), [$B$], radius: 1em, shape: Bshape, fill: red),
  edge((1,0), "u"),
  node((1,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%)),
  edge((1,-1), "u"),
  node((1,-2), [$B^ast$], radius: 1em, shape: Bshape, fill: red),
  edge((1,-2), "l"),
  node((2,0), [$dots.c$], fill: none, stroke: 0em),
  node((2,-1), [$dots.c$], fill: none, stroke: 0em),
  node((2,-2), [$dots.c$], fill: none, stroke: 0em),
  edge((2,0), "l"),
  edge((2,-1), "l"),
  edge((2,-2), "l"),
  edge((3,0), "l"),
  node((3,0), [$B$], radius: 1em, shape: Bshape, fill: red),
  edge((3,0), "u"),
  node((3,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%)),
  edge((3,-1), "u"),
  node((3,-2), [$B^ast$], radius: 1em, shape: Bshape, fill: red),
  edge((3,-2), "l"),
)
    )

$
直交中心のクリロフ部分空間法での時間発展における, この有効ハミルトニアンと試行直交中心の縮約が時間発展全体のボトルネックで, その計算量は $cal(O)(N d m^3 M + N d^2 m^2 M^2)$ です。また, 直交中心 $Sigma_j^(sigma_j sigma_(j+1))$ を逆方向に時間発展させる有効ハミルトニアンは以下のような図表です。
$
    #block(
diagram(
  node-stroke: .1em,
  spacing: 0.4em,
  edge-stroke: .1em,
  node((-3,0), [$tilde(A)$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((-3,0), "r"),
  edge((-3,-2), "r"),
  edge((-3,0), "u"),
  node((-3,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%)),
  edge((-3,-1), "r"),
  edge((-3,-1), "u"),
  node((-3,-2), [$tilde(A)^ast$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  node((-2,0), [$dots.c$], fill: none, stroke: 0em),
  node((-2,-1), [$dots.c$], fill: none, stroke: 0em),
  node((-2,-2), [$dots.c$], fill: none, stroke: 0em),
  edge((-2,0), "r"),
  edge((-2,-1), "r"),
  edge((-2,-2), "r"),
  node((-1,0), [$tilde(A)$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((-1,0), "r"),
  edge((-1,-2), "r"),
  edge((-1,0), "u"),
  node((-1,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%)),
  edge((-1,-1), "r,r"),
  edge((-1,-1), "u"),
  node((-1,-2), [$tilde(A)^ast$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  node((-0,0), [], radius: 1em, fill: none, stroke: 0em),
  node((-0,-2), [], radius: 1em, fill: none, stroke: 0em),
  edge((1,0), "l"),
  node((1,0), [$B$], radius: 1em, shape: Bshape, fill: red),
  edge((1,0), "u"),
  node((1,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%)),
  edge((1,-1), "u"),
  node((1,-2), [$B^ast$], radius: 1em, shape: Bshape, fill: red),
  edge((1,-2), "l"),
  node((2,0), [$dots.c$], fill: none, stroke: 0em),
  node((2,-1), [$dots.c$], fill: none, stroke: 0em),
  node((2,-2), [$dots.c$], fill: none, stroke: 0em),
  edge((2,0), "l"),
  edge((2,-1), "l"),
  edge((2,-2), "l"),
  edge((3,0), "l"),
  node((3,0), [$B$], radius: 1em, shape: Bshape, fill: red),
  edge((3,0), "u"),
  node((3,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%)),
  edge((3,-1), "u"),
  node((3,-2), [$B^ast$], radius: 1em, shape: Bshape, fill: red),
  edge((3,-2), "l"),
)
    )

$
掃引は以下のように行います。時間発展に必要な環境テンソルは密度行列繰り込み群法のときと同じように再帰的に更新します。

#figure(
  caption: [時間依存変分原理から導出される射影演算子を用いた掃引アルゴリズムの半掃引。1サイト直交中心 $Psi_j^(sigma_j)$ は $+$ $(Delta t)/2$ だけ時間発展させ, 0サイト直交中心 $Sigma_j$ は $-(Delta t)/2$ だけ時間発展させます。],
  diagram(
    node-stroke: .1em,
    edge-stroke: .1em,
    spacing: 0.5em,
    cell-size: 0.5em,
    let r=0.9em,
    let h=0,
    let w=0,
    node((0,h), $Psi_1$, radius: r, fill: yellow),
    edge("-"),
    node((2,h), $B_2$, shape: Bshape, radius: r, fill: red),
    edge("-"),
    node((4,h), $B_3$, shape: Bshape, radius: r, fill: red),
    edge("-"),
    node((6,h), $B_4$, shape: Bshape, radius: r, fill: red),
    edge("-"),
    node((8,h), $B_5$, shape: Bshape, radius: r, fill: red),
    edge((0,h), (0, h+.7), "-"),
    edge((2,h), (2, h+.7), "-"),
    edge((4,h), (4, h+.7), "-"),
    edge((6,h), (6, h+.7), "-"),
    edge((8,h), (8, h+.7), "-"),
    edge((w,h+.8), (w+.5, h+1.5), "=>"),
    let h=2,
    let w=1,
    node((0,h), $A_1$, shape: Ashape, radius: r, fill: blue.lighten(20%)),
    edge("-"),
    node((1,h), $Sigma_1$, shape: fletcher.shapes.rect, radius: r, fill: yellow),
    edge("-"),
    node((2,h), $B_2$, shape: Bshape, radius: r, fill: red),
    edge("-"),
    node((4,h), $B_3$, shape: Bshape, radius: r, fill: red),
    edge("-"),
    node((6,h), $B_4$, shape: Bshape, radius: r, fill: red),
    edge("-"),
    node((8,h), $B_5$, shape: Bshape, radius: r, fill: red),
    edge((0,h), (0, h+.7), "-"),
    edge((2,h), (2, h+.7), "-"),
    edge((4,h), (4, h+.7), "-"),
    edge((6,h), (6, h+.7), "-"),
    edge((8,h), (8, h+.7), "-"),
    edge((w+.5,h+.8), (w+1, h+1.5), "=>"),
    let h=4,
    let w=2,
    node((0,h), $A_1$, shape: Ashape, radius: r, fill: blue.lighten(20%)),
    edge("-"),
    node((2,h), $Psi_2$, radius: r, fill: yellow),
    edge("-"),
    node((4,h), $B_3$, shape: Bshape, radius: r, fill: red),
    edge("-"),
    node((6,h), $B_4$, shape: Bshape, radius: r, fill: red),
    edge("-"),
    node((8,h), $B_5$, shape: Bshape, radius: r, fill: red),
    edge((0,h), (0, h+.7), "-"),
    edge((2,h), (2, h+.7), "-"),
    edge((4,h), (4, h+.7), "-"),
    edge((6,h), (6, h+.7), "-"),
    edge((8,h), (8, h+.7), "-"),
    edge((w,h+.8), (w+.5, h+1.5), "=>"),
    let h=6,
    let w=3,
    node((0,h), $A_1$, shape: Ashape, radius: r, fill: blue.lighten(20%)),
    edge("-"),
    node((2,h), $A_2$, shape: Ashape, radius: r, fill: blue.lighten(20%)),
    edge("-"),
    node((3,h), $Sigma_2$, shape: fletcher.shapes.rect, radius: r, fill: yellow),
    edge("-"),
    node((4,h), $B_3$, shape: Bshape, radius: r, fill: red),
    edge("-"),
    node((6,h), $B_4$, shape: Bshape, radius: r, fill: red),
    edge("-"),
    node((8,h), $B_5$, shape: Bshape, radius: r, fill: red),
    edge((0,h), (0, h+.7), "-"),
    edge((2,h), (2, h+.7), "-"),
    edge((4,h), (4, h+.7), "-"),
    edge((6,h), (6, h+.7), "-"),
    edge((8,h), (8, h+.7), "-"),
    edge((w+.5,h+.8), (w+1, h+1.5), "=>"),
    let h=8,
    let w=4,
    node((0,h), $A_1$, shape: Ashape, radius: r, fill: blue.lighten(20%)),
    edge("-"),
    node((2,h), $A_2$, shape: Ashape, radius: r, fill: blue.lighten(20%)),
    edge("-"),
    node((4,h), $Psi_3$, radius: r, fill: yellow),
    edge("-"),
    node((6,h), $B_4$, shape: Bshape, radius: r, fill: red),
    edge("-"),
    node((8,h), $B_5$, shape: Bshape, radius: r, fill: red),
    edge((0,h), (0, h+.7), "-"),
    edge((2,h), (2, h+.7), "-"),
    edge((4,h), (4, h+.7), "-"),
    edge((6,h), (6, h+.7), "-"),
    edge((8,h), (8, h+.7), "-"),
    edge((w,h+.8), (w+.5, h+1.5), "=>"),
    let h=10,
    let w=5,
    node((0,h), $A_1$, shape: Ashape, radius: r, fill: blue.lighten(20%)),
    edge("-"),
    node((2,h), $A_2$, shape: Ashape, radius: r, fill: blue.lighten(20%)),
    edge("-"),
    node((4,h), $A_3$, shape: Ashape, radius: r, fill: blue.lighten(20%)),
    edge("-"),
    node((5,h), $Sigma_3$, shape: fletcher.shapes.rect, radius: r, fill: yellow),
    edge("-"),
    node((6,h), $B_4$, shape: Bshape, radius: r, fill: red),
    edge("-"),
    node((8,h), $B_5$, shape: Bshape, radius: r, fill: red),
    edge((0,h), (0, h+.7), "-"),
    edge((2,h), (2, h+.7), "-"),
    edge((4,h), (4, h+.7), "-"),
    edge((6,h), (6, h+.7), "-"),
    edge((8,h), (8, h+.7), "-"),
    edge((w+.5,h+.8), (w+1, h+1.5), "=>"),
    let h=12,
    let w=6,
    node((0,h), $A_1$, shape: Ashape, radius: r, fill: blue.lighten(20%)),
    edge("-"),
    node((2,h), $A_2$, shape: Ashape, radius: r, fill: blue.lighten(20%)),
    edge("-"),
    node((4,h), $A_3$, shape: Ashape, radius: r, fill: blue.lighten(20%)),
    edge("-"),
    node((6,h), $Psi_4$, radius: r, fill: yellow),
    edge("-"),
    node((8,h), $B_5$, shape: Bshape, radius: r, fill: red),
    edge((0,h), (0, h+.7), "-"),
    edge((2,h), (2, h+.7), "-"),
    edge((4,h), (4, h+.7), "-"),
    edge((6,h), (6, h+.7), "-"),
    edge((8,h), (8, h+.7), "-"),
    edge((w,h+.8), (w+.5, h+1.5), "=>"),
    let h=14,
    let w=7,
    node((0,h), $A_1$, shape: Ashape, radius: r, fill: blue.lighten(20%)),
    edge("-"),
    node((2,h), $A_2$, shape: Ashape, radius: r, fill: blue.lighten(20%)),
    edge("-"),
    node((4,h), $A_3$, shape: Ashape, radius: r, fill: blue.lighten(20%)),
    edge("-"),
    node((6,h), $A_4$, shape: Ashape, radius: r, fill: blue.lighten(20%)),
    edge("-"),
    node((7,h), $Sigma_4$, shape: fletcher.shapes.rect, radius: r, fill: yellow),
    edge("-"),
    node((8,h), $B_5$, shape: Bshape, radius: r, fill: red),
    edge((0,h), (0, h+.7), "-"),
    edge((2,h), (2, h+.7), "-"),
    edge((4,h), (4, h+.7), "-"),
    edge((6,h), (6, h+.7), "-"),
    edge((8,h), (8, h+.7), "-"),
    edge((w+.5,h+.8), (w+1, h+1.5), "=>"),
    let h=16,
    let w=8,
    node((0,h), $A_1$, shape: Ashape, radius: r, fill: blue.lighten(20%)),
    edge("-"),
    node((2,h), $A_2$, shape: Ashape, radius: r, fill: blue.lighten(20%)),
    edge("-"),
    node((4,h), $A_3$, shape: Ashape, radius: r, fill: blue.lighten(20%)),
    edge("-"),
    node((6,h), $A_4$, shape: Ashape, radius: r, fill: blue.lighten(20%)),
    edge("-"),
    node((8,h), $Psi_5$, radius: r, fill: yellow),
    edge((0,h), (0, h+.7), "-"),
    edge((2,h), (2, h+.7), "-"),
    edge((4,h), (4, h+.7), "-"),
    edge((6,h), (6, h+.7), "-"),
    edge((8,h), (8, h+.7), "-"),
  )
)


#quote(block:true,
[*余談: エネルギーとノルムが保存する理由*\
$
   i hbar dot(ket(Psi)) = hat(cal(P))_(T_ket(Psi) cal(M)_m) hat(H) ket(Psi)
$
が成立します。
$
  i hbar "d" / ("d" t) braket(Psi, Psi) 
  &= 
  i hbar braket(Psi, dot(Psi)) + i hbar braket(dot(Psi), Psi)
  \
  &= 
  braket(Psi, hat(cal(P))_(T_ket(Psi) cal(M)_m) hat(H), Psi)
  - braket(Psi, hat(H) hat(cal(P))_(T_ket(Psi) cal(M)_m), Psi)
  \
  &=
  braket(Psi, hat(H), Psi) - braket(Psi, hat(H), Psi)
  quad (because hat(cal(P))_(T_ket(Psi) ket(Psi)) ket(Psi) = ket(Psi))
  \
  &= 0
$
よりノルムが保存します。
$
  i hbar "d" / ("d" t) braket(Psi, hat(H), Psi)
  &=
  i hbar braket(dot(Psi), hat(H), Psi) + i hbar braket(Psi, hat(H), dot(Psi))
  \
  &=
  braket(Psi, hat(H) hat(cal(P))_(T_ket(Psi) cal(M)_m) hat(H), Psi) - 
  braket(Psi, hat(H) hat(cal(P))_(T_ket(Psi) cal(M)_m) hat(H), Psi)
  \
  &= 0
$
よりハミルトニアンの期待値, すなわちエネルギーが保存します。
])

#quote(block:true,
[*余談: 2サイト中心の時間発展*\
時間発展に応じて, 結合次元を適応的に変化させるべくHaegemanらは2サイト中心の時間発展方法も提案しています。@haegeman2016verstraete このとき射影演算子は
$
  sum_(j=1)^(N-1) hat(cal(P))_L^[1:j-1] times.o hat(bb(1))_j times.o hat(bb(1))_(j+1)
  times.o hat(cal(P))_R^[j+2:N]
  - sum_(j=2)^(N-1) hat(cal(P))_L^[1:j-1] times.o hat(bb(1))_j times.o hat(cal(P))_R^[j+1:N]
$
のように定義され, トロッター分解により, 2サイト中心の順伝搬, 特異値分解による圧縮, 1サイト中心の逆伝搬を繰り返して時間発展を評価します。ただし, この場合, 計算量が $d^2$ 倍増加するので, 振動子系のように $d=10$ 程度の時間発展ではあまり現実的ではありません。また, 特異値分解で圧縮する操作を含むため, エネルギーやノルムが保存しないという問題があります。
])

#quote(block:true,
[*余談: 1サイト中心で適応的に結合次元を増やす方法*\
DunnettとChinは1サイト中心の射影演算子を用いた時間発展でも結合次元を適応的に増やす方法を提案しています。@dunnett2021chin
この方法では, 
$
  hat(cal(P))_L^[1:j] = A_1^(sigma_1) dots.c A_(j)^(sigma_(j)) ket(sigma_1 dots.c sigma_(j)) bra(sigma_1 dots.c sigma_(j)) (A_1^(sigma_1))^dagger dots.c (A_(j)^(sigma_j))^dagger
  \
  hat(cal(P))_R^[j+1:N] = B_(j+1)^(sigma_(j+1)) dots.c B_N^(sigma_N) ket(sigma_(j+1) dots.c sigma_N) bra(sigma_(j+1) dots.c sigma_N) (B_(j+1)^(sigma_(j+1)))^dagger dots.c (B_N^(sigma_N))^dagger
$
の射影演算子でケット側の $A_j^(sigma_j)$ と $B_(j+1)^(sigma_(j+1))$ に工夫を加えます。完全なQR分解は
$
  mat(delim: "[", Q_1, Q_2) mat(delim: "[", R_1; 0) 
$
のようになりますが, ランク落ちする $Q_2$ 部分は普通は使いません。具体的には $d m times d$ の行列をQR分解するとき, $d m - d$ 本の列は冗長です。しかし, この方法では, $Q_2$ 部分のいくつかの列をあえて残して, $A_j^(sigma_j)$ を構成することで, 有効ハミルトニアンがランクを増やすような作用素になるようにします。($B_(j+1)^(sigma_(j+1))$ についてもLQ分解で同様のことを行います。)
ただし, $Q_2$ のどの列ベクトルを使うかは任意性があります。なお, この方法では射影演算子が直交射影にならないため, ハミルトニアンの期待値や波動関数のノルムを保存しません。
])

#quote(block:true,
[*余談: 射影演算子の並列化*\
著者は#text([@sec:psi-v-form])で導入したゲージを用いて, 1サイト中心の時間発展を並列化する方法を考えました。(@fig:one-tdvp-parallel)
しかしながら, トロッター分解の局所誤差が2次精度になってしまうことや, 擬似逆行列の数値不安定性が課題であり, 必ずしもどんなハミルトニアンで効率的に並列化できるとは限りませんでした。射影演算子を用いることで逆行列を排除したにも拘らず, 並列化で逆行列を扱わなければならないジレンマを解決できれば実用的になるかもしれません。
])

#figure(
  caption: [1サイト中心の時間発展の並列化における反掃引。$Psi$-$V$ ゲージを用いることで, 直交中心を複数保持できます。各プロセスで反掃引を行い, 端に達したら環境テンソルを隣のプロセスに通信して渡すことで並列化を実現します。// #text([赤色], fill: red.lighten(20%))がまだ時間発展していないノード, #text([青色], fill: blue.lighten(20%))が時間発展した後のノード, #text([橙色], fill: orange.lighten(20%))が時間発展中ノードです。
  ],
  diagram(
    node-stroke: .1em,
    edge-stroke: .1em,
    spacing: .0em,
    cell-size: .1em,
    node((2, -2), [proc. 1]),
    node((10, -2), [proc. 2]),
    node((18, -2), [proc. 3]),

    let h=0,
    node((0,h), text($A_1$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: right, fit: 0.1), radius: 1em, fill: red.lighten(20%)),
    edge("-"),
    node((2,h), text($A_2$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: right, fit: 0.1), radius: 1em, fill: red.lighten(20%)),
    edge("-"),
    node((4,h), text($A_3$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: right, fit: 0.1), radius: 1em, fill: red.lighten(20%)),
    edge("-"),
    node((6,h), text($Sigma_3$, size: 6pt), shape: fletcher.shapes.rect, radius: .7em, fill: orange.lighten(20%)),
    edge("-"),
    node((8,h), text($B_4$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: left, fit: 0.1), radius: 1em, fill: red.lighten(20%)),
    edge("-"),
    node((10,h), text($B_5$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: left, fit: 0.1), radius: 1em, fill: red.lighten(20%)),
    edge("-"),
    node((12,h), text($B_6$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: left, fit: 0.1), radius: 1em, fill: red.lighten(20%)),
    edge("-"),
    node((14,h), text($Sigma_6^plus$, size: 6pt), shape: fletcher.shapes.rect, radius: .7em, fill: red.lighten(20%)),
    edge("-"),
    node((16,h), text($A_7$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: right, fit: 0.1), radius: 1em, fill: red.lighten(20%)),
    edge("-"),
    node((18,h), text($A_8$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: right, fit: 0.1), radius: 1em, fill: red.lighten(20%)),
    edge("-"),
    node((20,h), text($Psi_9$, size: 8pt), radius: 1em, fill: red.lighten(20%)),
    edge((0,h), (0, h+1), "-"),
    edge((2,h), (2, h+1), "-"),
    edge((4,h), (4, h+1), "-"),
    edge((8,h), (8, h+1), "-"),
    edge((10,h), (10, h+1), "-"),
    edge((12,h), (12, h+1), "-"),
    edge((16,h), (16, h+1), "-"),
    edge((18,h), (18, h+1), "-"),
    edge((20,h), (20, h+1), "-"),

    let h=4,
    node((0,h), text($A_1$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: right, fit: 0.1), radius: 1em, fill: red.lighten(20%)),
    edge("-"),
    node((2,h), text($A_2$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: right, fit: 0.1), radius: 1em, fill: red.lighten(20%)),
    edge("-"),
    node((4,h), text($Psi_3$, size: 8pt), radius: 1em, fill: orange.lighten(20%)),
    edge("-"),
    node((6,h), text($Sigma_3^(prime plus)$, size: 6pt), shape: fletcher.shapes.rect, radius: .7em, fill: blue.lighten(20%)),
    edge("-"),
    node((8,h), text($Psi_4$, size: 8pt), radius: 1em, fill: orange.lighten(20%)),
    edge("-"),
    node((10,h), text($B_5$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: left, fit: 0.1), radius: 1em, fill: red.lighten(20%)),
    edge("-"),
    node((12,h), text($B_6$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: left, fit: 0.1), radius: 1em, fill: red.lighten(20%)),
    edge("-"),
    node((14,h), text($Sigma_6^plus$, size: 6pt), shape: fletcher.shapes.rect, radius: .7em, fill: red.lighten(20%)),
    edge("-"),
    node((16,h), text($A_7$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: right, fit: 0.1), radius: 1em, fill: red.lighten(20%)),
    edge("-"),
    node((18,h), text($A_8$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: right, fit: 0.1), radius: 1em, fill: red.lighten(20%)),
    edge("-"),
    node((20,h), text($Psi_9$, size: 8pt), radius: 1em, fill: orange.lighten(20%)),
    edge((0,h), (0, h+1), "-"),
    edge((2,h), (2, h+1), "-"),
    edge((4,h), (4, h+1), "-"),
    edge((8,h), (8, h+1), "-"),
    edge((10,h), (10, h+1), "-"),
    edge((12,h), (12, h+1), "-"),
    edge((16,h), (16, h+1), "-"),
    edge((18,h), (18, h+1), "-"),
    edge((20,h), (20, h+1), "-"),

    let h=8,
    node((0,h), text($A_1$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: right, fit: 0.1), radius: 1em, fill: red.lighten(20%)),
    edge("-"),
    node((2,h), text($A_2$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: right, fit: 0.1), radius: 1em, fill: red.lighten(20%)),
    edge("-"),
    node((3-0.15,h), text($Sigma_2$, size: 6pt), shape: fletcher.shapes.rect, radius: .7em, fill: orange.lighten(20%)),
    edge("-"),
    node((4,h), text($B_3^(prime)$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: left, fit: 0.1), radius: 1em, fill: blue.lighten(20%)),
    edge("-"),
    node((6,h), text($Sigma_3^(prime plus)$, size: 6pt), shape: fletcher.shapes.rect, radius: .7em, fill: blue.lighten(20%)),
    edge("-"),
    node((8,h), text($A_4^(prime)$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: right, fit: 0.1), radius: 1em, fill: blue.lighten(20%)),
    edge("-"),
    node((9+0.15,h), text($Sigma_4$, size: 6pt), shape: fletcher.shapes.rect, radius: .7em, fill: orange.lighten(20%)),
    edge("-"),
    node((10,h), text($B_5$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: left, fit: 0.1), radius: 1em, fill: red.lighten(20%)),
    edge("-"),
    node((12,h), text($B_6$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: left, fit: 0.1), radius: 1em, fill: red.lighten(20%)),
    edge("-"),
    node((14,h), text($Sigma_6^plus$, size: 6pt), shape: fletcher.shapes.rect, radius: .7em, fill: red.lighten(20%)),
    edge("-"),
    node((16,h), text($A_7$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: right, fit: 0.1), radius: 1em, fill: red.lighten(20%)),
    edge("-"),
    node((18,h), text($A_8$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: right, fit: 0.1), radius: 1em, fill: red.lighten(20%)),
    edge("-"),
    node((19-0.15,h), text($Sigma_8$, size: 6pt), shape: fletcher.shapes.rect, radius: .7em, fill: orange.lighten(20%)),
    edge("-"),
    node((20,h), text($B_9^(prime)$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: left, fit: 0.1), radius: 1em, fill: blue.lighten(20%)),
    edge((0,h), (0, h+1), "-"),
    edge((2,h), (2, h+1), "-"),
    edge((4,h), (4, h+1), "-"),
    edge((8,h), (8, h+1), "-"),
    edge((10,h), (10, h+1), "-"),
    edge((12,h), (12, h+1), "-"),
    edge((16,h), (16, h+1), "-"),
    edge((18,h), (18, h+1), "-"),
    edge((20,h), (20, h+1), "-"),

    let h=12,
    node((0,h), text($A_1$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: right, fit: 0.1), radius: 1em, fill: red.lighten(20%)),
    edge("-"),
    node((2,h), text($Psi_2$, size: 8pt), radius: 1em, fill: orange.lighten(20%)),
    edge("-"),
    node((4,h), text($B_3^(prime)$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: left, fit: 0.1), radius: 1em, fill: blue.lighten(20%)),
    edge("-"),
    node((6,h), text($Sigma_3^(prime plus)$, size: 6pt), shape: fletcher.shapes.rect, radius: .7em, fill: blue.lighten(20%)),
    edge("-"),
    node((8,h), text($A_4^(prime)$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: right, fit: 0.1), radius: 1em, fill: blue.lighten(20%)),
    edge("-"),
    node((10,h), text($Psi_5$, size: 8pt), radius: 1em, fill: orange.lighten(20%)),
    edge("-"),
    node((12,h), text($B_6$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: left, fit: 0.1), radius: 1em, fill: red.lighten(20%)),
    edge("-"),
    node((14,h), text($Sigma_6^plus$, size: 6pt), shape: fletcher.shapes.rect, radius: .7em, fill: red.lighten(20%)),
    edge("-"),
    node((16,h), text($A_7$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: right, fit: 0.1), radius: 1em, fill: red.lighten(20%)),
    edge("-"),
    node((18,h), text($Psi_8$, size: 8pt), radius: 1em, fill: orange.lighten(20%)),
    edge("-"),
    node((20,h), text($B_9^(prime)$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: left, fit: 0.1), radius: 1em, fill: blue.lighten(20%)),
    edge((0,h), (0, h+1), "-"),
    edge((2,h), (2, h+1), "-"),
    edge((4,h), (4, h+1), "-"),
    edge((8,h), (8, h+1), "-"),
    edge((10,h), (10, h+1), "-"),
    edge((12,h), (12, h+1), "-"),
    edge((16,h), (16, h+1), "-"),
    edge((18,h), (18, h+1), "-"),
    edge((20,h), (20, h+1), "-"),

    let h=16,
    node((0,h), text($A_1$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: right, fit: 0.1), radius: 1em, fill: red.lighten(20%)),
    edge("-"),
    node((1+0.15,h), text($Sigma_2$, size: 6pt), shape: fletcher.shapes.rect, radius: .7em, fill: orange.lighten(20%)),
    edge("-"),
    node((2,h), text($B_2^(prime)$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: left, fit: 0.1), radius: 1em, fill: blue.lighten(20%)),
    edge("-"),
    node((4,h), text($B_3^(prime)$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: left, fit: 0.1), radius: 1em, fill: blue.lighten(20%)),
    edge("-"),
    node((6,h), text($Sigma_3^(prime plus)$, size: 6pt), shape: fletcher.shapes.rect, radius: .7em, fill: blue.lighten(20%)),
    edge("-"),
    node((8,h), text($A_4^(prime)$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: right, fit: 0.1), radius: 1em, fill: blue.lighten(20%)),
    edge("-"),
    node((10,h), text($A_5^(prime)$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: right, fit: 0.1), radius: 1em, fill: blue.lighten(20%)),
    edge("-"),
    node((11-0.15,h), text($Sigma_5$, size: 6pt), shape: fletcher.shapes.rect, radius: .7em, fill: orange.lighten(20%)),
    edge("-"),
    node((12,h), text($B_6$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: left, fit: 0.1), radius: 1em, fill: red.lighten(20%)),
    edge("-"),
    node((14,h), text($Sigma_6^plus$, size: 6pt), shape: fletcher.shapes.rect, radius: .7em, fill: red.lighten(20%)),
    edge("-"),
    node((16,h), text($A_7$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: right, fit: 0.1), radius: 1em, fill: red.lighten(20%)),
    edge("-"),
    node((17+0.15,h), text($Sigma_7$, size: 6pt), shape: fletcher.shapes.rect, radius: .7em, fill: orange.lighten(20%)),
    edge("-"),
    node((18,h), text($B_8^(prime)$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: left, fit: 0.1), radius: 1em, fill: blue.lighten(20%)),
    edge("-"),
    node((20,h), text($B_9^(prime)$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: left, fit: 0.1), radius: 1em, fill: blue.lighten(20%)),
    edge((0,h), (0, h+1), "-"),
    edge((2,h), (2, h+1), "-"),
    edge((4,h), (4, h+1), "-"),
    edge((8,h), (8, h+1), "-"),
    edge((10,h), (10, h+1), "-"),
    edge((12,h), (12, h+1), "-"),
    edge((16,h), (16, h+1), "-"),
    edge((18,h), (18, h+1), "-"),
    edge((20,h), (20, h+1), "-"),

    let h=20,
    node((0,h), text($Psi_1$, size: 8pt), radius: 1em, fill: orange.lighten(20%)),
    edge("-"),
    node((2,h), text($B_2^(prime)$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: left, fit: 0.1), radius: 1em, fill: blue.lighten(20%)),
    edge("-"),
    node((4,h), text($B_3^(prime)$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: left, fit: 0.1), radius: 1em, fill: blue.lighten(20%)),
    edge("-"),
    node((6,h), text($Sigma_3^(prime plus)$, size: 6pt), shape: fletcher.shapes.rect, radius: .7em, fill: blue.lighten(20%)),
    edge("-"),
    node((8,h), text($A_4^(prime)$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: right, fit: 0.1), radius: 1em, fill: blue.lighten(20%)),
    edge("-"),
    node((10,h), text($A_5^(prime)$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: right, fit: 0.1), radius: 1em, fill: blue.lighten(20%)),
    edge("-"),
    node((12,h), text($Psi_6$, size: 8pt), radius: 1em, fill: orange.lighten(20%)),
    edge("-"),
    node((14,h), text($Sigma_6^plus$, size: 6pt), shape: fletcher.shapes.rect, radius: .7em, fill: red.lighten(20%)),
    edge("-"),
    node((16,h), text($Psi_7$, size: 8pt), radius: 1em, fill: orange.lighten(20%)),
    edge("-"),
    node((18,h), text($B_8^(prime)$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: left, fit: 0.1), radius: 1em, fill: blue.lighten(20%)),
    edge("-"),
    node((20,h), text($B_9^(prime)$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: left, fit: 0.1), radius: 1em, fill: blue.lighten(20%)),
    edge((0,h), (0, h+1), "-"),
    edge((2,h), (2, h+1), "-"),
    edge((4,h), (4, h+1), "-"),
    edge((8,h), (8, h+1), "-"),
    edge((10,h), (10, h+1), "-"),
    edge((12,h), (12, h+1), "-"),
    edge((16,h), (16, h+1), "-"),
    edge((18,h), (18, h+1), "-"),
    edge((20,h), (20, h+1), "-"),
    
    let h=24,
    node((0,h), text($Psi_1^(prime)$, size: 8pt), radius: 1em, fill: blue.lighten(20%)),
    edge("-"),
    node((2,h), text($B_2^(prime)$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: left, fit: 0.1), radius: 1em, fill: blue.lighten(20%)),
    edge("-"),
    node((4,h), text($B_3^(prime)$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: left, fit: 0.1), radius: 1em, fill: blue.lighten(20%)),
    edge("-"),
    node((6,h), text($Sigma_3^(prime plus)$, size: 6pt), shape: fletcher.shapes.rect, radius: .7em, fill: blue.lighten(20%)),
    edge("-"),
    node((8,h), text($A_4^(prime)$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: right, fit: 0.1), radius: 1em, fill: blue.lighten(20%)),
    edge("-"),
    node((10,h), text($A_5^(prime)$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: right, fit: 0.1), radius: 1em, fill: blue.lighten(20%)),
    edge("-"),
    node((12,h), text($A_6^(prime)$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: right, fit: 0.1), radius: 1em, fill: blue.lighten(20%)),
    edge("-"),
    node((14,h), text($Sigma_6^plus$, size: 6pt), shape: fletcher.shapes.rect, radius: .7em, fill: orange.lighten(20%)),
    edge("-"),
    node((16,h), text($B_7^(prime)$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: left, fit: 0.1), radius: 1em, fill: blue.lighten(20%)),
    edge("-"),
    node((18,h), text($B_8^(prime)$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: left, fit: 0.1), radius: 1em, fill: blue.lighten(20%)),
    edge("-"),
    node((20,h), text($B_9^(prime)$, size: 8pt), shape: fletcher.shapes.chevron.with(dir: left, fit: 0.1), radius: 1em, fill: blue.lighten(20%)),
    edge((0,h), (0, h+1), "-"),
    edge((2,h), (2, h+1), "-"),
    edge((4,h), (4, h+1), "-"),
    edge((8,h), (8, h+1), "-"),
    edge((10,h), (10, h+1), "-"),
    edge((12,h), (12, h+1), "-"),
    edge((16,h), (16, h+1), "-"),
    edge((18,h), (18, h+1), "-"),
    edge((20,h), (20, h+1), "-"),
    node(enclose: ((0, 0), (4, h)), stroke: teal),
    node(enclose: ((8, 0), (12, h)), stroke: teal),
    node(enclose: ((16, 0), (20, h)), stroke: teal),
  )
) <fig:one-tdvp-parallel>
