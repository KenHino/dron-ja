#import "macro.typ": substack
#import "@preview/fletcher:0.5.8" as fletcher: diagram, node, edge
#import "@preview/physica:0.9.7": ket, bra, braket, hbar
#import "macro.typ": H1, N14, C13, F19, P31

#show quote.where(block: true): block.with(stroke: (left:2pt + gray, rest: none))

== 行列積密度演算子

#text([@sec:liouville-space])で説明したように密度行列の大きさは波動関数の大きさの2乗に達するため, これもまた次元の呪いにより多自由度を扱うことが困難です。*行列積密度演算子 (matrix product density operator; MPDO)* は密度行列をテンソルトレイン形式で表したもので, 行列積演算子 (@eq:mpo) と同じ構造をしています。数式を示すと以下のような形をしています。
$
hat(rho) &= hat(C)_1^(sigma_1, sigma_1^prime)  hat(C)_2^(sigma_2, sigma_2^prime) dots.c hat(C)_N^(sigma_N, sigma_N^prime) \
&=
substack(C, sigma_1^prime, 1 gamma_1, sigma_1)
substack(C, sigma_2^prime, gamma_1 gamma_2, sigma_2)
dots.c
substack(C, sigma_N^prime, gamma_(N-1) 1, sigma_N)
\
&=
#block(
diagram(
  node-stroke: .2em,
  node-fill: none,
  node-shape: fletcher.shapes.rect,
  spacing: 1.3em,
  edge-stroke: .2em,
  node((0,0), [$C_1$], corner-radius: 0.5em),
  edge((0,0), "r", [$gamma_1$], "-"),
  edge((0,0), "u", [$sigma_1^prime$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((0,0), "d", [$sigma_1$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  node((1,0), [$C_2$], corner-radius: 0.5em),
  edge((1,0), "r", [$gamma_2$], "-"),
  edge((1,0), "u", [$sigma_2^prime$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((1,0), "d", [$sigma_2$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  node((2,0), [$C_3$], corner-radius: 0.5em),
  edge((2,0), "r", [$gamma_3$], "-"),
  edge((2,0), "u", [$sigma_3^prime$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((2,0), "d", [$sigma_3$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  node((3,0), [$C_4$], corner-radius: 0.5em),
  edge((3,0), "r", [$gamma_4$], "-"),
  edge((3,0), "u", [$sigma_4^prime$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((3,0), "d", [$sigma_4$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  node((4,0), [$C_5$], corner-radius: 0.5em),
  edge((4,0), "u", [$sigma_5^prime$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((4,0), "d", [$sigma_5$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
)
)
$ <eq:mpdo>
本書では行列積密度演算子の結合次元を $chi$ として表します。すなわち, すべての $sigma_j,sigma_j^prime$ に対して $hat(C)_j^(sigma_j, sigma_j^prime) in CC^(chi_(j-1) times chi_j)$ とします。フォンノイマン・リウヴィル方程@eq:von-neumann によって動力学を素直に追おうとすると, 時間推進演算子を作用させた密度行列 $hat(rho)(t) = hat(U)(t) hat(rho) hat(U)(t)^dagger$ を計算することになりますが, これを時間ステップ毎に繰り込んで評価するのは計算量の観点から非現実的です。そこで時間依存変分原理に帰着させるために, 時間発展方程式の作用素を線形演算子に変換し, 状態ベクトル形式で動力学を記述することを考えます。ここでは二つの方法を導入します。時間発展法について#text([@sec:tdvp])で説明します。

=== ベクトル化行列積演算子 <sec:vmpdo>
いまベクトル化された密度行列 $"vec"(hat(rho))$ を
$
  lr(| rho chevron.r chevron.r) := "vec"(hat(rho))
$
と定義することにします。ここで, $hat(rho)$ が@eq:mpdo の行列積密度演算子であるとき, 
$
  lr(| rho chevron.r chevron.r) = sum_(rho_1, rho_2, dots.c rho_N) C_1^(rho_1) C_2^(rho_2) dots.c C_N^(rho_N) lr(| rho_1 rho_2 dots.c rho_N chevron.r chevron.r)
$
とベクトル化できます。ここで, 
$
  lr(|rho_j chevron.r chevron.r) = "vec"(ket(sigma_j^prime) bra(sigma_j))
$
として, $C_j^(rho_j)$ は $C_j^(sigma_j, sigma_j^prime)$ の添字について $rho_j = sigma_j times.o sigma_j^prime$ となるように平坦化したものです。また密度行列の時間発展を関係@eq:vec-rho を用いて
$
  "d" / ("d" t) lr(| rho chevron.r chevron.r) = hat(hat(cal(L))) lr(| rho chevron.r chevron.r)
$
と表すことにします。この形式で密度演算子を時間発展させる方法を本書では*ベクトル化行列積密度演算子 (vectorised matrix product density operator; vMPDO)* と呼ぶことにします。#footnote([
  対空間 (twin space) 形式と呼ばれることもあります。@borrelli2019borrelli
])

ただし, #text([@sec:liouville-space])で説明したように密度行列は任意の複素正方行列というわけではなくエルミート行列である必要があります。また, @eq:haberkorn-hamiltonian のハバーコーン項 $hat(H)_("K")$ のような項がない場合は対角和が1に保存されなくてはいけません。しかしながら, 時間依存変分原理のように結合次元のテンソルトレインの多様体の上を動くように設計された更新アルゴリズムでは, その多様体のエルミート性や対角和保存は保証されません。ですから, 時間発展に伴いこうした物理制約が破れる場合があります。

=== 局所浄化行列積状態 <sec:lp-mps>
このエルミート性が保たれない問題を解決するために, *局所浄化行列積状態 (locally purified matrix product state; LP-MPS)* を導入します。#footnote([
  参考文献 @verstraete2004cirac @cuevas2013ignaciocirac @werner2016montangero では locally purified tensor network (LPTN) と呼ばれていますが, 本書ではテンソルネットワークの形式も具体的に行列積状態と呼ぶことにします。
])
数式では
$
hat(rho) &= tr_({s_1,s_2,dots.c s_N}) ket(Psi) bra(Psi)
\
&=
#block(
diagram(
  node-stroke: .1em,
  spacing: 1.2em,
  edge-stroke: .1em,
  node((0,0), [$C_1$], radius: 1em),
  node((0,1), [$C_1^ast$], radius: 1em),
  edge((0,0), "r,r", [$alpha_1$], "-", label-pos: 20%, label-sep: 0.3em),
  edge((0,1), "r,r", [$alpha_1^prime$], "-", label-pos: 20%, label-sep: 0.3em),
  edge((0,0), "u", [$sigma_1$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  edge((0,1), "d", [$sigma_1^prime$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  node((2,0), [$C_2$], radius: 1em, fill: silver),
  node((2,1), [$C_2^ast$], radius: 1em, fill: silver),
  edge((2,0), "r,r", [$alpha_2$], "-", label-pos: 20%, label-sep: 0.3em),
  edge((2,1), "r,r", [$alpha_2^prime$], "-", label-pos: 20%, label-sep: 0.3em),
  edge((2,1), "d,l,u,u,u,r,d", [$s_1$], "-", label-pos: 140%, label-side: right, label-sep: 0.8em),
  node((4,0), [$C_3$], radius: 1em),
  node((4,1), [$C_3^ast$], radius: 1em),
  edge((4,0), "r,r", [$alpha_3$], "-", label-pos: 20%, label-sep: 0.3em),
  edge((4,1), "r,r", [$alpha_3^prime$], "-", label-pos: 20%, label-sep: 0.3em),
  edge((4,0), "u", [$sigma_2$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  edge((4,1), "d", [$sigma_2^prime$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  node((6,0), [$C_4$], radius: 1em, fill: silver),
  node((6,1), [$C_4^ast$], radius: 1em, fill: silver),
  edge((6,0), "r,r", [$alpha_4$], "-", label-pos: 20%, label-sep: 0.3em),
  edge((6,1), "r,r", [$alpha_4^prime$], "-", label-pos: 20%, label-sep: 0.3em),
  edge((6,1), "d,l,u,u,u,r,d", [$s_2$], "-", label-pos: 140%, label-side: right, label-sep: 0.8em),
  node((8,0), [$C_5$], radius: 1em),
  node((8,1), [$C_5^ast$], radius: 1em),
  edge((8,0), "r,r", [$alpha_3$], "-", label-pos: 20%, label-sep: 0.3em),
  edge((8,1), "r,r", [$alpha_3^prime$], "-", label-pos: 20%, label-sep: 0.3em),
  edge((8,0), "u", [$sigma_3$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  edge((8,1), "d", [$sigma_3^prime$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  node((10,0), [$C_6$], radius: 1em, fill: silver),
  node((10,1), [$C_6^ast$], radius: 1em, fill: silver),
  edge((10,1), "d,l,u,u,u,r,d", [$s_3$], "-", label-pos: 140%, label-side: right, label-sep: 0.8em),
  )
  )
  \
ket(Psi) &= C_1^(sigma_1) C_2^(s_1) C_3^(sigma_2) C_4^(s_2) dots.c C_(2N-1)^(sigma_N) C_(2N)^(s_N) ket(sigma_1 s_1 sigma_2 s_2 dots.c sigma_N s_N)
$ <eq:lp-mps>
のように長さ $2N$ の行列積状態の $N$ 個の補助 (ancilla) サイト ${ket(s_j)}_(j=1)^N$ の部分対角和として表現します。#footnote([$ket(s_j)$ のとりうる値の最大値をクラウス次元 (Kraus dimension) と呼びます。@werner2016montangero @eq:liouvillian-radicalpair のリウヴィリアンの場合はクラウス次元は固定で $ket(sigma_j)$ の大きさに一致します。])
密度行列は純粋状態の密度行列から補助サイトに関する部分対角和をとることで定義されますから, エルミート性を保ちます。補助サイトを含む行列積状態 $ket(Psi)$ は $hat(H) times.o hat(bb(1))_"ancilla"$ をハミルトニアンするシュレディンガー方程式で時間発展されます。このとき時間推進演算子は
$
  hat(U)(t) = hat(U)_"physical" (t) times.o hat(U)_"ancilla" (t) = hat(U)_"physical" (t) times.o hat(bb(1))_"ancilla"
$
で与えられます。よって, 
$
  hat(rho)(t) = tr_({s_1,s_2,dots.c s_N})[hat(U)(t) ket(Psi) bra(Psi) hat(U)(t)^dagger] = 
  hat(U)_"physical" (t) hat(rho)_"physical" (0) hat(U)_"physical" (t)^dagger
  \
  =
#block(
diagram(
  node-stroke: .1em,
  spacing: 1.2em,
  edge-stroke: .1em,
  edge((0,-2), "u", [$sigma_1$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  edge((4,-2), "u", [$sigma_2$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  edge((8,-2), "u", [$sigma_3$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  node(enclose: ((0,-2), (8,-2)), [$hat(U)_"physical" (t)$], corner-radius: 0.5em),
  edge((0,3), "d", [$sigma_1^prime$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  edge((4,3), "d", [$sigma_2^prime$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  edge((8,3), "d", [$sigma_3^prime$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  node(enclose: ((0,3), (8,3)), [$hat(U)_"physical"^dagger (t)$], corner-radius: 0.5em),
  node((0,0), [$C_1$], radius: 1em),
  node((0,1), [$C_1^ast$], radius: 1em),
  edge((0,0), "r,r", [$alpha_1$], "-", label-pos: 20%, label-sep: 0.3em),
  edge((0,1), "r,r", [$alpha_1^prime$], "-", label-pos: 20%, label-sep: 0.3em),
  edge((0,0), "u,u"),
  edge((0,1), "d,d"),
  node((2,0), [$C_2$], radius: 1em, fill: silver),
  node((2,1), [$C_2^ast$], radius: 1em, fill: silver),
  edge((2,0), "r,r", [$alpha_2$], "-", label-pos: 50%, label-sep: 0.3em),
  edge((2,1), "r,r", [$alpha_2^prime$], "-", label-pos: 50%, label-sep: 0.3em),
  edge((2,1), "d,l,u,u,u,r,d", [$s_1$], "-", label-pos: 140%, label-side: right, label-sep: 0.8em),
  node((4,0), [$C_3$], radius: 1em),
  node((4,1), [$C_3^ast$], radius: 1em),
  edge((4,0), "r,r", [$alpha_3$], "-", label-pos: 20%, label-sep: 0.3em),
  edge((4,1), "r,r", [$alpha_3^prime$], "-", label-pos: 20%, label-sep: 0.3em),
  edge((4,0), "u,u"),
  edge((4,1), "d,d"),
  node((6,0), [$C_4$], radius: 1em, fill: silver),
  node((6,1), [$C_4^ast$], radius: 1em, fill: silver),
  edge((6,0), "r,r", [$alpha_4$], "-", label-pos: 50%, label-sep: 0.3em),
  edge((6,1), "r,r", [$alpha_4^prime$], "-", label-pos: 50%, label-sep: 0.3em),
  edge((6,1), "d,l,u,u,u,r,d", [$s_2$], "-", label-pos: 140%, label-side: right, label-sep: 0.8em),
  node((8,0), [$C_5$], radius: 1em),
  node((8,1), [$C_5^ast$], radius: 1em),
  edge((8,0), "r,r", [$alpha_3$], "-", label-pos: 20%, label-sep: 0.3em),
  edge((8,1), "r,r", [$alpha_3^prime$], "-", label-pos: 20%, label-sep: 0.3em),
  edge((8,0), "u,u"),
  edge((8,1), "d,d"),
  node((10,0), [$C_6$], radius: 1em, fill: silver),
  node((10,1), [$C_6^ast$], radius: 1em, fill: silver),
  edge((10,1), "d,l,u,u,u,r,d", [$s_3$], "-", label-pos: 140%, label-side: right, label-sep: 0.8em),
  )
  )
$
として $hat(rho)_"physical" (t)$ の時間発展を計算できます。

なお, 局所浄化形式でリンドブラッド (Lindblad) 方程式
$
  "d"/ ("d" t) hat(rho) = 1/(i hbar) [hat(H), hat(rho)] + sum_{hat(L)_j} (hat(L)_j hat(rho) hat(L)_j^dagger - 1/2 {hat(L)_j^dagger hat(L)_j, hat(rho)})
$
の動力学を計算する場合には, 補助サイト $ket(s_j)$ の次元が時間ステップ毎に増大するため, 繰り込み計算が必要になります。@werner2016montangero
