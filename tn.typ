#import "macro.typ": substack
#import "@preview/fletcher:0.5.8" as fletcher: diagram, node, edge
#import "@preview/physica:0.9.7": ket, bra, braket

#show quote.where(block: true): block.with(stroke: (left:2pt + gray, rest: none))

= テンソルネットワーク <chp:tn>

== テンソルネットワークの歴史
テンソルネットワークは1992年にSteven Whiteによって一次元量子多体系を厳密解に迫る精度で変分的に解く手法として開発されました。@white1992white @white1993white
古典統計物理でもテンソルネットワークが使われてきたほか, 物理学の歴史とは独立に情報科学分野でも高次元データを効率よく圧縮する技術としてテンソル分解が再発見されています。近年発展の著しいニューラルネットワークも実は非線形活性化間数を含まないテンソルネットワークとしてみなすこともできます。テンソルネットワークの発展は計算資源の発展とも一心同体であり, 1992年にWhiteが最初に提案した論文では, 限られた計算資源のもとでいかに正確に量子多体問題を解くべく, 結合次元 $m=50$ で実証されていましたが, 近年の半導体技術の発展により2023年には結合次元 $m=65 thin 536$ の計算まで実証されています。@ganahl2023vidal
そしておそらく, 数十年後にはさらに巨大な系でも計算が可能になり, 量子コンピュータによる置き換えも進んでいるかもしれません。しかしながら量子回路はテンソルネットワークにほかならず, 既存の古典アルゴリズムと新しい量子アルゴリズムが互いにフィードバックを与えながら発展していく時代に突入していくでしょう。

== 多様体とテンソルネットワーク
多様体 (manifold) というと専門的な数学知識を要する印象を抱くかもしれませんが, 情報科学, とりわけテンソルネットワークの観点から利用する多様体は限られたものです。多様体に関する参考文献として @satoManifoldOpt が役に立つでしょう。例を挙げた方が理解しやすいでしょうから, まず, もっとも身近でイメージしやすい多様体として2次元球面を考えてみます。

我々に最も身近な空間である3次元ユークリッド空間
$
  bb(R)^3= {(x,y,z) | x in bb(R), y in bb(R), z in bb(R)}
$
の中に半径$1$の球面があるとします。この球面こそ多様体の一つであり, 集合的な書き方をするならば
$
  cal(S)^2 = {(x, y, z) in bb(R)^3 | x^2+y^2+z^2=1}
$
と表せます。これは3次元ユークリッド空間の中に $x^2+y^2+z^2=1$ という拘束条件を課した集合とも解釈できます。テンソルネットワークや計算化学で必要な多様体をあげるとすれば, $n$ 次直交群 (orthogonal group)
$
  O(n) = {X in bb(R)^(n times n) | X^top X = I_n}
$
や(実)シュティーフェル多様体 (Stiefel manifold)
$
 "St"(p, n) = {X in bb(R)^(n times p) | X^top X = I_p}
$
や複素シュティーフェル多様体
$
 "St"(p, n; bb(C)) = {X in bb(C)^(n times p) | X^dagger X = I_p}
$
などが挙げられます。そして後述するように, テンソルネットワーク自身も $bb(R)^(n_1 times n_2 times dots.c times n_f)$ や $bb(C)^(n_1 times n_2 times dots.c times n_f)$ という高次元配列データの集合を後述する結合次元 $m$ という拘束条件のもとで表現している多様体 $cal(M)_m$ として解釈することもできます。


== 図表表現と縮約
テンソルネットワークは高次元配列データの添字を「辺」あるいは「脚」, データを「頂点」として図表表現することで, *アインシュタイン和 (Einstein summation)* と呼ばれる多数の添字に対する積和演算, すなわち*縮約 (contraction)* を図形的に表現することで理解しやすくします。はじめに, ベクトル $v_i$, 行列 $M_(i j)$, 3次元配列 (特にこの文脈では3階テンソルと呼びます) $T_(i j k)$ を考えます。またテンソルの添字はどこに書いても問題ありません。それぞれの図表表現は以下の通りです。
$
  #diagram(
    node-stroke: .1em,
    node-fill: blue.lighten(80%),
    spacing: 1em,
    edge-stroke: .1em,
    node((0,0), [$v_i=$], radius: 1em, fill: none, stroke: 0em),
    node((1,0), [$v$], radius: 1em),
    edge([$i$], "-"),
  ),
  space
  #diagram(
    node-stroke: .1em,
    node-fill: blue.lighten(80%),
    spacing: 1em,
    edge-stroke: .1em,
    node((0,0), [$M_(i j)=$], radius: 1em, fill: none, stroke: 0em),
    node((2,0), [$M$], radius: 1em),
    edge((1,0), (2,0), [$i$], "-"),
    edge((2,0), (3,0), [$j$], "-"),
  ),
  space
  #diagram(
    node-stroke: .1em,
    node-fill: blue.lighten(80%),
    spacing: 1em,
    edge-stroke: .1em,
    node((0,0), [$T_(i j k)=substack(T, j, i k)=$], fill: none, stroke: 0em),
    node((2,0), [$T$], radius: 1em),
    edge((1,0), (2,0), [$i$], "-"),
    edge((2,0), (2,-1), [$j$], "-", label-pos: 1.6, label-sep: -0.5em),
    edge((2,0), (3,0), [$k$], "-"),
  )
$
多次元配列の場合, どの脚がどの添字に対応しているかは図表表現では一意に定まらないことがあるので, 添字を脚の近くに記述しておきます。すると, 行列--ベクトル積は次のように書けます。
$
  #diagram(
    node-stroke: .1em,
    node-fill: blue.lighten(80%),
    spacing: 1em,
    edge-stroke: .1em,
    node((-4,0), [#math.equation(block: true, numbering: none)[
	$u_i = sum_(j=1)^N M_(i j) v_j <=>$
	]], radius: 1em, fill: none, stroke: 0em),
    edge((0,0), (1,0), [$i$], "-"),
    node((1,0), [$u$], radius: 1em),
    node((1.75,0), [$=$], radius: 1em, fill: none, stroke: 0em),
    edge((2.5,0), (3.5,0), [$i$], "-"),
    node((3.5,0), [$M$], radius: 1em),
    edge((3.5,0), (5, 0), [$j$], "-"),
    node((5,0), [$v$], radius: 1em),
  ),
$
行列--ベクトル積の計算量は $cal(O)(N^2)$ ですが, これは $N$ 通りの添字 $i$ を埋めるのに, $N$ 通りの添字 $j$ に対して走査する必要があることからきています。これは上の図表表現からも演算に関わっている脚の本数を数えることで視覚的に解釈できます。行列--行列積は次のように書けます。
$
  #diagram(
    node-stroke: .1em,
    node-fill: blue.lighten(80%),
    spacing: 1em,
    edge-stroke: .1em,
    node((-4,0), [#math.equation(block: true, numbering: none)[
	$C_(i j) = sum_(k=1)^N A_(i k) B_(k j) <=>$
	]], radius: 1em, fill: none, stroke: 0em),
    edge((0,0), (1,0), [$i$], "-"),
    node((1,0), [$C$], radius: 1em),
    edge((1,0), (2,0), [$j$], "-"),
    node((2,0), [$=$], radius: 1em, fill: none, stroke: 0em),
    edge((2,0), (3,0), [$i$], "-"),
    node((3,0), [$A$], radius: 1em),
    edge((3,0), (4,0), [$k$], "-"),
    node((4,0), [$B$], radius: 1em),
    edge((4,0), (5,0), [$j$], "-"),
  ),
$
この計算量は $cal(O)(N^3)$ です。これは $(i, j)$ の $N^2$ 通りの添字を埋めるのに, $N$ 通りの添字 $k$ に対して走査する必要があることからきています。密度行列の期待値は次のように書けます。
$
  tr(hat(rho) hat(O)) = sum_(i=1)^N sum_(j=1)^N rho_(i j) O_(j k) delta_(i k) = sum_(i=1)^N sum_(j=1)^N rho_(i j) O_(j i)
$
これをテンソルネットワークの図表表現で表すと次のようになります。
$
  #diagram(
    node-stroke: .1em,
    node-fill: blue.lighten(80%),
    spacing: 1em,
    edge-stroke: .1em,
    node((-4,0), [#math.equation(block: true, numbering: none)[
	$sum_(i=1)^N sum_(j=1)^N rho_(i j) O_(j i) <=>$
	]], radius: 1em, fill: none, stroke: 0em),
    node((1,0), [$rho$], radius: 1em),
    edge((1,0), (2,0), [$j$], "-"),
    node((2,0), [$O$], radius: 1em),
    edge("r,u,l,l,l,d,r", [$i$], "-"),
  ),
$
この計算量は $cal(O)(N^2)$ です。これはスカラー期待値を評価するのに $(i,j)$ を $N^2$ 回走査する必要があることからきています。#footnote([テンソルネットワークの図表を用いると, 対角和の巡回性 $tr(A B) = tr(B A)$ も自明に見えてきます。])
最後に以下のような図表表現の縮約にかかる計算量を考えてみましょう。
$
  #diagram(
    node-stroke: .1em,
    node-fill: blue.lighten(80%),
    spacing: 1em,
    edge-stroke: .1em,
    node((0,0), [$Psi_1$], radius: 1em),
    edge((0,0), (1,0), [$alpha_1$], "-", label-side: right),
    node((1,0), [$Psi_2$], radius: 1em),
    edge((1,0), (2,0), [$alpha_2$], "-", label-side: right),
    node((2,0), [$Psi_3$], radius: 1em),
    edge((0,0), (0, -1), [$sigma_1$], "-", label-side: left),
    edge((1,0), (1, -1), [$sigma_2$], "-", label-side: left, label-sep: -0.1em),
    edge((2,0), (2, -1), [$sigma_3$], "-", label-side: right),
    edge((0,-1), (1, -1), [$beta_1$], "-", label-side: left, label-sep: -0.1em),
    edge((1,-1), (2, -1), [$beta_2$], "-", label-side: right, label-sep: -0.1em),
    node((0,-1), [$W_1$], radius: 1em),
    node((1,-1), [$W_2$], radius: 1em),
    node((2,-1), [$W_3$], radius: 1em),
    edge((0,-1), (0, -2), [$sigma_1^prime$], "-", label-side: left),
    edge((1,-1), (1, -2), [$sigma_2^prime$], "-", label-sep: -0.1em, label-side: right),
    edge((2,-1), (2, -2), [$sigma_3^prime$], "-", label-side: right),
    node((0,-2), [$Psi_1^prime$], radius: 1em),
    node((1,-2), [$Psi_2^prime$], radius: 1em),
    node((2,-2), [$Psi_3^prime$], radius: 1em),
    edge((0,-2), (1, -2), [$alpha_1^prime$], "-"),
    edge((1,-2), (2, -2), [$alpha_2^prime$], "-"),
  )
$
この縮約を取ったあとに残る脚の数は 0 本ですから, これはスカラー量です。脚の総数は12 本ですからスカラー量を埋めるために愚直に走査すると $cal(O)(N^12)$ の計算量が最悪の場合かかります。ですが, 次のように縮約をとるとどうなるでしょうか。
$
  #diagram(
    node-stroke: .1em,
    node-fill: blue.lighten(80%),
    spacing: 1em,
    edge-stroke: .1em,
    node(enclose: ((0,0),(0,-1)), [$L_1$], corner-radius: 0.5em),
    edge((0,0), (1,0), [$alpha_1$], "-", label-side: right),
    node((1,0), [$Psi_2$], radius: 1em),
    edge((1,0), (2,0), [$alpha_2$], "-", label-side: right),
    node(enclose: ((2,0),(2,-1)), [$R_1$], corner-radius: 0.5em),
    edge((1,0), (1, -1), [$sigma_2$], "-", label-side: left, label-sep: -0.1em),
    edge((0,-1), (1, -1), [$beta_1$], "-", label-side: left, label-sep: -0.1em),
    edge((1,-1), (2, -1), [$beta_2$], "-", label-side: right, label-sep: -0.1em),
    node((1,-1), [$W_2$], radius: 1em),
    edge((0,-1), (0, -2), [$sigma_1^prime$], "-", label-side: left),
    edge((1,-1), (1, -2), [$sigma_2^prime$], "-", label-sep: -0.1em, label-side: right),
    edge((2,-1), (2, -2), [$sigma_3^prime$], "-", label-side: right),
    node((0,-2), [$Psi_1^prime$], radius: 1em),
    node((1,-2), [$Psi_2^prime$], radius: 1em),
    node((2,-2), [$Psi_3^prime$], radius: 1em),
    edge((0,-2), (1, -2), [$alpha_1^prime$], "-"),
    edge((1,-2), (2, -2), [$alpha_2^prime$], "-"),
  )
$
これは $L_1$ および $R_1$ という三つの脚をもつテンソルを作るために, $sigma_1$ および $sigma_3$ の脚を縮約しています。したがってこの縮約にかかる計算量は $cal(O)(N^4)$ です。次に $sigma_1^prime$ および $sigma_3^prime$ の脚を縮約します。
$
  #diagram(
    node-stroke: .1em,
    node-fill: blue.lighten(80%),
    spacing: 1em,
    edge-stroke: .1em,
    node(enclose: ((0,0), (0,-2)), [$L_2$], corner-radius: 0.5em),
    edge((0,0), (1,0), [$alpha_1$], "-", label-side: right),
    node((1,0), [$Psi_2$], radius: 1em),
    edge((1,0), (2,0), [$alpha_2$], "-", label-side: right),
    node(enclose: ((2,0),(2,-2)), [$R_2$], corner-radius: 0.5em),
    edge((1,0), (1, -1), [$sigma_2$], "-", label-side: left, label-sep: -0.1em),
    edge((0,-1), (1, -1), [$beta_1$], "-", label-side: left, label-sep: -0.1em),
    edge((1,-1), (2, -1), [$beta_2$], "-", label-side: right, label-sep: -0.1em),
    node((1,-1), [$W_2$], radius: 1em),
    edge((1,-1), (1, -2), [$sigma_2^prime$], "-", label-sep: -0.1em, label-side: right),
    node((1,-2), [$Psi_2^prime$], radius: 1em),
    edge((0,-2), (1, -2), [$alpha_1^prime$], "-"),
    edge((1,-2), (2, -2), [$alpha_2^prime$], "-"),
  )
$
この計算量も脚が4本関わりますから $cal(O)(N^4)$ です。次に $alpha_1$ を縮約してみます。
$
  #diagram(
    node-stroke: .1em,
    node-fill: blue.lighten(80%),
    spacing: 1em,
    edge-stroke: .1em,
    node(enclose: ((0,0), (0,-2)), [$L_3$], corner-radius: 0.5em),
    edge((2,0), "d,l,l,u", [$alpha_2$], "-", label-side: left),
    node(enclose: ((2,0),(2,-2)), [$R_2$], corner-radius: 0.5em),
    edge((1,-1), "d,l", [$sigma_2$], "-", label-side: left, label-sep: -0.1em),
    edge((0,-1), (1, -1), [$beta_1$], "-", label-side: left, label-sep: -0.1em),
    edge((1,-1), (2, -1), [$beta_2$], "-", label-side: right, label-sep: -0.1em),
    node((1,-1), [$W_2$], radius: 1em),
    edge((1,-1), (1, -2), [$sigma_2^prime$], "-", label-sep: -0.1em, label-side: right),
    node((1,-2), [$Psi_2^prime$], radius: 1em),
    edge((0,-2), (1, -2), [$alpha_1^prime$], "-"),
    edge((1,-2), (2, -2), [$alpha_2^prime$], "-"),
  )
$
この縮約に関わる脚の数は5本ですから, 計算量は $cal(O)(N^5)$ です。次に $sigma_2$ と $beta_1$ を縮約してみます。
$
  #diagram(
    node-stroke: .1em,
    node-fill: blue.lighten(80%),
    spacing: 1em,
    edge-stroke: .1em,
    node(enclose: ((0,0), (0,-2)), [$L_4$], corner-radius: 0.5em),
    edge((2,0), "d,l,l,u", [$alpha_2$], "-", label-side: left),
    node(enclose: ((2,0),(2,-2)), [$R_2$], corner-radius: 0.5em),
    edge((2, 0), "l,l", [$beta_2$], "-", label-side: right, label-sep: -0.1em),
    edge((1, -2), "d,l", [$sigma_2^prime$], "-", label-side: right, label-pos: 30%),
    node((1,-2), [$Psi_2^prime$], radius: 1em),
    edge((0,-2), (1, -2), [$alpha_1^prime$], "-"),
    edge((1,-2), (2, -2), [$alpha_2^prime$], "-"),
  )
$
この縮約に関わる脚の数は6本ですから, 計算量は $cal(O)(N^6)$ です。最後に残った5本の脚を計算量は $cal(O)(N^5)$ で縮約することで最終的な評価値を得ます。以上の結果から最悪計算量 $cal(O)(N^12)$ の縮約が脚の総数が増えないように積和計算の順序を工夫することで $cal(O)(N^6)$ に削減されることがわかりました。一般に, テンソルネットワークの縮約の順序の組み合わせ数は階乗スケールで増大するため, 全探索することが困難になる場合もありますが, 後述する一次元テンソルネットワーク程度であれば最適な縮約順序を見つけることができます。また, 一部のテンソルネットワーク縮約は並列化による恩恵を受けられます。例えば, 上の例であれば, $R$ と $L$ の縮約は途中まで独立に実行できます。また, テンソル縮約を行列--行列積や行列--ベクトル積などの基本的な演算に帰着させることで, BLASなどの既存の高速な行列演算ライブラリを利用することができるため, 多次元配列をどの添字を先にして多次元配列に格納するかについても高速化に大きく寄与します。また, この例ではすべての添字の取りうる最大値を $N$ としましたが, 一般の量子多体系においては, 繰り込み次元に対応する添字が巨大なものとなるため, その脚をいかに減らして情報を保持するかが重要になります。

#quote(block: true,
[*余談: ニューラルネットワーク図表とテンソルネットワーク図表の関係*\
深層学習におけるニューラルネットワークでは $W_i in RR^(N_(i+1) times N_i)$ の重み行列, 
$bold(b)_i in RR^(N_(i+1) times 1)$ のバイアスベクトル, 活性化関数 $f_i: RR^(N_(i+1)) -> RR^(N_(i+1))$ を用いて, 
入力 $bold(x)_0 in RR^(N_0 times 1)$ は
$
  bold(x)_N &= f_N (W_N bold(x)_(N-1) + bold(b)_N)\
  bold(x)_(N-1) &= f_(N-1) (W_(N-1) bold(x)_(N-2) + bold(b)_(N-1))\
  &dots.v\
  bold(x)_1 &= f_1(W_1 bold(x)_0 + bold(b)_1)
$
のように伝搬されます。例えば, $N=3$ 層の場合は以下のような図表を深層学習のコミュニティではよく見かけます。
$
#block(
diagram(
  node-stroke: .1em,
  spacing: 1.0em,
  for i in range(3) {
    node((0,i), radius: 1em)
  },
  for j in range(-1, 4) {
    node((1,j), radius: 1em)
  },
  for k in range(-1, 4) {
    node((2,k), radius: 1em)
  },
  for l in range(3) {
    node((3,l), radius: 1em)
  },
  for i in range(3) {
    for j in range(-1, 3) {
      edge((0, i), (1, j), "->")
    }
  },
  for j in range(-1, 4) {
    for k in range(-1, 3) {
      edge((1, j), (2, k), "->")
    }
  },
  for k in range(-1, 4) {
    for l in range(3) {
      edge((2, k), (3, l), "->")
    }
  },
)
)
$
一方でテンソルネットワークでは, 活性化関数 $f_i$ は線形写像です。#footnote([線形写像であることにより, 縮約の順番について結合律をもちますが, ゲージ自由度も出てきます。また, 平行移動+回転+スケール変換のアフィン変換とみなすことができます。])
仮に, $f_i$ を恒等演算子とすれば, $N=3$ 層の場合は
$
  bold(x)_3 = W_3 W_2 W_1 bold(x)_0 + W_3 W_2 bold(b)_1 + W_3 bold(b)_2 + bold(b)_3
$
となり, テンソルネットワークの図表では以下のように表現できます。
$
  #diagram(
    node-stroke: .2em,
    node-fill: blue.lighten(80%),
    spacing: 0.4em,
    edge-stroke: .2em,
    node((0,0), [$bold(x)_0$], radius: 1.0em, fill: orange.lighten(80%)),
    edge((0,0), "r"),
    node((1,0), [$W_1$], radius: 1em),
    edge((1,0), "r"),
    node((2,0), [$W_2$], radius: 1em),
    edge((2,0), "r"),
    node((3,0), [$W_3$], radius: 1em),
    edge((3,0), "r"),
    node((4,0), [$+$], radius: 0.8em, fill: none, stroke: 0em),
    node((5,0), [$bold(b)_1$], radius: 1em, fill: green.lighten(80%)),
    edge((5,0), "r"),
    node((6,0), [$W_2$], radius: 1em),
    edge((6,0), "r"),
    node((7,0), [$W_3$], radius: 1em),
    edge((7,0), "r"),
    node((8,0), [$+$], radius: 0.8em, fill: none, stroke: 0em),
    node((9,0), [$bold(b)_2$], radius: 1em, fill: green.lighten(80%)),
    edge((9,0), "r"),
    node((10,0), [$W_3$], radius: 1em),
    edge((10,0), "r"),
    node((11,0), [$+$], radius: 0.8em, fill: none, stroke: 0em),
    node((12,0), [$bold(b)_3$], radius: 1em, fill: green.lighten(80%)),
    edge((12,0), "r"),
  )
$
]
)

== 特異値分解と低ランク近似
まず最も簡単なテンソルネットワークを用いた情報圧縮方法について, *特異値分解 (singular value decomposition; SVD)*を用いた方法について, 多様体の視点から解説します。はじめに, 巨大な行列 $M in bb(C)^(m times n)$ を考えます。#footnote([$bb(C)$は実数でもよいです。])
この行列は特異値分解により次の形に表現しなおせます。
$
  M = U Sigma V^dagger
$
いま, $k="rank"(M)$とします。このとき, 元の行列は直交行列 $U in "St"(k, m; bb(C))$, 対角行列 $Sigma in bb(C)^(k times k)$, 直交行列 $V in "St"(k, n; bb(C))$ の積で正確に再現できます。特異値分解の計算量に関しては対角化と同じおおよそ $cal(O)(k^3)$ と認識して問題ないですが, 詳しい方法については, 参考文献 @hasegawaDiagSVD をあげておきます。このとき, 元の行列 $M$ の要素数は $m n$ です。いま, 中心の対角行列 $Sigma = "diag"[sigma_1, sigma_2, dots.c, sigma_k]$ の特異値が降順に並べられているとします。このとき, 上から $r space (<= k)$ 番目までの特異値と左右特異ベクトルを用いることで元の行列 $M$ を次式で近似できます。
$
  tilde(M) = tilde(U) tilde(Sigma) tilde(V)^dagger
$
ここで
$
  tilde(U) = U[1:n, 1:r]\
  tilde(Sigma) = "diag"[sigma_1, sigma_2, dots.c, sigma_r]\
  tilde(V) = V[1:m, 1:r]\
$
です。右辺を構成する行列の要素数の総和は $r(m+n+r)$ です。例えば, $m=n=100$, $r=10$ であったとすると元の配列要素数は $10000$ であるのに対して, 特異値を切り捨てたあとのデータ数は $2100$ まで削減されています。さらに $tilde(M)$ はランク $r$ の多様体
$
  cal(M)(m, n, r) = {X = A B^dagger | A in bb(C)^(m times r), B in bb(C)^(n times r)}
$
の中で最も元の行列とフロベニウスノルム
$
  ||M-tilde(M)||_F = sqrt(sum_(i=1)^m sum_(j=1)^n |M_(i j) - tilde(M)_(i j)|^2)
$
が小さいものと言えます。#footnote([フロベニウスノルムの定義は, 各要素の二乗和の平方根です。])

#quote(block:true,
[*フロベニウスノルムを最小化することの証明*\
$B in cal(M)(m, n, r)$ とし, 
$ ||M - B||_F^2 = ||U Sigma V^dagger - B||_F^2 $
を最小化します。
$U$ と $V$ はユニタリ行列なので $U^dagger U = I, V^dagger V = I$ です。フロベニウスノルムはユニタリ変換で不変なため, 
$ ||U^dagger (U Sigma V^dagger - B) V||_F^2 = ||Sigma - U^dagger B V||_F^2 $
となります。ここで, $C = U^dagger B V$ とおきます。$U$ と $V$ は正則行列であるため, 
$ "rank"(C) = "rank"(B) = r $
となります。したがって, 元の問題は, ランク $r$ の行列 $C$ の中で $||Sigma - C||_F^2$ を最小化する問題に帰着します。
$ min_("rank"(C)=r) ||Sigma - C||_F^2 $
フロベニウスノルムの二乗は, 行列の全要素の二乗和であるから, 次のように書けます。
$ ||Sigma - C||_F^2 = sum_(i=1)^(k) (sigma_i - C_(i i))^2 + sum_(i != j) C_(i j)^2 $
この式を最小化するためには, 各項をできるだけ小さくする必要があります。右辺第二項 $sum_(i != j) C_(i j)^2$ は, 非負の値の和です。これを最小化するには, $i != j$ のすべての $C_(i j)$ をゼロにするのが最適です。
$ C_(i j) = 0 quad (i != j) $
次に, 第一項 $sum_(i=1)^(k) (sigma_i - C_(i i))^2$ を考えます。$C$ は対角行列であり, かつ $"rank"(C) = r$ という制約があります。したがって, $C_(i i)$ のうち非ゼロであるものの個数は $r$ 個であり$||Sigma - C||_F^2$ を最小化するランク $r$ の行列 $C_("opt")$ は, 
$ (C_("opt"))_(i i) =
  cases(
    sigma_i & "if " 1 <= i <= r,
    0      & "if " i > r,
  ) $
となり, 非対角成分はすべてゼロです。
]
)

このように特異値を切り落として圧縮する近似を*低ランク近似 (low-rank approximation)* と呼びます。#footnote([勘の良い読者は気づくかもしれないが, この圧縮は元の配列のすべてのデータにアクセスできるという仮定があり, 指数関数的に大きな要素数のデータを特異値分解するのは現実的でない。])
また特異値分解は
$
  M_(i j) = sum_(c=1)^r U_(i c) Sigma_(c c) (V^dagger)_(c j)
$
と記述できるので, テンソルネットワークの図表で表現すると
$
#diagram(
  node-stroke: .1em,
  node-fill: blue.lighten(80%),
  spacing: 1em,
  edge-stroke: .1em,
  edge((-1,0), (0,0), [$i$], "-"),
  node((0,0), [$M$], radius: 1em),
  edge((0,0), (1,0), [$j$], "-"),
  node((2,0), [$=$], radius: 1em, fill: none, stroke: 0em),
  edge((2.5,0), (4,0), [$i$], "-"),
  node((4,0), [$U$], radius: 1em, shape: fletcher.shapes.chevron.with(dir: right, fit: 0.2),),
  edge([$c$], "-"),
  node((5,0), [$Sigma$], radius: 1em, shape: fletcher.shapes.diamond.with(fit: 0.1)),
  edge([$c$], "-"),
  node((6,0), [$V^dagger$], radius: 1em, shape: fletcher.shapes.chevron.with(dir: left, fit: 0.2),),
  edge((6,0), (7.5,0), [$j$], "-"),
)
$
のように記述できます。#text([@fig:svd-comparison])に特異値分解による画像圧縮を示しました。元画像は $100 times 100$ ピクセルのグレースケール画像であり, 上から特異値を10個保持するだけで元画像が鮮明に再現できることがわかります。また特異値分解を実行する前に元画像をあらかじめ都合の良い方向に回転すると, 同じランクでもより高効率に圧縮できることがわかります。#footnote([基底の回転 $U, V$ と元データの回転 $P$ は別の話です。画像の例の場合 $U, V in "O"(100)$ ですが, $P in "SO"(2)$ です。])
分子系では, 振動座標の回転や, 分子軌道の回転など, こうした前処理の回転が許されるケースが多いです。その例については#text([@sec:anharm-coord])で解説します。

#align(center)[
#figure(
  image("figures/svd_comparison.pdf", width: 90%),
  caption: [特異値分解による画像の圧縮],
) <fig:svd-comparison>
]

== シュミット分解とエンタングルメントエントロピー <sec:schmidt-decomposition>
特異値分解による情報圧縮は量子系に対しても有効です。いま, ある量子系 $ket(Psi)$ が互いにもつれた部分系 $L$ と $R$ から構成されているとします。それぞれの部分系の規格直交 (orthonormal) 基底 $ket(i)_L$, $ket(j)_R$ を用いて
$
  ket(Psi) = sum_(i=1)^(m) sum_(j=1)^(n) M_(i j) ket(i)_L ket(j)_R
$
で記述できます。前節で説明したように規格化された複素行列 $M_(i j) in bb(C)^(m times n)$ を特異値分解しランク $r$ まで保持することで, 
$
  ket(Psi) = sum_(i=1)^(m) sum_(j=1)^(n) sum_(rho=1)^r A_(i rho) lambda_rho B_(j rho)^ast ket(i)_L ket(j)_R
$
と記述できます。#footnote([慣習的に, テンソルネットワーク分野では $(U, Sigma, V) -> (A, Lambda, B)$ で記述することが多いです。])
$
  ket(A_rho)_L = sum_(i=1)^m A_(i rho) ket(i)_L,
  quad
  ket(B_rho)_R = sum_(j=1)^n B_(j rho)^ast ket(j)_R
$
で定義されるシュミット (Schmidt) 基底を導入することで
$
  ket(Psi) = sum_(rho=1)^r lambda_rho ket(A_rho)_L ket(B_rho)_R
$
となります。いま
$
  lambda_1 = 1, lambda_2=lambda_3=dots.c=lambda_r=0
$ <eq:best-case>
であるならば, 全系は部分系 $L, R$ の分離可能 (separable) な直積状態 $ket(Psi)=ket(A_1)_L ket(B_1)_R$ で記述できます。このランク1の状態のことをエンタングルメントのない状態と呼びます。例えば, ハミルトニアンが2次元調和振動子系の場合は, $hat(H)=hat(H)_L + hat(H)_R$ のように左右のハミルトニアンが分離可能であり, $hat(H)$ の固有状態は $hat(H)_L$ と $hat(H)_R$ の固有状態の積で記述され, 二つの1次元調和振動子は互いにエンタングルしていないと言えます。逆にそうでないケースでは, 部分系がエンタングルしており, 全系を記述するためには, 部分系の直交基底の積の重み付き和で表現されます。ここで重み $lambda_i$ の小さな状態は全系に与える寄与が小さいため, 切り落としても良い近似となりうるでしょう。これが, 量子系に対する低ランク近似, すなわちシュミット分解による情報圧縮の本質です。

ではシュミット分解がうまく機能するケースとそうでない最悪のケースについて考えてみましょう。まず全系は規格化されているため
$
  sum_(rho=1)^r |lambda_rho|^2 = 1
$
という制約があります。さらにそれぞれの重みが降順に並び替えられているとしても一般性を失わないでしょう。#footnote([特異値は必ず非負になります。])
$
 lambda_1 >= lambda_2 >= dots.c >= lambda_r >= 0
$
この制約下で最もうまく機能するのは, 前述した通り@eq:best-case のときです。このとき, ランクは1だけで全系を正確に再現できます。最悪なケースは
$
  lambda_1 = lambda_2 = dots.c = lambda_r = 1 / sqrt(r)
$ <eq:worst-case>
のときです。このとき, 仮に $r=100$ のうちランクを10まで保持しても, 全体の僅か10%の情報しか再現できません。系がどれほどエンタングルしているかの基準として*フォンノイマン (von Neumann) エントロピー*があります。その定義は次式です。
$
  S = - tr(rho ln rho)
$ <eq:von-neumann-entropy>
密度行列 $rho$ の対角和は
$
  tr(rho) = tr(ket(Psi)bra(Psi))
  =sum_(i, j, rho)
  A_(i rho) lambda_rho V_(j rho)^ast
  sum_(i^prime, j^prime, rho^prime)
  A^ast_(i^prime rho^prime) lambda_rho^prime V_(j^prime rho^prime)
  delta_(i i^prime) delta_(j j^prime)
  = sum_(rho=1)^(r) lambda_rho^2
$
であるから
$
  S = - sum_rho lambda_rho^2 ln lambda_rho^2
$
となります。これは@eq:best-case のとき最小値 $S=0$ をとり, @eq:worst-case のとき最大値 $S= ln r$ をとります。

== 様々なテンソル分解
前説で見た低ランク近似を行列で表現できる二次元配列から一般の多次元配列へと拡張します。テンソルネットワークには様々なトポロジーがあります。そのいくつかを紹介します。まず, 以下に $5 times 5 times 5 = 125$ 個の要素をもつテンソルを分解した図表を示します。#footnote([この図表表現は3次元までしか表示できないので, 物理の文脈ではあまり使いませんが, 情報科学分野ではよく用いられます。特に, 配列の大きさが一目瞭然です。])

// 小さなcubicを打つヘルパ
#let cubic(p, c, sz: 1em) = {
  let (x, y) = p
    node((x+0.13, y - 0.40), [], shape: fletcher.shapes.parallelogram.with(angle: 65deg), width: sz * 0.62, height: sz * 0.45, fill: c.lighten(50%), stroke: 0.1em)
    node((x+0.41, y - 0.12), [], shape: fletcher.shapes.parallelogram.with(angle: 63deg, flip: true), width: sz*0.46, height: sz*0.7, fill: c.darken(20%), stroke: 0.1em)
    node(p, [], shape: fletcher.shapes.rect, width: sz, height: sz, fill: c, stroke: 0.1em)
};

#let rank1_diag = diagram(
  node-stroke: .12em,
  edge-stroke: .08em,
  spacing: 1em,
  node((0,0), [], radius: 0.3em, fill: white, stroke: .12em),
  for i in range(1, 6) {
    cubic((0.27*(5-i),-0.27*(7-i)), rgb(255, 225, 143))
    cubic((-0.15,0.5*(6.7-i)), rgb(152, 197, 255))
    cubic((0.5*i,0), rgb(247, 176, 196))
  }
)
#let cp_component = diagram(
   node-stroke: .12em,
   edge-stroke: .08em,
   spacing: 1em,
  node((0,0), [], radius: 0.3em, fill: white, stroke: .12em),
  for i in range(1, 6) {
    cubic((0.27*(5-i),-0.27*(7-i)), rgb(255, 225, 143))
    cubic((-0.15,0.5*(6.7-i)), rgb(152, 197, 255))
    cubic((0.5*i,0), rgb(247, 176, 196))
  },
  node((4,0), [$+$], radius: 0.3em, fill: white, stroke: none),
  node((5,0), [], radius: 0.3em, fill: white, stroke: .12em),
  for i in range(1, 6) {
    cubic((0.27*(5-i) + 5,-0.27*(7-i)), rgb(255, 225, 143).darken(30%))
    cubic((-0.15+5,0.5*(6.7-i)), rgb(152, 197, 255).darken(30%))
    cubic((0.5*i+5,0), rgb(247, 176, 196).darken(30%))
  },
 )
#let tucker_diag = diagram(
  node-stroke: .12em,
  edge-stroke: .08em,
  spacing: 1em,
  for z in range(1, 3) {
    for y in range(1, 4) {
      for x in range(4, 1, step: -1){
        cubic((0.27*(3-z)+0.5*(4.7 - x),-0.27*(3-z)+0.5*(4.7 - y)),
        rgb(200-40*x, 50+y*30, 130+20*x))
      }
    }
  },
  for z in range(4, 9) {
    for y in range(7, 8) {
      for x in range(4, 1, step: -1){
        cubic((0.27*(3-z)+0.5*(4.7 - x) + 1.6,-0.27*(3-z)+0.5*(4.7 - y) - 1.),
        rgb(200 - 40*x, 193, 143))
      }
    }
  },
  for z in range(1, 2) {
    for y in range(0, 3) {
      for x in range(0, -5, step: -1){
        cubic((0.27*(3-z)+0.5*(4.7 - x),-0.27*(3-z)+0.5*(4.7 - y)-0.3),
        rgb(255, 140+y*20, 180))
      }
    }
  },
  for z in range(1, 3) {
    for y in range(-6, -1) {
      for x in range(0, -1, step: -1){
        cubic((0.27*(3-z)+0.5*(4.7 - x)-2,-0.27*(3-z)+0.5*(4.7 - y)-0.3),
        rgb(20*x, 193, 255))
      }
    }
  },
 )

#let tt_diag = diagram(
  node-stroke: .12em,
  edge-stroke: .08em,
  spacing: 1em,
  for z in range(1, 2) {
    for y in range(1, 4) {
      for x in range(0, -5, step: -1){
        cubic((0.27*(3-z)+0.5*(4.7 - x),-0.27*(3-z)+0.5*(4.7 - y)),
        rgb(255, 200, 180))
      }
    }
  },
  for z in range(1, 6) {
    for y in range(1, 4) {
      for x in range(0, -3, step: -1){
        cubic((0.27*(3-z)+0.5*(4.7 - x) + 3,-0.27*(3-z)+0.5*(4.7 - y)),
        rgb(180, 255, 180))
      }
    }
  },
  for z in range(5, 6) {
    for y in range(1, 6) {
      for x in range(0, -3, step: -1){
        cubic((0.27*(3-z)+0.5*(4.7 - x) + 3,-0.27*(3-z)+0.5*(4.7 - y)+3),
        rgb(180, 180, 255))
      }
    }
  },
)

#align(center,
grid(
  rows: 2,
  columns: 2,
  gutter: 1.4em,
  align: center,
  figure(rank1_diag, caption: "ランク1分解"),
  figure(cp_component, caption: "CP分解"),
  figure(tucker_diag, caption: "タッカー分解"),
  figure(tt_diag, caption: "テンソルトレイン分解"),
)
)

=== CP分解 <sec:cpd>
*CP (canonical polyadic) 分解*は, $d$ 次元テンソルをランク1テンソルの線形結合として表す手法です。CP分解では元のテンソル $cal(T)_(i_1 i_2 dots.c i_d)$ を以下のように分解します。
$
  #text(
    [$
  cal(T)_(i_1 i_2 dots.c i_d)
  approx sum_(alpha=1)^r lambda_alpha
  product_(n=1)^d A^((n))_(i_n alpha)
  =
  $],
    size: 1em,
    baseline: -15pt,
  )
#align(center,
diagram(
  node-stroke: .18em,
  node-fill: purple.lighten(70%),
  node-shape: fletcher.shapes.circle,
  spacing: 1.6em,
  edge-stroke: .18em,

  node((0,0), [$Lambda$], shape: fletcher.shapes.diamond.with(fit: 0.15)),

  node((-1,-1), [$A^((1))$], radius: 1em),
  edge((-1,-1), "u", [$i_1$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((-1,-1), (0,0), [$alpha$], "-", label-side: right),

  node((0,-1), [$A^((2))$], radius: 1em),
  edge((0,-1), "u", [$i_2$], "-", label-pos: 150%, label-side: right, label-sep: -0.5em),
  edge((0,-1), (0,0), [$alpha$], "-", label-side: left),

  node((1,-1), [$dots.c$], radius: 1em, fill: none, stroke: 0em),

  node((2,-1), [$A^((d))$], radius: 1em),
  edge((2,-1), "u", [$i_d$], "-", label-pos: 150%, label-side: right, label-sep: -0.5em),
  edge((2,-1), (0,0), [$alpha$], "-", label-side: left),
)
)
$
ここで $lambda_alpha$ はスカラーの重み, $A^((n))_(i_n r)$ はモード $n$ に対応する因子行列の要素であり, $r$ がCPランクです。すべての $alpha$ に対して要素の積をとることで, 元のテンソル要素を再構成します。平均場近似波動関数は $r=1$ のランク1分解に対応し, 一つの積状態だけで全体を記述します。例えば, 電子状態計算における平均場波動関数の@eq:slater-determinant の場合, 原子軌道基底の係数 $c_(k mu)$ が $A_(i_n alpha)$ に対応します。図表表現においては, 中心のダイヤモンド $Lambda$ に $alpha$ 添字が集約し, 各因子テンソル $A^((n))$ の物理脚 $i_n$ が外へ伸びています。CP分解ではすべての因子が同じランク $alpha$ を共有するため, 縮約される仮想脚は一本だけです。例えば, 多項式のように1変数関数の積の和で与えられる関数は $f(q_1, q_2, dots.c, q_d) = sum_(alpha=1)^(r) lambda_alpha f_alpha^1 (q_1) f_alpha^2 (q_2) dots.c f_alpha^d (q_d)$ のように表現できます。この形式でポテンシャル演算子をフィッテングするときなどにCP分解が応用されています。@schroder2020schroder

=== タッカー分解
*タッカー (Tucker) 分解*は, コアテンソル $cal(G)$ と各モードの因子行列 $U^(n)$ によってテンソルを表す一般化された直交展開です。
$
  #text(
    [$
  cal(T)_(i_1 i_2 dots.c i_d)
  approx sum_(alpha_1=1)^(r_1) dots.c sum_(alpha_d=1)^(r_d)
  cal(G)_(alpha_1 alpha_2 dots.c alpha_d)
  product_(n=1)^d U^((n))_(i_n alpha_n)
  =
  $],
    size: 1em,
    baseline: -15pt,
  )
#align(center,
diagram(
  node-stroke: .18em,
  node-fill: teal.lighten(70%),
  node-shape: fletcher.shapes.circle,
  spacing: 1.6em,
  edge-stroke: .18em,

  node((0,0), [$cal(G)$], radius: 1em),

  node((-1,-1), [$U^((1))$], radius: 1em),
  edge((-1,-1), "u", [$i_1$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((-1,-1), (0,0), [$alpha_1$], "-", label-side: right),

  node((0,-1), [$U^((2))$], radius: 1em),
  edge((0,-1), "u", [$i_2$], "-", label-pos: 150%, label-side: right, label-sep: -0.5em),
  edge((0,-1), (0,0), [$alpha_2$], "-", label-side: left),

  node((1,-1), [$dots.c$], fill: none, stroke: 0em),

  node((2,-1), [$U^((d))$], radius: 1em),
  edge((2,-1), "u", [$i_d$], "-", label-pos: 150%, label-side: right, label-sep: -0.5em),
  edge((2,-1), (0,0), [$alpha_d$], "-", label-side: left),
)
)
$

各 $r_n$ はモード $n$ に対応するタッカーランクであり, CP分解に比べてモードごとに独立したランク調整が可能です。*多配置時間依存ハートリー (multi-configuration time-dependent Hartree; MCTDH)* 法 @beck2000beck @meyer1990cederbaum の波動関数がこの形式に対応します。#footnote([
  電子状態計算の完全活性空間 (complete active space; CAS) 法 @roos1980sigbahn も多配置時間依存ハートリーと同様に一体基底を扱いやすい形に回転させたあとに多配置関数を考えるという点で共通点がありますが, テンソルネットワークの視点では, 分子軌道法は第二量子化した代数を扱うので, タッカー分解では表現できません。例えば, $alpha_n$ を分子軌道の ${ket("vac"), ket(arrow.b), ket(arrow.t), ket(arrow.b arrow.t)}$ に対応させると, $U_(i_n alpha_n)$ を構成する $i_n$ の脚に意味をもたせることができません。
])
コアテンソルが高次元の多体相関を保持しますが, その大きさは $r_1 r_2 dots.c r_d$ と指数関数的に増大するため注意が必要です。図表表現ではコアテンソル $cal(G)$ に各仮想脚 $alpha_n$ が接続し, その先で物理脚 $i_n$ をもつ因子テンソル $U^((n))$ と縮約されます。CP分解は $r_n=r$ かつ $cal(G)$ が対角的なタッカー分解ともみなせます。

=== テンソルトレイン分解
テンソルトレインは一次元鎖状に仮想添字を並べたテンソルネットワークで, 次のように表現されます。
$
  cal(T)_(i_1 i_2 dots.c i_d)
  &approx sum_(alpha_1, dots, alpha_(d-1))
    G^((1))_(1 i_1 alpha_1)
    G^((2))_(alpha_1 i_2 alpha_2)
    dots.c
    G^((d))_(alpha_(d-1) i_d 1)
  \
  &#text([$=$], size: 1em, baseline: -15pt)
#align(center,
diagram(
  node-stroke: .18em,
  node-fill: blue.lighten(70%),
  node-shape: fletcher.shapes.circle,
  spacing: 1.6em,
  edge-stroke: .18em,

  node((0,0), [$G^((1))$], radius: 1em),
  edge((0,0), "u", [$i_1$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((0,0), (1.7,0), [$alpha_1$], "-"),
  node((1.7,0), [$G^((2))$], radius: 1em),
  edge((1.7,0), "u", [$i_2$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((1.7,0), (3.4,0), [$alpha_2$], "-"),
  node((3.4,0), [$dots.c$], fill: none, stroke: none),
  edge((3.4,0), (5.1,0), [$alpha_(d-1)$], "-"),
  node((5.1,0), [$G^((d))$], radius: 1em),
  edge((5.1,0), "u", [$i_d$], "-", label-pos: 150%, label-side: right, label-sep: -0.5em)
)
)
$
ここで $G^((k))$ は $k$ 番目のコアテンソルであり, 仮想添字 $alpha_k$ の最大値を結合次元あるいはテンソルトレインランク $r_k$ と呼びます。最初と最後の添字は $alpha_0 = alpha_d = 1$ で, 鎖の両端がスカラーに閉じています。本書では特にテンソルトレイン分解に焦点をおき, #text([@sec:ttd])以降で詳細に解説します。

=== 木テンソル分解
*木テンソルネットワーク (tree tensor network; TTN)* は, 階層的に配置された内部テンソルと葉テンソルの縮約で多体テンソルを表現する方法です。二分木の例を考えると, 葉が物理添字 $i_l$ をもち, 内部ノードが仮想添字 $alpha$ で結ばれます。木テンソルネットワークは階層タッカー (hierarchical Tucker) 分解とも呼ばれ, 特に層数が1の場合はタッカー分解に帰着します。木テンソルネットワークでは, テンソル $cal(T)_(i_1 i_2 i_3 i_4)$ を以下のように分解します。
$
  cal(T)_(i_1 i_2 i_3 i_4)
  &approx sum_(alpha_1, alpha_2, alpha_3, alpha_4, alpha_5, alpha_6)
  T^((0))_(alpha_1 alpha_2)
  T^((1))_(alpha_1 alpha_3 alpha_4)
  T^((2))_(alpha_2 alpha_5 alpha_6)
  A^((1))_(i_1 alpha_3)
  A^((2))_(i_2 alpha_4)
  A^((3))_(i_3 alpha_5)
  A^((4))_(i_4 alpha_6)
  \
  &#text([$=$], size: 1em, baseline: -15pt)
#align(center,
diagram(
  node-stroke: .18em,
  node-fill: orange.lighten(70%),
  node-shape: fletcher.shapes.circle,
  spacing: 1.6em,
  edge-stroke: .18em,

  node((0,2.8), [$T^((0))$], radius: 1.1em),
  edge((0,2.8), (-2,1.2), [$alpha_1$], "-", label-side: left),
  edge((0,2.8), (2,1.2), [$alpha_2$], "-", label-side: right),

  node((-2,1.2), [$T^((1))$], radius: 1.1em),
  edge((-2,1.2), (-3,-0.4), [$alpha_3$], "-", label-side: left),
  edge((-2,1.2), (-1,-0.4), [$alpha_4$], "-", label-side: right),

  node((2,1.2), [$T^((2))$], radius: 1.1em),
  edge((2,1.2), (1,-0.4), [$alpha_5$], "-", label-side: left),
  edge((2,1.2), (3,-0.4), [$alpha_6$], "-", label-side: right),

  node((-3,-0.4), [$A^((1))$], radius: 1em),
  edge((-3,-0.4), "u", [$i_1$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),

  node((-1,-0.4), [$A^((2))$], radius: 1em),
  edge((-1,-0.4), "u", [$i_2$], "-", label-pos: 150%, label-side: right, label-sep: -0.5em),

  node((1,-0.4), [$A^((3))$], radius: 1em),
  edge((1,-0.4), "u", [$i_3$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),

  node((3,-0.4), [$A^((4))$], radius: 1em),
  edge((3,-0.4), "u", [$i_4$], "-", label-pos: 150%, label-side: right, label-sep: -0.5em)
)
)
$

ここで $T^((0))$ は根ノード, $T^((1)), T^((2))$ は内部ノード, $A^((l))$ は葉ノードのテンソルです。縮約される仮想添字の次元を調整することで, 系の各階層に応じた相関の強さを表現できます。例えば原子核波束動力学では*多層多配置時間依存ハートリー (ML-MCTDH)* 法などの木テンソル分解が用いられています。@wang2003thoss @manthe2008manthe @wang2015wang
より多くの自由度を扱う場合は, 内部ノードを増やしたり木の分岐数を変えたりすることで階層を拡張できます。テンソルトレインでは一次元鎖に沿って縮約されますが, 木テンソルでは上位ノードに情報を集約しやすく, 遠隔な自由度どうしの相関をより少ないランクで保持できる場合があります。
