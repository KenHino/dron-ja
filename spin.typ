#import "@preview/physica:0.9.7": ket, bra, braket, hbar
#import "@preview/algorithmic:1.0.6" as algorithmic: style-algorithm, algorithm-figure
#import "@preview/fletcher:0.5.8" as fletcher: diagram, node, edge
#import "macro.typ": H1, N14, C13, F19, P31

#show quote.where(block: true): block.with(stroke: (left:2pt + gray, rest: none))

=== スピン基底 <sec:spin-basis>

==== 電子スピン基底
さて, 対象を電子スピンに移しましょう。電子スピンはスピン量子数 $S=1/2$, 多重度 $2S+1=2$ をもつことから, 1電子スピンに作用する演算子は $2 times 2$ の行列で表現できます。その自由度は四つですから, 以下の四つの演算子の線形結合で表現できます。
$
  hat(sigma)_(+)hat(sigma)_(-) = mat(delim: "[",
    1, 0;
    0, 0
  ),
  space
  hat(sigma)_(+) = mat(delim: "[",
    0, 1;
    0, 0
  ),
  space
  hat(sigma)_(-) = mat(delim: "[",
    0, 0;
    1, 0
  ),
  space
  hat(sigma)_(-)hat(sigma)_(+) = mat(delim: "[",
    0, 0;
    0, 1
  ),
$
特に, 物理量はエルミート演算子で記述されますから, 以下のパウリ行列と恒等演算子の線形結合で表現できます。
$
  hat(sigma)_x = hat(sigma)_(+) + hat(sigma)_(-) = mat(delim: "[",
    0, 1;
    1, 0
  ),
  space
  hat(sigma)_y = -i (hat(sigma)_(+) - hat(sigma)_(-)) = mat(delim: "[",
    0, -i;
    i, 0
  ),
  \
  space
  hat(sigma)_z = hat(sigma)_(+)hat(sigma)_(-) - hat(sigma)_(-)hat(sigma)_(+) = mat(delim: "[",
    1, 0;
    0, -1
  ),
  space
  hat(bb(1)) = hat(sigma)_(+)hat(sigma)_(-) + hat(sigma)_(-)hat(sigma)_(+) = mat(delim: "[",
    1, 0;
    0, 1
  ),
$
パウリ行列は以下のような性質をもちます。
$
  hat(sigma)_x^2 = hat(sigma)_y^2 = hat(sigma)_z^2 = bb(1)
  \
  hat(sigma)_x hat(sigma)_y = i hat(sigma)_z, hat(sigma)_y hat(sigma)_z = i hat(sigma)_x, hat(sigma)_z hat(sigma)_x = i hat(sigma)_y
$
また, スピン角運動量演算子はパウリ行列を用いて以下のように表現できます。
$
  hat(bold(S)) = hbar/2 mat(delim: "[",
    hat(sigma)_x,
    hat(sigma)_y,
    hat(sigma)_z
  )^top
$
これは次の交換関係を満たします。
$
  [hat(S)_x, hat(S)_y] = i hbar hat(S)_z, [hat(S)_y, hat(S)_z] = i hbar hat(S)_x, [hat(S)_z, hat(S)_x] = i hbar hat(S)_y
$
もう少し, 数学的に踏み込むと, 
$
  ket(psi) = alpha ket(arrow.t) + beta ket(arrow.b)
  \
  |alpha|^2 + |beta|^2 = 1
$
の形で表現される波動関数 $ket(psi)$ を回転させる演算子は, 
$
  U in "SU"(2) = {U in bb(C)^(2 times 2) | U^dagger U = bb(1), det(U) = 1}
$
であり, この演算子はスピン角運動量演算子 $hat(bold(S)) = hbar/2 hat(bold(sigma))$ を用いて
$
  U(hat(bold(n)), theta) = exp(theta/(i hbar) hat(bold(n)) dot.c bold(hat(S))) = exp(theta/(2i) hat(bold(n)) dot.c bold(sigma))
$ <eq:spin-rotation>
の形で表現できます。ここで $hat(n) = [n_x, n_y, n_z]$ は回転軸の単位ベクトルで, $theta$ が回転角に対応します。#footnote([
ユニタリかつ行列式が1になるような行列の集合を特殊ユニタリ群 (special unitary group) と呼び $2 times 2$ の行列の集合を $"SU"(2)$ と表記します。これは3次元空間の回転群 $"SO"(3)$ と密接な関係があります。例えば, ロボット工学などの回転操作は四元数 (quaternion) を用いて表現されますが, これは先の $hat(bold(n)), theta$ と対応がつきます。
])
例えば, ハミルトニアンの時間推進演算子は $U = exp(hat(H)/(i hbar) t)$ の形で表現できました。磁場 $bold(B)$ 中でのスピンの時間発展を考えます。ゼーマン相互作用は以下のように書けます。
$
  hat(H)_"Z" = -gamma bold(B) dot.c hat(bold(S)) = (hbar Omega)/2 hat(bold(n)) dot.c hat(bold(sigma))
$
ここで, $gamma$ は*磁気回転比 (gyromagnetic ratio)* であり, 量子スピンがどれほど磁場に敏感かを表す量です。その符号はスピンに依って異なりますが, 電子スピンの場合は負です。$Omega = |gamma bold(B)|$ は*ラーモア周波数 (Larmor frequency)* と呼ばれます。ゼーマンハミルトニアンの時間推進演算子と@eq:spin-rotation を比較すると, 
$
  theta = Omega t, hat(bold(n)) = bold(B)/(|bold(B)|)
$
の関係があることがわかります。これはゼーマン相互作用によって, 磁場の向きを軸とする角周波数 $Omega$ で歳差運動をすることを表しています。

==== 原子核スピン基底
では, 化学系に現れる原子核スピンについて考えてみましょう。電子スピンと区別するため, 原子核スピンは慣習的に大文字 $I$ で表記します。#footnote([そのため, 恒等演算子を $hat(E)$ とする場合もあるが, 本書では $hat(bb(1))$ と表記します。])
代表的な原子核スピンの磁気回転比とスピン量子数を#text([@tab:nuclear-spin])に示します。一般に原子核スピンの磁気回転比は電子スピンの磁気回転比の1000倍程度小さいです。したがって, 原子核スピンの歳差運動は電子スピンと比べて1000倍程度遅くなります。通常, 核磁気共鳴の対象となる #H1 水素原子核スピンや #C13 炭素原子核スピンは, 磁気量子数が $I=1/2$ ですが, #N14 窒素原子核スピンは $I=1$ で3準位のスピン基底をもちます。この場合も同様に, スピン角運動量演算子が導入できます。まず, 回転対称性から交換関係
$
  [hat(I)_x, hat(I)_y] = i hbar hat(I)_z, [hat(I)_y, hat(I)_z] = i hbar hat(I)_x, [hat(I)_z, hat(I)_x] = i hbar hat(I)_y
$
が成り立ちます。また, 磁気量子数 $m_I in {-I, -I+1, dots.c, I-1, I}$ の状態を $ket(I"," m_I)$ と表記すると
$
  hat(I)_z ket(I"," m_I) = m_I hbar ket(I"," m_I)
$
が成り立ちます。例えば, #N14 ($I=1$) の場合は, 
$
  hat(I)_z^((I=1)) = hbar mat(delim: "[",
    1, 0, 0;
    0, 0, 0;
    0, 0, -1
  )
$
と記述できます。さらに, 昇降演算子 (ladder operator) は, 
$
  hat(I)_(plus.minus) ket(I"," m_I) =
  hbar sqrt(I(I+1) - m_I (m_I plus.minus 1)) ket(I"," m_I plus.minus 1)
$
と記述できます。
$
  hat(I)_x = 1/2 (hat(I)_plus + hat(I)_minus),
  space
  hat(I)_y = 1/(2i) (hat(I)_plus - hat(I)_minus),
$
より, 例えば #N14 ($I=1$) の場合は, 
$
  hat(I)_x^((I=1)) = hbar/2 mat(delim: "[",
    0, sqrt(2), 0;
    sqrt(2), 0, sqrt(2);
    0, sqrt(2), 0
  ),
  space
  hat(I)_y^((I=1)) = hbar/(2i) mat(delim: "[",
    0, -sqrt(2), 0;
    sqrt(2), 0, -sqrt(2);
    0, sqrt(2), 0
  )
$
と記述できます。#footnote([$2I+1=3$ 準位のスピン基底に対する演算子は $3 times 3=9$ 個の自由度をもちます。$hat(bb(1)), hat(I)_x, hat(I)_y, hat(I)_z$ の4つのほかに, $hat(Q)_(z^2)=hat(I)_z^2 - I(I+1)bb(1)$, $hat(Q)_(x^2-y^2)=hat(I)_x^2 - hat(I)_y^2$, $hat(Q)_(x y)=hat(I)_x hat(I)_y + hat(I)_y hat(I)_x$, $hat(Q)_(y z)=hat(I)_y hat(I)_z + hat(I)_z hat(I)_y$, $hat(Q)_(z x)=hat(I)_z hat(I)_x + hat(I)_x hat(I)_z$ の5つのエルミート演算子を導入すると自然な基底を構成できます。例えば, 四極子相互作用（quadrupolar interaction）を考慮する際は, $hat(I)_r hat(I)_(r^prime)$ のような演算子が現れます。])

#figure(
  caption: [スピンの磁気回転比とスピン量子数 @levitt2008levitt],
  placement: top,
  table(
    columns: (2.5fr, 2.5fr, 2fr),
    align: left,
    table.header([スピン], [磁気回転比 $gamma$ ($T^(-1) dot.c s^(-1)$)], [スピン量子数 $S, I$]),
    [$e^-$ 電子スピン], [$-1.7608596 times 10^(11)$], [$S=1/2$],
    [#H1 水素原子核スピン], [$2.6752 times 10^(8)$], [$I=1/2$],
    [#C13 炭素原子核スピン], [$6.728 times 10^(7)$], [$I=1/2$],
    [#N14 窒素原子核スピン], [$1.934 times 10^(7)$], [$I=1$],
    [#F19 フッ素原子核スピン], [$2.5181 times 10^(8)$], [$I=1/2$],
    [#P31 リン原子核スピン], [$1.0839 times 10^(8)$], [$I=1/2$],
  )
) <tab:nuclear-spin>


==== 角運動量の直和分解

区別できないスピンをもつ系を考えてみましょう。例えば, 区別できない二つの電子スピン, あるいは分子内で対称性によって等価化された複数の核スピンなどです。このような同じ種類のスピンが複数集まるとき, 個々に扱うよりも, 全体の合成スピンを導入してブロック対角化（直和分解）する方が, 物理も計算も明瞭になります。まず二つの角運動量 $S_1$ と $S_2$ の合成を考えます。テンソル積空間は $cal(H) = cal(H)_(S_1) times.o cal(H)_(S_2)$（次元 $(2S_1+1)(2S_2+1)$）ですが, 物理的には全角運動量 $S_"tot"$ をもつ既約表現の直和に分解されます：
$
S_1 times.o S_2 = |S_1 - S_2| plus.o dots.c plus.o (S_1 + S_2)
$

ここで右辺は $S_"tot"$ の取りうるすべての値に対応する直和です。それぞれのブロックは次元 $2S_"tot"+1$ をもちます。

// #quote(block:true,
// [*余談: 直和分解がなぜ成り立つか*\
// 直観的には, ベクトル和 $bold(S) = bold(S)_1 + bold(S)_2$ を作れば, それ自身が角運動量代数を満たすので, $bold(S)^2$ と $bold(S)_z$ を同時対角化できる, という事実に拠っています。
// 
// 1. 合成演算子の定義
// 
//   $bold(S) = bold(S)_1 + bold(S)_2$ とおくと, 交換関係はそのまま保たれます。よって $bold(S)^2$ と $bold(S)_z$ の固有系をとれます。
// 
// 2. 最高重みからの構成（highest-weight 法）
// 
//   テンソル積基底 $braket(S_1","m_1, S_2","m_2)$ で, $M = m_1 + m_2$ を最大にする状態 $braket(S_1","S_1, S_2","S_2)$ は, 合成ラダー $S_+ = S_(1+) + S_(2+)$ でこれ以上上げられません。したがってこれは $S_+ket(dot.c) = 0$ を満たす最高重み状態です。この状態を $S_-$ で $2(S_1+S_2)+1$ 回だけ降ろすと, 次元 $2(S_1+S_2)+1$ の不変部分空間（$S_"tot"=S_1+S_2$ の既約表現）が生成されます。
// 
// 3. 直交補空間に対する繰り返し
// 
//   上で張った部分空間の直交補を取り, そこから再び最高重み状態を選べば, 次は $S_"tot"=S_1+S_2-1$ の不変部分空間が得られます。これを繰り返すと, $S_"tot"=|S_1-S_2|$ に到るまで, 全空間を既約部分空間の直和として埋め尽くせます。
// 
// 4. 次元一致
// 
//   $sum_(S=|S_1-S_2|)^(S_1+S_2) (2S+1) = (2S_1+1)(2S_2+1)$ が恒等的に成り立つため, 取り漏らしも重複もありません。
// ]
// )

==== 直和分解 <sec:irreducible-decomposition>

電子は $S=1/2$ のスピンをもちます。二つの電子スピンの合成は
$
1/2 times.o 1/2 = 0 plus.o 1
$
に分解され, $S=1$ が三重項（triplet）, $S=0$ が一重項（singlet）です。具体形は
$
ket(1","1) = ket(arrow.t arrow.t),
space
ket(1","0) = 1/sqrt(2) (ket(arrow.t arrow.b) + ket(arrow.b arrow.t)),
space
ket(1","-1) = ket(arrow.b arrow.b),
space
\
ket(0","0) = 1/sqrt(2) (ket(arrow.t arrow.b) - ket(arrow.b arrow.t))
$
で三重項はスピン部分が対称, 一重項は反対称です。電子はフェルミ粒子なので, 全波動関数は反対称でなければならず, スピンが対称（三重項）のとき空間部分は反対称, スピンが反対称（一重項）のとき空間部分は対称になります。

より一般化し, テンソル積基底 $ket(S_1", "m_1) times.o ket(S_2", "m_2)$ を, 全角運動量の基底 $ket(S","M)$ に変換する重みを *Clebsch--Gordan 係数 (CG 係数)* と呼びます。

$
  ket(S","M) = sum_(m_1,m_2) C^(S","M)_(S_1","m_1; S_2","m_2) ket(S_1", "m_1) times.o ket(S_2", "m_2)
$

係数はラダー関係（$S_(plus.minus) = S_(1plus.minus) + S_(2plus.minus)$）と正規化から再帰的に決まります。実務上は, 最高重み $ket(S_1+S_2", "S_1+S_2) = ket(S_1", "S_1) times.o ket(S_2", "S_2)$ から降ろしていき, 規格直交化していきます。

三つの $1/2$ スピンを合成すると
$
1/2 times.o 1/2 times.o 1/2 = 3/2 plus.o 1/2 plus.o 1/2
$
となります。$S_"tot"=3/2$ はカルテット（quartet, 次元 4）で完全対称, $S_"tot"=1/2$ はダブレット（doublet, 次元 2）が二つ現れ, 対称性は混合です。以後も同様に, $n$ 個の $1/2$ スピンの合成は $S_"tot" = n/2, n/2-1, …$ までの直和となり, 各 $S_"tot"$ の重複度（同じ $S_"tot"$ が何本出るか）は#text([@fig:bratteli])に示したような再帰関係で与えられます。物理的には, 回転対称（$[H, S^2]=0$）かつ粒子が区別不能・等価な場合, 同じ $S_"tot"$ に属するブロックは同一スペクトルを与え, 計算は各ブロックごとに済ませば十分です。

いくつか核スピンについても例を挙げてみましょう。例えば, メチル基 ($"-CH"_3$) のプロトンは一般にピコ秒スケールで回転しているため, ナノ秒スケールの観測では, 三つのプロトンスピンは区別できません。このとき, $I=1/2$ のプロトンスピンが合成された $(I=1/2)^(times.o 3)$ の系を考える必要があります。これは $2^3$ 準位の問題となります。しかし#text([@fig:bratteli])に示すように, 直和分解により, $I_"tot"=3/2$ の問題一つと $I_"tot"=1/2$ の問題二つに分解できます。さらに, 同じ $I_"tot"=1/2$ の問題二つは同じ結果を与えるため, 4準位の問題と2準位の問題を解くことで, 8準位の問題の結果を得ることができます。ベンゼン ($"C"_6"H"_6$) のプロトンも対称性から同一であるとみなせます。このとき, $(I=1/2)^(times.o 6)$ の系を考える必要があります。これは $2^6=64$ 準位の問題となりますが, 最大 $I_"tot"=3$ の7準位の問題を解くことで, 64準位の問題の結果を得ることができます。このテクニックを提案し一中心スピン模型で検証している論文 @lindoy2018manolopoulos を参考論文として挙げておきます。

#figure(
  caption: [$1/2$ スピンの合成],
  placement: top,
  image("figures/bratteli.pdf", width: 60%),
) <fig:bratteli>


#quote(block:true,
[*余談: 3スピン系の Clebsch--Gordan 係数（再帰的構成）*\
ここでは $1/2 times.o 1/2 times.o 1/2$ を例に, 二つを先に合成してから三つ目を足す再帰手順でCG係数を求めます。
1. 最初の二つ (スピン1と2) を合成して, $S_(1 2) = 1 plus.o 0$ を得ます。このとき基底は以下の通りです。
  $
  ket(1","1) = ket(arrow.t arrow.t),\
  space ket(1","0) = 1/sqrt(2) (ket(arrow.t arrow.b) + ket(arrow.b arrow.t)),\
  space ket(1","-1) = ket(arrow.b arrow.b),\
  space ket(0","0) = 1/sqrt(2) (ket(arrow.t arrow.b) - ket(arrow.b arrow.t))
  $
2. $S_(12)$ と三つ目の $1/2$ を合成する
直和として
$(1 plus.o 0) times.o 1/2 = (1 times.o 1/2) plus.o (0 times.o 1/2) = (3/2 plus.o 1/2) plus.o (1/2)$
となります。以下, ラダー $S_(minus) = S_(12,minus) + s_(3,minus)$ と正規化から係数を決めます。

(1) 最高重みから $S_"tot"=3/2$ をつくる
$
ket(3/2","3/2) = ket(1","1)_(1 2)ket(arrow.t)_(3) = ket(arrow.t arrow.t arrow.t)
$

これに $S_-$ を1回作用すると2通りで $M=1/2$ に降ります。
$
S_(minus) ket(3/2","3/2) &= (S_(12,-) + s_(3,-)) ket(1","1)_(1 2) ket(arrow.t)_(3) \
&= sqrt(2) ket(1","0)_(1 2) ket(arrow.t)_(3) + 1 ket(1","1)_(1 2) ket(arrow.b)_(3)
$
一方で角運動量の一般式より
$
S_- ket(J","M) = sqrt(J(J+1) - M(M-1)) ket(J","M-1)
$
なので, $J=3/2, M=3/2$ のとき係数は $sqrt(3)$ です。したがって
$
sqrt(3) ket(3/2","1/2) &= sqrt(2) ket(1","0)_(1 2) ket(arrow.t)_(3) + 1 ket(1","1)_(1 2) ket(arrow.b)_(3) \
$
となり, 正規化された形は
$
ket(3/2","1/2) &= sqrt(2/3) ket(1","0)_(1 2) ket(arrow.t)_(3) + sqrt(1/3) ket(1","1)_(1 2) ket(arrow.b)_(3)\
&= sqrt(1/3) (ket(arrow.t arrow.b arrow.t) + ket(arrow.b arrow.t arrow.t)+ket(arrow.t arrow.t arrow.b))
$
です。同様に
$
  ket(3/2","-1/2)
  = sqrt(1/3) ( ket(arrow.t arrow.b arrow.b) + ket(arrow.b arrow.b arrow.t) + ket(arrow.b arrow.t arrow.b))
    \
  space ket(3/2","-3/2) = ket(arrow.b arrow.b arrow.b).
$
となります。
(2) $S_"tot" = 1/2$（分岐 A：$S_(1 2) = 1$ からくるもの）\
  $M = 1/2$ の2次元空間では, $\{ket(3/2","1/2), ket(1/2","1/2)_A\}$ を直交正規基底としてとります。
  $ket(1/2","1/2)_A$ は $\{ket(1","0)_(1 2) ket(arrow.t)_(3), ket(1","1)_(1 2) ket(arrow.b)_(3)\}$ の線形結合で, 
  $ket(3/2","1/2)$ に直交かつ規格化を満たすように係数を選べばよいです。直交条件
  $
  0 = braket(3/2","1/2, 1/2","1/2)_A = sqrt(2/3) a + sqrt(1/3) b,
  $
　と正規化条件 $a^2 + b^2 = 1$ を満たす簡単な解は $a = sqrt(1/3), b = -sqrt(2/3)$ です。よって
  $
  ket(1/2","1/2)_A
  &= sqrt(1/3) ket(1","0)_(1 2) ket(arrow.t)_(3)
    - sqrt(2/3) ket(1","1)_(1 2) ket(arrow.b)_(3)\
  &= sqrt(1/6) (ket(arrow.t arrow.b arrow.t) + ket(arrow.b arrow.t arrow.t) - 2 ket(arrow.t arrow.t arrow.b))
  $
  を得ます。さらに
  $
  ket(1/2","-1/2)_A
  &= sqrt(1/3) ket(1","0)_(1 2) ket(arrow.b)_(3)
    - sqrt(2/3) ket(1","-1)_(1 2) ket(arrow.t)_(3)\
  &= sqrt(1/6) (ket(arrow.t arrow.b arrow.b) + ket(arrow.b arrow.t arrow.b) - 2 ket(arrow.b arrow.b arrow.t))
  $
  となります。

  (3) $S_"tot" = 1/2$（分岐 B：$S_(1 2) = 0$ からくるもの）\
  こちらは混ざりがなく, そのまま
  $
  ket(1/2","1/2)_B = ket(0","0)_(1 2) ket(arrow.t)_(3) = sqrt(1/2) (ket(arrow.t arrow.b arrow.t) - ket(arrow.b arrow.t arrow.t))  ,\
  space ket(1/2","-1/2)_B = ket(0","0)_(1 2) ket(arrow.b)_(3) = sqrt(1/2) (ket(arrow.t arrow.b arrow.b) - ket(arrow.b arrow.t arrow.b)).
  $
  です。A系列とは $S_(1 2)$ が異なるため自動的に直交します。
]
)
