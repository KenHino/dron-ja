#import "macro.typ": substack
#import "@preview/fletcher:0.5.8" as fletcher: diagram, node, edge
#import "@preview/physica:0.9.7": ket, bra, braket

#show quote.where(block: true): block.with(stroke: (left:2pt + gray, rest: none))
#let Ashape = fletcher.shapes.chevron.with(dir: right, fit: 0.2)
#let Bshape = fletcher.shapes.chevron.with(dir: left, fit: 0.2)
#let Lshape = fletcher.shapes.diamond.with(fit: 0.1)

== 密度行列繰り込み群
<sec:dmrg>

前節までに, 行列積状態と行列積演算子を導入し, テンソルネットワーク波動関数の変分最適化や, 時間発展のための道具が準備できました。

*密度行列繰り込み群 (density matrix renormalization group; DMRG)* は, 一般にエネルギー期待値
$
  E = braket(Psi, hat(H), Psi) / braket(Psi, Psi)
$
を最小化するような行列積状態 $ket(Psi)$ を求めます。@white1992white @white1993white また, ハミルトニアン $hat(H)$ は一つの行列積演算子で表されているとします。2サイト直交中心が $(j, j+1)$ のサイトにあるようなとき, その直交中心の成分を
$
  Phi_(j,j+1) (alpha_(j-1), sigma_j, sigma_(j+1), alpha_(j+1))
$
と書き, これを1本の添字にまとめて
$
  mu := alpha_(j-1) times.o sigma_j times.o sigma_(j+1) times.o alpha_(j+1)
$
と定義し直交中心をベクトル
$
  phi_mu := Phi_(j,j+1)(alpha_(j-1), sigma_j, sigma_(j+1), alpha_(j+1))
$
とみなします。左右正準ゲージのもとでは, 全体のノルムは直交中心のノルムに一致します。
$
  braket(Psi, Psi)
  = sum_mu phi_mu^ast phi_mu
  = bold(phi)^dagger bold(phi).
$
一方, ハミルトニアン $hat(H)$ と次に説明する環境テンソルをすべて縮約したものを有効ハミルトニアン$H_("eff")$ と書くと, 
$
  braket(Psi, hat(H), Psi)
  = sum_(mu,nu) phi_mu^ast (H_"eff")_(mu nu) phi_nu
  = bold(phi)^dagger H_("eff") bold(phi).
$
となります。よってエネルギー期待値は
$
  E(bold(phi))
    = braket(Psi, hat(H), Psi) / braket(Psi, Psi)
    = (bold(phi)^dagger H_("eff") bold(phi)) / (bold(phi)^dagger bold(phi))
$
と書けます。

ここで変分法を考えます。規格化条件 $bold(phi)^dagger bold(phi) = 1$ のもとで $E(bold(phi))$ を最小化するために, ラグランジアン
$
  cal(L)(bold(phi), bold(phi)^ast, lambda)
    = bold(phi)^dagger H_("eff") bold(phi)
      - lambda (bold(phi)^dagger bold(phi) - 1)
$
を導入します。$bold(phi)_mu^ast$ に関する変分をゼロとおくと, 
$
  (partial cal(L)) / (partial phi_mu^ast)
    = sum_nu (H_("eff"))_(mu nu) phi_nu - lambda phi_mu
    = 0
$
となるので, 
$
  sum_nu (H_("eff"))_(mu nu) phi_nu = lambda phi_mu
$
がすべての $mu$ について成り立ちます。これは行列表現で書き直すと
$
  H_("eff") bold(phi) = lambda bold(phi)
$
という固有値方程式になっています。#footnote(
  [ラグランジュの未定乗数 $lambda$ は
  有効ハミルトニアン $H_("eff")$ の固有値, すなわち
  そのステップでの変分最適化によって得られるエネルギー固有値に対応します。]
)

したがって, 密度行列繰り込み群法では, 直交中心の位置を変えながら, 有効ハミルトニアンの固有状態を求めることになります。具体的なアルゴリズムは以下の通りです。

1. 直交中心を $(j, j+1)$ 番目のサイトに設定する。

  はじめにQR/LQ/特異値分解を用いて, 直交中心が $(j, j+1)$ 番目のサイトにあるような正準ゲージに変形しておきます。(一番最初は $j=1$ とするのが一般的です。)
  @eq:ortho-centre-twodot を再掲します。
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
    edge((4,0), "r", [$alpha_5$], "-", label-pos: 80%, label-sep: 0.3em),
    node((5,0), [$B$], radius: 1em, shape: Bshape, fill: red),
    edge((5,0), "u", [$sigma_6$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  )
  $



2. 環境テンソルを用意する。

  行列積演算子と行列積状態の直交中心以外のサイトを事前に縮約して以下のような環境テンソル $L_(j-1) in bb(C)^(m_(j-1) times M_(j-1) times m_(j-1)), R_(j+2) in bb(C)^(m_(j+1) times M_(j+1) times m_(j+1))$ を得ます。
  $
    L_(j-1)
    &=
    sum_(
    sigma_1^prime, sigma_2^prime, dots.c, sigma_(j-1)^prime
    \
    sigma_1, sigma_2, dots.c, sigma_(j-1)
    )
    (product_(i=1)^(j-1) (A_i^(sigma_i^prime))^ast) (product_(i=1)^(j-1) W_i^(sigma_i^prime, sigma_i)) (product_(i=1)^(j-1) A_i^(sigma_i^prime))
    \
    &=
    #block(
    diagram(
    node-stroke: .1em,
    spacing: 1.2em,
    edge-stroke: .1em,
    node((0,0), [$A$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
    edge((0,0), "r", [$alpha_1$], "-", label-pos: 20%, label-sep: 0.3em, label-side: right),
    edge((0,0), "u", [$sigma_1$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
    node((1,0), [$A$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
    edge((1,0), "r", [$alpha_2$], "-", label-pos: 20%, label-sep: 0.3em, label-side: right),
    edge((1,0), "u", [$sigma_2$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
    node((0,-2), [$A^ast$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
    edge((0,-2), "r", [$alpha_1^prime$], "-", label-pos: 20%, label-sep: 0.3em, label-side: left),
    edge((0,-2), "d", [$sigma_1^prime$], "-", label-pos: 50%, label-side: right, label-sep: 0em),
    node((1,-2), [$A^ast$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
    edge((1,-2), "r", [$alpha_2^prime$], "-", label-pos: 20%, label-sep: 0.3em, label-side: left),
    edge((1,-2), "d", [$sigma_2^prime$], "-", label-pos: 50%, label-side: right, label-sep: 0em),
    node((0, -1), [$W_1$], corner-radius: 0.5em, fill: red.lighten(80%)),
    edge((0, -1), "r", [$beta_1$], "-", label-pos: 20%, label-sep: 0.3em),
    node((1, -1), [$W_2$], corner-radius: 0.5em, fill: red.lighten(80%)),
    edge((1, -1), "r", [$beta_2$], "-", label-pos: 20%, label-sep: 0.3em),
    )
    )
  $
  $
    R_(j+2)
    &=
    sum_(
    sigma_(j+2), dots.c, sigma_N
    \
    sigma_(j+2)^prime, dots.c, sigma_N^prime
    )
    (product_(i=j+2)^N (B_i^(sigma_i^prime))^ast) (product_(i=j+2)^N W_i^(sigma_i^prime, sigma_i)) (product_(i=j+2)^N B_i^(sigma_i^prime))
    \
    &=
    #block(
    diagram(
    node-stroke: .1em,
    spacing: 1.2em,
    edge-stroke: .1em,
    edge((0,0), "r", [$alpha_(4)$], "-", label-pos: 80%, label-sep: 0.3em, label-side: right),
    node((1,0), [$B$], radius: 1em, shape: Bshape, fill: red),
    edge((1,0), "u", [$sigma_5$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
    edge((1,0), "r", [$alpha_5$], "-", label-pos: 80%, label-sep: 0.3em, label-side: right),
    node((2,0), [$B$], radius: 1em, shape: Bshape, fill: red),
    edge((2,0), "u", [$sigma_6$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
    edge((0,-2), "r", [$alpha_(4)^prime$], "-", label-pos: 80%, label-sep: 0.3em, label-side: left),
    node((1,-2), [$B^ast$], radius: 1em, shape: Bshape, fill: red),
    edge((1,-2), "d", [$sigma_5^prime$], "-", label-pos: 50%, label-side: right, label-sep: 0em),
    edge((1,-2), "r", [$alpha_5^prime$], "-", label-pos: 80%, label-sep: 0.3em, label-side: left),
    node((2,-2), [$B^ast$], radius: 1em, shape: Bshape, fill: red),
    edge((2,-2), "d", [$sigma_6^prime$], "-", label-pos: 50%, label-side: right, label-sep: 0em),
    edge((0, -1), "r", [$beta_4$], "-", label-pos: 50%, label-sep: 0.3em),
    node((1, -1), [$W_5$], corner-radius: 0.5em, fill: red.lighten(80%)),
    edge((1, -1), "r", [$beta_5$], "-", label-pos: 50%, label-sep: 0.3em),
    node((2, -1), [$W_6$], corner-radius: 0.5em, fill: red.lighten(80%)),
    )
    )
  $ <eq:environment-tensor>
  ここで, 再帰関係
  $
  L_(j+1) &= sum_(sigma_(j+1), sigma_(j+1)^prime)L_j W_(j+1) A_(j+1)^ast A_(j+1) \
  L_0 &= 1 \
  R_j &= sum_(sigma_j, sigma_j^prime) W_(j) B_(j)^ast B_(j) R_(j+1)\
  R_N &= 1
  $
  が成り立ちますから, メモリに $L_j, R_j$ を保存しておけば, 前回の結果を再利用できます。

3. 直交中心を変分最適化する。

  #text([@sec:als])に示した交互最小二乗法と同じように, 直交中心以外を定数とみなして, 直交中心を変分最適化します。このとき, 直交中心 $Psi_(j,j+1)^(sigma_j sigma_(j+1))$ に対する作用素は
  $
    H_"eff" = L_(j-1) W_j W_(j+1) R_(j+2)
    =
    #block(
    diagram(
    node-stroke: .1em,
    spacing: 1.8em,
    edge-stroke: .1em,
    node(enclose: ((1,0), (2,0)), stroke: 0em, height: 2em),
    node(enclose: ((1,-2), (2,-2)), stroke: 0em, height: 2em),
    node(enclose: ((0,0), (0,-2)), [$L_(j-1)$], corner-radius: 0.5em, width: 3em),
    edge((0,0), "r", [$alpha_(j-1)$], "-", label-pos: 100%, label-sep: 0.3em, label-side: right),
    edge((0,-2), "r", [$alpha_(j-1)^prime$], "-", label-pos: 100%, label-sep: 0.3em),
    edge((0,-1), "r", [$beta_(j-1)$], "-", label-pos: 50%, label-sep: 0.3em),
    node((1,-1), [$W_j$], corner-radius: 0.5em, fill: red.lighten(80%), width: 3em),
    edge((1,-1), "r", [$beta_(j)$], "-", label-pos: 50%, label-sep: 0.3em),
    edge((1,-1), "d", [$sigma_(j)$], "-", label-pos: 80%, label-side: right, label-sep: 0em),
    edge((1,-1), "u", [$sigma_(j)^prime$], "-", label-pos: 80%, label-side: left, label-sep: 0em),
    node((2,-1), [$W_(j+1)$], corner-radius: 0.5em, fill: red.lighten(80%), width: 3em),
    edge((2,-1), "r", [$beta_(j+1)$], "-", label-pos: 50%, label-sep: 0.3em),
    edge((2,-1), "d", [$sigma_(j+1)^prime$], "-", label-pos: 80%, label-side: right, label-sep: 0em),
    edge((2,-1), "u", [$sigma_(j+1)$], "-", label-pos: 80%, label-side: left, label-sep: 0em),
    node(enclose: ((3,0), (3,-2)), [$R_(j+2)$], corner-radius: 0.5em, width: 3em),
    edge((3,0), "l", [$alpha_(j+1)$], "-", label-pos: 100%, label-sep: 0.3em, label-side: left),
    edge((3,-2), "l", [$alpha_(j+1)^prime$], "-", label-pos: 100%, label-sep: 0.3em),
    )
    )
  $ <eq:effective-hamiltonian>
  で与えられます。実はこれは射影演算子
  $
    hat(cal(P))^([1:j-1])_L &= sum_(alpha_(j-1)=1)^(m_(j-1)) ket(i_L)_(alpha_(j-1)) bra(i_L)_(alpha_(j-1))
    \
    ket(i_L)_(alpha_(j-1)) &= A_1 A_2 dots.c A_(j-1) ket(sigma_1 sigma_2 dots.c sigma_(j-1))
    \
    hat(cal(P))^([j+2:N])_R &= sum_(alpha_(j+1)=1)^(m_(j+1)) ket(j_R)_(alpha_(j+1)) bra(j_R)_(alpha_(j+1))
    \
    ket(j_R)_(alpha_(j+1)) &= B_(j+2) B_(j+3) dots.c B_N ket(sigma_(j+2) sigma_(j+3) dots.c sigma_N)
  $
  を用いて, 
  $
    cal(P)^([1:j-1])_L times.o hat(bb(1))_j times.o hat(bb(1))_(j+1) times.o hat(cal(P))^([j+2:N])_R hat(H) ket(Psi)
    = H_"eff" Psi_(j,j+1)^(sigma_j sigma_(j+1))
    ket(sigma_1 sigma_2 dots.c sigma_N)
  $
  とも書けます。有効ハミルトニアン $H_"eff"$ の大きさは $m_(j-1) d_j d_(j+1) m_(j+1) times m_(j-1) d_j d_(j+1) m_(j+1)$ ですから, $m=50$, $d=2$ 程度であれば厳密対角化が可能ですが, それ以上の大きさの場合そもそも有効ハミルトニアンですら構築が困難です。#footnote([対角化の計算量は $cal(O)(d^6m^6)$ です。])
  さて, #text([@sec:krylov-subspace])に示したように, クリロフ部分空間法を用いる場合は作用素と試行関数の積のみを計算できればよいです。
  $
    H_"eff" Psi_(j,j+1)^(sigma_j sigma_(j+1))
  $
  の縮約にかかる計算量について考察してみましょう。@eq:effective-hamiltonian の図表を眺めてみると, 

  - $L_(j-1) Psi_(j,j+1)^(sigma_j sigma_(j+1))$ の縮約にかかる計算量は $cal(O)(m_(j-1)^2 m_(j+1) d_j d_(j+1) M_(j-1))$
  - それに, $W_j$ を縮約する計算量は $cal(O)(m_(j-1) m_(j+1) d_j^2 d_(j+1)M_(j-1) M_j)$
  - さらに, $W_(j+1)$ を縮約する計算量は $cal(O)(m_(j-1) m_(j+1) d_j d_(j+1)^2 M_j M_(j+1))$
  - 最後に, $R_(j+2)$ を縮約する計算量は $cal(O)(m_(j-1) m_(j+1)^2 d_(j) d_(j+1) M_(j+1))$

  ですから, 反復一回にかかる計算量はおおよそ $cal(O)(m^3)$ と見積もれます。なお, 原子核波束のグリッドポテンシャルや, @eq:second-quantized-hamiltonian に示した電子状態計算の場合は, 行列積演算子の結合次元 $M$ も数百程度と大きくなるため, その場合は反復にかかる計算量は $cal(O)(m^3 M + m^2 M^2)$ と認識しておくとよいでしょう。#footnote([このほか, 局所解にはまらないように掃引の早期では, 摂動的なノイズを加えるなど実用的なテクニックがあります。])

4. 直交中心を圧縮する。

  さて, 環境テンソルを用意し, クリロフ部分空間法によって直交中心 $Psi_(k,k+1)^(sigma_k sigma_(k+1))$ が更新され, $Phi_(k,k+1)^(sigma_k sigma_(k+1)) = f(Psi_(k,k+1)^(sigma_k sigma_(k+1)))$ になったとします。新しい直交中心 $Phi_(k,k+1)^(sigma_k sigma_(k+1))$ を特異値分解しても, もはや元のランク $m_k$ の行列積状態で表現できる保証はありません。したがって計算量を保つためには, 特異値分解によって小さい特異値を切り捨てる必要があります。幸い, @eq:svd-2dot に示したように, $Phi_(k,k+1)^(sigma_k sigma_(k+1))$ のシュミット分解と全体の波動関数のシュミット分解は一致しますから, 特異値切り捨てによるフロベニウスノルムの誤差を最小化することができます。そして
  $
    Phi_(j,j+1)^(sigma_j sigma_(j+1)) = tilde(A)_j^(sigma_j) tilde(Lambda)_j tilde(B)_(j+1)^(sigma_(j+1))
  $
  を得ます。この特異値分解にかかる計算量は $cal(O)(d^3 m^3)$ です。

5. $j <- j plus.minus 1$ として 1. に戻る。

  交互最小二乗法と同じように, 掃引します。例えば, $j -> j + 1$ とする場合は
  $
    Psi_(j+1,j+2)^(sigma_(j+1) sigma_(j+2)) = tilde(Lambda)_j tilde(B)_(j+1)^(sigma_(j+1)) B_(j+2)^(sigma_(j+2))
  $
  とすればよいでしょう。逆に $j -> j - 1$ とする場合は
  $
    Psi_(j-1,j)^(sigma_(j-1) sigma_j) = A_(j-1)^(sigma_(j-1)) tilde(A)_j^(sigma_j) tilde(Lambda)_(j-1)
  $
  とすればよいでしょう。また, 必要に応じて収束判定を行うこともできます。例えば, 前回の反復で得られた行列積状態との重なり積分が1に近いか, あるいは, エネルギー期待値の変化が小さくなったか, などです。

行列積状態に対する密度行列繰り込み群法についての詳細は例えば, 総説論文 @schollwock2011schollwock が詳しいです。また, 電子状態計算については, 行列積演算子を使わない形式ですが日本語の総説 @yanai2014yanai も参考になります。

#quote(
  block:true,
  [*余談: 1サイト中心の最適化について*\
  これまで, 2サイトの直交中心 $Psi_(j,j+1)^(sigma_j sigma_(j+1))$ を最適化する方法について考えてきましたが, 最適化をすすめる中で結合次元が取り扱えないくらい大きくなった場合や, 収束に近づいて特異値分解の切り捨ての誤差の方がネックになる場合は, 1サイト中心 $Psi_(j)^(sigma_j)$ の最適化に切り替えます。その場合, 結合次元は増加しません。また, 3.の縮約における計算量は $1/d$ になりますし, 4. の特異値分解はそもそも不要で代わりに, QR/LQ分解によってゲージを維持しながら最適化することができます。
  それでも, 直交中心のゲージは保つ方がよいです。そうでないと, 変分法で規格化項が重なり積分を産み出し, 一般化固有値問題 $H_("eff") bold(phi) = lambda S bold(phi)$ を解くはめになります。
  ]
)

== 演算子の作用状態 <sec:operator-action>
$hat(O)$ が行列積演算子, $ket(Psi)$ が行列積状態の場合, $ket(Phi) = hat(O) ket(Psi)$ を行列積状態で表す方法について考えてみましょう。例えば, @eq:absorption-spectrum に示したようにスペクトル計算をするために初期状態を用意する場合, 量子回路のシミュレーションをするとき, 時間推進演算子を作用させる際などに, この操作が必要になります。

=== 変分的に求める方法 <sec:variational-operator-action>

変分的に求める方法では以下のようにして, $hat(O) ket(Psi)$ を行列積状態で表します。
$
  ket(Phi) = op("argmin", limits: #true)_(ket(Phi)) || ket(Phi) - hat(O) ket(Psi) ||^2
$
さて, @eq:frobenius-error-wavefunction に示したように, $ket(Phi)$ と $hat(O) ket(Psi)$ のフロベニウスノルムの誤差は, 
$
  ||ket(Phi) - hat(O) ket(Psi)||_F^2 = braket(Phi) - braket(Phi, hat(O) Psi) - braket(hat(O) Psi, Phi) + braket(hat(O) Psi, hat(O) Psi)
$ <eq:frobenius-error-operator-action>
となります。いま, $ket(Phi)$ が@eq:ortho-centre-onedot のような1サイト直交中心の左右正準ゲージを用いて表現されているとします。$ket(Psi)$ のゲージはなんでもよいです。
$
  ket(Phi) &= sum_(sigma_1 sigma_2 dots.c sigma_N) A_1^(sigma_1) dots.c A_(j-1)^(sigma_(j-1)) Phi_j^(sigma_j) B_(j+1)^(sigma_(j+1)) dots.c B_N^(sigma_N) ket(sigma_1 sigma_2 dots.c sigma_N)
  \
  &=
#block(
diagram(
  node-stroke: .1em,
  spacing: 1.2em,
  edge-stroke: .1em,
  node((0,0), [$A$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((0,0), "r", [$alpha_1$], "-", label-pos: 20%, label-sep: 0.3em),
  edge((0,0), "u", [$sigma_1$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  node((1,0), [$A$], radius: 1em, shape: Ashape, fill: blue.lighten(20%)),
  edge((1,0), "r", [$alpha_2$], "-", label-pos: 20%, label-sep: 0.3em),
  edge((1,0), "u", [$sigma_2$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  node((2,0), [$Phi$], radius: 1em, fill: yellow),
  edge((2,0), "u", [$sigma_3$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  edge((2,0), "r", [$alpha_3$], "-", label-pos: 50%, label-sep: 0.3em),
  node((3,0), [$B$], radius: 1em, shape: Bshape, fill: red),
  edge((3,0), "r", [$alpha_4$], "-", label-pos: 80%, label-sep: 0.3em),
  edge((3,0), "u", [$sigma_4$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  node((4,0), [$B$], radius: 1em, shape: Bshape, fill: red),
  edge((4,0), "u", [$sigma_5$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
)
)
$
@eq:frobenius-error-operator-action を最小化したいので, 変分をとります。$(Phi_j^(sigma_j))^ast$ に関する変分がゼロになるようにすると, 以下のようになります。
$
  #block(
  diagram(
  node-stroke: .1em,
  spacing: 0.8em,
  edge-stroke: .1em,
  node-fill: green.lighten(80%),
  node((0,0), [$A$], radius: 0.8em, shape: Ashape, fill: blue.lighten(20%)),
  edge((0,0), "r"),
  edge((0,0), "u"),
  node((1,0), [$A$], radius: 0.8em, shape: Ashape, fill: blue.lighten(20%)),
  edge((1,0), "r", [$alpha_j$], "-", label-pos: 50%, label-sep: 0.3em),
  edge((1,0), "u"),
  node((2,0), [$Phi$], radius: 0.8em, fill: yellow),
  edge((2,0), "u", [$sigma_j$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  edge((2,0), "r", [$alpha_(j+1)$], "-", label-pos: 50%, label-sep: 0.3em),
  node((3,0), [$B$], radius: 0.8em, shape: Bshape, fill: red),
  edge((3,0), "r"),
  edge((3,0), "u"),
  node((4,0), [$B$], radius: 0.8em, shape: Bshape, fill: red),
  edge((4,0), "u"),
  node((0,-1), [$A^ast$], radius: 0.8em, shape: Ashape, fill: blue.lighten(20%)),
  edge((0,-1), "r"),
  node((1,-1), [$A^ast$], radius: 0.8em, shape: Ashape, fill: blue.lighten(20%)),
  edge((1,-1), "r", [$alpha_j^prime$], "-", label-pos: 50%, label-sep: 0.3em),
  node((2,-1), [$$], radius: 0.8em, fill: none, stroke: 0em),
  edge((2,-1), "r", [$alpha_(j+1)^prime$], "-", label-pos: 50%, label-sep: 0.3em),
  node((3,-1), [$B^ast$], radius: 0.8em, shape: Bshape, fill: red),
  edge((3,-1), "r"),
  node((4,-1), [$B^ast$], radius: 0.8em, shape: Bshape, fill: red),
  node((5,-1), [$-$], radius: 1em, fill: none, stroke: 0em),
  node((6,0), [$C$], radius: 0.8em),
  edge((6,0), (7,0)),
  edge((6,0), "u"),
  node((7,0), [$C$], radius: 0.8em),
  edge((7,0), (8,0)),
  edge((7,0), "u"),
  node((8,0), [$C$], radius: 0.8em),
  edge((8,0), (9,0)),
  edge((8,0), "u"),
  node((9,0), [$C$], radius: 0.8em),
  edge((9,0), (10,0)),
  edge((9,0), "u"),
  node((10,0), [$C$], radius: 0.8em),
  edge((10,0), "u"),
  node((6,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em),
  edge((6,-1), "r"),
  node((7,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em),
  edge((7,-1), "r"),
  node((8,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em),
  edge((8,-1), "r"),
  node((9,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em),
  edge((9,-1), "r"),
  node((10,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em),
  node((6,-2), [$A^ast$], radius: 0.8em, shape: Ashape, fill: blue.lighten(20%)),
  edge((6,-2), "r"),
  edge((6,-2), "d"),
  node((7,-2), [$A^ast$], radius: 0.8em, shape: Ashape, fill: blue.lighten(20%)),
  edge((7,-2), "r", [$alpha_j^prime$], "-"),
  edge((7,-2), "d"),
  node((8,-2), [$$], radius: 1em, fill: none, stroke: 0em),
  edge((8,-2), "r", [$alpha_(j+1)^prime$], "-"),
  edge((8,-2), "d", [$sigma_(j)^prime$], "-", label-pos: -60%, label-side: left, label-sep: -0.6em),
  node((9,-2), [$B^ast$], radius: 0.8em, shape: Bshape, fill: red),
  edge((9,-2), "r"),
  edge((9,-2), "d"),
  node((10,-2), [$B^ast$], radius: 0.8em, shape: Bshape, fill: red),
  edge((10,-2), "d"),
  node((11,-1), [$=0$], fill: none, stroke: 0em),
)
  )
  \
  <=>
  #block(
  diagram(
  node-stroke: .1em,
  spacing: 0.8em,
  edge-stroke: .1em,
  node-fill: green.lighten(80%),
  edge((1,-1), "r", [$alpha_j$], "-", label-pos: 50%, label-sep: 0.3em),
  node((2,-1), [$Phi$], radius: 0.8em, fill: yellow),
  edge((2,-1), (2,-1.7), [$sigma_j$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  edge((2,-1), "r", [$alpha_(j+1)$], "-", label-pos: 50%, label-sep: 0.3em),
  node((4,-1), [$=$], radius: 1em, fill: none, stroke: 0em),
  node(enclose: ((5,0), (5,-2)), [$L$], corner-radius: 0.5em),
  edge((5,0), "r"),
  node((6,0), [$C$], radius: 0.8em),
  edge((6,-1), "u", [$sigma_j^prime$], "-", label-pos: 170%, label-side: left, label-sep: -0.5em),
  edge((6,-1), "d"),
  edge((6,0), "r"),
  node(enclose: ((7,0), (7,-2)), [$R$], corner-radius: 0.5em),
  node((6,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em),
  edge((6,-1), "r"),
  edge((6,-1), "l"),
  edge((5,-2), "r", [$alpha_j^prime$], "-", label-pos: 50%, label-sep: 0.3em),
  edge((6,-2), "r", [$alpha_(j+1)^prime$], "-", label-pos: 50%, label-sep: 0.3em),
  node((6,-2), [$$], radius: 1em, fill: none, stroke: 0em),
)
)
  \
  <=>
  Phi_j^(sigma_j^prime) = sum_(sigma_j) L_(j-1) W_j^(sigma_j, sigma_j^prime) R_(j+1) C_j^(sigma_j)
$ <eq:operator-action-variational>
ここで直交関係@eq:ortho-condition を用いました。また $L_(j-1)$ および $R_(j+1)$ は@eq:environment-tensor で定義した環境テンソルで, ブラ状態とケット状態が異なる点を除けば等価です。したがって, $L_j, R_j$ も再帰的に更新することができます。
$Phi_j^(sigma_j)$ を@eq:operator-action-variational で評価した後は, #text([@fig:qr-decomposition])のように直交中心を隣のサイトに移すことで, $Phi_(j+1)^(sigma_(j+1))$ を得ることができ, @eq:operator-action-variational を$j+1$ 番目のサイトに対しても適用します。この掃引を収束するまで繰り返すことで, $hat(O) ket(Psi)$ を行列積状態の多様体の中でもっとも良い近似で表現できます。もし結合次元のランクを適応的に増やしたい場合は, 密度行列繰りこみ群 (#text([@sec:dmrg])参照) のように, 2サイト中心の直交中心を更新し特異値分解で適応的に結合次元のランクを操作することもできます。また, 吸収スペクトルの絶対値を計算する際は $ket(hat(O)Psi)$ のノルムの二乗を求める必要があります。一般に波動関数は規格化されますから, 直交中心 $Phi_j^(sigma_j)$ は最適化の度に規格化します。このときに, 規格化前のノルムの二乗が, $braket(hat(O)Psi, hat(O)Psi) approx braket(Phi, Phi) = || Phi_j^(sigma_j)||_F^2$ を満たすため, このノルムを保存しておけば, 吸収スペクトルの絶対値を求める際にそのまま使うことができます。この変分的な方法は, @eq:operator-action-variational の縮約がボトルネックですが, クリロフ部分空間法を用いる場合とは異なり, 直交中心の最適化に際して, $cal(O)(m^3 M d + m^2 M^2 d^2)$ の評価は1回だけで済みます。参考文献 @paeckel2019hubig がこの方法について詳しく説明しています。

=== ネットワークグラフの繰り込みで求める方法

さて, 変分的に求める方法を解説しましたが, テンソルネットワークの図表を見ると, わざわざ何度も掃引して非線形の最適化をするのは面倒くさそうですし, 局所的な最適解に陥る可能性もあります。行列積演算子の行列積状態への作用は, 以下のような図表で表現できます。
$
hat(O) ket(Psi) =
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
  node((0,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%)),
  edge((0,-1), "r", [$beta_1$], "-"),
  node((1,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%)),
  edge((1,-1), "r", [$beta_2$], "-"),
  node((2,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%)),
  edge((2,-1), "r", [$beta_3$], "-"),
  node((3,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%)),
  edge((3,-1), "r", [$beta_4$], "-"),
  node((4,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%)),
  edge((0,-2), "d", [$sigma_1^prime$], "-", label-pos: 50%, label-side: right, label-sep: 0em),
  edge((1,-2), "d", [$sigma_2^prime$], "-", label-pos: 50%, label-side: right, label-sep: 0em),
  edge((2,-2), "d", [$sigma_3^prime$], "-", label-pos: 50%, label-side: right, label-sep: 0em),
  edge((3,-2), "d", [$sigma_4^prime$], "-", label-pos: 50%, label-side: right, label-sep: 0em),
  edge((4,-2), "d", [$sigma_5^prime$], "-", label-pos: 50%, label-side: right, label-sep: 0em),
)
)
$
したがって, この図表で $sigma_j$ の脚を縮約して $C_j$ と $W_j$ を一つのノードにまとめれば, 正確な行列積状態を得ることができます。問題は計算量です。$C_j$ と $W_j$ を一つにまとめて, $alpha_j times.o beta_j$ を再び新しい仮想添字として定義すると, 新しい結合次元は, $m_j M_j$ となります。例えば, $hat(O)$ がランク1の構造をもつような場合は, この方法が最適です。#footnote([例えば, $hat(U)=exp(-i sum_(i=1)^N hat(h)_i t) = product_(i=1)^N exp(-i hat(h)_i t)$ のような時間推進演算子を作用させる場合など。])
また, @eq:apply-nearest-neighbour に示したように, 隣接相互作用演算子を作用させる場合もグラフの縮約を考えて, 直交中心を繰りこむ方法も現実的に適用できます。ここでは, 一般の行列積演算子を行列積状態に作用させたときに効率的に結合次元を $m M$ から $chi (<m M)$ に圧縮する方法を考えてみましょう。最も愚直な方法は結合次元 $m M$ の行列積状態に対して左端から QR分解を繰り返していき, 左右正準系にした上で, 2サイト直交中心の特異値分解による切り捨てを右端から繰り返す方法でしょう。この場合2サイト直交中心の大きさは $d chi times d m M$ ですから特異値分解の計算量は $cal(O)(d^2 m M chi^2)$ となります。

ここで $cal(O)(chi^3)$ で済むような別の方法を考えてみましょう。@eq:frobenius-error-wavefunction に示したように, 重なり積分
$Re[braket(Phi, hat(O)Psi)]$ を最大にするような規格化された行列積状態 $ket(Phi)$ を求めてもよいです。位相やノルムは最後に調整すればよいので, 
$||braket(Phi, hat(O)Psi)||^2 = braket(Psi, hat(O)^dagger, Phi) braket(Phi, hat(O), Psi)$ を最大にするような規格化された行列積状態 $ket(Phi)$ を求めることを考えます。特に, 結合次元 $chi$ の行列積状態 $ket(Phi)$ による射影演算子 $hat(P) = ket(Phi) bra(Phi)$ を求めることを目標にします。#footnote(
  [$hat(P) ket(hat(O)Psi) = ket(Phi) braket(Phi, hat(O), Psi) = C ket(Phi)$ は行列積状態 $ket(Phi)$ にスカラー量 $C$ を乗じたものになります。このうち, $ket(hat(O)Psi)$ に最も近いものを求めること, すなわち $||ket(hat(O)Psi) - hat(P) ket(hat(O)Psi)||_F$ を最小化するような $hat(P)$ を求めることと等価です。]
)
ここで次のような主張を考えます。
#quote(block:true,
  [*フロベニウスノルム誤差を最小化する局所的な射影演算子の求め方*\
  $
    ket(Phi) = (hat(bb(1))_L times.o hat(P)_R) ket(Psi)
    \
    hat(P)_R^2 = hat(P)_R = hat(P)_R^dagger
    \
    "rank"(hat(P)_R) = chi_R
  $
  のもとで, フロベニウスノルム誤差
  $
    epsilon(hat(P)_R)
    &= || ket(Psi) - ket(Phi) ||_F^2 \
    &= braket(Psi, hat(bb(1))_L - 2 hat(bb(1))_L times.o hat(P)_R + hat(bb(1))_L times.o hat(P)_R, Psi)\
    &= 1 - tr_L [hat(P)_R rho_R]
  $
  を最小化するような $hat(P)_R$ は
  $rho_R = tr_L (ket(Psi) bra(Psi))$ の固有値分解
  $
    rho_R = U_R Sigma_R U_R^dagger
  $
  で降順に固有値が対角成分に並べられているとしたとき, $hat(P)_R = tilde(U)_R tilde(U)_R^dagger$ となる。
  ここで $tilde(U)_R$ は $U_R$ の上位 $chi_R$ 個の固有ベクトルを列ベクトルとして並べた行列です。
  ]
)

上の主張を用いて, まず $hat(P) = hat(bb(1))_(1,2,dots.c,N-1) times.o hat(P)_N$ として, 
$
  || ket(hat(O)Psi) - (hat(bb(1))_(1,2,dots.c,N-1) times.o hat(P)_N) ket(hat(O)Psi) ||_F^2
$
を最小化するような $hat(P)_N$ を求めます。#footnote(
  [この段階では行列積状態ではなく, $Psi_(1,2,dots.c, N-1)^(sigma_1, sigma_2, dots.c, sigma_(N-1)) B_(N)^(sigma_(N)) ket(sigma_1 sigma_2 dots.c sigma_(N-1)) times.o ket(sigma_N)$ という形の波動関数に対する射影演算子を求めています。]
)
右端のサイトに対する縮約密度行列 $rho_N = tr_(sigma_1, sigma_2, dots.c, sigma_(N-1)) ket(hat(O)Psi) bra(hat(O)Psi)$ は, 
$
#block(
diagram(
  node-stroke: .2em,
  node-fill: green.lighten(80%),
  spacing: 0.7em,
  edge-stroke: .2em,
  node((0,0), [$C$], radius: 0.8em),
  edge((0,0), "r"),
  edge((0,0), "u"),
  node((1,0), [$C$], radius: 0.8em),
  edge((1,0), "r"),
  edge((1,0), "u"),
  node((2,0), [$C$], radius: 0.8em),
  edge((2,0), "r"),
  edge((2,0), "u"),
  node((3,0), [$C$], radius: 0.8em),
  edge((3,0), "r"),
  edge((3,0), "u"),
  node((4,0), [$C$], radius: 0.8em),
  edge((4,0), "u"),
  node((0,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em),
  edge((0,-1), "r"),
  node((1,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em),
  edge((1,-1), "r"),
  node((2,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em),
  edge((2,-1), "r"),
  node((3,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em),
  edge((3,-1), "r"),
  node((4,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em),
  edge((0,-1), "u,u"),
  edge((1,-1), "u,u"),
  edge((2,-1), "u,u"),
  edge((3,-1), "u,u"),
  edge((4,-1), (4,-1.5), [$sigma_N$], "-", label-pos: 230%, label-side: right, label-sep: -0.5em),
  node((0,-3), [$W^ast$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em),
  edge((0,-3), "r"),
  node((1,-3), [$W^ast$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em),
  edge((1,-3), "r"),
  node((2,-3), [$W^ast$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em),
  edge((2,-3), "r"),
  node((3,-3), [$W^ast$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em),
  edge((3,-3), "r"),
  node((4,-3), [$W^ast$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em),
  edge((4,-3), (4,-2.5), [$sigma_N^prime$], "-", label-pos: 230%, label-side: left, label-sep: -0.5em),
  node((0,-4), [$C^ast$], radius: 0.8em),
  edge((0,-4), "r"),
  edge((0,-4), "d"),
  node((1,-4), [$C^ast$], radius: 0.8em),
  edge((1,-4), "r"),
  edge((1,-4), "d"),
  node((2,-4), [$C^ast$], radius: 0.8em),
  edge((2,-4), "r"),
  edge((2,-4), "d"),
  node((3,-4), [$C^ast$], radius: 0.8em),
  edge((3,-4), "r"),
  edge((3,-4), "d"),
  node((4,-4), [$C^ast$], radius: 0.8em),
  edge((4,-4), "d"),
  node((5,-2), [$=$], radius: 1em, fill: none, stroke: 0em),
  node(enclose: ((6,0), (6,-4)), [$L_(N-1)$], corner-radius: 0.5em, width: 2.5em),
  edge((6,0), "r"),
  edge((6,-1), "r"),
  edge((6,-4), "r"),
  edge((6,-3), "r"),
  node((7,-4), [$C^ast$], radius: 0.8em),
  edge((7,-4), "d"),
  node((7,-3), [$W^ast$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em),
  edge((7,-3), (7,-2.5), [$sigma_N^prime$], "-", label-pos: 230%, label-side: left, label-sep: -0.5em),
  node((7,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em),
  edge((7,-1), (7,-1.5), [$sigma_N$], "-", label-pos: 230%, label-side: right, label-sep: -0.5em),
  node((7,0), [$C$], radius: 0.8em),
  edge((7,0), "u"),
  node((8,-2), [$=$], radius: 1em, fill: none, stroke: 0em),
  node((9,-2), [$rho_N$], corner-radius: 0.5em, fill: blue.lighten(80%), width: 2em),
  edge((9,-2), "d", [$sigma_N$], "-", label-pos: 130%, label-side: right, label-sep: -1.1em),
  edge((9,-2), "u", [$sigma_N^prime$], "-", label-pos: 130%, label-side: left, label-sep: -1.1em),
  node((10,-2), [$=$], radius: 1em, fill: none, stroke: 0em),
  node((11,-2), [$Sigma_N$], shape: Lshape, fill: yellow),
  edge((11,-2), "d", [$alpha_(N-1)$], label-side: left),
  edge((11,-2), "u", [$alpha_(N-1)^prime$], "-", label-side: right),
  node((11,-1), [$U^dagger_N$], radius: 1em, shape: fletcher.shapes.chevron.with(dir: top, fit: 0.1), fill: blue.lighten(20%)),
  edge((11,-1), "d", [$sigma_(N)$], "-", label-side: left),
  node((11,-3), [$U_N$], radius: 1em, shape: fletcher.shapes.chevron.with(dir: bottom, fit: 0.1), fill: blue.lighten(20%)),
  edge((11,-3), "u", [$sigma_N^prime$], "-", label-side: right),
)
)
$
と表現できます。ここで縮約密度行列 $rho_N$ は半正定値エルミート演算子ですから, 対角化により非負固有値を降順に並べた行列 $Sigma_N$ とユニタリ行列 $U_N$ により, 
$
  rho_N = U_N Sigma_N U_N^dagger
$
と分解できます。したがって, 最適な射影 $hat(P)_N$ は $hat(P)_N = tilde(U)_N tilde(U)_N^dagger$ となります。次に, $hat(P) = hat(bb(1))_(1,2,dots.c,N-2) times.o tilde(U)_N hat(P)_(N-1) tilde(U)_N^dagger$ として, フロベニウスノルム誤差を最小化するような $hat(P)_(N-1)$ を求めます。
$
#block(
diagram(
  node-stroke: .2em,
  node-fill: green.lighten(80%),
  spacing: 0.7em,
  edge-stroke: .2em,
  node(enclose: ((0,0), (0,-6)), [$L_(N-2)$], corner-radius: 0.5em, width: 2.5em),
  edge((0,0), "r"),
  edge((0,-1), "r"),
  edge((0,-6), "r"),
  edge((0,-5), "r"),
  node((1,-6), [$C^ast$], radius: 0.8em),
  edge((1,-6), "d"),
  edge((1,-6), "r"),
  node((1,-5), [$W^ast$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em),
  edge((1,-5), "d", [$sigma_(N-1)^prime$], "-", label-pos: 130%, label-side: left, label-sep: -1.1em),
  edge((1,-5), "r"),
  node((2,-6), [$C^ast$], radius: 0.8em),
  edge((2,-6), "d"),
  node((2,-5), [$W^ast$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em),
  edge((2,-5), "d"),
  node((2,-4), [$tilde(U)_N$], radius: 1em, shape: fletcher.shapes.chevron.with(dir: bottom, fit: 0.1), fill: blue.lighten(20%)),
  edge((2,-4), "d", [$alpha_(N-1)^prime$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
  node((2, -3), [], radius: 1em, fill: none, stroke: 0em),
  edge((2, -2), "u", [$alpha_(N-1)$], "-", label-pos: 50%, label-side: right, label-sep: 0em),
  node((2,-2), [$tilde(U)_N^dagger$], radius: 1em, shape: fletcher.shapes.chevron.with(dir: top, fit: 0.1), fill: blue.lighten(20%)),
  edge((2,-2), "d"),
  node((1,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em),
  edge((1,-1), "u", [$sigma_(N-1)$], "-", label-pos: 130%, label-side: right, label-sep: -1.1em),
  node((1,0), [$C$], radius: 0.8em),
  edge((1,0), "u"),
  edge((1,0), "r"),
  edge((1,-1), "r"),
  node((2,0), [$C$], radius: 0.8em),
  edge((2,0), "u"),
  node((2,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em),
  node((3,-3), [$=$], radius: 1em, fill: none, stroke: 0em),
  node(enclose:((4, -3), (5, -3)), [$rho_(N-1,N)$], corner-radius: 0.5em, fill: blue.lighten(80%), width: 3em),
  edge((4,-3), "d", [$sigma_(N-1)$], "-", label-pos: 130%, label-side: right, label-sep: -1.1em),
  edge((4,-3), "u", [$sigma_(N-1)^prime$], "-", label-pos: 130%, label-side: left, label-sep: -1.1em),
  edge((5,-3), "d", [$alpha_(N-1)$], "-", label-pos: 130%, label-side: right, label-sep: -1.1em),
  edge((5,-3), "u", [$alpha_(N-1)^prime$], "-", label-pos: 130%, label-side: left, label-sep: -1.1em),
  node((6,-3), [$=$], radius: 1em, fill: none, stroke: 0em),
  node(enclose:((7,-3), (8, -3)), [$Sigma_(N-1)$], shape: Lshape, fill: yellow),
  edge((7.5,-3), (7.5, -1.5), "-", [$alpha_(N-2)$]),
  edge((7.5,-3), (7.5, -4.5), "-", [$alpha_(N-2)^prime$]),
  node(enclose:((7,-1.5), (8,-1.5)), [$U^dagger_(N-1)$], radius: 1.2em, shape: fletcher.shapes.chevron.with(dir: top, fit: 0.6), fill: blue.lighten(20%)),
  edge((7, -1.5), "d", "-"),
  edge((8, -1.5), "d", "-"),
  node(enclose:((7,-4.5), (8,-4.5)), [$U_(N-1)$], radius: 1.2em, shape: fletcher.shapes.chevron.with(dir: bottom, fit: 0.6), fill: blue.lighten(20%)),
  edge((7, -4.5), "u", "-"),
  edge((8, -4.5), "u", "-"),
)
)
$
のように変形できますから, 縮約密度行列
$
rho_(N-1,N) = tr_(sigma_1, sigma_2, dots.c, sigma_(N-2)) [tilde(U)_N ket(hat(O)Psi) bra(hat(O)Psi) tilde(U)_N^dagger]
$
の固有値分解
$
  rho_(N-1,N) = U_(N-1) Sigma_(N-1) U_(N-1)^dagger
$
を用いて, 最適な射影 $hat(P)_(N-1)$ は $hat(P)_(N-1) = tilde(U)_(N-1) tilde(U)_(N-1)^dagger$ となります。
この操作を繰り返すと, 
$
#block(
diagram(
  node-stroke: .2em,
  node-fill: green.lighten(80%),
  spacing: 1em,
  edge-stroke: .2em,
  node(enclose: ((-1,0), (-1,-6)), [$L_(N-3)$], corner-radius: 0.5em, width: 2.5em),
  edge((-1,0), "r"),
  edge((-1,-1), "r"),
  edge((-1,-6), "r"),
  edge((-1,-5), "r"),
  node((0,-6), [$C^ast$], radius: 0.8em),
  edge((0,-6), "d"),
  edge((0,-6), "r"),
  node((0,-5), [$W^ast$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em),
  edge((0,-5), "d", [$sigma_(N-2)^prime$], "-", label-pos: 130%, label-side: left, label-sep: -1.1em),
  edge((0,-5), "r"),
  node((1,-6), [$C^ast$], radius: 0.8em),
  edge((1,-6), "d"),
  edge((1,-6), "r"),
  node((1,-5), [$W^ast$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em),
  edge((1,-5), "d"),
  edge((1,-5), "r"),
  node((2,-6), [$C^ast$], radius: 0.8em),
  edge((2,-6), "d"),
  node((2,-5), [$W^ast$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em),
  edge((2,-5), "d"),
  node((1,-4), [$tilde(U)_(N-1)$], radius: 1.3em, shape: fletcher.shapes.chevron.with(dir: bottom, fit: 0.1), fill: blue.lighten(20%)),
  edge((1,-4), "d", [$alpha_(N-2)^prime$], "-", label-pos: 120%, label-side: left, label-sep: 0em),
  node((1, -3), [], radius: 1em, fill: none, stroke: 0em),
  edge((1, -2), "u", [$alpha_(N-2)$], "-", label-pos: 120%, label-side: right, label-sep: 0em),
  node((1,-2), [$tilde(U)_(N-1)^dagger$], radius: 1.3em, shape: fletcher.shapes.chevron.with(dir: top, fit: 0.1), fill: blue.lighten(20%)),
  node((2,-4), [$tilde(U)_N$], radius: 1.3em, shape: fletcher.shapes.chevron.with(dir: bottom, fit: 0.1), fill: blue.lighten(20%)),
  edge((2,-4), (1.55,-4), bend: 100deg),
  edge((1.55,-4), (1.1,-4), bend: -100deg),
  node((2, -3), [], radius: 1em, fill: none, stroke: 0em),
  edge((2,-2), (1.55,-2), bend: -100deg),
  edge((1.55,-2), (1.1,-2), bend: +100deg),
  node((2,-2), [$tilde(U)_N^dagger$], radius: 1.3em, shape: fletcher.shapes.chevron.with(dir: top, fit: 0.1), fill: blue.lighten(20%)),
  edge((2,-2), "d"),
  node((0,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em),
  edge((0,-1), "u", [$sigma_(N-2)$], "-", label-pos: 130%, label-side: right, label-sep: -1.1em),
  node((0,0), [$C$], radius: 0.8em),
  edge((0,0), "u"),
  edge((0,0), "r"),
  edge((0,-1), "r"),
  node((1,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em),
  edge((1,-1), "u"),
  node((1,0), [$C$], radius: 0.8em),
  edge((1,0), "u"),
  edge((1,0), "r"),
  edge((1,-1), "r"),
  node((2,0), [$C$], radius: 0.8em),
  edge((2,0), "u"),
  node((2,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em),
  node((3,-3), [$=$], radius: 1em, fill: none, stroke: 0em),
  node(enclose:((4, -3), (5, -3)), [$rho_(N-2,N-1,N)$], corner-radius: 0.5em, fill: blue.lighten(80%), width: 6em),
  edge((4,-3), "d", [$sigma_(N-2)$], "-", label-pos: 130%, label-side: right, label-sep: -1.1em),
  edge((4,-3), "u", [$sigma_(N-2)^prime$], "-", label-pos: 130%, label-side: left, label-sep: -1.1em),
  edge((5,-3), "d", [$alpha_(N-2)$], "-", label-pos: 130%, label-side: right, label-sep: -1.1em),
  edge((5,-3), "u", [$alpha_(N-2)^prime$], "-", label-pos: 130%, label-side: left, label-sep: -1.1em),
  node((6,-3), [$=$], radius: 1em, fill: none, stroke: 0em),
  node(enclose:((7,-3), (8, -3)), [$Sigma_(N-2)$], shape: Lshape, fill: yellow),
  edge((7.5,-3), (7.5, -1.5), "-", [$alpha_(N-3)$], label-side: left),
  edge((7.5,-3), (7.5, -4.5), "-", [$alpha_(N-3)^prime$], label-side: right),
  node(enclose:((7,-1.5), (8,-1.5)), [$U^dagger_(N-2)$], radius: 1.2em, shape: fletcher.shapes.chevron.with(dir: top, fit: 0.6), fill: blue.lighten(20%)),
  edge((7, -1.5), "d", "-"),
  edge((8, -1.5), "d", "-"),
  node(enclose:((7,-4.5), (8,-4.5)), [$U_(N-2)$], radius: 1.2em, shape: fletcher.shapes.chevron.with(dir: bottom, fit: 0.6), fill: blue.lighten(20%)),
  edge((7, -4.5), "u", "-"),
  edge((8, -4.5), "u", "-"),
)
)
$
のようになり, 行列積状態を用いた射影演算子は
$
  hat(P) = hat(bb(1))_1 times.o tilde(U)_N tilde(U)_(N-1) dots.c tilde(U)_2 tilde(U)_2^dagger tilde(U)_3^dagger dots.c tilde(U)_N^dagger
$
まで求めることができます。一番左端は, 
$
braket(Phi, hat(O)Psi) =
  Psi^dagger_1 U_2^dagger U_3^dagger dots.c U_N^dagger ket(hat(O)Psi)
$
を最大化すればよいです。内積を最大化するのは自分自身ですから, 
$
  Psi_1 & prop U_2^dagger U_3^dagger dots.c U_N^dagger ket(hat(O)Psi)
  \
  &=
#block(
diagram(
  node-stroke: .2em,
  node-fill: green.lighten(80%),
  spacing: 1em,
  edge-stroke: .2em,
  node((-2,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em),
  edge((-2,-1), "u"),
  node((-2,0), [$C$], radius: 0.8em),
  edge((-2,0), "u"),
  edge((-2,0), "r"),
  edge((-2,-1), "r"),
  node((-2,-2), [], radius: 1em, fill: none, stroke: 0em),
  for j in range(-1, 3) {
  edge((j,0), "l")
  edge((j,-1), "l")
  node((j,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em)
  edge((j,-1), "u")
  node((j,0), [$C$], radius: 0.8em)
  edge((j,0), "u")
  node((j,-2), [$tilde(U)^dagger$], radius: 1.3em, shape: fletcher.shapes.chevron.with(dir: left, fit: 0.1), fill: blue.lighten(20%))
  edge((j,-2), "l")
  },
)
)
$
とすればよいです。よって最終的に得られる $braket(Psi, hat(O)^dagger hat(P) hat(O), Psi)$ は
以下のような図表表現で与えられます。
$
#block(
diagram(
  node-stroke: .2em,
  node-fill: green.lighten(80%),
  spacing: 1em,
  edge-stroke: .2em,
  node((-2,-6), [$C^ast$], radius: 0.8em),
  edge((-2,-6), "d"),
  edge((-2,-6), "r"),
  node((-2,-5), [$W^ast$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em),
  edge((-2,-5), "d"),
  edge((-2,-5), "r"),
  node((-2,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em),
  edge((-2,-1), "u"),
  node((-2,0), [$C$], radius: 0.8em),
  edge((-2,0), "u"),
  edge((-2,0), "r"),
  edge((-2,-1), "r"),
  node((-2,-2), [$Psi^dagger$], radius: 1em, fill: yellow),
  node((-2,-4), [$Psi$], radius: 1em, fill: yellow),
  for j in range(-1, 3) {
  edge((j,0), "l")
  edge((j,-1), "l")
  edge((j,-6), "l")
  edge((j,-5), "l")
  node((j,-6), [$C^ast$], radius: 0.8em)
  edge((j,-6), "d")
  node((j,-5), [$W^ast$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em)
  edge((j,-5), "d")
  node((j,-1), [$W$], corner-radius: 0.5em, fill: red.lighten(80%), width: 1.6em)
  edge((j,-1), "u")
  node((j,0), [$C$], radius: 0.8em)
  edge((j,0), "u")
  node((j,-4), [$tilde(U)$], radius: 1.3em, shape: fletcher.shapes.chevron.with(dir: left, fit: 0.1), fill: blue.lighten(20%))
  node((j,-3), [], radius: 1em, fill: none, stroke: 0em)
  node((j,-2), [$tilde(U)^dagger$], radius: 1.3em, shape: fletcher.shapes.chevron.with(dir: left, fit: 0.1), fill: blue.lighten(20%))
  edge((j,-4), "l")
  edge((j,-2), "l")
  },
)
)
$
表記を $U_j -> B_j^(sigma_j)$ と変更すると, 
$hat(O)hat(Psi)$ を近似するような規格化された行列積状態
$
  ket(Phi) = Psi_1^sigma_1 B_1^(sigma_1) B_2^(sigma_2) dots.c B_N^(sigma_N) ket(sigma_1 sigma_2 dots.c sigma_N)
$
が $cal(O)(chi^3 d^3)$ で得られました。そしてそのノルムは $sqrt(|braket(Phi, hat(O)Psi)|)$ です。このアルゴリズムは #link("https://tensornetwork.org/mps/algorithms/denmat_mpo_mps/")[`https://tensornetwork.org/mps/algorithms/denmat_mpo_mps/`] で提案されています。

#quote(
  block:true,
  [*余談: 量子コンピュータとテンソルネットワークの関係について*\
  量子コンピュータでは量子状態に対してユニタリ変換を作用させることで量子状態を操作し, 観測量を計算します。
  $
    U( bold(theta) ) ket(psi) 
  $
  実行するアルゴリズムは量子回路で表現します。そして量子回路は一般に以下のように記述できます。
  $
  #block(
    diagram(
      node-stroke: .1em,
      spacing: 1em,
      edge-stroke: .1em,
      for i in range(5) {
      node((0,i), [$ket(0)$], radius: 1em, stroke: 0em, fill: none)
      edge((0,i), "r,r")
      edge((4,i), "r,r")
      },
      node(enclose:((2,0), (4, 4)), [$U(bold(theta))$], corner-radius: 0.5em),
    )
  )
  $
  これはランク1の行列積状態を初期状態として用意して, $bold(theta)$ でパラメータ化されたユニタリ変換を作用させているとみなせます。実際には, 多数の量子ビット (qubit) を同時に回転させるのは難しいので, 1体や2体のユニタリ変換を組み合わせて量子状態を操作します。二準位系 (qu"bit") の場合, 1体のユニタリ変換はパウリ行列で表現できます。量子コンピュータ実機で計算を行う前に, 量子アルゴリズムの有効性を確認するために, 古典(従来型の)コンピュータでシミュレーションを行いますが, その際に $U(bold(theta))$ を行列積演算子に変換できれば, 行列積演算子の行列積状態への作用として効率的にシミュレーションできるようになります。
  ]
)

