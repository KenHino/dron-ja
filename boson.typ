#import "@preview/physica:0.9.7": ket, bra, braket, hbar
#import "@preview/fletcher:0.5.8" as fletcher: diagram, node, edge

#show quote.where(block: true): block.with(stroke: (left:2pt + gray, rest: none))

=== 調和振動子基底 <sec:ho-basis>
==== 質量荷重座標と基準振動座標と無次元化座標
次に原子核運動に視点を移します。与えられた原子核座標 ${bold(R)_A}$ に対して, 電子状態計算の結果から注目する電子状態の固有エネルギー $E({bold(R)_A})$ と波動関数 $ket(Psi_("e")({bold(R)_A}))$ が得られたとします。ボルン・オッペンハイマー近似のもとで原子核波束 $ket(Psi_("n")({bold(R)_A}, t))$ と電子波動関数 $ket(Psi_("e") (bold(R)_A))$ は分離されますから, 原子核波束は次のハミルトニアンによって駆動されます。
$
  hat(H)_("n") = hat(T)_("n") + hat(V)_("n") \
  hat(T)_("n") = - sum_(A=1)^N hbar^2/(2 M_A) nabla_A^2 \
  hat(V)_("n") = E_i ({bold(R)_A})
$
原子核運動を考えるときは, デカルト参照構造 $overline(bold(R))_A$ を引いた, ベクトル化された $3N$ 変数の*質量荷重座標 (mass-weighted coordinate)*
$
  bold(xi) = mat(delim: "[",
    sqrt(M_1) (x_1 - overline(x)_1);
    sqrt(M_1) (y_1 - overline(y)_1);
    sqrt(M_1) (z_1 - overline(z)_1);
    dots.v;
    sqrt(M_N) (x_N - overline(x)_N);
    sqrt(M_N) (y_N - overline(y)_N);
    sqrt(M_N) (z_N - overline(z)_N)
  ) in bb(R)^(3N times 1)
$
を導入すると見通しが良くなります。このとき, ハミルトニアンは以下のように書けます。
$
  hat(H)_("n") = -hbar^2/2 "d"^2/("d" bold(xi)^2) + E(bold(xi))
$
いま, 平衡点 ${overline(bold(R))_A}$ 近傍の分子構造を考え, 多次元曲面 $E(bold(xi))$ が2次までのテイラー (Taylor) 展開でよく近似できるとします。
$
  hat(H)_("n") = -hbar^2/2 "d"^2/("d" bold(xi)^2) + 1/2 bold(xi)^top bold(K) bold(xi)
  \
  K_(i j) = lr((partial^2 E)/(partial xi_i partial xi_j) |)_(bold(xi)=bold(0))
  in "Sym"_+(3N)
$ <eq:hessian-matrix>
ここで, $bold(K)$ はエネルギー曲面の核座標に関する*ヘッセ行列 (Hessian matrix)* です。#footnote([平衡点において, 一次微分係数が0であることを利用しました。])
次にヘッセ行列 $bold(K)$ を対角化するような座標回転を考えます。
$
  bold(K) = bold(P)^top bold(Omega)^2 bold(P)
  \
  bold(Omega) = "diag"[omega_1, omega_2, dots.c, omega_(3N)]
  \
  bold(q) = bold(P) bold(xi)
$
このとき, $bold(q)$ は*基準座標 (normal coordinate)* と呼ばれ, ハミルトニアンは以下のように書けます。
$
  hat(H)_("n") = sum_(i=1)^(3N) (-hbar^2/2 ("d"^2)/("d" q_i^2) + 1/2 omega_i^2 q_i^2)
$ <eq:ho-hamiltonian>
さらに, $bold(q)$ を構成する $omega_i = 0$ となるような運動自由度は分子全体の並進・回転運動に対応するため, これらを除いた $f$ 個の基準座標 $bold(q) = (q_1, q_2, dots.c, q_f)^top$ について考えます。#footnote([$f = 3N-6$ (非直線分子), $f = 3N-5$ (直線分子) が一般的です。また, 回転自由度は一般に直線座標系ではないため, 厳密には回転自由度を取り除けていません。])
さらに, 周波数とプランク定数を質量荷重基準座標 $bold(q)$ に吸収した*無次元化基準座標 (dimensionless coordinate)* $hat(Q)_i = sqrt(omega_i/hbar) q_i$ を導入すると, ハミルトニアンは以下のように書けます。
$
  hat(H)_("n") = sum_(i=1)^f (hbar omega_i)/2 (hat(P)_i^2 + hat(Q)_i^2)
$
ここで, $hat(P)_i = - i "d"/("d" Q_i)$ は $hat(Q)_i$ の共役運動量演算子です。以上が, 分子系における*調和振動子 (harmonic oscillator; HO)* のハミルトニアンの導出です。

==== 調和振動子基底と昇降演算子
*昇降演算子 (ladder operator)*
$
  hat(b)_i = 1/sqrt(2) (hat(Q)_i - i hat(P)_i),
  space
  hat(b)_i^dagger = 1/sqrt(2) (hat(Q)_i + i hat(P)_i)
$
を導入した形式もよく用いられます。#footnote([本書ではほかの第二量子化と区別するため, 調和振動子系の昇降演算子を $hat(b), hat(b)^dagger$ と表記します。])
この形式では, ハミルトニアンは以下のように書けます。
$
  hat(H)_("n") = sum_(i=1)^f hbar omega_i (hat(b)_i^dagger hat(b)_i + 1/2)
$
調和振動子の固有関数は解析的に求められ, 一次元の場合以下のように与えられます。#footnote([多次元の場合は, $H=sum_i H_i$ の形をしているため各次元の一次元調和振動子の直積で与えられます。])
$
  ket(n) = (hat(b)^dagger)^(n)/sqrt(n !) ket(0)
  = A_n H_n (Q) exp(-Q^2/2)
  \
  A_n = (pi^(-1/4)) / (sqrt(2^n n !))
  \
  H_n (Q) = (-1)^n exp(Q^2) ("d"^n)/(d Q^n) exp(-Q^2)
$ <eq:ho-analytic>
ここで, $n in bb(Z)_(>= 0)$ は振動量子数, $H_n (Q)$ はエルミート (Hermite) 多項式です。#footnote([エルミート多項式は区間 $(-infinity, infinity)$ 測度関数 $exp(-x^2)$ で定義される直交多項式です。])
テイラー展開の高次の非調和 (anharmonic) 項を取り込んだ精密な振動状態計算や, 互いに相互作用するような熱浴振動子を扱う非平衡系といった, 量子多体問題においては, 有限の $n$ で打ち切り, その基底の積の和で波動関数を展開します。例えば, $n in {0, 1, 2, 3, 4}$ のとき, 昇降演算子は具体的に以下の $5 times 5$ の行列で表されます。
$
  hat(b) = mat(delim: "[",
    0, sqrt(1), 0, 0, 0;
    0, 0, sqrt(2), 0, 0;
    0, 0, 0, sqrt(3), 0;
    0, 0, 0, 0, sqrt(4);
    0, 0, 0, 0, 0
  ),
  space
  hat(b)^dagger = mat(delim: "[",
    0, 0, 0, 0, 0;
    sqrt(1), 0, 0, 0, 0;
    0, sqrt(2), 0, 0, 0;
    0, 0, sqrt(3), 0, 0;
    0, 0, 0, sqrt(4), 0
  )
$
基準座標系 $bold(q)$ は平衡点近傍の2次近似においてはモード間結合がなく解析的に解ける最適な座標系ですが, より一般の振動計算においては必ずしも最適とは限らないことを#text([@sec:anharm-coord])で示していきます。

// ==== 多項式型非調和振動子

=== グリッド基底 <sec:dvr-basis>
#figure(
  grid(
    columns: 2,
    gutter: 6pt,
    image("figures/ho-fbr.pdf", width: 100%),
    image("figures/ho-dvr.pdf", width: 100%),
  ),
  caption: [調和振動子基底 (左) と対応する離散変数表示基底 (右) の可視化],
  placement: top,
) <fig:ho-basis>
調和振動子基底は, 振動系において基底数 $d$ をせいぜい15程度と少なくできるほか, $hat(Q)^k, hat(P)^k$ の積の和で表せる演算子との積を解析的に評価できるという利点があります。一方で, より一般の $Q$ の多項式で記述できないポテンシャルエネルギー曲面 $E (bold(Q))$ を扱う場合, 調和振動子基底よりもグリッド基底を用いた方がポテンシャル関数の積分や, ポテンシャル演算子と基底関数の積の評価を効率化できる場合があります。グリッド基底は, 有限要素法や*離散変数表示 (discrete variable representation; DVR)* @light1985lill そしてフーリエ基底 (平面波基底) に大別されます。有限要素法は, 流体シミュレーションなどでよく用いられる最も素朴な方法ですが, $f$ 次元かつ, 各構造点でエネルギーの評価に時間のかかる原子核波束計算においては, グリッド数が非常に多くなるため, 一般的ではありません。#footnote([例えば, 3次元空間に1軸あたり100点グリッドを考えると, 総数は100万点に達します。しかし3次元空間は水分子などの3原子系に過ぎません。それでも100万回の電子状態計算を解くのは骨の折れる作業です。])
そこで, より少ない基底数で済む離散変数表示がよく用いられます。

==== 有限基底表示から離散変数表示への変換
まず有限基底表示 (finite basis representation; FBR) の規格直交基底 $ {ket(phi_i)}_(i=1)^d$ と位置演算子 $hat(x)$ の表現行列 $bold(X)$ を考えます。#footnote([例えば, 調和振動子基底なら, $ket(phi_i) = ket(i-1)$, $hat(x) = hat(Q)$ と考えてよいでしょう。])
$
  X_(i j) = braket(phi_i, hat(x), phi_j)
$
ここで, エルミート行列 $X_(i j)$ を対角化するようなユニタリ行列 $bold(U)$ とその固有値 $ {x_i}_(i=1)^d$ を考えます。
$
  bold(U)^dagger bold(X) bold(U) = "diag"[x_1, x_2, dots.c, x_d]
$
新しい規格直交基底 $ {ket(chi_i)}_(i=1)^d$ を $bold(U)$ を用いて次のように定めます。
$
  ket(bold(chi)) = bold(U)^ast ket(bold(phi))
  &<=>
  ket(chi_alpha) = sum_(j=1)^d U^ast_(alpha j) ket(phi_j)
  \
  &<=>
  chi_alpha (x) = sum_(j=1)^d phi_j (x) U_(j alpha)
  (because U^ast = U^top)
$
すると, 位置演算子の $ket(bold(chi))$ に対する表現行列は対角行列となります。
$
  braket(chi_alpha, hat(x), chi_beta) =
  sum_(i j) (U^dagger)_(alpha i) braket(phi_i, hat(x), phi_j) U_(j beta)
  =x_alpha delta_(alpha beta)
$
この $ket(bold(chi))$ が離散変数表示基底です。導出から明らかなように, 離散変数表示基底が張る空間は, もとの規格直交基底が張る空間と等価です。離散変数表示基底の利点は位置 $bold(x)$ に依存するポテンシャル関数 $V(bold(x))$ の数値積分の計算量を大幅に削減できることにあります。ポテンシャル項の表現行列について考えてみましょう。
$
  braket(phi_i, V(hat(x)), phi_j) = integral_(-infinity)^infinity "d" x phi_i^ast (x) V(x) phi_j (x)
$ <eq:dvr-integral>
この積分を数値的に評価するのは力技であり, 仮に1次元で可能であっても, $f$ 次元に拡張するのは現実的ではありません。そこで, 離散変数表示基底を用いて $d$ 点のみで評価できないか考えてみましょう。すなわち, 以下のように近似します。
$
  braket(phi_i, V(hat(x)), phi_j) approx sum_(alpha=1)^d w_alpha phi_i^ast (x_alpha) V(x_alpha) phi_j (x_alpha)
$ <eq:dvr-quadrature>
さて離散変数表示基底の各グリッド点の重み $w_alpha$ はどのように定めればよいでしょうか。簡単のために, $V(x)=x^2$ を考えてみましょう。このとき, 
$
  braket(phi_i, hat(x)^2, phi_j) &=
  sum_(k=1)^d braket(phi_i, hat(x), phi_k) braket(phi_k, hat(x), phi_j)
  \
  &=
  sum_(k=1)^d X_(i k) X_(k j)
  \
  &= sum_(alpha=1)^d U_(i alpha) x_alpha^2 (U^dagger)_(alpha j)
  \
  &= sum_(alpha=1)^d U_(i alpha) V(x_alpha) (U^dagger)_(alpha j)
$ <eq:dvr-x2-example>
となります。@eq:dvr-quadrature の右辺と@eq:dvr-x2-example の最終行を比較すると, 
$
  sqrt(w_alpha) = (U^dagger)_(alpha j) / (phi_j (x_alpha))
$
となるように $w_alpha$ を定めればよいことがわかります。ただし, $w_alpha$ は有限基底表現の添字 $j$ に依らないべきです。実は, $bold(X)$ が三重対角 (tridiagonal) 行列であれば, 三項再帰関係から直交多項式を用いて $w_alpha$ は $j$ に依らないことが示せます。@dickinson1968certain #footnote([位置演算子が三重対角行列で表されないような基底では, 位置を変数変換します。例えば, Sine (Chebyshev) 離散変数表示では $z=cos(pi(x-x_0)/L) (x_0 <= x <= x_0+L)$ と変数変換します。])
例えば, 調和振動子基底に対して, $hat(Q)$ の表現行列は三重対角行列であるため, 離散変数表示基底による積分点と重みの組 $(x_alpha, w_alpha)$ がガウス型求積 (Gaussian quadrature) として一意に定まります。

==== 離散変数表示とガウス型求積の関係
ガウス型求積についてもう少し詳しく考えてみましょう。そもそもガウス型求積は, 区間 $[a, b]$ における $N$ 次多項式 $f(x)$ と重み関数 $w(x)$ の積の積分を, $d$ 点の評価で厳密に評価する方法です。
$
  integral_a^b "d" x w(x)f(x) = sum_(alpha=1)^d w_alpha f(x_alpha)
$
@eq:dvr-integral の具体例として調和振動子基底と $k$ 次多項式ポテンシャル $V_k (x)$を考えてみましょう。@eq:ho-analytic に示したように, 調和振動子基底はエルミート多項式 $H_n (x)$ とガウス関数 $exp(-x^2/2)$ の積で表されます。したがって, 離散変数表示の積分は以下のガウス型求積に対応しています。#footnote([ガウス・エルミート求積 (Gauss-Hermite quadrature) にほかならず, 離散変数表示のグリッド点はエルミート多項式の零点で与えられます。])
$
  (a, b) = (-infinity, infinity), space w(x) = exp(-x^2) A_i A_j, space f(x) = H_i (x) H_j (x) V_k (x)
$
ここで, $A_n$ は@eq:ho-analytic に示した正規化定数です。いま, $f(x)$ の次数は $N=i+j+k$ であるから, ガウス型求積の理論から, $d=(N+1)/2$ 点さえあれば, この積分を厳密に評価できます。例えば, 調和振動子の準位 $0<= i,j <= 10$ まで, かつ3次多項式で表せる非調和ポテンシャル $k=3$ を考えると, $N=23$ であり, $d=12$ 点の離散変数表示基底を用意すれば, ポテンシャルエネルギー項の表現行列を厳密に評価できます。実際のポテンシャル面は多項式でないため, 厳密に評価することはできませんが, 低次多項式で近似できるような滑らかな曲面で, 振動準位 $i,j$ が小さい状態については少ない点で精度よく評価できることが期待できます。

==== 離散変数表示基底の計算量
以上の論理から, 離散変数表示基底への位置依存ポテンシャル $V(hat(x))$ の作用は以下のように近似できます。
$
  braket(chi_alpha, V(hat(x)), chi_beta) approx V(x_alpha) delta_(alpha beta)
$
例えば, $d=10$ であれば, 10点の構造点 $ {x_i}_(i=1)^10$ におけるポテンシャルエネルギー $V(x_i)$ を計算すれば, ポテンシャルエネルギー演算子の表現行列を近似的に得られます。

またポテンシャル演算子が対角的になるため, 行列--ベクトル積の計算量は $cal(O)(d)$ で済みます。一方で, 運動量演算子の表現行列に対しては, このような恩恵はなく
$
  braket(chi_alpha, hat(p)^k, chi_beta) = sum_(i j) (U^dagger)_(alpha i) braket(phi_i, hat(p)^k, phi_j) U_(j beta)
$
を計算する必要があります。ただし, 原子核波束のハミルトニアンからも明らかなように, ポテンシャルエネルギー項は原子核の位置に依存した電子状態計算の結果から与えられる複雑な関数であるのに対して, 運動量演算子は解析的に与えられるため, 離散変数表示基底を用いることには大きな利点があります。

具体的な離散変数表示基底を#text([@tab:basis-dvr])にまとめました。フーリエ基底は指数離散変数表示 (exponential DVR) と対応する周期性をもつ等間隔グリッドであり, 例えば周期境界条件で解かれた界面上の量子波束計算や, 多球面座標 (polyspherical coordinate) を用いた分子の回転自由度を含む計算などで用いられます。フーリエ基底は, 計算複雑性 $cal(O)(d log d)$ の高速フーリエ変換により, 運動量空間においても対角的な表現に帰着できるため, 一般に$cal(O)(d^2)$ かかる行列--ベクトル積を $cal(O)(d log d)$ で評価できるという利点があります。これは $d$ が100を超えてくるときに有効です。具体的な基底に対する離散変数表示については, 例えば文献 @beck2000beck の付録Bなどが詳しいです。

#figure(
  caption: [離散変数表示 (DVR) 基底の例],
  placement: top,
  table(
    columns: (3fr, 4fr, 5fr),
    align: left,
    table.header([離散変数表示の名称], [元の基底], [ノート]),
    [調和振動子 (HO)], [調和振動子の固有関数], [振動子系で有効。],
    [放射調和振動子 (radial HO)], [奇数番目の調和振動子の固有関数], [$psi(x_0)=0$ かつ $x in [x_0, infinity)$ で有効。],
    [ルジャンドル (Legendre)], [ルジャンドル関数 $phi_(l-m+1) (theta) = (-1)^m sqrt((2l+1)/(2) (l+m)!/(l-m)!)P_l^m (cos theta)$, $m>=0$, $m<=l<=m+N-1$], [球面座標系における極角 $theta$ の自由度などで有効。],
    [Sine, チェビシェフ (Chebyshev)], [$phi_j (x) = sqrt(2/L) sin (j pi (x-x_0)/L)$, $x in [x_0, x_0+L]$], [等間隔グリッドであるが, 運動量演算子の作用の評価に $cal(O)(d^2)$ の計算量がかかる。],
    [指数 (exponential), フーリエ (Fourier)], [$phi_j (x) = sqrt(1/L) exp(2 pi "i" j (x-x_0)/L)$, $-n <= j <= n$], [平面波基底と等価。界面上の並進自由度や球面座標系の方位角 $phi$ など周期境界条件 $psi(x_0)=psi(x_0+L)$ で有効。$d$ が大きい場合は高速フーリエ変換で運動量演算子の作用を $cal(O)(d log d)$ で評価できる。],
  )
) <tab:basis-dvr>

// ==== 非直線座標系
// 読者の誰しもが一度は3次元球面座標系のラプラシアンを導出する大変さを味わったことがあるでしょう。
// - Jacobian
// - 剛体模型
// - Holstein 模型

=== 電子励起子基底 <sec:electronic-basis>

前節で導入した調和振動子基底やグリッド基底は, 複数の電子状態のポテンシャル面にも拡張できます。異なる電子状態間で原子核の運動に応じて遷移が起こる現象は*非断熱遷移 (nonadiabatic transition)* と呼ばれます。しかし, 電子状態計算の解として得られる固有状態は*断熱基底 (adiabatic basis)* と呼ばれ, 互いに直交しています。それゆえ重なり積分は一般にゼロであるにもかかわらず, 光励起された電子状態が基底状態へ再び緩和するのはなぜでしょうか？再び@eq:full-quantum-hamiltonian に戻りましょう。原子核の運動エネルギー演算子 $hat(T)_("n")$ の電子状態に対する作用はこれまで議論してきませんでしたが, 電子波動関数の形状は原子核座標に依存するのは明らかで, $hat(T)_("n")$ に含まれる微分演算子 $nabla_bold(R)$ と電子波動関数の重なり積分を考える必要があります。#footnote([簡単のため, 2次微分の寄与は無視します。])
$
  bold(d)_(alpha beta)
  := braket(Psi_alpha (bold(R)_A), nabla_(bold(R)), Psi_beta (bold(R)_A))
  in bb(C)^(3N times 1)
$
この $bold(d)_(alpha beta)$ は*微分結合 (derivative coupling)* ベクトルと呼ばれ, 断熱状態 $alpha-beta$ 間の重なりの変化率を表すベクトルで*非断熱結合 (nonadiabatic coupling; NAC)* ベクトル
$
  bold(h)_(alpha beta)
  := braket(chi_alpha (bold(R)_A), nabla_(bold(R)) hat(H)_(e) (bold(R)_A), chi_beta (bold(R)_A))
  = bold(d)_(alpha beta) (E_beta - E_alpha)
$
と結びついています。そして, 上式から明らかなように, $E_alpha = E_beta$ となるような*円錐交差 (conical intersection; CI)* 点では, 微分結合ベクトル $bold(d)_(alpha beta)$ は特異点をもちます。原子核を古典粒子として扱い, 複数のポテンシャル面を確率的に遷移させるような表面跳躍 (surface hopping) 法などでは, 断熱基底とその微分結合ベクトルを用いることで近似的に非断熱遷移を扱うことができます。非断熱動力学については, 例えば文献 @gonzalez2020lindh などが網羅的で詳しいです。

原子核運動を量子力学的に扱う場合, 断熱基底を回転させた*透熱基底 (diabatic basis)* を用いて動力学を追うのが一般的です。例えば二準位系を考えると, 断熱基底 $phi_1, phi_2$ の有効電子ハミルトニアンが
$
  H_("adiabatic") = mat(delim: "[",
    E_1, 0;
    0, E_2
  )
$
と対角的に与えられるのに対し, 透熱基底 $psi_1, psi_2$ の有効電子ハミルトニアンは
$
  H_("diabatic") = mat(delim: "[",
    V_11, V_12;
    V_21, V_22
  )
$
として, 状態間の透熱結合 $V_12 = V_21^ast != 0$ を含む非対角行列で与えられます。@fig:diabatic-adiabatic に概念図を示しました。断熱エネルギーは固有エネルギーを小さい順に並べたものであるから, 定義より交差することはありません。一方で, 透熱エネルギーは交差することがあり, 分子軌道などの描像を一貫性をもって追うことができるため, 曲線が滑らかになります。また, 交差点付近では, 透熱結合 $V_12$ が大きくなります。

#figure(
  caption: [断熱状態と透熱状態の概念図],
  placement: top,
  image("figures/diabatic_adiabatic.pdf", width: 100%),
) <fig:diabatic-adiabatic>

$V_(alpha beta) (bold(q))$ は原子核座標 $bold(q)$ に依存する関数であり, 波動関数は調和振動子基底あるいはグリッド基底 $ket(q_i)$ と透熱基底 $ket(psi)$ を組み合わせて表現できます。すなわち, $"span"{ket(q_1), ket(q_2), dots.c, ket(q_f), ket(psi)}$ におけるヒルベルト空間を考えれば, ハミルトニアンは
$
  hat(H) = -1/2 "d"^2/("d" bold(q)^2) + sum_(i j) V_(i j)(bold(q)) ket(i) bra(j)
$
のように書けます。ここで, $ket(i)bra(j)$ は透熱基底に対する演算子で二準位系ならば
$
  ket(0) bra(0) = mat(delim: "[",
    1, 0;
    0, 0
  ),
  space
  ket(0) bra(1) = mat(delim: "[",
    0, 1;
    0, 0
  ),
  space
  ket(1) bra(0) = mat(delim: "[",
    0, 0;
    1, 0
  ),
  space
  ket(1) bra(1) = mat(delim: "[",
    0, 0;
    0, 1
  )
$
のように表されます。
