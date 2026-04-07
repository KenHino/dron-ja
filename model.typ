
#import "@preview/physica:0.9.7": ket, bra, braket, hbar
#import "@preview/algorithmic:1.0.6" as algorithmic: style-algorithm, algorithm-figure
#import "@preview/fletcher:0.5.8" as fletcher: diagram, node, edge
#import "macro.typ": H1, N14, C13, F19, P31

#show quote.where(block: true): block.with(stroke: (left:2pt + gray, rest: none))

== 化学系における典型的な多体問題
さて, 多体問題を解くための基底を一通り見てきたので, その基底を用いて計算する具体的な多体模型を見ていきましょう。電子状態計算については#text([@sec:ao-to-mo])で詳しく述べたので割愛します。

// === 配置間相互作用

=== 非調和振動子

==== テイラー展開
調和振動子近似, すなわち, ポテンシャル面の2次までのテイラー展開を用いた近似においては, ポテンシャルエネルギーの質量荷重座標に対するヘッセ行列を対角化するような基準振動座標を導入することで, 多体問題が独立な調和振動子の問題に帰着させることができました。(#text([@sec:ho-basis])参照)

高周波振動を精度よく ($<10space "cm"^(-1)$) 計算したい場合や実験的に観測されている倍音や結合音が赤外吸収スペクトルを再現したい場合は*非調和 (anharmonic)* 項を取り込む必要があります。典型的な例として, 次のような3体相互作用までの4次テイラー展開によるポテンシャル項を考えます。
$
  V(bold(q)) = sum_(i=1)^f V_i (q_i) + sum_(i<j)^f V_(i j) (q_i, q_j) + sum_(i<j<k)^f V_(i j k) (q_i, q_j, q_k)
  \
  V_i (q_i) = 1/2 c_(i i) q_i^2 + 1/3! c_(i i i) q_i^3 + 1/4! c_(i i i i) q_i^4
  \
  V_(i j) (q_i, q_j) = c_(i j) q_i q_j + c_(i i j) / 2 q_i^2 q_j + c_(i j j)/2 q_i q_j^2 + c_(i i i j) / 3! q_i^3 q_j + c_(i i j j) / 4 q_i^2 q_j^2 + c_(i j j j) / 3! q_i q_j^3
  \
  V_(i j k) (q_i, q_j, q_k) = c_(i j k) q_i q_j q_k + c_(i i j k) / 2 q_i^2 q_j q_k + c_(i j j k) / 2 q_i q_j^2 q_k + c_(i j k k) / 2 q_i q_j q_k^2 
$ <eq:qff-potential>
ここで, $q_i$ は質量荷重デカルト座標を直交回転したものです。また, $c_(i j), c_(i j k), c_(i j k l)$ はポテンシャルエネルギー面を質量荷重座標に関してテイラー展開したときの係数です。
$
  c_(i j) = (partial^2 V)/(partial q_i partial q_j)
  \
  c_(i j k) = (partial^3 V)/(partial q_i partial q_j partial q_k)
  \
  c_(i j k l) = (partial^4 V)/(partial q_i partial q_j partial q_k partial q_l)
$ <eq:qff-coefficients>
例えば, 基準振動座標なら@eq:ho-hamiltonian と対応させると, $c_(i i) = omega_i^2$ となります。また, 分子構造は最安定構造にあり, 一次微分係数はどんな座標系でもゼロになるとしました。多くの電子状態計算のソフトウェアは解析的なヘッセ行列が実装していることが多いですが, 3次以上の微分係数は数値微分を複数回適用することで近似します。
$
  c_(i j k) = (partial c_(i j))/(partial q_k) approx (c_(i j)(+delta_k) - c_(i j)(-delta_k)) / (2 delta_k)
  \
  c_(i j k k) = (partial^2 c_(i j)) / (partial q_k^2) approx (c_(i j)(+delta_k) - 2 c_(i j)(0) + c_(i j)(-delta_k)) / (delta_k^2)
$
つまり, 自由度 $f$ の系では, $2f+1$ 回, ヘッセ行列を計算すれば, @eq:qff-coefficients の係数を決定できます。#footnote([もし, ヘッセ行列を解析勾配の数値微分で評価する場合には, 合計で $cal(O)(f^3)$ 回の勾配を計算する必要があります。])

==== グリッドベースのポテンシャル面 <sec:grid-pes>
テイラー展開のポテンシャル面は, 参照とする安定構造付近では良い近似となりますが, ポテンシャル面を大域的に捉えたい場合は不適切です。
#figure(
  caption: "グリッドベースのポテンシャル面の例",
  image("figures/morse_vs_harmonic.pdf", width: 60%),
)
例えば, 低周波振動エネルギー障壁が低く, 分子構造はより大きく低周波振動モードに沿って変化しやすいです。さらに, プロトン移動などはトンネル効果の影響を受けやすく, 平衡点からより遠方の情報を必要とします。また, 化学反応など非平衡過程を捉える場合にも大域的なポテンシャル面が必要となります。

大域的なポテンシャル面の構築の最大のボトルネックは計算量です。これまで運動自由度に対して指数関数的に大きさが増大する多体波動関数を見てきましたが, グリッドベースの原子核波束計算においては, これに加えて二つの次元の呪いに苦しみます。

1. グリッド点の数, すなわち, ポテンシャル面を構築するために必要な電子状態計算の回数が指数関数的に増大します。
2. ハミルトニアンが密行列となり指数関数的なメモリ使用量を必要します。またこれに伴い, 行列--ベクトル積 $hat(H) ket(psi)$ の計算量も指数関数的に増大します。

この二つの問題を同時に解決する必要があります。$n$ モード表現 ($n$ mode representation; $n$-MR)#footnote([別名, 高次元模型表現 (high-dimensional model representation; HDMR) とも呼ばれます。]) は, この二つの問題を同時に解決するための手法です。@li2001rabitz
例えば, 3モード表現では, ポテンシャル面を以下のように近似します。
$
  V(q_1, q_2, dots, q_f) approx sum_(i=1)^f V_i (q_i) + sum_(i<j)^f V_(i j) (q_i, q_j) + sum_(i<j<k)^f V_(i j k) (q_i, q_j, q_k) 
$ <eq:n-mode-potential>
実は, 非調和テイラーポテンシャル@eq:qff-potential もこの $n=3$ の場合の一つです。ただし, ここではテイラー展開は使いません。まず, 行列--ベクトル積の計算量について考えてみます。もし, 波動関数の基底関数として離散変数表示基底 (@sec:dvr-basis 参照) を用いる場合, 3体ポテンシャル演算子の作用は以下のように評価できます。
$
  V_(i j k) ket(sigma_1 sigma_j dots.c sigma_f) approx 
  V_(i j k) (x_(sigma_i), x_(sigma_j), x_(sigma_k)) ket(sigma_1 sigma_2 dots.c sigma_f)
  =: V_(sigma_i sigma_j sigma_k) ket(sigma_1 sigma_2 dots.c sigma_f)
$ <eq:grid-tensor-operator>
ここで, $x_(sigma_i)$ は自由度 $i$ の離散変数表示基底の添字 $sigma_i$ に対応するグリッド点です。よってこのベクトル行列積は $cal(O)(d^3)$ の計算量で評価できます。したがって, 離散変数表示に対して $n$ モード表現のすべての項を考慮する場合, $hat(V)ket(psi)$ の計算量は $cal(O)(binom(f, n) d^n)$ となり, 多項式時間で評価できます。

では@eq:n-mode-potential の右辺を構成する高々 $n$ 体関数をどのように用意するとよいでしょうか。まず考えられるのは, 適当な分布からサンプリングされた構造点とエネルギーの組 $(bold(q), E(bold(q)))$ を用意しておき, これらを $sum_(i<j<k) overline(V)_(i j k) (q_i, q_j, q_k)$ の形式で表される関数でフィッティングすることです。@manzhos2006carrington-2 #footnote([この方法は特にランダムサンプリング高次元模型表現 (random sampling high-dimensional model representation; RS-HDMR) と呼ばれます。])
そして, より一般的なのは, 
$
  V_i (q_i) + V_(j) (q_j) + V_(k) (q_k) + V_(i j) (q_i, q_j) + V_(i k) (q_i, q_k) + V_(j k) (q_j, q_k) + V_(i j k) (q_i, q_j, q_k)
  \
  = V(0, dots, 0, q_i, 0, dots, 0, q_j, 0, dots, 0, q_k, 0, dots, 0)
$ <eq:cut-hdmr>
を満たすように, $i,j,k$ 以外の自由度を参照構造で固定して評価するものです。#footnote([この方法は特に切断高次元模型表現 (cut high-dimensional model representation; cut-HDMR) と呼ばれます。])
ここで $n$ 体項は包除原理に基づいて決定されます。(#text([@fig:inclusion-exclusion])参照)
まずはじめに, 参照構造のエネルギーが0つまり, $V(bold(0))=0$ となるようにシフトしておきます。つぎに, 参照構造における一次元の断面を 
$
  V(0, dots, 0, q_i, 0, dots, 0) =: V_i (q_i)
$ 
として定義します。2次元の断面も $V_(i j) (q_i, q_j)$ も $V(0, dots, 0, q_i, 0, dots, 0, q_j, 0, dots, 0)$ として定義したいところですが, こうすると, $V_i (q_i)$ と $V_j (q_j)$ の寄与も含んでしまいます。したがって, 包除原理を考えて, 
$
V_(i j) (q_i, q_j) = V(0, dots, 0, q_i, 0, dots, 0, q_j, 0, dots, 0) - V_i (q_i) - V_j (q_j)
$ 
として定義します。3次元の断面 $V_(i j k) (q_i, q_j, q_k)$ も同様に, 
$
V_(i j k) (q_i, q_j, q_k) = V(0, dots, 0, q_i, 0, dots, 0, q_j, 0, dots, 0, q_k, 0, dots, 0) \
- V_i (q_i) - V_j (q_j) - V_k (q_k) + V_(i j) (q_i, q_j) + V_(i k) (q_i, q_k) + V_(j k) (q_j, q_k)
$ 
として定義します。このようにして, $n$ 体項を包除原理に基づいて再帰的に決定することができます。

#figure(
  caption: "包除原理",
  image("figures/inclusion_exclusion_3sets_wide.pdf", width: 60%),
) <fig:inclusion-exclusion>

次に, $n$ モード表現のグリッド表示について考えてみます。@eq:n-mode-potential の左辺をすべての離散変数表示グリッド点について評価するには $d^f$ 回の電子状態計算が必要で自由度に対して指数関数的に増大します。一方で右辺について眺めてみると, 一体項は $f d$ 回の電子状態計算で評価できます。二体項は $binom(f, 2) d^2$ 回の電子状態計算で評価できます。三体項は $binom(f, 3) d^3$ 回の電子状態計算で評価できます。したがって, $n$ モード表現のグリッド表示については, $binom(f, n) d^n$ 回の電子状態計算で評価できます。#footnote([正確には, $n$ 体項が $m (m < n)$ 体項と共通するグリッド点をもつ場合は, その点は評価を省略できます。例えば調和振動子の離散変数表示基底を使った場合, $d$ が奇数ならば必ず原点を含むため, $1 + f (d-1) + binom(f, 2) (d-1)^2 + binom(f, 3) (d-1)^3 + dots + binom(f, n) (d-1)^n$ 回の電子状態計算で評価できます。また基準振動座標のように対称性を有する座標系の場合は, モードによっては対称性を活用して計算回数を減らすこともできます。])

=== 系-熱浴模型 <sec:system-bath-model>
本節では, 系-熱浴模型を考えます。ここでいう系とは電子励起準位など最も興味のある量子準位を指し, 熱浴とは分子内や分子間の振動を指すことにします。まず, どのようにして, #text([@sec:electronic-basis])で考えた断熱基底 $ket(phi_i)$ と断熱エネルギー $E_i$ から透熱基底 $ket(psi_i)$ と透熱ポテンシャルおよび透熱結合 $V_(i j)$ を求めればよいかを考えます。この操作は*透熱化 (diabatisation)* と呼ばれ, 断熱基底 $ket(phi_i)$ と透熱基底 $ket(psi_i)$ を結ぶユニタリ変換
$
  ket(bold(psi)) = bold(S) (bold(Q)) ket(bold(phi))
$
をどのように求めるかが問題となります。結論から言うと, $bold(S) (bold(Q))$ の決め方に正解はなく, さまざまな方法が提案されています。一つめは, 微分結合ベクトル $bold(d)_(i j)$ を最小化するような $bold(S) (bold(Q))$ を求める方法です。この方法は, 伝搬透熱化 (propagation diabatisation) と呼ばれ, 微分結合ベクトルを直接計算できる場合に有効です。$bold(S)(bold(Q))$ は非断熱結合が0になるような参照構造 $bold(Q)_0$ で $bold(S)(bold(Q)_0)=bold(I)$ として定めたあと, 以下の微分方程式を $bold(Q)$ に沿って積分することで求められます。
$
  nabla_(bold(Q)) bold(S) (bold(Q)) = - bold(d) (bold(Q)) bold(S) (bold(Q))
  \
  therefore
  bold(S) (bold(Q)+Delta bold(Q)) = exp(- integral_(bold(Q))^(bold(Q) + Delta bold(Q)) "d" bold(Q) prime bold(d) (bold(Q) prime)) bold(S) (bold(Q))
$
参照構造の選び方や, 積分路の取り方に依存するため, 厳密な意味で一意には定まりません。また大域的に位相を揃える必要がある点も注意が必要です。導出や具体的な実装までは文献 @baer1975baer @esry2003sadeghpour @christopoulou2021worth が参考になります。

二つめは, 透熱基底の分子軌道の描像が $bold(Q)$ に対して, 一貫するように $bold(S) (bold(Q))$ を求める方法です。例えば, 遷移双極子モーメントなどに基づいて $bold(S) (bold(Q))$ を求める方法があります。@hoyer2014truhlar

また, 三つ目は, 透熱基底のポテンシャルエネルギー曲面ができるだけ滑らかになるように $bold(S) (bold(Q))$ を求める方法です。断熱ポテンシャル面はエネルギー固有値であるという情報でしかないため, 例えばエネルギー面が交差するような場合, 急激に傾きが変化することがあります。そこでニューラルネットワークが関数を滑らかに内挿するという性質を利用して, 透熱ポテンシャル面を構築する方法もあります。@williams2018eisfeld
他にも透熱化については述べられないほどの先人たちのアイディアがあります。詳しくはレビュー論文 @shu2022truhlar などを参照されたいです。

==== 線形振電結合模型 <sec:lvc>

電子状態と振動状態の相互作用である*振電 (vibronic) 相互作用*を組み込むもっとも単純な模型である, *線形振電結合 (linear vibronic coupling; LVC)* 模型は透熱結合を核座標 $Q_i$ の一次式で近似します。#footnote([vibronic は「振動子 (vibrational)」と「電子 (electronic)」を合成した造語です。]) 
$
  V_(alpha alpha) (bold(Q)) = E_alpha + sum_(i=1)^f (kappa_(alpha)^(i) Q_i + (hbar omega_i) / 2 Q_i^2)
  \
  V_(alpha beta) (bold(Q)) =
  J_(alpha beta) +
  sum_(i=1)^f lambda_(alpha beta)^(i) Q_i
$
$J_(alpha beta)$ は透熱ハミルトニアンの非対角成分の定数項, $lambda_(alpha beta)^(i)$ は $Q_i$ に対する一次の微分係数に対応します。ただし, #text([@fig:diabatic-adiabatic])に示したように核波束が到達しうる領域にポテンシャル面の交差点がある場合など, $V_(1 2)$ を1次式で近似できない場合も多いです。その場合は先述したように透熱化によって $V_(alpha beta) (bold(Q))$ を記述すべきです。$kappa_(alpha)^(i)$ は*変位調和振動子 (displaced harmonic oscillator; DHO)* のパラメータとしても解釈できます。平方完成することにより
$
  kappa_(alpha)^(i) Q_i + (hbar omega_i) / 2 Q_i^2
  &= (hbar omega_i) / 2 (Q_i + kappa_(alpha)^(i) / (hbar omega_i))^2 - (kappa_(alpha)^(i))^2 / (2 hbar omega_i)\
  &= (hbar omega_i) / 2 {(Q_i - sqrt(2)g_(alpha)^(i))^2 - 2(g_(alpha)^(i))^2}
$ <eq:dho-displaced>
となります。これは調和振動子を $sqrt(2) g_(alpha)^(i) = -kappa_(alpha)^(i)/(hbar omega_i)$ だけ平行移動したものと解釈できます。次のような状況を考えましょう。#footnote([この文脈でのみ無次元座標を $g_i = sqrt(omega_i/(2 hbar)) q_i$ とする流儀を採用します。])
1. ある参照構造 (例えば電子基底状態の最安定構造) における振動状態の角周波数 $omega_i$ と基準振動座標 $Q_i$ が得られました。
2. ある電子状態 $alpha$ を構造最適化して得られた座標を基準振動座標系 $Q_i$ で表現すると, 参照構造に対してどのくらい平行移動したかを表すパラメータ $g_(alpha)^(i)$ が得られました。
状態 $alpha$ と 参照構造の間の無次元化相対変位の二乗和
$
sum_(i=1)^f (g_(alpha)^i)^2
$
は*ファン・リース (Huang-Rhys) 因子*と呼ばれます。*再配向 (reorganisation) エネルギー* $lambda_(alpha)$ あるいは, *ストークス (Stokes) シフト* $S_(alpha)$ は, ファン・リース因子の二乗和を用いて以下のように表されます。
$
  S_(alpha) = 2 lambda_(alpha) = 2hbar sum_(i=1)^f omega_i (g_(alpha)^(i))^2
$ <eq:stokes-shift>
これは, 参照構造から$sqrt(2) g_(alpha)^(i)$ だけ変位させると, 励起状態の調和振動子は $hbar omega_i (g_(alpha)^(i))^2$ だけエネルギーが上昇し, 基底状態の調和振動子は $hbar omega_i (g_(alpha)^(i))^2$ だけエネルギーが下降することに由来します。

#figure(
  caption: [変位調和振動子],
  placement: top,
  image("figures/dho.pdf", width: 60%),
)

==== ファン・リース因子の分布としてのスペクトル密度
以上の議論は気相中の単分子についての議論でしたが, 溶媒, 結晶あるいは多数の分子内振動を含む比較的大きな系にも通じます。もし, 多数の振動モードが電子遷移と結合している場合, 振動周波数の分布は連続的なものとみなせます。そのような場合には, *スペクトル密度 (spectral density)* を導入すると都合がよいです。スペクトル密度 $J_(alpha)(omega)$ は, 振動周波数 $omega$ における振動子の密度を表し, 以下のように離散化できます。
$
  J_(alpha)(omega) = sum_(i=1)^f (g_(alpha)^(i))^2  delta(omega - omega_i)
$ <eq:sd-HR>
さらに, スペクトル密度を周波数に対して積分すると, 再配向エネルギーが得られます。
$
  lambda_(alpha) = hbar integral_(0)^(infinity) "d" omega  omega J_(alpha)(omega)
$
この式は@eq:stokes-shift に示した再配向エネルギーの定義と一致します。
$J(omega)$ については模型がいくつか提案されており, 例えば, デバイ (Debye) スペクトル密度は
$
  omega J_(alpha)(omega) = (2 lambda_(alpha)) / (pi hbar) (omega_c) / (omega^2 + omega_c^2)
$ <eq:sd-Debye>
となります。ここで, $omega_c$ は特徴周波数 (characteristic frequency) です。#footnote([$arctan$ の積分に帰着させることで $lambda_(alpha)$ が取り出せることを確認できます。])
スペクトル密度と変位調和振動子, 溶媒緩和との関係などは参考文献 @may2023kuhn の3,6,7章を参照されたいです。

==== 熱浴相関関数としてのスペクトル密度
系-熱浴結合演算子が線形
$
  hat(B) = 1 / hbar sum_i kappa_i Q_i = sum_i kappa_i /sqrt(2) (hat(a)_i + hat(a)_i^dagger)
$
で与えられるとき, この演算子の相関関数を考えます。 ここで $hat(B)$ の単位が角周波数 $omega_i$ と一致するように $hbar$ で割ってあります。ハイゼンベルク描像では, 
$
  i hbar ("d" hat(a)_i) / ("d" t)
  = [hat(a)_i, hat(H)]
  = [hat(a)_i, sum_i hbar omega_i (hat(a)_i^dagger hat(a)_i + 1/2)]
  = hbar omega_i hat(a)
  quad (because [hat(a)_i, hat(a)_j^dagger] = delta_(i j))
  \
  therefore
  hat(a)_i (t) = exp(-i omega_i t) hat(a)_i (0)
$
となります。同様に, $hat(a)_i^dagger (t) = exp(i omega_i t) hat(a)_i^dagger (0)$ となります。これらを用いて, $hat(B)(t)$ の相関関数を計算すると, 
$
  C_B (t) = chevron.l hat(B)(t) hat(B)(0) chevron.r = sum_(i=1)^f kappa_i^2 / (2 hbar^2) [(n_i+1) e^(-i omega_i t) + n_i e^(i omega_i t)]
$
となります。ここで $n_i$ はボーズ・アインシュタイン (Bose-Einstein) 分布であり, 次のように表されます。
$
  n_i = 1 / (exp(beta hbar omega_i) - 1) (=chevron.l hat(a)_i^dagger (0) hat(a)_i (0) chevron.r)
$
デルタ関数のフーリエ変換表示
$
delta(omega) = (1)/(2 pi) integral_(-infinity)^(infinity) "d" t e^(i omega t)
$
に注意して, 相関関数 $C_B(t)$ を逆フーリエ変換すると, 次式を得ます。
$
  cal(F)^(-1)[C_B (t)] = sum_(i=1)^f kappa_i^2 / (2 hbar^2) [(n_i+1) delta(omega - omega_i) + n_i delta(omega + omega_i)]
$
ゼロ温度 $(beta -> infinity)$ では $n_i = 0$ となり, 次式を得ます。
$
  cal(F)^(-1)[C_B (t)] = sum_(i=1)^f kappa_i^2 / (2 hbar^2) delta(omega - omega_i) = sum_(i=1)^f omega^2 g_i^2 delta(omega - omega_i)
$
これは@eq:sd-HR のスペクトル密度を $omega^2$ 倍したものに一致します。流儀によっては, こちらをスペクトル密度と呼ぶこともあります。特に, 相関関数が以下のような指数減衰するような系を考えてみます。
$
  C_B (t) = (2lambda) / (hbar) exp(-omega_c |t|)
$
この相関関数は実偶関数であるから, 逆フーリエ変換すると, 
$
  cal(F)^(-1)[C_B (t)] = (2 lambda) / (pi hbar) integral_0^(infinity) "d" t exp(-omega_c t) cos(omega t) = (2 lambda) / (pi hbar) (omega_c) / (omega_c^2 + omega^2)
$
となり, @eq:sd-Debye のスペクトル密度に一致します。なお, 文献によっては, スペクトル密度をエネルギーの次元をもつ量として, 
$
  tilde(J)_("Debye") (xi) = (2 lambda xi xi_c) / (xi_c^2 + xi^2)
$
と表すこともあります。この場合, 離散化した式は
$
  tilde(J)(xi) = pi / 2 sum_(i=1)^f kappa_i^2 delta(xi - xi_i)
$ <eq:sd-energy-unit-discrete>
に対応し, @eq:sd-Debye のスペクトル密度 $J(omega)$ と比較して
$
  xi = hbar omega
  \
  tilde(J)(xi) = pi xi omega J(omega)
  \
  lambda = integral_0^(infinity) "d" xi (tilde(J)(xi)) / (pi xi) = hbar integral_0^(infinity) "d" omega omega J(omega)
$ <eq:sd-between-units>
の関係があることを注意します。

==== 連続スペクトル密度関数から再び線形振電結合模型へ

#figure(
  caption: [デバイスペクトル密度 (エネルギースケール) の離散化],
  placement: top,
  image("figures/debye_discretised.pdf", width: 80%),
)

連続スペクトル密度関数 $J(omega)$ によって定義される調和振動子熱浴をもつ量子多体系を考えます。系–熱浴ハミルトニアンは次のように与えられます。
$
  hat(H) = hat(H)_("sys") + hat(H)_("bath") + hat(H)_("sys-bath")
  \
  hat(H)_("bath") = integral_0^(x_max) "d"x g(x) hat(a)_(x)^dagger hat(a)_(x)
  \
  hat(H)_("sys-bath") = hat(A) integral_0^(x_max) "d"x h(x) ( hat(a)_(x) + hat(a)_(x)^dagger )
$

ここで $hat(A)$ は系の演算子（例：$hat(A)=ket(i)bra(i)$）, $x$ は連続変数の添字で特に物理的な意味はない無次元量です。$g(x)$ と $h(x)$ の意味を考えてみます。どちらもエネルギーの次元をもつ量であることは明らかです。さらに, $g(x)$ は積分変数を離散化すると,  $xi=hbar omega$ に対応するはずです。さらに, $h(x)$ も同様に, $kappa / sqrt(2)$ に対応するはずです。$x$ に物理的な意味はないので, 簡単のために, 
$
  x: 0 -> 1
  \
  Delta x = 1 / N
  \
  x_i = i Delta x
$
として離散化してみよう。このとき, 
$
  g(x) = xi_max x / (Delta x)
$
とおくと, 
$
  integral_0^1 "d" x g(x)
   = sum_(i=1)^(N) g(x_i) Delta x = xi_max sum_(i=1)^(N) i Delta x
$ <eq:ham-bath-discrete>
$
  integral_0^1 "d" x h(x)  sqrt(2) = sum_(i=1)^(N) h(x_i) sqrt(2) Delta x
$
となります。@eq:ham-bath-discrete はエネルギー周波数 $xi_max$ までの調和振動子に離散化したことに対応します。そして, $i$ 番目の調和振動子のエネルギー周波数は $xi_i = xi_max i / N$ となります。また, 系-熱浴結合を表す $kappa$ の離散化は, 
$
  kappa_i = h(x_i) sqrt(2) Delta x
$
となると都合がよいです。いま, スペクトル密度 $tilde(J)(xi)$ が連続関数として与えられてそれを離散化することを考えます。
@eq:sd-energy-unit-discrete のスペクトル密度を離散化を参照すれば, 
$
kappa_i = sqrt(2/pi tilde(J)(xi_i)) C_lambda
$
になると都合がよいです。したがって, 
$
  h(x_i) = sqrt((tilde(J)(xi_i)) /pi) C_lambda / (Delta x)
$
のような関係があるはずです。ここで $C_lambda$ は再配向エネルギー $lambda$ (例えば, 電子励起によって溶媒や分子配置が変化することで安定化されるエネルギー) を保存するために導入した比例定数です。連続スペクトル密度を離散化したときに, 再配向エネルギーが保存することを要請します。
$xi_i / 2 Q^2$ の調和振動子を $Q=kappa_i / xi_i$ だけ変位させるエネルギーが再配向エネルギー $lambda$ になるので, 
$
  lambda = sum_(i=1)^(N) kappa_i^2 / (2 xi_i) = sum_(i=1)^(N) 1/pi (tilde(J)(xi_i)) / xi_i C_lambda^2
  \
  therefore
  C_lambda = sqrt(lambda / (sum_(i=1)^(N) 1/pi (tilde(J)(xi_i)) / xi_i))
  \
  therefore
  kappa_i = sqrt(2lambda (tilde(J)(xi_i)) / (sum_(i=1)^(N) (tilde(J)(xi_i)) / xi_i))
$
のようにとれば, 再配向エネルギーが保存するように離散化され
$
  hat(H)_("bath") = sum_(i=1)^(N) xi_i (P_i^2 + Q_i^2)
  \
  hat(H)_("sys-bath") = hat(A) sum_(i=1)^(N) kappa_i Q_i
$
の線形振電相互作用の形に帰着できます。ただし, $xi_i = hbar omega_i$ であり, ゼロ点エネルギー (定数項) を補正しました。

==== 鎖マッピングについて <sec:chain-mapping>
線形振電結合模型は熱浴モード間の結合はありませんが, 系と熱浴モードはすべて結合しています。とある変数変換をかけることで, この模型は隣接相互作用形式のハミルトニアンに変換できます。
$
  H_"sys-bath" + H_"bath" 
  = hat(A) c_0 (b_0^dagger + b_0) + sum_(n=1)^N (omega_n b_n^dagger b_n + t_n b^(dagger)_(n+1)b_n + t_n b_n b^(dagger)_(n+1))
$ <eq:chain-mapping>
この変形は鎖マッピング (chain mapping) と呼ばれます。例えばランチョス法を使った方法 
@wolf2014schollwock @devega2015wolf @ren2018kin-licchan や直交多項式を使った方法 @chin2010plenio がありますが, 本質は直交多項式の漸化式の性質やランチョス法のヘッセンベルグ行列が三重対角行列になる性質を利用しています。鎖マッピングは振動モードの解釈性を失ってしまいますが, ハミルトニアンの相互作用が局所的なものになるためテンソルネットワークのスケーラビリティを上げられる可能性があります。#footnote([ただし文献 @ren2018kin-licchan では比較した結果あまり効果がなかったという結論もあります。])

==== 複数の系からなるハミルトニアン
さらに系が $N$ 個の二準位系からなる場合を考えてみよう。(例: $N$ 個の励起子) $alpha_n in {1, 2} space (n=1, dots.c, N)$ とし, $i$ 番目の二準位系と結合している振動子の数を $f_i$ とすれば, 全体のハミルトニアンは
$
  \
  hat(H) = sum_(n=1)^N hat(H)_(n) + sum_(n!=m) hat(H)_(n, m)
  \
  hat(H)_(n, m) = sum_(alpha_n in {1, 2}) sum_(alpha_m in {1, 2}) J_(alpha_n alpha_m) c_(alpha_n)^dagger c_(alpha_m)
  \
  hat(H)_(n) = hat(H)_("sys"-n) + hat(H)_("bath"-n) + hat(H)_("sys-bath"-n)
  \
  hat(H)_("sys"-n) = sum_(alpha_n in {1, 2}) E_(alpha_n) c_(alpha_n)^dagger c_(alpha_n) + sum_(alpha_n != alpha_n^prime) J_(alpha_n alpha_n^prime) c_(alpha_n)^dagger c_(alpha_n^prime)
  \
  hat(H)_("bath"-n) = sum_(alpha_n in {1, 2}) c_(alpha_n)^dagger c_(alpha_n)
  sum_(i=1)^(f_n) hbar omega_(alpha_n)^(i)  (hat(b)_(alpha_n,i)^dagger hat(b)_(alpha_n,i) + 1/2)
  \
  hat(H)_("sys-bath"-n) = sum_(alpha_n in {1, 2}) c_(alpha_n)^dagger c_(alpha_n) 
  sum_(i=1)^(f_n) kappa_(alpha_n)^(i) / sqrt(2) (hat(b)_(alpha_n, i)^dagger + hat(b)_(alpha_n, i))
$
となりヒルベルト空間は $N$ 個の電子状態 ($2^N$ 次元) と $f_1 + dots.c + f_N$ 個の振動子 ($d^(N times f)$ 次元) の直積空間となり巨大な量子多体系を構成します。(#text([@sec:lh2-dynamics])で説明します。)


=== ラジカル対模型 <sec:radical-pair-model>
ラジカル対とは異なる分子に局在化した二つの不対電子スピンと, それらを囲む数十個の原子核スピンからなる系のことを指し, 電子スピンを系, 原子核スピンをスピン熱浴とみなして扱われます。電子スピンの緩和スケールはナノ ($10^(-9)$) 秒からマイクロ秒 ($10^(-6)$ 秒) 程度であり, 分子振動や電子励起子の運動スケールはフェムト秒 ($10^(-15)$ 秒) からピコ秒 ($10^(-12)$ 秒) 程度で, 電子スピンの方が圧倒的に遅いです。したがって, 電子スピンの動力学を考えるときは, 原子核運動や電子励起子の量子力学的な振る舞いを積分によって周辺化したマルコフ近似で扱うことが多いです。#footnote([
もちろん, 高磁場環境下など電子スピンの反転にかかるエネルギースケールが低周波分子振動のエネルギースケールと近い場合は, 両者を同時に量子力学的に扱うスピン-ボソン模型 (spin-boson model) などを用いることで, スピン格子緩和を正確に考慮することができます。
])
一般的に分子の基底状態は閉殻, すなわち偶数個の電子が2個ずつ分子軌道に占有されています。そこに光を照射させると, 片方の電子は励起されます。さらに, 周囲に電子供与分子があれば, 電子が分子間を移動することで, 二つの分子に一つずつ局在化します。二つの電子は
$
  "span"{ket(arrow.t arrow.t), ket(arrow.t arrow.b), ket(arrow.b arrow.t), ket(arrow.b arrow.b)}
$
の四つの状態を張ります。二つの電子は $hat(S)_1 dot hat(S)_2$ の固有状態となるように回転させると便利です。
$
  ket(S) = ket(S=0", " M_S=0) = 1/sqrt(2) (ket(arrow.t arrow.t) - ket(arrow.b arrow.b))
  \
  ket(T_+) = ket(S=1", " M_S=1) = ket(arrow.t arrow.t)
  \
  ket(T_0) = ket(S=1", " M_S=0) = 1/sqrt(2) (ket(arrow.t arrow.b) + ket(arrow.b arrow.t))
  \
  ket(T_-) = ket(S=1", " M_S=-1) = ket(arrow.b arrow.b)
$
のような基底を用いて表現する方が一般的です。

*交換相互作用 (exchange interaction)* は次式で与えられます。
$
  hat(H)_("J") = -2J hat(S)_1 dot hat(S)_2
$
ここで, $J$ は交換積分に対応しており, 一重項状態と三重項状態のエネルギー差は $2J$ になります。

*双極子相互作用 (dipolar interaction)* は*点-双極子近似 (point-dipole approximation)* を用いて次式で与えられます。
$
  hat(H)_("D") = hat(bold(S))^top_1 dot.c bold(D) dot.c hat(bold(S))_2
  \
  bold(D) = mu_0/(4pi) (gamma_"e" hbar)^2/ r^3 (bb(1) - 3 hat(bold(r))^top hat(bold(r)))
$ <eq:point-dipole-approximation>
ここで, $mu_0$ は真空の透磁率, $hat(bold(r))$ は二つの電子スピンの相対ベクトルの単位ベクトルです。点-双極子近似では, 双極子相互作用が電子の距離の3乗に反比例するほか, 相対的な位置による異方的 (anisotropic) な相互作用を産み出します。$bb(1)-3 hat(bold(r))^top hat(bold(r))$ の固有値は常に $1, 1, -2$ であるため, 双極子相互作用はスカラー $D$ を用いて
$
  bold(D) = mat(delim: "[",
    -(2D)/3, 0, 0;
    0, -(2D)/3, 0;
    0, 0, (4D)/3
  )\
  D = -(3mu_0)/(8pi) (gamma_"e" hbar)^2/ r^3 < 0
$
のように表すこともあります。このとき, 三重項状態の縮退が解け, $ket(T_plus)$, $ket(T_-)$ は $ket(T_0)$ よりもエネルギーが $2|D|$ だけ高くなります。交換相互作用と双極子相互作用を合わせて電子スピン間の結合テンソル
$
bold(C) = bold(D) - 2J bb(1)
$
と表すことができます。

電子スピン共鳴分光実験では, 磁場の強さを掃引することで, 電子スピンのエネルギー準位の変化を観測します。このとき, ゼーマン相互作用によってリフトされることで異なるエネルギー準位が交差するような磁場を与えると, 蛍光収率が大幅に変化することがあります。この現象を*磁場効果 (magnetic field effect; MFE)* と呼びます。#text([@fig:radical-pair-energy-level])にラジカル対のエネルギー準位図を示しました。電子スピン共鳴の文脈ではエネルギーをmT単位で表すことが多いです。これは本来磁場の強さの単位ですが, 磁場が電子に与えるゼーマン相互作用によりエネルギーへ換算されます。したがって, $J$ や $bold(D)$ のエネルギー量をmT単位で表すときは, 磁気回転比とプランク定数の積 $gamma_"e" hbar$ で割ることで換算できます。特に $hbar=1$ として省略されることも多いので注意が必要です。

#figure(
  caption: [ラジカル対のエネルギー準位図],
  placement: top,
  image("figures/rp.pdf", width: 50%),
) <fig:radical-pair-energy-level>


一般にスピン多重度の異なる電子準位間で遷移が起きるためには, 原子核スピンとの相互作用が必要です。#footnote(
  [他にも, 電子のスピン軌道結合 (spin-orbit coupling) や $g$ 因子の相違などによって, 異なるスピン多重度間の遷移が誘発されますが, ラジカル対を構成するような有機分子の場合, 原子核スピンの寄与が支配的です。]
)
ラジカル対問題の文脈では*超微細相互作用 (hyperfine interaction)* は特に原子核スピンと電子スピンの相互作用を表し, 次式で与えられます。
$
  hat(H)_("A") = hat(bold(S))^top dot.c bold(A) dot.c hat(bold(I))
$
ここで, $A in bb(R)^(3 times 3)$ は超微細結合定数です。

これらの相互作用をふまえて, ラジカル対のハミルトニアンは次式で与えられます。
#let rp_ham = $
  hat(H)_"tot" = H_("Z") + H_("J") + H_("D") + H_("A") \
  H_("Z") = - bold(B)^top (gamma_"e" sum_(i=1)^2 hat(bold(S))_i + sum_(i=1)^2 sum_(j=1)^(N_i) gamma_("n")^(i,j) hat(bold(I))_(i,j))
  \
  H_("J") = -2J hat(bold(S))^top_1 dot.c hat(bold(S))_2
  \
  H_("D") = hat(bold(S))^top_1 dot.c bold(D) dot.c hat(bold(S))_2
  \
  H_("A") = sum_(i=1)^2 sum_(j=1)^(N_i) hat(bold(S))_i dot.c bold(A)_(i,j) dot.c hat(bold(I))_(i,j)
$ 
#rp_ham <eq:radical-pair-hamiltonian>
原子核スピンの磁気回転比は電子スピンのそれよりも1000倍程度小さいですから, 原子核スピン間の超微細相互作用は通常無視されます。さらに, $I>1$ の原子核スピンの四極子相互作用も通常無視されます。また, ゼーマン相互作用の $g$ 因子も本来は異方性をもちますが, 低磁場領域では $bold(A), bold(D)$ の異方性と比較して小さいため, 等方的 (isotropic) な磁気回転比として扱うことが多いです。

スピン選択的な緩和を考えるときは, *ハバーコーン (Haberkorn) 模型*を考えます。@haberkorn1976haberkorn ハバーコーン模型は次の歪エルミート演算子で与えられます。
$
  hat(H)_("K") = -(i hbar)/2 (k_S hat(P)_S - k_T hat(P)_T)
$ <eq:haberkorn-hamiltonian>
ここで, $k_S, k_T$ はスピン選択的な緩和率です。時間依存シュレディンガー方程式
$
  i hbar partial / (partial t) psi = hat(H)_"K" psi
$
の両辺を $i hbar$ で割ると, 
$
  partial / (partial t) psi = -1/2 (k_S hat(P)_S - k_T hat(P)_T) psi
$
となります。この方程式を解くと, 
$
  |psi(t)|^2 = exp(-(k_S + k_T) t) |psi(0)|^2
$
となることから, $k_S$ と $k_T$ が速度定数と対応していることが確認できます。そして特に, $k=k_S=k_T$ のときは, $hat(H)_"K" prop hat(bb(1))$ となり, ハミルトニアンと可換になるので, 計算結果に $exp(-k t)$ という因子を乗じているのと等価です。
