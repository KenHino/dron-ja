#import "macro.typ": substack
#import "@preview/fletcher:0.5.8" as fletcher: diagram, node, edge
#import "@preview/physica:0.9.7": ket, bra, braket, hbar
#import "macro.typ": H1, N14, C13, F19, P31

#show quote.where(block: true): block.with(stroke: (left:2pt + gray, rest: none))

#figure(
  image("figures/quantum-birds.pdf", width: 80%),
)
本節の内容は参考論文#text([@hino2025antill])に基づいています。原子核の運動よりエネルギースケールが小さく, 遅い電子スピンの動力学に関する現象を見ていきます。本節のラジカル対に関する事前知識は#text([@sec:spin-basis])と#text([@sec:radical-pair-model])を参照してください。

=== ラジカル対問題におけるベンチマーク
二つの電子スピンと, それぞれの電子スピンが局在化した二つの分子に含まれる $N_1, N_2$ 個の原子核スピンをすべて明示的に記述したシミュレーションもまた量子多体問題であるため, テンソルネットワークにより効率的に計算できるはずです。しかしながら, これまで説明してきた化学系とは本質的に異なる二つの難しい点があります。

1. 室温では原子核スピンはランダムに配向しているため, 可能なすべての初期状態の古典的な統計平均を取る必要があること
2. スピン緩和はナノ秒からマイクロ秒スケールの現象であるため, 一部の緩和はレッドフィールド理論 @redfield1965redfield @wangsness1953wangsness やハバーコーン模型 @haberkorn1976haberkorn などのマルコフ的な減衰項で近似する必要があること

ラジカル対のハミルトニアン@eq:radical-pair-hamiltonian とスピン選択的な減衰項 (ハバーコーン模型) @eq:haberkorn-hamiltonian を用いて, 室温でのラジカル対のスピン緩和を計算します。ハミルトニアン $hat(H)_("tot")$ と緩和の複素吸収ポテンシャル $hat(H)_("K")$ を再掲します。
$
  hat(H)_("tot") = H_("Z") + H_("J") + H_("D") + H_("A")\
  H_("Z") = - bold(B)^top (gamma_"e" sum_(i=1)^2 hat(bold(S))_i + sum_(i=1)^2 sum_(j=1)^(N_i) gamma_("n")^(i,j) hat(bold(I))_(i,j))
  \
  H_("J") = -2J hat(bold(S))^top_1 dot.c hat(bold(S))_2
  \
  H_("D") = hat(bold(S))^top_1 dot.c bold(D) dot.c hat(bold(S))_2
  \
  H_("A") = sum_(i=1)^2 sum_(j=1)^(N_i) hat(bold(S))_i dot.c bold(A)_(i,j) dot.c hat(bold(I))_(i,j)
  \
$ <eq:radical-pair-hamiltonian-again>
$
  hat(H)_("K") = -(i hbar)/2 (k_S hat(P)_S - k_T hat(P)_T)
$ 
古典的な統計平均を扱うため, 観測量は@eq:expectation-value-rho に示した密度演算子と期待値演算子の積の対角和で表現されます。特に電子状態 $X in {S, T_-, T_0, T_+}$ の密度は, 電子スピン $ket(X)$ への射影演算子 $hat(P)_X$ を用いて
$
  chevron.l hat(P)_X chevron.r (t) = tr(hat(P)_X hat(rho)(t))
$ <eq:expectation-value-rho-again>
で与えられます。ここで初期状態は電子スピンの一重項 $ket(S)$ とします。原子核スピンのエネルギースケールは室温300Kに比べて十分小さいため, 熱平衡状態 $exp(-beta hat(H)) approx hat(bb(1))$ であると近似できます。よって初期状態は対角和が1になるように調整して
$
  rho(0) = underbrace(ket(S)bra(S), =hat(P)_S) times.o 
  underbrace(hat(bb(1))_(2I_1+1) / (2I_1+1) times.o hat(bb(1))_(2I_2+1) / (2I_2+1) times.o dots.c times.o hat(bb(1))_(2I_N+1) / (2I_N+1), =: 1/Z hat(bb(1))_("nuc"))
$ <eq:radical-pair-initial-state>
となります。したがって, $Z=product_(i=1)^N (2I_i+1)$ 個の純粋状態の和で表現されますから@eq:expectation-value-rho-again はこれらすべての純粋状態の期待値の和でも評価できます。つまり, 時間推進演算子 $hat(U)(t)$ と対角和の巡回性を用いて, @eq:expectation-value-rho-again は以下のように書き直せます。
$
  chevron.l hat(P)_X chevron.r (t) &= 1/Z tr(hat(P)_X hat(U)(t) (ket(S)bra(S) times.o hat(bb(1))_("nuc")) hat(U)(t)^dagger)
  \
  &= 1/Z sum_(m_(I_1)=-I_1)^(I_1) ... sum_(m_(I_N)=-I_N)^(I_N)
  braket(S m_(I_1) dots.c m_(I_N),
  hat(U)(t)^dagger hat(P)_X hat(U)(t), 
  S m_(I_1) dots.c m_(I_N))
$
しかしながら, $Z$ の大きさは原子核スピンの数 $N=N_1+N_2$ に対して指数関数的に増大するため, このすべての軌跡を評価することは現実的ではありません。そこで, $hat(bb(1))_("nuc")$ を別の基底 $ket(bold(Omega))$ による恒等演算子の分解
$
  hat(bb(1))_("nuc") = integral "d" bold(Omega) p(bold(Omega)) ket(bold(Omega)) bra(bold(Omega))
$
で置き換えます。すると期待値は
$
  chevron.l hat(P)_X chevron.r (t) &= integral "d" bold(Omega) p(bold(Omega)) braket(S bold(Omega), hat(U)(t)^dagger hat(P)_X hat(U)(t), S bold(Omega))
$
となります。この形式にすると, 連続多変数関数のモンテカルロ積分で近似できるようになります。特にテンソルネットワーク状態の場合, ランク1の波動関数を初期状態として取れると都合がよいので, *スピンコヒーレント状態基底* @radcliffe1971radcliffe
$
  ket(bold(Omega)) = times.o.big_(j=1)^N ket(Omega_j) \
  ket(Omega_j) = ket(theta_j", "phi_j) = (1+|zeta|^2)^(-I_j) e^(zeta hat(I)_-) ket(I_j", "m_I=+I_j) \
  zeta = e^(i phi_j) tan(theta_j/2)
$
を用いて#footnote([
  $R(theta_j, phi_j) ket(I", "I) = e^(i phi_j hat(I)_z) e^(theta_j hat(I)_y) ket(I", "I)$ になっていることをWei-Norman公式を用いて確認できます。また, 半径 $sqrt(2I_j+1)$ のブロッホ球面からのサンプリングに対応します。
  //これはWei-Norman公式 $e^(-i theta_j hat(I)_y) = e^(tan(theta_j/2) hat(I)_-) e^((2 ln cos (theta_j/2)) hat(I)_z) e^(-tan(theta_j/2) hat(I)_+)$ を用いて一致することが確認できます。
])
$
  hat(bb(1))_("nuc") = times.o.big_(j=1)^N (2I_j+1) / (4pi) integral_(0)^(2pi) "d" phi_j integral_(0)^(pi) "d" theta_j sin theta_j ket(Omega_j) bra(Omega_j)
$
とします。ランク1の初期状態
$
  ket(Psi(0)) = ket(S) times.o ket(Omega_1) times.o dots.c times.o ket(Omega_N)
$
を用意したらヒルベルト空間の動力学はこれまで説明してきた方法 (@sec:tdvp 参照) で計算できます。#footnote([
  $ket(Omega_j)$ は $ket(m_I)$ の線形結合で表現できます。
])
特にこのような行列積状態の軌跡をモンテカルロ積分で評価したものを*確率的行列積状態 (stochastic matrix product state; SMPS)* と呼ぶことにします。#footnote([波動関数をサンプリングすることで統計平均をとる手法はモンテカルロ波動関数法と呼ばれることもあります。また, 分子動力学計算と組み合わせてハミルトニアンも確率的に時間発展する場合は確率的シュレディンガー方程式と呼ばれることもあります。@fay2021manolopoulos])
行列積演算子のサイトの配置は電子スピンサイトがそれぞれの分子の原子核スピンのサイトに挟まれるような位置にならべます。(#text([@fig:radical-pair-tn-diagram])参照) 
また, 電子スピンとの超微細結合が強い原子核スピンほど, 電子スピンのサイトの近くに配置します。
$
  ket(sigma_k) = cases(
    ket(sigma_"nuc"^((1,k))) & "for " 1 <= k <= N_1,
    ket(sigma_"ele") & "for " k = N_1+1,
    ket(sigma_"nuc"^((2,k-N_1))) & "for " N_1+1 < k <= N_1+N_2+1
  )
$
ここで, $ket(sigma_"ele") in {ket(S), ket(T_-), ket(T_0), ket(T_+)}$ は電子スピンの自由度で, $ket(sigma_"nuc"^((i,j))) in {ket(m_I) | m_I = -I_j, ..., I_j}$ は分子 $i$ の $j$ 番目の原子核スピン $I_j$ の自由度です。本節では確率的行列積状態の結合次元を $m$, モンテカルロサンプル数を $K$ とします。

また, 波動関数の軌跡のモンテカルロ積分による評価を行う場合にもサンプル数 $K$ に対する不確定性があり, 実用的な実行時間を考えればできれば密度行列形式で決定論的に評価したいところです。例えば@eq:radical-pair-hamiltonian-again にスピン選択的な緩和項 $hat(H)_("K")$ を加えた場合
$
  hat(hat(cal(L))) = 1/(i hbar) (bb(1) times.o hat(H)_("tot") - hat(H)_("tot")^top times.o bb(1)) - 1/2 sum_(X in {S, T}) (hat(P)_X times.o hat(bb(1)) + hat(bb(1)) times.o hat(P)_X)
$ <eq:liouvillian-radicalpair>
とすることで#text([@sec:vmpdo])で説明したベクトル化行列積密度演算子で計算できます。このとき線形作用素となったリウヴィリアン $hat(hat(cal(L)))$ も積の和の構造 (CP分解形式) になるので, #text([@sec:graph-mpo])で説明した方法によって行列積演算子に変換できます。初期状態は@eq:radical-pair-initial-state で与えられた状態を結合次元 $chi=1$ のテンソルトレインとして表現できます。

密度行列のエルミート性を保証する方法として#text([@sec:lp-mps])で説明した局所浄化行列積状態を用いることもできます。問題はどのようにして@eq:radical-pair-initial-state の密度演算子を構成する初期状態 $ket(Psi(0))$ を構成するかです。初期状態は
$
  hat(rho)(0) = ket(S) bra(S) times.o times.o.big_(i=1)^2 times.o.big_(j=1)^(N_i) {1/(2I_(i,j)+1) sum_(m=-I_(i,j))^(I_(i,j)) ket(I_(i,j)","m) bra(I_(i,j)","m)}
$
と書けるので
$
  ket(Psi(0)) = ket(S) times.o times.o.big_(i=1)^2 times.o.big_(j=1)^(N_i) 
  {1 / sqrt(2I_(i,j)+1) sum_(m=-I_(i,j))^(I_(i,j)) ket(I_(i,j)","m)_"physical" times.o ket(I_(i,j)","m)_"ancilla"
  }
$ <eq:lp-mps-initial-state>
と定義すれば, 密度行列の $ket(I_(i,j)","m)_"ancilla"$ に関する部分対角和をとったときに $hat(rho)(0)$ に一致します。ここで, 電子スピンだけの密度行列 $ket(S) bra(S)$ は純粋状態の密度行列ですから補助サイトは不要です。したがって総サイト数は $2N_1 + 2N_2 +1$ です。@eq:lp-mps-initial-state を行列積状態で表現すると$ket(I_(i,j)","m)_"physical"$ と $ket(I_(i,j)","m)_"ancilla"$ の間は結合次元 $2I_(i,j)+1$ が必要ですが, それ以外は結合次元1となります。


#figure(
  caption: [ラジカル対を記述する三つのテンソルネットワークの図表表現],
  placement: top,
  image("figures/tn-diagram.pdf", width: 80%),
) <fig:radical-pair-tn-diagram>

#figure(
  caption: [三つのテンソルネットワーク手法の比較],
  table(
  columns: (2.1fr, 2fr, 2fr, 2fr),
  align: (center, center, center, center),
  inset: (y: 3pt),

  table.hline(),

  // 見出し行（1行目）
  table.header(
    [手法],
    [確率的行列積状態],
    [ベクトル化\ 行列積密度演算子],
    [局所浄化行列積状態],
  ),

  table.hline(),

  // 本文（1列目だけ全部 *...* で強調）
  [*空間*],          [ヒルベルト空間],                 [リウヴィル空間],           [ヒルベルト空間 + 補助サイト],
  [*状態*],          [$ket(Psi)$ \ のアンサンブル平均], [$lr(|rho chevron.r chevron.r)$], [$ket(Psi_"purified")$],
  [*線形作用素*],  [$hat(H)$],               [$hat(hat(cal(L))) $],           [$H_"phys" times.o hat(bb(1))_"anc"$],
  [*結合次元*],      [$m$],                     [$chi$],              [$r$],
  [*計算量*],           [$cal(O)(K N m^3)$],            [$cal(O)(N chi^3)$],       [$cal(O)(N r^3)$],
  [*決定論的?*], [No],                      [Yes],                 [Yes],
  [*エルミート性を保証?*], [Yes],            [No],                  [Yes],

  table.hline(),
)
)

以上の確率的行列積状態, ベクトル化行列積密度演算子, 局所浄化行列積状態の三つの手法のラジカル対模型に対する図表表現を#text([@fig:radical-pair-tn-diagram])に示します。これらの三つの手法を用いて, ラジカル対模型のベンチマーク計算を行います。ラジカル対模型のパラメータは $J=0.224space"mT"$, $bold(D)=-0.38 times "diag"(-2/3, -2/3, 4/3) space"mT"$, $k_S = k_T = 1space mu"s"^(-1)$ としました。これらのパラメータは参考文献 @p.fay2020j.hore @schweiger2001jeschke のフラビン--トリプトファンのラジカル対模型のパラメータに対応しています。電子スピンと18個の原子核スピン間の超微細結合テンソル $bold(A)_(i,j)=a_(i,j) bb(1)_3$ は#text([@tab:iso-hyperfine])に示します。この値は`RadicalPy`ライブラリ @antill2024vatai のデータベースから取得した値です。このとき系のヒルベルト空間の大きさは500万に達し, おおよそ現代計算機1台で取り扱える限界の大きさです。外部磁場の大きさは $B_z = 0.05space"mT"$, $0.50space"mT"$, $5.00space"mT"$ で実行しました。$0.05space"mT"$ は地磁気の大きさに相当します。$0.50space"mT"$ は電子スピン間の相互作用 $bold(C)=bold(D)-2J bb(1)$ のスケールと競合します。$5.00space"mT"$ ではゼーマン相互作用が支配的になり, EPR実験で感知可能な磁場強度です。

#figure(
  caption: [
    ベンチマーク系における18個の原子核スピンの等方的超微細結合定数 $a_(i,j)$ の値
  ],
  placement: top,
  grid(
    rows: 1,
    columns: 2,
    inset: 2mm,
  table(
      columns: 5,
      align: (center, center, center, center, center),

      table.hline(),
      table.header(
        [$i$],
        [$j$],
        [原子核],
        [$2 I_(i,j) + 1$],
        [$a_(i,j)$ / $"mT"$],
      ),
      table.hline(),

      [1], [1], [#H1],  [2], [-0.1371],
      [1], [2], [#H1],  [2], [-0.1371],
      [1], [3], [#H1],  [2], [-0.1371],
      [1], [4], [#N14], [3], [ 0.1784],
      [1], [5], [#H1],  [2], [ 0.4233],
      [1], [6], [#H1],  [2], [ 0.4263],
      [1], [7], [#H1],  [2], [-0.4403],
      [1], [8], [#H1],  [2], [ 0.4546],
      [1], [9], [#H1],  [2], [ 0.4546],
      [1], [10], [#H1], [2], [ 0.4546],
      [1], [11], [#N14], [3], [ 0.5141],

      table.hline(),
    ),
  table(
      columns: 5,
      align: (center, center, center, center, center),

      table.hline(),
      table.header(
        [$i$],
        [$j$],
        [原子核],
        [$2 I_(i,j) + 1$],
        [$a_(i,j)$ / $"mT"$],
      ),
      table.hline(),

      [2], [1], [#H1],  [2], [ 1.605],
      [2], [2], [#H1],  [2], [-0.5983],
      [2], [3], [#H1],  [2], [-0.4879],
      [2], [4], [#H1],  [2], [-0.3634],
      [2], [5], [#N14], [3], [ 0.3216],
      [2], [6], [#H1],  [2], [-0.278],
      [2], [7], [#N14], [3], [ 0.1465],

      table.hline(),
    ),
  )
) <tab:iso-hyperfine>

まず, ベンチマーク系における原子核スピンの量子的な振る舞いの重要性を確認します。比較対象として原子核スピンを静的な古典スピンとして記述したSchulten--Wolynes (SW) 理論 @schulten1978wolynes と, 動的な時間発展する古典スピンとして記述した改良半古典 (semi-classical; SC) 理論 @manolopoulos2013hore @lewis2014hore @p.fay2020j.hore, テンソルネットワークを用いないモンテカルロ波動関数法 (full-QM) @fay2021manolopoulos と結合次元16の確率的行列積状態を比較しました。#footnote([SW/SCではサンプル数を $K=10^7$, MPS/full QMではサンプル数を $K=4000$ として収束を確認しました。])
各電子状態の密度変化を#text([@fig:B005-SW-vs-SC-vs-m16-vs-full])に示します。まず原子核スピンの動力学を考慮しないSWは他の三つの方法に比べて緩和したあとの一重項密度を過大評価しています。SCはSWに比べると幾分改善しているものの, 原子核スピンを古典的に扱うと緩和の初期過程の密度の揺れを捉えることができません。MPSはわずか $m=16$ の結合次元でも厳密解に近い結果を与えています。次に三つのテンソルネットワーク手法の結合次元に対する依存性を調べました。結果を#text([@fig:B-behaviour])に示します。確率的行列積状態 (MPS) はアンサンブル平均が必要という問題点を抱えますが, 結合次元の観点からは最も計算量が少ないことがわかります。例えば, 結合次元 $m=128$ とすれば $200space"ns"$ の緩和でも一重項密度を0.3%程度の相対誤差で評価できます。この精度に迫るには, ベクトル化行列積密度演算子 (vMPDO) と局所浄化行列積状態 (LP-MPS) はどちらも $1000$ を超える結合次元 $chi, r$ を必要としますが, 例えばGPUが利用できるならば, これを決定論的に1本の軌跡で評価できるので最も実用的かもしれません。ただし, ベクトル化行列積密度演算子は結合次元が不十分であると, 非物理的な密度の振動を示すことがあります。また磁場を強くすると, どの手法も厳密解に近づきます。これはゼーマン相互作用という一体の演算子が支配的になるためだと考えられます。ですから, 一般に地磁気ほどの低磁場環境の計算の方がEPR実験の環境よりもエンタングルメントが強く難しいです。

#grid(
  rows: 2,
  columns: 1,
  [#figure(
  caption: [原子核スピンを古典的に記述した場合 (SC, SW) と量子力学的に記述した場合 (MPS, full QM) との比較],
  image("figures/B005-SW-vs-SC-vs-m16-vs-full.pdf", width: 100%),
) <fig:B005-SW-vs-SC-vs-m16-vs-full>
],
[#figure(
  caption: [三つのテンソルネットワーク手法の結合次元と磁場強度に対する依存性],
  grid(
    rows: 2,
    columns: 1,
    image("figures/B005-deviation.pdf", width: 100%),
    image("figures/B-behaviour.pdf", width: 100%),
  ) 
) <fig:B-behaviour>
]
)

次に, 原子核スピンの数 $N=N_1 + N_2$ に対するスケーリングを見ます。ここでは系のパラメータを $J=2.5space"mT"$, $bold(D)=bold(0)$, $k_S = k_T =0$, $a_(1,j) = 3.0 / N_1 space"mT"$, $a_(2,j) = 9.0 / N_2 space"mT"$, $|B| = 5.0space"mT"$ としました。このトイモデルではすべての分子 $i$ に含まれるすべての原子核スピンは同一であるため, #text([@sec:irreducible-decomposition])の直和分解を用いることで, 厳密解を多項式時間で評価できます。厳密解および厳密解と $r=256$ で計算した局所浄化行列積状態 (LP-MPS) の一重項密度の差を#text([@fig:N-vs-exactPs])に示します。原子核スピンの数が少ないときほど, 一重項密度の振動は顕著になりますが, 結合次元 $r=256$ で厳密解に近い結果を与えています。さらに原子核スピンを60個まで増やしても相対誤差0.8%程度で評価できます。実行時間は原子核スピン数に対して線形, 結合次元に対して3乗でスケーリングしていることがわかります。また, GPUを使えば数時間で $200space"ns"$ の緩和を計算できます。

#figure(
  caption: [原子核スピンの数に対するスケーリング],
  grid(
    rows: 2,
    columns: 2,
  image("figures/N-vs-exactPs.pdf", width: 100%),
  image("figures/N-vs-deltaPs.pdf", width: 100%),
  image("figures/time.pdf", width: 100%),
  )
) <fig:N-vs-exactPs>

=== ラジカル対仮説の検証
ここから本題に入ります。前節までに, テンソルネットワーク手法がラジカル対模型をどの程度まで高精度に記述できるかを確認しました。本節では, 生物が活用する量子力学的な現象として現在もっとも科学的関心を集めているラジカル対模型の一つであるフラビン–トリプトファン系を取り上げ, ラジカル対仮説の妥当性を検証します。ラジカル対仮説とは, 渡り鳥の方位感知が眼球内で生じるラジカル対のスピン化学に由来するという仮説です。@ritz2009wiltschko @hore2016mouritsen @hiscock2016hore すなわち, 眼球内の光受容たんぱく質において光吸収によりラジカル対が生成され, この二つの局在化した電子スピンの量子状態が地磁気との相互作用によって変化し, その結果としてスピン選択的な生成物収率が磁場方向に依存することで, 渡り鳥が方角を読み取っていると考えられています。より具体的には, クリプトクロム内の flavin adenine dinucleotide (FAD) が光を吸収すると, 近傍のトリプトファン (Trp) 残基から電子が供与され, FAD–Trp ラジカル対が生成されます。さらに, その周辺には3ないし4個のトリプトファンが配列しており, これらの間で段階的な電子移動が起こることで, 最終的には約 $10 space angstrom$ 以上離れた FAD とトリプトファン(C/D)との間にラジカル対が形成されます。このとき, 電子スピン間の有効相互作用 $bold(C)=bold(D)-2J bb(1)$ のスケールが地磁気のスケールと競合すること, 十分離れることで電子の再結合までの時間が引き延ばされることで, 外部磁場の方向に感受性を示すと理解されています。この過程において, 超微細相互作用テンソル $bold(A)$ および双極子相互作用テンソル $bold(D)$ は異方的であり, その異方性が磁気コンパスとしての感度を決定づけます。(@fig:chromo4-rp_flow) 実験的な検証をしている参考文献として @maeda2012hore @xu2021hore @gravell2025timmel を挙げておきます。

#figure(
  caption: [渡り鳥のクリプトクロム内のラジカル対模型],
  grid(
    rows: 1,
    columns: 2,
  image("figures/chromo4.pdf", width: 100%),
  image("figures/rp_flow.pdf", width: 100%),
  )
) <fig:chromo4-rp_flow>

まず, 本節で計算する模型を定義します。実験的に鳩や鶏などの非渡り鳥と比較して4番目のトリプトファンの有無が磁気感受性に大きく影響を与えるという結果が報告されています。@xu2021hore @gravell2025timmel
テンソルネットワーク手法の最大の恩恵は数十の原子核スピンを明示的に扱えることにあるので, TrpCとTrpDの両方を含んだシミュレーションを考えます。つまり, 一つの電子はFADに, もう一方の電子はTrpCまたはTrpDのどちらかに局在化する, という模型を考えます。このとき, 電子スピンの基底は ${ket(arrow.t arrow.t 0), ket(arrow.t arrow.b 0), ket(arrow.b arrow.b 0), ket(arrow.b arrow.t 0), ket(arrow.t 0 arrow.t), ket(arrow.t 0 arrow.b), ket(arrow.b 0 arrow.b), ket(arrow.b 0 arrow.t)}$ の8状態となります。これをこれまでの模型と同じように回転して, ${ket(S^C), ket(T_+^C), ket(T_0^C), ket(T_-^C), ket(S^D), ket(T_+^D), ket(T_0^D), ket(T_-^D)}$ の8状態とします。TrpCとTrpD間の電子移動はスピン反転しないという仮定のもとで, 以下のリンドブラッド跳躍演算子で記述します。
$
  hat(L)_(C->D) = sqrt(k_(C->D)) ket(D) bra(C)\
  hat(L)_(D->C) = sqrt(k_(D->C)) ket(C) bra(D)
$
ここで $ket(C)bra(D) := ket(S^C)bra(S^D) + ket(T_+^C)bra(T_+^D) + ket(T_0^C)bra(T_0^D) + ket(T_-^C)bra(T_-^D)$ で, $ket(D)bra(C)$ はその転置です。この模型ではCとDの電子間に透熱結合は存在しないため, $lr(|rho_"ele" chevron.r chevron.r)$ を考える際, $8^2=64$ 成分のうち, CとDの間のブロック成分は常にゼロですから, ブロック対角成分 $4^2+4^2=32$ 成分のみを考えればよいです。またスピン選択的な緩和の速度定数を $k_S^W = k_f^W + k_r^W, k_T^W = k_r^W space W in {C, D}$ とします。ここで $k_f^W$ はTrpWの蛍光による減少で, $k_r^W$ はTrpWの再結合による減少です。これらの速度定数は参考文献 @xu2021hore の補助資料から引用しました。以下に値を示します。
$
  k_f^C = 5.7 space mu"s"^(-1),\
  k_f^D = 10 space mu"s"^(-1),\
  k_r^C = 17 space mu"s"^(-1),\
  k_r^D = 0 space mu"s"^(-1),\
  k_(C->D) = 15 space "ns"^(-1),\
  k_(D->C) = 13 space "ns"^(-1),
$
ここで TrpD は十分ラジカル対が離れているため再結合しないとしています。交換相互作用 $J$ は実験値から
$
  J_C = 0.011 space "mT", J_D = 0.013 space "mT"
$
としました。@gravell2025timmel 双極子テンソル $bold(D)$ は点電荷近似の@eq:point-dipole-approximation を用います。そのために, クリプトクロム内のFADとTrpC/Dの相対位置ベクトル $bold(r)_C, bold(r)_D$ を定義します。結晶構造 (PDB: 6PU0) @zoltowski2019takahashi から相対位置ベクトルを芳香環の重心を結ぶベクトルとして
$
  bold(r)_C = mat(delim: "[", 9.480, -13.675, 5.388) space angstrom, \
  bold(r)_D = mat(delim: "[", 8.980, -18.684, 4.159) space angstrom
$
としました。この相対位置ベクトルから, $bold(D)$ を決定し, 最終的な電子スピン間の相互作用テンソル $bold(C)= bold(D)-2J bb(1)$ は
$
  bold(D)_C - 2J_C bb(1) &= mat(delim: "[", 
  -0.019, -0.441, -0.174;
  -0.441, -0.311, 0.251;
  -0.174, 0.251, -0.226
  ) space "mT",\
  bold(D)_D - 2J_D bb(1) &= mat(delim: "[",
  0.068, 0.221, -0.049;
  0.221, -0.286, 0.102;
  -0.049, 0.102, 0.152
  ) space "mT"
$
としました。微細結合テンソル $bold(A)$ は結晶構造から抽出した構造を`ORCA`ソフトウェア @neese2012neese を用いて, 汎関数`ωB97X-D4`, 基底関数 `def2-TZVPD`とした非制限コーンシャム法で側鎖の二面角が結晶構造に一致するような拘束条件を課して構造最適化したあと, 基底関数を`EPR-III`に変えて $bold(A)$ を計算しました。結果を#text([@tab:aiso-hyperfine-flavin])に示します。得られた原子核スピンのうち, $bold(A)$ の絶対固有値の大きい30個の原子核スピンを用いて, 異方性を計算します。外部磁場は地磁気と同じ $|B|=0.05 space "mT"$ とEPR実験で観測できる $|B|=5.0 space "mT"$ に設定し, 極角 $theta$ を掃引しました。
$
  bold(B) = |B| [sin theta, 0, cos theta]
$
初期状態はTrpCに電子が局在化したときの一重項状態として, 観測量として角度 $theta$ のときの一重項から生成される累積量の比を考えます。
$
  M^W (t, theta) = (Phi^W(t, theta_k)-Phi_"ref"^W(t)) / (Phi_"ref"^W(t)) \
  Phi^W(t, theta_k) = integral_0^t "d" tau k_f^W tr[hat(P)_S^W hat(rho)_S^W(tau, theta)]
$
ここで参照とする $Phi_"ref"^W(t)$ は $theta$ について平均化した累積量とします。結果を#text([@fig:M-vs-theta])に示します。まず, 地磁気の強度 ($0.05 space"mT"$) では $theta=pi/2$ 付近で一重項は減少し, $theta=0,pi$ 付近で一重項が増加することがわかります。しかしながらその比の差はわずか0.06%程度で, 果たして生物が感知できるかは疑問です。一方で, 磁場が強くなると異方性の向きも強度も全く異なることがわかります。特に一重項の比の差は5%にも達します。ですからEPR実験のみによるラジカル対仮説の検証は現実を反映しない評価をする可能性があり注意が必要です。最後に, TrpDの有無による異方性の寄与について注目すると, 強度, 角度ともに大きな違いはないように見えます。一方で, TrpDに電子が局在化することで再結合が阻害されラジカル対が長寿命化する効果は考えられそうですが, 今回の $150space"ns"$ のシミュレーションではその効果は見られませんでした。これはテンソルネットワーク手法の課題の一つで, ベンチマーク計算でも示したように長時間のシミュレーションを実行するとテンソルトレインの一定の結合次元の多様体から真の解が離れていくことに起因していると考えられます。

#figure(
  caption: [一重項由来の累積量の磁場方向依存性。(左パネル: $0.05 space"mT"$), (右パネル: $5.00 space"mT"$) です。また, それぞれのパネルにおいて, (左列: CとDを両方考慮した模型, 右列: CまたはDの片方のみを考慮した模型)で(上行: Cの一重項由来の異方性, 下行: Dの一重項由来の異方性)です。],
  grid(
    rows: 1,
    columns: (3fr, 3fr, 1fr),
  image("figures/phi_cutoff0.1_chi1024_theta_4subplots.pdf", width: 100%),
  image("figures/phi_cutoff0.1_chi1024_theta_4subplots_B5.0.pdf", width: 100%),
  image("figures/legend.pdf", width: 100%),
  )
) <fig:M-vs-theta>

#figure(
  kind: table,
  caption: [
    フラビン陰イオンとトリプトファン陽イオン (TrpC, TrpD) の密度汎関数理論計算による異方的超微細結合テンソル。フラビンのメチル基の水素原子は十分速く回転して区別がつかないとみなして平均化した等法的な値にしました。計算では $J=4$ と $J=2$ のスピンとして直和分解しました。また, たんぱく質中で側鎖と繋がっているはずの水素原子は省略しました。$x,y,z$ 軸は#text([@fig:chromo4-rp_flow])に示したように $z$ 軸がフラビンの芳香環に対して垂直, $y$ 軸がフラビンの芳香環の長軸方向として, 右手系をとりました。
  ],
  grid(
    rows: 2,
    columns: 1,
    image("figures/flavin-trpC-trpD-label.pdf", width: 80%),
  grid(
    rows: 1,
    columns: (2fr, 3fr),
    inset: 1pt,
  table(
      columns: (1fr, 2fr),
      align: (center, center),
      inset: (y: 5pt),

      table.hline(),
      table.header(
        [label],
        [flavin anion $A_(1,j) / "mT"$],
      ),
      table.hline(),

      [N1],
      [$mat(
        delim: "[",
        -0.022, -0.002, -0.003;
        -0.002, -0.019, -0.005;
        -0.003, -0.005,  0.043;
      )$],

      [N2],
      [$mat(
        delim: "[",
        -0.041,  0.000, -0.002;
        0.000, -0.030, -0.000;
        -0.002, -0.000, -0.066;
      )$],

      [N3],
      [$mat(
        delim: "[",
        -0.153,  0.005,  0.005;
        0.005, -0.143,  0.034;
        0.005,  0.033,  1.927;
      )$],

      [N4],
      [$mat(
        delim: "[",
        -0.002,  0.002,  0.079;
        0.002, -0.021, -0.006;
        0.079, -0.006,  0.627;
      )$],

      [H1],
      [$mat(
        delim: "[",
        -0.012, -0.005, -0.001;
        -0.005,  0.044,  0.000;
        -0.001,  0.000, -0.052;
      )$],

      [H2],
      [$mat(
        delim: "[",
        -0.199, -0.046,  0.003;
        -0.046, -0.547, -0.003;
        0.003, -0.003, -0.448;
      )$],

      [H3,4,5],
      [$-0.197 times bb(1)_3$],

      [H6,7,8],
      [$0.441 times bb(1)_3$],

      [H9],
      [$mat(
        delim: "[",
        0.097,  0.033, -0.004;
        0.033,  0.227,  0.002;
        -0.004,  0.002,  0.052;
      )$],

      [H10],
      [$mat(
        delim: "[",
        0.238,  0.027, -0.045;
        0.027,  0.133, -0.010;
        -0.045, -0.010,  0.131;
      )$],

      [H11],
      [$mat(
        delim: "[",
        0.195, -0.033, -0.040;
        -0.033,  0.101,  0.012;
        -0.040,  0.012,  0.086;
      )$],

      table.hline(),
    ),
    table(
      columns: 3,
      align: (center, center, center),
      inset: (y: 5pt),

      table.hline(),
      table.header(
        [label],
        [Trp C $A_(2,j) / "mT"$],
        [Trp D $A_(3,j) / "mT"$],
      ),
      table.hline(),

      [N1],
      [$mat(
        delim: "[",
        0.237, -0.045, -0.019;
        -0.045,  0.228,  0.015;
        -0.019,  0.015,  0.199;
      )$],
      [$mat(
        delim: "[",
        0.011, -0.006,  0.004;
        -0.006,  0.014, -0.006;
        0.004, -0.006,  0.009;
      )$],

      [N2],
      [$mat(
        delim: "[",
        -0.127, -0.090,  0.046;
        -0.090,  0.274, -0.262;
        0.046, -0.262,  0.027;
      )$],
      [$mat(
        delim: "[",
        -0.151,  0.001,  0.005;
        0.001,  0.467,  0.038;
        0.005,  0.038, -0.131;
      )$],

      [H1],
      [$mat(
        delim: "[",
        -0.096, -0.020,  0.016;
        -0.020,  0.004,  0.047;
        0.016,  0.048, -0.160;
      )$],
      [$mat(
        delim: "[",
        -0.095, -0.080,  0.001;
        -0.080, -0.062, -0.059;
        0.001, -0.059, -0.107;
      )$],

      [H2],
      [$mat(
        delim: "[",
        0.606, -0.021, -0.084;
        -0.021,  0.562,  0.078;
        -0.084,  0.078,  0.714;
      )$],
      [$mat(
        delim: "[",
        0.062,  0.015, -0.082;
        0.015,  0.016, -0.014;
        -0.082, -0.014,  0.267;
      )$],

      [H3],
      [$mat(
        delim: "[",
        0.476, -0.007, -0.102;
        -0.007,  0.218,  0.007;
        -0.102,  0.007,  0.279;
      )$],
      [$mat(
        delim: "[",
        1.386,  0.029,  0.086;
        0.029,  1.298,  0.038;
        0.086,  0.038,  1.522;
      )$],

      [H4],
      [$mat(
        delim: "[",
        -0.531,  0.263,  0.347;
        0.263, -0.546,  0.107;
        0.347,  0.108, -0.622;
      )$],
      [$mat(
        delim: "[",
        -0.074, -0.008, -0.100;
        -0.008, -0.664,  0.025;
        -0.100,  0.025, -0.919;
      )$],

      [H5],
      [$mat(
        delim: "[",
        -0.594, -0.104, -0.114;
        -0.104, -0.338,  0.203;
        -0.114,  0.203, -0.091;
      )$],
      [$mat(
        delim: "[",
        -0.369, -0.022,  0.343;
        -0.022, -0.452, -0.018;
        0.343, -0.018, -0.224;
      )$],

      [H6],
      [$mat(
        delim: "[",
        -0.676, -0.138, -0.187;
        -0.138, -0.525,  0.098;
        -0.187,  0.098, -0.348;
      )$],
      [$mat(
        delim: "[",
        -0.662, -0.019,  0.230;
        -0.019, -0.550, -0.014;
        0.230, -0.014, -0.310;
      )$],

      [H7],
      [$mat(
        delim: "[",
        0.084,  0.029,  0.018;
        0.029,  0.040,  0.062;
        0.018,  0.062,  0.089;
      )$],
      [$mat(
        delim: "[",
        0.153,  0.000,  0.008;
        0.000,  0.002, -0.005;
        0.008, -0.005,  0.077;
      )$],

      [H8],
      [$mat(
        delim: "[",
        0.306, -0.008, -0.064;
        -0.008,  0.144,  0.015;
        -0.064,  0.015,  0.177;
      )$],
      [$mat(
        delim: "[",
        0.170,  0.003, -0.048;
        0.003,  0.137, -0.015;
        -0.048, -0.015,  0.316;
      )$],

      [H9],
      [$mat(
        delim: "[",
        -0.166,  0.082,  0.028;
        0.082, -0.580, -0.133;
        0.028, -0.133, -0.716;
      )$],
      [$mat(
        delim: "[",
        -0.486,  0.028, -0.321;
        0.028, -0.499, -0.003;
        -0.321, -0.003, -0.456;
      )$],

      table.hline(),
    ),
  )
  )
) <tab:aiso-hyperfine-flavin>
