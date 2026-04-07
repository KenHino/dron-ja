#import "@preview/physica:0.9.7": ket, bra, braket, hbar
#import "@preview/fletcher:0.5.8" as fletcher: diagram, node, edge

前節までいかに正確にポテンシャル面を構築して, 分光精度に迫る計算を行うかという話をしてきましたが, 本節ではポテンシャル面はもっと粗い近似で, 古典力学では再現できないような量子動力学の本質を追ってみます。

// === 一重項励起子分裂の初期過程
// #text([@sec:chain-mapping])で導出したデバイスペクトルを解析的に離散化する方法を導いたので, それを用いて単純な3準位系の計算をします。

=== 光捕集複合体の電子励起子移動 <sec:lh2-dynamics>

#figure(
  caption: [光捕集複合体 II (LH-2)の模型図],
  placement: top,
  image("figures/lh2-ring.pdf", width: 80%),
) <fig:lh2-ring>

#figure(
  caption: [光捕集複合体 II (LH-2)の行列積状態への配置図],
  placement: top,
  image("figures/lh2-lattice.pdf", width: 100%),
) <fig:lh2-lattice>

テンソルネットワーク手法の最大の強みは, その優れたスケーラビリティにあります。このスケーラビリティを最もよく実証できる系の一つが, 光合成システムにおける電子励起子移動の解析, 特に光捕集複合体II (light-harvesting complex 2; LH2) の動力学です。LH2は, 光合成紫色細菌がもつ周辺アンテナ複合体です。これは, 反応中心 (reaction centre; RC) を含むLH1-RCコア複合体の周囲に配置され, 太陽光を高効率に捕集し, 励起エネルギーをLH1へと伝達する膜たんぱく質複合体として機能します。LH2の基本的な構造は, 膜を貫通するヘリックスをもつ $alpha beta$ ヘテロ二量体サブユニットが環状に繰り返したオリゴマーとして構築されています。例えば, 代表的な細菌である Rhodoblastus acidophilus のLH2は, 9個の $alpha beta$ サブユニットからなる環構造をとることが結晶構造解析により示されています。@mcdermott1995isaacs また, 一部の種では, 環外側をさらに取り巻く $gamma$ サブユニットをもつLH2も確認されています。この複合体の各サブユニットには, バクテリオクロロフィル $a$ (BChl $a$) とカロテノイドなどの色素が結合しています。これらの色素は, LH2の主要な吸収帯であるB800 ($gamma$) とB850 ($alpha,beta$) を生み出します。特に, 内側のB850環に存在するBChl $a$色素間では強い励起子相互作用が働いています。この強い結合によって, LH2は広帯域で光を捕集できるだけでなく, B800からB850へのエネルギー移動, およびB850環内での伝達をピコ秒スケールという極めて高速かつ高効率に実現しています。ここでは, $alpha, beta, gamma$ からなるサブユニット9個からなる環状複合体を考えます。また, $alpha, beta, gamma$ がそれぞれ励起状態か基底状態かの2通りを考えるほか, それぞれの分子の振動も明示的に考慮します。まずハミルトニアンを定義します。
$
  H = H_"sys" + H_"bath" + H_"sys-bath"
$
ここで, $H_"sys"$ は9個の $alpha, beta, gamma$ の励起子に関するハミルトニアンで
$
  H_"sys" &= sum_(i=1)^9 lr([(E_alpha hat(c)_(alpha,i)^dagger hat(c)_(alpha,i) + E_beta hat(c)_(beta,i)^dagger hat(c)_(beta,i) + E_gamma hat(c)_(gamma,i)^dagger hat(c)_(gamma,i)) \
  &quad + lr([V_(alpha beta)^(1) (hat(c)_(alpha,i)^dagger hat(c)_(beta,i) + hat(c)_(beta,i)^dagger hat(c)_(alpha,i)) + V_(beta gamma)^(1) (hat(c)_(beta,i)^dagger hat(c)_(gamma,i) + hat(c)_(gamma,i)^dagger hat(c)_(beta,i)) \
  &quad quad quad quad + V_(gamma alpha)^(1) (hat(c)_(gamma,i)^dagger hat(c)_(alpha,i) + hat(c)_(alpha,i)^dagger hat(c)_(gamma,i)) ])
  \
  &quad + lr([V_(alpha alpha)^(1)( hat(c)_(alpha,i)^dagger hat(c)_(alpha,i+1) + hat(c)_(alpha,i+1)^dagger hat(c)_(alpha,i) ) + V_(beta beta)^(1)( hat(c)_(beta,i)^dagger hat(c)_(beta,i+1) + hat(c)_(beta,i+1)^dagger hat(c)_(beta,i) ) \
  &quad quad quad quad + V_(gamma gamma)^(1)( hat(c)_(gamma,i)^dagger hat(c)_(gamma,i+1) + hat(c)_(gamma,i+1)^dagger hat(c)_(gamma,i) ) ])
  \
  &quad + lr([V_(beta gamma)^2 (hat(c)_(beta,i)^dagger hat(c)_(gamma,i+1) + hat(c)_(gamma,i+1)^dagger hat(c)_(beta,i)) + V_(alpha beta)^2 (hat(c)_(alpha,i)^dagger hat(c)_(beta,i+1) + hat(c)_(beta,i+1)^dagger hat(c)_(alpha,i))])
  \
  &quad + [V_(alpha beta)^(3) (hat(c)_(alpha,i)^dagger hat(c)_(beta,i-1) + hat(c)_(beta,i-1)^dagger hat(c)_(alpha,i)) + V_(alpha beta)^(4) (hat(c)_(alpha,i-1)^dagger hat(c)_(beta,i+1) + hat(c)_(beta,i+1)^dagger hat(c)_(alpha,i-1))] \
  &quad + [V_(beta beta)^(2) (hat(c)_(beta,i+1)^dagger hat(c)_(beta,i-1)+ hat(c)_(beta,i-1)^dagger hat(c)_(beta,i+1)) + V_(gamma gamma)^(2) (hat(c)_(gamma,i-1)^dagger hat(c)_(gamma,i+1) + hat(c)_(gamma,i+1)^dagger hat(c)_(gamma,i-1))] ])
$
で与えます。ここで $i$ は環状複合体のサブユニットの番号で連続するラベルが隣接するサブユニットを指すようにします。また, $i+1$ と $i-1$ は9で割ったときの余りとしてください。結合定数は文献 @cupellini2016mennucci にてQM/MM計算により得られた分子間距離から見積もった値を採用しました。(#text([@fig:lh2-heatmap]))

#figure(
  caption: [LH2の励起子相互作用のヒートマップ可視化。$alpha(1), beta(1), gamma(1)$ をラベル $i$ に対応させると, $alpha(2), beta(2), gamma(2)$ は $i+1$ に対応します。また, $alpha(3), beta(3), gamma(3)$ は $i-1$ に対応します。#text([@fig:lh2-lattice])も参照してください。対角成分は $E_alpha = 13089 space "cm"^(-1), E_beta = 13051 space "cm"^(-1), E_gamma = 13350 space "cm"^(-1)$ です。],
  image("figures/lh2-interaction-mat.png", width: 60%),
) <fig:lh2-heatmap>

$H_"sys-bath" + H_"bath"$ は線形振電結合模型 (@sec:lvc) で記述します。
$
  &H_"sys-bath" + H_"bath" \
  &=
  sum_(x in {alpha, beta, gamma}) sum_(i=1)^9 sum_(xi=1)^(26) (
  (hbar omega_xi) / 2 (hat(P)_(xi,i,x))^2 + (hat(Q)_(xi,i,x) - sqrt(2S_xi) hat(c)_(x,i)^dagger hat(c)_(x,i))^2
  )
$
ここでファン・リース因子 $S_xi$ は文献 @shibl2017kuhn から採用しました。(#text([@tab:lh2-phonon]))
また調和振動子基底の準位は $d_xi=10$ までとりました。

#figure(
  caption: [LH2の振動モードの振動数とファン・リース因子。],
  grid(
    rows: 1,
    columns: 2,
    inset: 2mm,
table(
  columns: 3,
  align: (center, center, center),

  table.hline(),
  table.header(
    [$omega_xi ("cm"^(-1))$],
    [$S_xi$],
    [分類],
  ),
  table.hline(),

  [23.3],  [0.017], [分子内振動],
  [88.2],  [0.020], [分子内振動],
  [203.3], [0.056], [分子内振動],
  [361.6], [0.044], [分子内振動],
  [562.6], [0.021], [分子内振動],
  [748.2], [0.050], [分子内振動],
  [915.7], [0.051], [分子内振動],

  table.hline(),
),
table(
  columns: 3,
  align: (center, center, center),

  table.hline(),
  table.header(
    [$omega_xi ("cm"^(-1))$],
    [$S_xi$],
    [分類],
  ),
  table.hline(),

  [25],  [0.106], [熱浴フォノン],
  [50],  [0.081], [熱浴フォノン],
  [75],  [0.065], [熱浴フォノン],
  [100], [0.050], [熱浴フォノン],
  [125], [0.037], [熱浴フォノン],
  [150], [0.028], [熱浴フォノン],
  [175], [0.021], [熱浴フォノン],
  [200], [0.016], [熱浴フォノン],
  [225], [0.013], [熱浴フォノン],
  [250], [0.010], [熱浴フォノン],
  [275], [0.008], [熱浴フォノン],
  [300], [0.007], [熱浴フォノン],
  [325], [0.006], [熱浴フォノン],
  [350], [0.005], [熱浴フォノン],
  [375], [0.004], [熱浴フォノン],
  [400], [0.004], [熱浴フォノン],
  [425], [0.003], [熱浴フォノン],
  [450], [0.003], [熱浴フォノン],
  [475], [0.003], [熱浴フォノン],

  table.hline(),
)
  ),
) <tab:lh2-phonon>

行列積状態の計算を実行するため, #text([@fig:lh2-lattice])に示すように, 環状複合体にラベルをつけて#text([@fig:lh2-ring])に示すように一次元上に配置します。このとき, それぞれの分子に結合する振動モード26個を間に配置しました。この行列積状態の長さは $27 times (26+1) = 729$ に達し, ヒルベルト空間の大きさは $(2 times 10^26)^27$ に達するほどの巨大な系です。初期状態は#text([@fig:lh2-ring])に示すように, $5$ 番目のユニットのB800 ($gamma$) が励起した状態としました。振動状態の初期状態はすべての振動モードが基底状態にあるとしました。#footnote([これはゼロ温度に対応しています。有限温度の初期状態を用意するには補助サイトを導入し $-beta/2$ だけ虚時間発展し部分対角和を取ることで $exp(-beta H)$ を求める方法などがあります。@ren2018kin-licchan 
他にも最小エンタングル典型熱状態 (minimally entangled typical thermal state; METTS) と呼ばれるサンプリング手法もあります。@stoudenmire2010white
密度行列に基づく手法全般については、#text([@sec:radical-pair])で無限温度における熱平衡密度行列を用いる方法を紹介します。])
結合次元 $m=30$ によるシミュレーションの結果を#text([@fig:lh2-population])に示します。励起子が光捕集複合体を一周するのに900 fs程度かかりました。また, 900 fsにおいては, 励起子の45%が内側のB850環に留まっている様子が見られました。

#figure(
  caption: [光捕集複合体 II (LH-2) の電子励起子移動の占有数の時間発展。初期状態は $5"-"gamma$ が電子励起した状態としました。],
  image("figures/exp_bw_subplots.png", width: 95%),
) <fig:lh2-population>
