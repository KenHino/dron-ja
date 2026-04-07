#import "@preview/physica:0.9.7": ket, bra, braket, hbar
#import "@preview/algorithmic:1.0.6" as algorithmic: style-algorithm, algorithm-figure
#import "@preview/fletcher:0.5.8" as fletcher: diagram, node, edge
#import "macro.typ": H1, N14, C13, F19, P31

= 化学と量子多体系 <chp:manybody>

== 化学に現れる量子準位
#figure(
  caption: "各量子準位におけるエネルギー・時間スケールの概略図",
  rect(image("figures/energylevels.pdf"), width: 75%),
) <fig:energy-level>

我々の興味を集める化学には様々な量子準位が潜んでおり, それらの量子準位が互いに複雑に相互作用し絡み合いながら, 現象を決定づけています。#text([@fig:energy-level])に化学系における代表的な量子準位を示しました。まず化学者の最も強い興味を集めるのは電子準位でしょう。この領域は可視光領域を含み, 有機ELデバイスなど産業的にも様々応用されます。電子状態計算 (electronic structure calculation) はハートリー・フォック (Hartree--Fock) 法や密度汎関数理論 (density functional theory; DFT) をはじめとする平均場近似 (mean-field approximation) から, より高精度な, 結合クラスター (coupled-cluster; CC) 法や配置間相互作用 (configuration interaction; CI) 法, そしてそれらの摂動補正まで様々な手法が確立されています。原子核運動と電子運動が分離可能であるとしたボルン・オッペンハイマー (Born--Oppenheimer) 近似のもとで電子準位をより詳細にみると, 分子を構成する $N$ 個の原子核の3次元座標に依存して, $3N$ 次元のポテンシャルエネルギー曲面 (potential energy surface; PES) が構築されます。この多次元曲面に駆動されることで原子核は運動するため, この多次元曲面を完全に理解できれば安定な化学構造を予言できます。特に, 安定な平衡構造近辺では原子核は量子力学的な波として振動しており, この振動が電子状態間の正確な遷移確率や緩和定数, そして温度依存性などを決定づけています。例えば, 光合成系では太陽光を吸収した光捕集複合体はその励起子を転送していきますが, その転送に際し, たんぱく質内の複雑な分子振動が熱浴として振る舞いその励起子を緩和させていきます。ポテンシャル面は分子全体の回転に対して不変であるにも拘わらず, 運動エネルギー項に由来して分子の回転運動もまた振動運動と同様に量子準位を構成しています。例えば, 正確な振動・回転計算は定性的に解釈不能な分子固有の「指紋」の由来を同定し, 分光実験に解釈を与えます。電子励起状態である多重項状態において, 相対論の範疇では電子のスピン角運動量が軌道角運動量と相互作用しています。あるいは電子スピン同士の磁気双極子相互作用や外部磁場とのゼーマン相互作用によっても多重項準位の縮退が解け, 新たな量子準位を構成することがあります。例えば, 渡り鳥は眼球で光吸収したたんぱく質内の電子スピンと核スピンと地磁気の多体相互作用による異方性を利用して方角を認識しているという仮説もあります。このように, 化学系は多様で興味深い量子準位に満ち溢れており, その振る舞いをコンピュータ一つで解明したり, 実験的事実に解釈を与えうるのが量子多体化学の面白みです。

== 多体波動関数の基底展開
量子多体系 (quantum many-body system) を素直にコンピュータで扱うには, 一般に波動関数を次式のように基底展開することで有限次元の問題に帰着させます。
$
  ket(Psi)
  &= sum_(bold(sigma)) C_(bold(sigma)) ket(bold(sigma)) \
  &= sum_(sigma_1=1)^(d_1) sum_(sigma_2=1)^(d_2) dots.c sum_(sigma_N=1)^(d_N) C_(sigma_1 sigma_2 dots.c sigma_N)
  ket(sigma_1) times.o ket(sigma_2) times.o dots.c times.o ket(sigma_N)
$ <eq:manybody>
ここで, それぞれの基底の重み係数 $C_(bold(sigma)) in bb(C)^(d_1 times d_2 times dots.c times d_N)$ の要素数, すなわち系のヒルベルト (Hilbert) 空間の大きさは $cal(O)(d^N)$ で系の自由度 $N$ に対して指数関数的に増大するという「*次元の呪い (curse of dimensionality)*」に直面します。この重み係数は一般には一次元配列として扱われ, 波動関数もベクトルとして扱います。例えば, $N=3, d=2$ の場合, 波動関数は三つの二準位系を表し, 以下のような長さ $2^3=8$ の列ベクトルで表現します。または, 各次元の長さが2の3次元配列として表現することもできます。
$
  ket(Psi)
  &= C_(1 1 1) ket(1 1 1) + C_(1 1 2) ket(1 1 2) + C_(1 2 1) ket(1 2 1) + C_(1 2 2) ket(1 2 2) \
  &quad + C_(2 1 1) ket(2 1 1) + C_(2 1 2) ket(2 1 2) + C_(2 2 1) ket(2 2 1) + C_(2 2 2) ket(2 2 2)
  \
  &= C_(1 1 1) mat(delim: "[", 1; 0; 0; 0; 0; 0; 0; 0)
  + C_(1 1 2) mat(delim: "[", 0; 1; 0; 0; 0; 0; 0; 0)
  + C_(1 2 1) mat(delim: "[", 0; 0; 1; 0; 0; 0; 0; 0)
  + C_(1 2 2) mat(delim: "[", 0; 0; 0; 1; 0; 0; 0; 0)
  \
  &quad + C_(2 1 1) mat(delim: "[", 0; 0; 0; 0; 1; 0; 0; 0)
  + C_(2 1 2) mat(delim: "[", 0; 0; 0; 0; 0; 1; 0; 0)
  + C_(2 2 1) mat(delim: "[", 0; 0; 0; 0; 0; 0; 1; 0)
  + C_(2 2 2) mat(delim: "[", 0; 0; 0; 0; 0; 0; 0; 1)
  \
  &= mat(delim: "[",
    C_(1 1 1),
    C_(1 1 2),
    C_(1 2 1),
    C_(1 2 2),
    C_(2 1 1),
    C_(2 1 2),
    C_(2 2 1),
    C_(2 2 2);
  )^top \
  &
  #text(size: 1em, baseline: -7pt)[$=$]
  quad
  #align(left,
  diagram(
	  node-stroke: 0.1em,
    node((0.3,-0.3), [$mat(delim: "[",
      C_(2 1 1),
      C_(2 1 2);
      C_(2 2 1),
      C_(2 2 2),
    )$], shape: fletcher.shapes.rect, fill: none, stroke: 0em, width: 3.8em, height: 1.8em),
    node((0,0), [$mat(delim: "[",
      C_(1 1 1),
      C_(1 1 2);
      C_(1 2 1),
      C_(1 2 2),
    )$], shape: fletcher.shapes.rect, fill: white.transparentize(20%), stroke: 0em, width: 3.8em, height: 1.8em),
  ))
$
一体の基底 $ket(sigma_i)$ の選択はどの量子準位に注目するかに依存します。その代表例を#text([@tab:basis])に示しました。#footnote([物性物理学の凝縮系における第一原理計算で用いられる平面波基底も基底の一つとして挙げられるが, 本書では「量子多体化学」に焦点を当てるため, 密度汎関数理論を含め, 詳しくは触れません。])
一般に量子多体計算で扱う波動関数の代数は, 基底に依存せず同じ形式で議論を進めることができます。なお, 電子状態計算をはじめとするフェルミオン系では, 波動関数を*ハートリー積 (Hartree product)* ではなく, 反対称性を組み込むために行列式で展開する必要があり, 符号の取り扱いに注意が必要ですが, 基本的な考え方は同じです。次節以降でそれぞれの基底についてより詳しく見ていきます。

#figure(
  caption: [基底の例],
  table(
    columns: (2.5fr, 2.5fr, 5fr),
    align: left,
    table.header([系], [準位 (離散化) 数 $d$], [基底の種類例]),
    [分子軌道法], [4], [$ket("vac"), ket(arrow.b), ket(arrow.t), ket(arrow.b arrow.t)$],
    [電子準位基底], [2-10], [$ket("電子状態" 1), ket("電子状態" 2), dots.c, ket("電子状態" d)$],
    [調和振動子基底], [8-16], [$ket(v=0), ket(v=1), dots.c, ket(v=d)$],
    [グリッド基底], [10-200], [$ket(x_1), ket(x_2), dots.c, ket(x_d)$],
    [電子スピン],[2],[$ket(arrow.b), ket(arrow.t)$],
    [2電子スピン],[4],[$ket(S)$, $ket(T_+)$, $ket(T_0)$, $ket(T_-)$],
    [#N14 原子核スピン], [3], [$ket(m_I=1)$, $ket(m_I=0)$, $ket(m_I=-1)$],
  )
) <tab:basis>
