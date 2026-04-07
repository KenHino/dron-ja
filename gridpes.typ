#import "macro.typ": substack
#import "@preview/fletcher:0.5.8" as fletcher: diagram, node, edge
#import "@preview/physica:0.9.7": ket, bra, braket, hbar

=== グリッドベースのポテンシャル面 <sec:grid-mpo>

本節の内容は主論文@hino2024kurashige[]に基づいています。#text([@sec:anharm-coord])では, テイラー展開に基づく非調和振動子系を考えました。ここでは#text([@sec:grid-pes])で説明したグリッドベースのポテンシャル面を用いた非調和振動子系を考えます。多体波動関数を行列積状態で表現するとき, 多体演算子は行列積演算子で表現することで統一的な実装で効率よく計算できることを#text([@sec:mpo])で見てきました。@eq:grid-tensor-operator に示したテンソル $V_(sigma_i sigma_j sigma_k)$ を行列積演算子に変換してみましょう。まず, 完全次元のテンソル $V_(sigma_1 sigma_2 dots.c sigma_f)$ を行列積演算子に変換することを考えます。グリッド基底を用いたときにポテンシャル演算子は対角行列となるため, 行列積演算子も対角的な形式で表現できます。
$
substack(V, sigma_1^prime sigma_2^prime dots.c sigma_N^prime, sigma_1 sigma_2 dots.c sigma_f) 
&= V_(sigma_1 sigma_2 dots.c sigma_f) delta_(sigma_1 sigma_1^prime) delta_(sigma_2 sigma_2^prime) dots.c delta_(sigma_f sigma_f^prime)
\
&=
substack(W, sigma_1, 1 beta_1) delta_(sigma_1 sigma_1^prime)
substack(W, sigma_2, beta_1 beta_2) delta_(sigma_2 sigma_2^prime)
dots.c
substack(W, sigma_f, beta_(f-1) 1) delta_(sigma_f sigma_f^prime)
\
&
=
#block(
diagram(
  node-stroke: .2em,
  node-fill: red.lighten(80%),
  node-shape: fletcher.shapes.rect,
  spacing: 1.5em,
  edge-stroke: .2em,
  node((0,0), [$W_1$], corner-radius: 0.5em, width: 2em),
  edge((0,0), (1,0), [$beta_1$], "-"),
  edge((0,0), (-0.5,-1), [$sigma_1$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((-0.5,-1), "d,d"),
  edge((-0.5,-1), "u"),
  node((1,0), [$W_2$], corner-radius: 0.5em, width: 2em),
  edge((1,0), (2,0), [$beta_2$], "-"),
  edge((1,0), (.5,-1), [$sigma_2$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((.5,-1), "d,d"),
  edge((.5,-1), "u"),
  node((2,0), [$W_3$], corner-radius: 0.5em, width: 2em),
  edge((2,0), (3,0), [$beta_3$], "-"),
  edge((2,0), (1.5,-1), [$sigma_3$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((1.5,-1), "d,d"),
  edge((1.5,-1), "u"),
  node((3,0), [$W_4$], corner-radius: 0.5em, width: 2em),
  edge((3,0), (4,0), [$beta_4$], "-"),
  edge((3,0), (2.5,-1), [$sigma_4$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((2.5,-1), "d,d"),
  edge((2.5,-1), "u"),
  node((4,0), [$W_5$], corner-radius: 0.5em, width: 2em),
  edge((4,0), (3.5,-1), [$sigma_5$], "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((3.5,-1), "d,d"),
  edge((3.5,-1), "u"),
)
)
$ <eq:grid-mpo>
この対角的な行列積演算子を*グリッド行列積演算子 (grid-based matrix product operator; Grid-MPO)* と命名します。そして, グリッド行列積演算子の期待値は次式で表現されます。
$
braket(Psi, hat(V), Psi) =
#block(
diagram(
  node-stroke: .2em,
  node-fill: green.lighten(80%),
  spacing: 1.5em,
  edge-stroke: .2em,
  node((-0.5,1), [$C$], radius: 1em),
  edge((-0.5,1), "r", [$alpha_1$], "-"),
  edge((-0.5,1), "u", [$sigma_1$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
  node((.5,1), [$C$], radius: 1em),
  edge((.5,1), "r", [$alpha_2$], "-"),
  edge((.5,1), "u", [$sigma_2$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
  node((1.5,1), [$C$], radius: 1em),
  edge((1.5,1), "r", [$alpha_3$], "-"),
  edge((1.5,1), "u", [$sigma_3$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
  node((2.5,1), [$C$], radius: 1em),
  edge((2.5,1), "r", [$alpha_4$], "-"),
  edge((2.5,1), "u", [$sigma_4$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
  node((3.5,1), [$C$], radius: 1em),
  edge((3.5,1), "u", [$sigma_5$], "-", label-pos: 50%, label-side: left, label-sep: 0em),
  node((0,0), [$W_1$], corner-radius: 0.5em, width: 2em, fill: red.lighten(80%)),
  edge((0,0), (1,0), [$beta_1$], "-"),
  edge((0,0), (-0.5,-1), "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((-0.5,-1), "d,d"),
  edge((-0.5,-1), "u"),
  node((1,0), [$W_2$], corner-radius: 0.5em, width: 2em, fill: red.lighten(80%)),
  edge((1,0), (2,0), [$beta_2$], "-"),
  edge((1,0), (.5,-1), "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((.5,-1), "d,d"),
  edge((.5,-1), "u"),
  node((2,0), [$W_3$], corner-radius: 0.5em, width: 2em, fill: red.lighten(80%)),
  edge((2,0), (3,0), [$beta_3$], "-"),
  edge((2,0), (1.5,-1), "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((1.5,-1), "d,d"),
  edge((1.5,-1), "u"),
  node((3,0), [$W_4$], corner-radius: 0.5em, width: 2em, fill: red.lighten(80%)),
  edge((3,0), (4,0), [$beta_4$], "-"),
  edge((3,0), (2.5,-1), "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((2.5,-1), "d,d"),
  edge((2.5,-1), "u"),
  node((4,0), [$W_5$], corner-radius: 0.5em, width: 2em, fill: red.lighten(80%)),
  edge((4,0), (3.5,-1), "-", label-pos: 150%, label-side: left, label-sep: -0.5em),
  edge((3.5,-1), "d,d"),
  edge((3.5,-1), "u"),
  node((-0.5,-2), [$C^ast$], radius: 1em),
  edge((-0.5,-2), "r", [$alpha_1^prime$], "-"),
  edge((-0.5,-2), "d", [$sigma_1^prime$], "-", label-pos: 50%, label-side: right, label-sep: 0em),
  node((.5,-2), [$C^ast$], radius: 1em),
  edge((.5,-2), "r", [$alpha_2^prime$], "-"),
  edge((.5,-2), "d", [$sigma_2^prime$], "-", label-pos: 50%, label-side: right, label-sep: 0em),
  node((1.5,-2), [$C^ast$], radius: 1em),
  edge((1.5,-2), "r", [$alpha_3^prime$], "-"),
  edge((1.5,-2), "d", [$sigma_3^prime$], "-", label-pos: 50%, label-side: right, label-sep: 0em),
  node((2.5,-2), [$C^ast$], radius: 1em),
  edge((2.5,-2), "r", [$alpha_4^prime$], "-"),
  edge((2.5,-2), "d", [$sigma_4^prime$], "-", label-pos: 50%, label-side: right, label-sep: 0em),
  node((3.5,-2), [$C^ast$], radius: 1em),
  edge((3.5,-2), "d", [$sigma_5^prime$], "-", label-pos: 50%, label-side: right, label-sep: 0em),
)
)
$ <eq:mps-grid-mpo-expectation-value>

グリッド行列積演算子は行列積演算子と同じ高々脚を3本もつようなテンソルトレインで記述できます。したがって, #text([@sec:tt-svd])で説明した左端から特異値分解を逐次的に適用する方法で圧縮しながら構築できます。また, この方法は対角成分のみを圧縮するため, 演算子のエルミート性を保ちます。

ここで, 分子の多次元曲面がどれほど高効率にテンソルトレインで圧縮できるのかという興味がわきます。そこで, ホルムアルデヒド分子 $"H"_2"CO"$ の6つの基準振動モードで張られる6次元ポテンシャルを一自由度あたり $d=9$ 個の離散変数基底グリッドを用いて, $9^6=53thin 1441$ 点からなるポテンシャル面を構築しました。電子状態計算には`BAGEL`ソフトウェア@shiozaki2018shiozaki で`B3LYP`汎関数と`def2-SVP`基底関数を用いて行いました。得られたポテンシャルエネルギーデータを含む多次元配列に対して, 特異値分解を適用してテンソルトレイン分解を行い, 再現率 (fidelity) 
$
  1-epsilon_"F" = 1-(||V_"exact" - V_"tensor-train"||_F) / (||V_"exact"||_F)
$
で評価しました。また, 特異値分解の寄与率
$
  r_p = (sum_(k=1)^(M_p) lambda_k^2) / (sum_(k=1) lambda_k^2)
$
を0.9から1.0まで変化させました。結果を#text([@tab:grid-pes-tensor-train-decomposition-result])に示します。特異値分解による切り捨てをしない場合, 最大の結合次元は $9^3=729$ となります。一方で, 例えば99.9%の再現率を達成するためには, 結合次元は $17$ 程度で済むことがわかりました。クリロフ部分空間法を使う場合, 結合次元 $m$ の行列積演算子との計算量は $cal(O)(m^3M + m^2 M^2)$ です。グリッドポテンシャルを用いる場合, $M$ は $m$ と同等のスケールに達するため, この圧縮が有効であることがわかります。

#show table.cell.where(y: 0): set text(fill: black)
#figure(
  caption: [
    $"H"_2"CO"$ 分子の6次元ポテンシャル面のテンソルトレイン分解結果。テンソルトレインのサイト割り当ては, 調和振動子の振動数の昇順にしています。
  ],
  table(
    columns: 8,
    fill: (_, y) => if y <= 1 { rgb("#eeeeee") } else { none },
    stroke: (_, y) => if y <= 1 {
      none
    },
    

    // 上の罫線
    table.hline(),

    // ヘッダ（2 行）: セルは行優先順に並べる
    table.header(
      // 1 行目
      table.cell(colspan: 5)[#text(fill: black)[行列積演算子の結合次元]],
      [#text(fill: black)[寄与率]],
      [#text(fill: black)[再現率]],
      [#text(fill: black)[$substack(W, sigma_p, beta_(p-1) beta_p)$ の最大大きさ]],

      // 2 行目
      [$M_1$],
      [$M_2$],
      [$M_3$],
      [$M_4$],
      [$M_5$],
      [$r_p$],
      [$1 - epsilon_F$],
      [],
    ),

    // ヘッダの下の罫線
    table.hline(),

    // 以下, データ行（8 列×行数）をそのまま並べる

    // 1  1  1  1  1  --  74.48090 %  9
    [1], [1], [1], [1], [1],
    [--],
    [74.48090 %],
    [$9$],

    // 2  3  4  3  3  0.9  92.88272 %  108
    [2], [3], [4], [3], [3],
    [0.9],
    [92.88272 %],
    [$108$],

    // 2  6  9  6  3  0.99  98.97093 %  486
    [2], [6], [9], [6], [3],
    [0.99],
    [98.97093 %],
    [$486$],

    // 3  10  17  11  5  0.999  99.90942 %  1,683
    [3], [10], [17], [11], [5],
    [0.999],
    [99.90942 %],
    [$1thin 683$],

    // 5  19  36  18  6  0.9999  99.99277 %  6,156
    [5], [19], [36], [18], [6],
    [0.9999],
    [99.99277 %],
    [$6thin 156$],

    // 8  52  103  38  8  0.99999  99.99878 %  48,204
    [8], [52], [103], [38], [8],
    [0.99999],
    [99.99878 %],
    [$48thin 204$],

    // 9  81  729  81  9  1.0 (Exact)  100.00000 %  (9^6 =) 531,441
    [9], [81], [729], [81], [9],
    [1.0 (Exact)],
    [100.00000 %],
    [$(9^6 =) 531thin 441$],
    // 下の罫線
    table.hline(),
  )
) <tab:grid-pes-tensor-train-decomposition-result>

さて, グリッド行列積演算子が効率よくポテンシャル面を圧縮できることがわかったので, 自由度をひろげてみます。これ以上の自由度を扱うには, $n$ モード表現のグリッドポテンシャル@eq:n-mode-potential を用いるのが現実的です。しかしながら, $n$ モード表現 $binom(f,n)$ 項のグリッド行列積演算子が現れ, これをすべて波動関数に作用させるのは膨大な時間を要します。ここでは#text([@sec:svd-qr-mpo])で説明した行列積演算子の和を, ふたたび一つの行列積演算子で表す方法を $n$ モード表現のグリッド行列積演算子に適用する方法を考えます。ここでは, 例として $V_(sigma_1 sigma_3 sigma_5) + V_(sigma_2 sigma_4 sigma_6)$ のような異なる自由度に脚をもつようなグリッド行列積演算子の和を考えます。まず, $V_(sigma_1 sigma_3 sigma_5)$ と $V_(sigma_2 sigma_4 sigma_6)$ をそれぞれテンソルトレイン分解によりグリッド行列積演算子に変換します。
$
  V_(sigma_1 sigma_3 sigma_5) = hat(W)_1^(sigma_1) hat(W)_3^(sigma_3) hat(W)_5^(sigma_5)\
  V_(sigma_2 sigma_4 sigma_6) = hat(W)_2^(sigma_2) hat(W)_4^(sigma_4) hat(W)_6^(sigma_6)
$
ここで次のような恒等コアテンソルを定義します。
$
  hat(I)_j^(sigma_j) := I(beta_(j-1), sigma_j, beta_j) := delta_(beta_(j-1) beta_j) space (forall sigma_j)
$
すると, 
$
  V_(sigma_1 sigma_3 sigma_5) = hat(W)_1^(sigma_1) hat(I)_2^(sigma_2) hat(W)_3^(sigma_3) hat(I)_4^(sigma_4) hat(W)_5^(sigma_5) hat(I)_6^(sigma_6)
  \
  V_(sigma_2 sigma_4 sigma_6) = hat(I)_1^(sigma_1) hat(W)_2^(sigma_2) hat(I)_3^(sigma_3) hat(W)_4^(sigma_4) hat(I)_5^(sigma_5) hat(W)_6^(sigma_6)
$
のように形式的に書けます。@eq:sum-of-mpo-code-def と同じようにして, 
$
  &V_(sigma_1 sigma_3 sigma_5) + V_(sigma_2 sigma_4 sigma_6) \
  &= 
  mat(delim: "[", hat(W)_1^(sigma_1), hat(I)_1^(sigma_1))
  mat(delim: "[", hat(I)_2^(sigma_2), 0;
                  0, hat(W)_2^(sigma_2))
  mat(delim: "[", hat(W)_3^(sigma_3), 0;
                  0, hat(I)_3^(sigma_3))
  mat(delim: "[", hat(I)_4^(sigma_4), 0;
                  0, hat(W)_4^(sigma_4))
  mat(delim: "[", hat(W)_5^(sigma_5), 0;
                  0, hat(I)_5^(sigma_5))
  mat(delim: "[", hat(I)_6^(sigma_6);
                  hat(W)_6^(sigma_6))
$
となり, 一つのグリッド行列積演算子で表すことができます。ここで, もし左右の共通コアテンソルが共通していれば, これをQR分解したときに自動的にランクを削ぎ落とすことができます。ここまでくると一般化も容易で, $binom(f, n)$ 項のグリッド行列積演算子の和も同じように一つのグリッド行列積演算子で表すことができます。そして一つにまとめたグリッド行列積演算子をQR分解で左右正準系 (@eq:ortho-centre-twodot) にしてから, 2サイト直交中心の特異値分解による切り捨てを端から掃引する方法 (@eq:svd-2dot) で圧縮できます。#footnote([実践的には, $binom(f,n)$ を一度にまとめて特異値分解を実行するのは計算量の観点で難しいので, $n=3$ なら50程度のグリッド演算子をまとめて圧縮し, さらに圧縮したグリッド演算子をまとめて圧縮するというように繰り返します。])#footnote([波動関数のときと異なり, ポテンシャル演算子はノルムが1になりません。したがって, 左右正準系を作りノルムを直交中心にすべておしつけると, 直交中心だけノルムが非常に大きい, あるいは小さいという状況に陥りやすいです。特異値分解の切り捨てはテンソル全体のノルムに依存しません。したがって, ノルムだけ別のスカラー値として保存しておいて, 圧縮後にすべてのテンソルに分配するとそのあとの量子多体計算での数値安定性が向上します。])

さて, 実践計算としてグリッドポテンシャルを用いる恩恵が大きい系として, 水のクラスターの振動状態計算を考えます。具体的には, Eigen陽イオン (Eigen cation) $"H"_3"O"^(+)("H"_2"O")_3$ と呼ばれる系で @eigen1964eigen, これは水素結合で連なった水の最小公倍数的なクラスターとして知られており, 水が水素をリレーするグロッタス機構 (Grotthuss mechanism) @agmon1995agmon の中心的な役割を果たしています。#footnote([このほかに, Zundel陽イオン (Zundel cation) $"H"^+("H"_2"O")_2$ と呼ばれるクラスターも知られています。@zundel1968metzger])

前節で, 局在化座標が非調和ポテンシャルをテンソルネットワークで扱う上では重要であることがわかったので, 今回も局在化座標を用います。まずグループ分割は#text([@fig:eigen-group])のようにしました。ここで, 中心の酸素原子は系の並進自由度を取り除くために固定しました。この局在化座標のうち, 振動周波数が $500 space "cm"^(-1)$ 以上の振動モードを対象に量子多体計算を実行し実験の赤外分光スペクトルを再現できるかを検証します。

#figure(
  caption: [Eigen陽イオンの局在化モードのグループ分割#footnote([Reprinted with permission from @hino2024kurashige. Copyright 2024 American Chemical Society.])],
  image("figures/eigen-group.pdf", width: 30%),
) <fig:eigen-group>

計算に用いた局在化座標の18個の振動モードを#text([@tab:eigen-mode])に示します。
$18$次元のポテンシャル面を全点でエネルギー計算するのは現実的ではないので, $3$モード表現のグリッドポテンシャルを用います。得られた $3$モード表現のグリッドポテンシャルをこれまでに説明してきた方法で一つのグリッド行列積演算子に変換しました。圧縮後のグリッド行列積演算子の結合次元を #text([@fig:eigen-grid-mpo-dimension])に示します。#text([@sec:tt-svd])で説明したように, 局所的な特異値分解の切り捨ての寄与率が $r$ のとき, 大域的な $f$ サイトの圧縮率は $r/sqrt(f-1)$ となることに注意します。また実用的には, $binom(18, 3)=816$ 個のグリッド行列積演算子を一度にすべて足して圧縮するのは困難なので, 50個ずつまとめて圧縮し, さらに圧縮したグリッド行列積演算子をまとめて圧縮するというように繰り返しました。そのため実際の圧縮率は $r/sqrt(f-1)$ よりも小さくなっているはずです。したがって, 寄与率 $r$ は6次元ポテンシャルの例よりも厳しく設定する必要があります。それでもなお, 結合次元最大 $15$ の行列積演算子 $816$ 個を足して圧縮したものが結合次元 $300$ 程度で表現できることがわかります。

#figure(
  caption: [Eigen陽イオンの局在化振動モード#footnote([Reprinted with permission from @hino2024kurashige. Copyright 2024 American Chemical Society.])],
  table(
      columns: (1.9fr, 3fr, 1.8fr, 1fr, 1.6fr),
      align: (center, center, center, center, center),

      table.hline(),

      // ヘッダ
      table.header(
        [行列積状態のサイト割り当て],
        [振動の分類],
        [変位ベクトル],
        [周波数 [cm⁻¹]],
        [グリッド点数 $N$],
      ),

      table.hline(),

      // 1 行目
      [1, 4, 16],
      [$"H"_2"O"$ 変角振動],
      image("figures/h2o-scissor.pdf", height: 10mm),
      [$tilde$1620],
      [9, 9, 9],

      // 2 行目
      [2, 5, 17],
      [$"H"_2"O"$ 対称伸縮振動],
      image("figures/h2o-sym-str.pdf", height: 10mm),
      [$tilde$3790],
      [9, 9, 9],

      // 3 行目
      [3, 6, 18],
      [$"H"_2"O"$ 非対称伸縮振動],
      image("figures/h2o-antisym-str.pdf", height: 10mm),
      [$tilde$3880],
      [9, 9, 9],

      // 4 行目
      [7],
      [$"H"_3"O"^(+)$ 対称面内変角振動],
      image("figures/eigen-sym-inner.pdf", height: 10mm),
      [700],
      [15],

      // 5 行目
      [8, 9],
      [$"H"_3"O"^(+)$ 非対称面外変角振動],
      image("figures/eigen-antisym-outer.pdf", height: 10mm),
      [$tilde$920],
      [15, 15],

      // 6 行目
      [10],
      [$"H"_3"O"^(+)$ 対称面外変角振動],
      image("figures/eigen-sym-outer.pdf", height: 10mm),
      [1142],
      [9],

      // 7 行目
      [11, 12],
      [$"H"_3"O"^(+)$ 非対称面内変角振動],
      image("figures/eigen-antisym-inner.pdf", height: 10mm),
      [$tilde$1610],
      [9, 9],

      // 8 行目
      [13, 14],
      [$"H"_3"O"^(+)$ 非対称面内伸縮振動],
      image("figures/eigen-antisym-str.pdf", height: 10mm),
      [$tilde$2710],
      [9, 9],

      // 9 行目
      [15],
      [$"H"_3"O"^(+)$ 対称面内伸縮振動],
      image("figures/eigen-sym-str.pdf", height: 10mm),
      [2985],
      [9],

      table.hline(),
    )
) <tab:eigen-mode>

#figure(
  caption: [Eigen陽イオンのグリッド行列積演算子の結合次元],
  image("figures/mpo_bond_dimension_vs_site_bw.pdf", width: 80%),
) <fig:eigen-grid-mpo-dimension>

さて, こうして得られた行列積演算子を用いて, 赤外吸収スペクトルを@eq:absorption-spectrum によって計算します。そのためには, ポテンシャル面と同様に双極子モーメント曲面 (dipole moment surface; DMS) を用意する必要があります。電子状態計算をするとエネルギーと双極子モーメントがどちらも得られるので, 本質的にグリッドポテンシャルからグリッド行列積演算子を構築することと, グリッド双極子モーメント曲面からグリッド行列積演算子を構築することは同じです。ただし, 双極子モーメントは $x,y,z$ 方向の値をもつベクトル量であるため, 三つのグリッド行列積演算子を用意する必要があります。まず, 振動基底状態の波動関数として, 調和振動子近似のランク1の基底状態波動関数 $ket(psi_"gs")$ を用意しました。#footnote([密度行列繰り込み群による変分最適化で基底状態を用意するのが理想ですが, この系の3モード表現による多次元曲面の外挿ではポテンシャル面に非物理的な穴があいているようで, うまくいきませんでした。おそらく低周波振動モードが $n$ モード表現では適切に外挿できないのだと思います。こういったポテンシャル面に穴が空いているような場合, 振動配置間相互作用 (vibrational configurational interaction; VCI) のような静的な固有値計算ではエネルギー準位を予測するのは困難です。])
次に, 得られた振動基底状態に双極子演算子を作用させます。作用方法は#text([@sec:variational-operator-action])で説明した変分的に求める方法を用いました。これを $x,y,z$ の3方向に対して行い三つの初期波動関数 $hat(mu)_x ket(psi_"gs"), hat(mu)_y ket(psi_"gs"), hat(mu)_z ket(psi_"gs")$ とそのノルムを得ました。それぞれの初期波動関数を#text([@sec:tdvp])で説明した時間依存変分原理に基づいて $500$ または $1000 space "fs"$ 時間発展させ, @eq:t2-trick により $T=1000$ または $2000 space "fs"$ までの自己相関関数 $a_x (t), a_y (t), a_z (t)$ を得ました。窓関数として $g(t) = exp(-t^2 / (T/4)^2)$ を用いて逆フーリエ変換し, 周波数と初期波動関数のノルムの2乗の積を取り, $x,y,z$ 方向の赤外吸収スペクトル強度 $I_x (omega), I_y (omega), I_z (omega)$ を得ました。(@eq:ir-spectrum-intensity 参照)
実験的な赤外吸収スペクトル @wolke2016johnson @esser2018kaledin, および計算によって得られた $I(omega) = I_x (omega) + I_y (omega) + I_z (omega)$ の比較を#text([@fig:eigen-ir-spectrum])に示します。ここで, $2600 space "cm"^(-1)$ 付近のメイン吸収ピーク位置が合うように振動ゼロ点エネルギーを $E_0 = 2.625$ eV に換算しました。また, Schröderらによる多層多配置時間依存ハートリー (ML-MCTDH) の計算結果も比較に示しました。@schroder2022vendrell-1 #footnote([ML-MCTDHは階層タッカー形式の波動関数で時間依存変分原理によって時間発展させたものです。ポテンシャル面は多球面座標 (polyspherical coordinates) で表現した33自由度からなり, マルコフ連鎖モンテカルロ法でサンプリングされた構造点をCP分解形式の積和演算子でフィッティングしています。この量子動力学計算には数週間を要するとコメントされていました。一方でMPS+3MR Grid MPOの計算はGPUを用いることで半日程度で計算できます。])
$1800 space "cm"^(-1)$ 付近や $2300 space "cm"^(-1)$ 付近のピークは, 調和振動子近似では再現できないようなピークで, 中心の $"H"_3"O"^(+)$ の局在化振動とその周りの$"H"_2"O"$ の振動が結合するようなピークです。(#text([@tab:eigen-mode])にもこの周波数に対応するモードはないことからもわかります。)
こうした吸収ピークも含め, 計算によって得られた赤外吸収スペクトルは実験的な赤外吸収スペクトルをよく再現していることがわかります。
// 行列積状態の結合次元 $m$ の依存性に注目すると $m=100$ と $m=150$ で吸収ピークに与える影響は大差ないことがわかりました。
//よってグリッドポテンシャルの振動計算では, 行列積状態の結合次元 $m$ よりも行列積演算子の結合次元 $M$ の方が支配的になる可能性があります。

#figure(
  caption: [Eigen陽イオンの赤外吸収スペクトル],
  image("figures/eigen_spec_bw.pdf", width: 90%),
) <fig:eigen-ir-spectrum>

