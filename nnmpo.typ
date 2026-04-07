#import "macro.typ": substack
#import "@preview/fletcher:0.5.8" as fletcher: diagram, node, edge
#import "@preview/physica:0.9.7": ket, bra, braket, hbar

#show quote.where(block: true): block.with(stroke: (left:2pt + gray, rest: none))

=== 機械学習によるポテンシャル面の構築 <sec:nnmpo>

本節の内容は主論文@hino2025kurashige[]に基づいています。#text([@sec:grid-mpo])では $n$ モード表現のグリッドポテンシャルを考えました。$n$ モード表現により, #text([@sec:grid-pes])で述べた電子状態計算の回数が指数関数的に増える問題が解決されると述べましたが, それでもなお, 例えば $18$ 次元 $3$ モード表現で $d=9$ 点を一自由度あたりとると, $binom(18, 3) times 9^3 = 59space 4864$ 点もの電子状態計算が必要となります。これは, 電子状態計算の精度を密度汎関数理論よりも高くしたい場合や自由度を増やしたい場合などにおいて現実的ではありません。また, $n$ モード表現では低次元ポテンシャル面の和で高次元のポテンシャル面を外挿しているため, 非物理的な穴が空きやすく量子多体計算を困難にすることも多くあります。そこで, ポテンシャル面の予測器 $tilde(V)(bold(q))$ を $n$ モード表現のグリッド点よりもずっと少ないデータ点数で機械学習により構築したいという動機が生まれます。

機械学習ポテンシャルというと, どんな系にも適用できる万能分子間ポテンシャル (universal intermolecular potential) が有望ですが, 量子多体計算を実行する上では#text([@sec:grid-pes])で述べた二つめの問題, すなわちポテンシャル演算子と多体テンソルネットワーク型波動関数との積 $hat(V) ket(psi)$ の計算量が指数関数的に増大する問題にも対処しなければなりません。一般の機械学習ポテンシャルでは, 予測器の内部に全結合的な構造をもつことが問題となり, 多次元積分 $hat(V) ket(psi)$ の計算量が指数関数的に増大します。例えば, 原子間ポテンシャルでは, 中心原子からみた他の原子の距離 $r_(i j)$ を入力特徴量として, 非線形な活性化関数を含むネットワークで予測するため, 出力エネルギーを入力座標 $bold(q)$ で積分しようとした場合, モンテカルロ積分などに頼らざるを得ません。しかし, 量子多体計算で何度も呼ばれる行列--ベクトル積 $hat(V) ket(psi)$ の度に十分な精度のモンテカルロ積分を実行するのは非現実的です。

そこで, 量子多体計算で用いるポテンシャル面を機械学習で構築するには, 入力特徴量として量子多体計算で実行する座標系 $bold(q)$ を直接用いて, 多項式のようなCP分解形式の積和演算子で回帰したり @manzhos2006carrington @panades-barrueta2020pelaez @sasmal2024vendrell @schroder2020schroder, $n$ モード表現の関数系を使った模型で回帰する @manzhos2006carrington-2 などが提案されています。小規模分子の正確な原子核波束ダイナミクスを実行するためのポテンシャル関数については, レビュー論文 @manzhos2021carrington などが詳しいです。

さて, 行列積状態で量子多体計算を実行する場合, 最終的にポテンシャル項は行列積演算子に変換することになります。ですから, 関数系の制約は多項式のようなCP分解形式の積和演算子や $n$ モード表現関数などに制限する必要はなく, 行列積演算子に変換できるポテンシャル関数系ならばなんでもよいです。そうであるならば, はじめからテンソルトレイン形式で予測器を構築するのが最適でしょう。テンソルトレイン形式の関数系を使った機械学習模型として, SchwabとStoudenmireは手書き数字の分類タスクを高精度に達成する模型を提案しました。@stoudenmire2016schwab
また, #text([@sec:als])で説明した交互最小二乗法や #text([@sec:tt-tci])で説明したテンソル交差内挿法, #text([@sec:riemannian-tt-optimisation])で説明したリーマン多様体上の最適化によるテンソルトレインの構築方法を用いることでも限られたデータ点からテンソルトレイン形式で多次元データを回帰することができます。

今回は次式で表現されるような関数を機械学習で構築することを考えます。以下の関数を*ニューラルネットワーク行列積演算子 (neural network matrix product operator; NN-MPO)* と命名します。
$
  V_"NN-MPO" (bold(x)) = Phi(bold(q)) bold(W) \
  bold(q) = bold(x) P
$ <eq:nnmpo-potential-def-abstract>
ここで, $P in "St"(f, n)$ は座標回転をする行列で, $bold(x)$ は入力の質量荷重座標で $bold(q)$ は回転後の座標で潜在座標 (latent coordinate) と命名します。#footnote([例えば, $bold(x)$ は基準振動座標などです。本節では座標を行志向で表現するので, @eq:rotation-coordinate の $P$ を転置したようなものと考えてよいです。])
この $Phi(bold(q)) bold(W)$ という形式はカーネル法と同じ形です。ただし, 基底関数 $Phi: RR^f -> RR^(N^f)$ は以下のように表現されます。
$
  bold(Phi)_(rho_1 rho_2 dots.c rho_f)(bold(q)) = {phi.alt_(rho_1)(q_1)} times.o {phi.alt_(rho_2)(q_2)} times.o dots times.o {phi.alt_(rho_f)(q_f)}
$
ここで一体の基底関数 $phi.alt_(rho_i): RR -> RR^N$ は非線形な関数とします。本節では
$
  phi.alt_(rho_i)(q_i) = 
  cases(
    1 & "for" rho_i= 1,
    1-exp(-(q_(rho_i)^((rho_i)))^2) + 1/20 (q_(rho_i)^((rho_i)))^2 & "for" 2<= rho_i <= ceil(N/2),
    (q_(rho_i)^((rho_i))) / (1+exp(-q_(rho_i)^((rho_i)))) & "for" ceil(N/2) < rho_i <= N,
  )
$
としました。

#figure(
  caption: [基底関数の模式図],
  image("figures/phi_functions.pdf", width: 50%),
) <fig:phi-functions>

また非線形関数の入力変数は平行移動とスケーリング変換を施して
$
  q_(rho_i)^((i)) = w_(rho_i)^((i)) (q-overline(q)_(rho_i)^((i))) + b_(rho_i)^((i))
$
とします。ここで $overline(q)_(rho_i)^((i))$ は学習データにある質量荷重座標をランダムに選び, 初期回転 $P$ を施し潜在座標に変換したものです。この関数系や座標を選んだ理由は参考文献 @hino2025kurashige で詳しく説明していますが, 正解があるものではなくポテンシャル面の特性や後述する万能近似器になりうるかによって良い非線形関数を見つけられるとよいと思います。

さらに, それぞれの基底関数の重み行列 $bold(W) in RR^(N^f)$ は結合次元 $M$ のテンソルトレイン
$
  bold(W) = W_1^(rho_1) W_2^(rho_2) dots.c W_f^(rho_f)
$ <eq:nnmpo-tt>
で表現されます。ここで, $W_k^(rho_k) in RR^(M_(k-1) times N times M_k)$ です。以上が, この模型のすべてで訓練パラメータは $W_k^(rho_k), w_(rho_i)^((i)), b_(rho_i)^((i)), P$ です。@eq:nnmpo-potential-def-abstract をもう少し具体的に書くと
$
  V_"NN-MPO" (bold(x)) &= tilde(V)_"NN-MPO" (bold(q))\
  &= sum_(rho_1 rho_2 dots.c rho_f) phi.alt_(rho_1)(q_1) phi.alt_(rho_2)(q_2) dots phi.alt_(rho_f)(q_f) W_1^(rho_1) W_2^(rho_2) dots.c W_f^(rho_f)
$ <eq:nnmpo-potential-def-concrete>
となります。

#grid(
  rows: 1,
  columns: 2,
figure(
  caption: [$V_"NN-MPO" (bold(x))$ の模式図 ($n=f=6, N=3, M=2$ の場合)],
  image("figures/nnmpo-eps-converted-to.pdf", width: 100%),
),
figure(
  caption: [$tilde(V)_"NN-MPO" (bold(q))$ の図表表現],
  image("figures/nnmpo-def-eps-converted-to.pdf", width: 90%),
)
)

さて, 機械学習模型を構築する上では以下の二つの問題を念頭におく必要があります。
- 模型が十分な表現力を有しているか
- 模型が過学習していないか

この模型は入力が一体関数のテンソル積で与えられていますから, 基底関数の数 $N$ と結合次元 $M$ を十分大きくとれば適当な非線形関数のもとでどんな関数でも望んだ精度で近似できます。(万能近似定理)
過学習を抑えるためには, 結合次元 $M$ を制御します。低ランク近似によって $M$ を制限すると, 多次元データに含まれる寄与の大きい本質的な低次元データを抽出するようになるためです @stoudenmire2016schwab。実際, この正則化がポテンシャル面に対してどの程度働くかについてはこのあと見ていきます。

次に機械学習ポテンシャルのデータ集合と損失関数を定義しましょう。機械学習ポテンシャルの訓練では, 解析的な力を訓練データに付与することで, 関数系が滑らかになるような正則化が効き汎化性能を向上させます。また密度汎関数理論のような電子状態計算の場合, 自己無撞着法が収束した波動関数に対して, 解析的な力の計算量は他の構造で追加でエネルギー計算量に比べて小さいです。そこで訓練データ集合は, 質量荷重座標 $bold(x)^((k)) in RR^(1 times n)$ とポテンシャル $V(bold(x)^((k))) in RR$ と解析的な力 $bold(F)(bold(x)^((k))) = - (partial V(bold(x)^((k)))) / (partial bold(x)) in RR^(1 times n)$ の組で
$
  cal(D) = {(bold(x)^((k)), V^((k)), bold(F)^((k))) | k = 1, 2, dots, |cal(D)|}
$
とします。データの添字 $k$ は以降省略します。損失関数はエネルギーと力の二乗和誤差を最小化するように定義します。
$
  cal(L) &= cal(L)_("energy") + cal(L)_("force")\
  cal(L)_("energy") &= 1/ (|cal(D)|) sum_(bold(x), V in cal(D))1/2 (V_("NN-MPO")(bold(x)) - V)^2\
  cal(L)_("force") &= 1/ (|cal(D)|) sum_(bold(x), bold(F) in cal(D)) 1/2 ||-nabla_bold(x) V_("NN-MPO")(bold(x)) - bold(F))||^2\

  &= 1/ (|cal(D)|) sum_(bold(x), bold(F) in cal(D)) 1/2 ||nabla_bold(q) tilde(V)_("NN-MPO")(bold(q)) + bold(F)P||^2\
$
ここで必要に応じて, エネルギーと力の損失の重みを設定してもよいです。

次に訓練方法を説明します。訓練パラメータ $w_(rho_i)^((i)), b_(rho_i)^((i)), P$ は自動微分により損失関数の勾配を計算し, 勾配降下法により更新します。一つの訓練データに対する損失関数の勾配を手でも導出しておくと, 
$
  partial / (partial w_(rho_i)^((i))) 1/2 (V_("NN-MPO")(bold(x)) - V)^2 
  = (V_("NN-MPO")(bold(x)) - V) (partial V_("NN-MPO")(bold(x))) / (partial w_(rho_i)^((i)))\
  (partial V_("NN-MPO")(bold(x))) / (partial w_(rho_i)^((i))) = 
  sum_(rho_1 dots.c rho_(i-1) rho_(i+1) dots.c rho_f) phi.alt_(rho_1)(q_1) dots (partial phi.alt_(rho_i)(q_i)) / (partial w_(rho_i)^((i))) dots phi.alt_(rho_f)(q_f) W_1^(rho_1) W_2^(rho_2) dots.c W_f^(rho_f)\
  (partial phi.alt_(rho_i)(q_i)) / (partial w_(rho_i)^((i))) = (phi.alt_(rho_i)^((i)))^prime (q_i) times q_i
$
のように計算できます。ここで $(phi.alt_(rho_i)^((i)))^prime (q_i)$ は $phi.alt_(rho_i)(q_i)$ の導関数です。$b_(rho_i)^((i))$ や $P_(i j)$ に関する勾配も同様に導出できます。

力の損失関数に関する勾配も考えてみましょう。まずはじめに, 模型の入力に対する勾配 (すなわち力の $-1$ 倍) を計算します。
$
  nabla_bold(q) tilde(V)_("NN-MPO")(bold(q)) = 
  mat(delim: "[",
    (partial tilde(V)_("NN-MPO")(bold(q))) / (partial q_1);
    (partial tilde(V)_("NN-MPO")(bold(q))) / (partial q_2);
    dots.c;
    (partial tilde(V)_("NN-MPO")(bold(q))) / (partial q_f)
  )\
  (partial tilde(V)_("NN-MPO")(bold(q))) / (partial q_i) = 
  sum_(rho_1 rho_2 dots.c rho_f) phi.alt_(rho_1)(q_1) dots (partial phi.alt_(rho_i)(q_i)) / (partial q_i) dots phi.alt_(rho_f)(q_f) W_1^(rho_1) W_2^(rho_2) dots.c W_f^(rho_f)\
  (partial phi.alt_(rho_i)(q_i)) / (partial q_i) = (phi.alt_(rho_i)^((i)))^prime (q_i) times w_(rho_i)^((i)) 
$
となります。よって, $j != i$ については
$
  partial / (partial w_(rho_i)^((i))) 1/2 ((partial tilde(V)(bold(q))) / (partial q_j) + (bold(F)P)_j)^2 
  = ((partial tilde(V)(bold(q))) / (partial q_j) + (bold(F)P)_j)  ((partial^2 tilde(V)(bold(q))) / (partial w_(rho_i)^((i)) partial q_j))
  \
  (partial^2 tilde(V)(bold(q))) / (partial w_(rho_i)^((i)) partial q_j) = sum_(rho_1 dots.c rho_(i-1) rho_(i+1) dots.c rho_f) phi.alt_(rho_1)(q_1) 
  dots (partial phi.alt_(rho_i)(q_i)) / (partial w_(rho_i)^((i)))
  dots (partial phi.alt_(rho_i)(q_i)) / (partial q_j) dots phi.alt_(rho_f)(q_f) W_1^(rho_1) W_2^(rho_2) dots.c W_f^(rho_f)\
$
となり, $j = i$ については
$
  partial / (partial w_(rho_i)^((i))) 1/2 ((partial tilde(V)(bold(q))) / (partial q_i) + (bold(F)P)_i)^2 
  = ((partial tilde(V)(bold(q))) / (partial q_i) + (bold(F)P)_i)  ((partial^2 tilde(V)(bold(q))) / (partial w_(rho_i)^((i)) partial q_i))
  \
  (partial^2 tilde(V)(bold(q))) / (partial w_(rho_i)^((i)) partial q_i) = sum_(rho_1 dots.c rho_(i-1) rho_(i+1) dots.c rho_f) phi.alt_(rho_1)(q_1) 
  dots (partial^2 phi.alt_(rho_i)(q_i)) / (partial w_(rho_i)^((i)) partial q_i)
  dots phi.alt_(rho_f)(q_f) W_1^(rho_1) W_2^(rho_2) dots.c W_f^(rho_f)\
  (partial^2 phi.alt_(rho_i)(q_i)) / (partial w_(rho_i)^((i)) partial q_i) = (phi.alt_(rho_i)^((i)))^prime (q_i) + (phi.alt_(rho_i)^((i)))^(prime prime) (q_i)^2 times w_(rho_i)^((i)) times q_i
$
となります。$b_(rho_i)^((i)), P_(i j)$ に関する勾配も同様に導出できます。なお, 実用的には手で導出して実装することなく`JAX`ライブラリの自動微分機能を用いました。また, 座標回転行列 $P$ は $P P^top = bb(1)$ という制約を満たすように最適化します。これは, 勾配降下の度にQR分解を行うことでシュティーフェル多様体にレトラクト (retract) することで実現できます。(@satoManifoldOpt など参照)

$W_k^(rho_k)$ に関する損失関数の勾配も同様に導出できるはずですが, @sec:mps で説明してきたようにテンソルトレインにはゲージ自由度があり同じような勾配降下法で同時にすべての変数を最適化しようとすると数値的に不安定になりやすいです。#footnote([例えば, $y= a b x$ という模型の場合, $a b$ 平面の損失地形が谷のような形状になり, $a=c alpha$ と $b=1/alpha$ で $alpha$ をどんなに極端な値にしても損失の値が変わらないという病的な状況が発生します。#text([@sec:riemannian-tt-optimisation])で述べたリーマン多様体上の最適化手法では損失勾配に@eq:projection-operator-tensor-train で示した射影演算子を作用させて接空間に移して最適化しています。])
そこで, 今回は#text([@sec:als])で説明した交互最小二乗法と同様に直交中心の最適化とテンソルトレインの掃引を組み合わせた方法を用いました。2サイト直交中心の圧縮や掃引アルゴリズムについては#text([@sec:als])や#text([@sec:mps-schmidt])などで説明してきたので, ここでは割愛します。いま, @eq:nnmpo-tt が以下のようなゲージで表現されているとします。
$
  bold(W) = A_1^(rho_1) dots.c A_(j-1)^(rho_(j-1)) W_(j,j+1)^(rho_j rho_(j+1)) B_(j+2)^(rho_(j+2)) dots.c B_f^(rho_f)
$
ここで, 直交中心 $W_(j,j+1)^(rho_j rho_(j+1))$ のみを最適化パラメータとして選び, 他のパラメータは固定します。いま
$
  phi_(r rho_i) (q_i) = cases(
    -partial / (partial q_f) phi.alt_(rho_i)(q_i) & "for" 1 <= r <= f,
    phi.alt_(rho_i)(q_i) & "for" r = f+1,
  )
$ <eq:concat-basis>
となるような基底関数を用いると, 一つのデータ点に対する損失関数 $1/2 (V_"NN-MPO" (bold(x)) - V)^2 + 1/2 sum_(i=1)^f (-(partial tilde(V)(bold(q))) / (partial q_i) - (bold(F)P)_i)^2$ は以下のように表せます。
$
  1/2 lr(||
  mat(
  delim: "[",
  phi_(1 rho_1) phi_(1 rho_2) dots.c phi_(1 rho_f);
  phi_(2 rho_1) phi_(2 rho_2) dots.c phi_(2 rho_f);
  dots.v ;
  phi_(f+1 rho_1) phi_(f+1 rho_2) dots.c phi_(f+1 rho_f);
  )
  A_1^(rho_1) dots.c A_(j-1)^(rho_(j-1))
  W_(j,j+1)^(rho_j rho_(j+1))
  B_(j+2)^(rho_(j+2)) dots.c B_f^(rho_f)
  - 
  mat(
    delim: "[",
    (bold(F)P)_1;
    (bold(F)P)_2;
    dots.v;
    (bold(F)P)_f;
    V
  )
  ||)^2
$ <eq:nnmpo-ortho-centre-loss-function>
ここで, 
$
  x_r = A_1^(rho_1) dots.c A_(j-1)^(rho_(j-1)) B_(j+2)^(rho_(j+2)) dots.c B_f^(rho_f) phi_(r rho_1) (q_1) dots phi_(r rho_f) (q_f)
  \
  y_r = cases(
    (bold(F)P)_r & "for" 1 <= r <= f,
    V & "for" r = f+1,
  )
$
を導入すると, @eq:nnmpo-ortho-centre-loss-function は以下のように表せます。
$
  sum_(r=1)^(f+1) 1/2 (x_r W_(j,j+1)^(rho_j rho_(j+1)) - y_r)^2
$
データ集合の添字 $k in 1,2,dots,|cal(D)|$ を復活させると, 損失関数は以下のように表せます。
$
  cal(L)(W_(j,j+1)^(rho_j rho_(j+1))) = sum_(k=1)^(|cal(D)|) sum_(r=1)^(f+1) 1/(|cal(D)|) 1/2 (x_r^((k)) W_(j,j+1)^(rho_j rho_(j+1)) - y_r^((k)))^2
$
よって, これはデータ点数 $|cal(D)|(f+1)$ , 重み係数の大きさ $"size"(W_(j,j+1)^(rho_j rho_(j+1))) = M_(j-1) times N times N times M_(j+1)$ の最小二乗誤差関数になっています。これは共役勾配法で計算できます。あるいは, 
// 1ステップあたり $cal(O)(|cal(D)|(f+1) N^2 M^2)$ 
$
  (partial cal(L)) / (partial W_(j,j+1)^(rho_j rho_(j+1))) = sum_(k=1)^(|cal(D)|) sum_(r=1)^(f+1) 1/(|cal(D)|) (x_r^((k)) W_(j,j+1)^(rho_j rho_(j+1)) - y_r^((k))) x_r^((k))
$ <eq:nnmpo-ortho-centre-gradient>
を用いて確率的勾配降下法で最適化することもできます。

#figure(
  caption: [@eq:concat-basis に示した力とエネルギーの基底関数(左)と, @eq:nnmpo-ortho-centre-gradient に示した損失勾配の図表表現(右)],
  grid(
    rows: 1,
    columns: 2,
    image("figures/grad-basis.pdf", width: 100%),
    image("figures/nnmpo-grad.pdf", width: 100%),
  ),
)

以上を踏まえて, 次のように最適化します。
1. $w_(rho_i)^((i)), b_(rho_i)^((i)), P$ に関する損失関数の勾配を計算し, 確率的勾配降下法などで数ステップ最適化する。
2. $W_(j,j+1)^(rho_j rho_(j+1))$ に関して, 共役勾配法や確率的勾配降下法などで最適化する。
3. $W_(j,j+1)^(rho_j rho_(j+1))$ を特異値分解で圧縮しながら $j$ を掃引して 2. に戻る。数掃引したら終了。
4. 1. に戻る。

実際に $"H"_2"CO"$ の6次元ポテンシャル面を構築して予測器の性能を評価します。学習データの電子状態計算のレベルは#text([@sec:grid-mpo])と同じで $625$ 点用意しました。サンプリングは振動スペクトルをよく再現しやすい反転ポテンシャル確率密度関数 (inverted potential probability density function) @ku2019manzhos
$
   P(V) prop max((V_"max"+Delta -V)/(V_"max"+Delta), 0)
$
で $V_"max"=17space 000space "cm"^(-1)$ と $Delta=500space "cm"^(-1)$ としてメトロポリス・ヘイスティングス法でサンプリングしました。入力の質量荷重座標の次元と, 潜在座標の次元は共に $n=f=6$ としました。また, 初期座標 $P$ は基準振動座標の回転行列を採用し, 初期結合次元は $M=2$ としました。#footnote([調和振動子関数は#text([@sec:graph-mpo])の方法で厳密に $M=2$ のテンソルトレインに変換できます。])
最も汎化性能が良かったパラメータの学習の様子を#text([@fig:nnmpo-learning])に示します。掃引最適化は500ステップごとに実行しており, はじめは確率的勾配降下法で最適化し, そのあと, 厳しい収束を課す為に共役勾配法に切り替えています。直交中心の最適化は事前に決めた結合次元の最大値に達したあとは1サイト直交中心の最適化に切り替えます。また確率的な勾配降下法ではAdamを用いました。@kingma2017ba @becigneul2019ganea
最適化の詳細については, 原著論文#text([@hino2025kurashige])を参照してください。得られた模型はテストデータを平均絶対誤差 (mean absolute error; MAE) で $3.03 space "cm"^(-1)$ で再現できることがわかりました。

#figure(
  caption: [$N=21, M=14$ での学習過程のエネルギーに関する根号平均二乗誤差 (root mean square error; RMSE) の推移 (左) とテストデータに対する予測結果 (右)。],
  grid(
    rows: 1,
    columns: 2,
    image("figures/trace.pdf", width: 100%),
    image("figures/test_prediction-crop-eps-converted-to.pdf", width: 80%),
  ),
) <fig:nnmpo-learning>

この模型はハイパーパラメータ $N$ と $M$ を含みます。また座標回転 $P$ の有効性も興味があります。そこで, $M=4,7,14,28, N=11,21,41$ そして $P$ の有無を変えて性能を評価しました。エネルギーの根号平均二乗誤差について汎化性能を#text([@tab:nnmpo-hyperparameter-evaluation])に示します。
$N$ と $M$ が大きいほど表現力は向上しますが, $N=21, M=14$ より大きくすると625点では過学習を引き起こしてしまうことがわかりました。これは $N M^2 < |cal(D)|(f+1)$ という条件を満たさない場合, 1サイトの直交中心を最適化したとき, データ点数よりもパラメータ数が多くなってしまうためだと考えられます。また, $N=21, M=14$ の模型で最適化したときの座標回転行列 $P$ を#text([@fig:nnmpo-coordinator])に示します。同じ対称性を有するCH変角振動が混ざりあうものの, 全体としては基準振動モードとよく一致した座標系になりました。結合次元が小さいときは, 座標回転 $P$ を入れることで性能が向上します。#footnote([結合次元 $M$ をより小さくして最適化すると二つの$C-H$伸縮振動が局在化する様子も確認できました。])
もともと$P$ を導入した動機は模型の予測精度を向上させるほか, #text([@sec:anharm-coord])で説明したようにポテンシャル面をテンソルトレインでフィッティングする際に都合の良い座標系が得られば, 後続の行列積状態の計算でも有利な座標系になっているかもしれないと期待したからです。しかしながら, テンソルトレイン自身の表現力が高い場合は座標回転が過学習を引き起こしてしまうことがわかりました。したがって, 例えば損失関数にテンソルトレインのエントロピーを小さくするような項を入れると座標回転の最適化も進むかもしれません。

#figure(
  caption: [ハイパーパラメータに対する汎化性能評価。値はエネルギーに関する根号平均二乗誤差 (root mean square error; RMSE) の値をmeV単位で示しています。],
table(
  columns: (1fr, 1fr, 1fr, 1fr, 1fr),
  align: center,
  table.hline(),
  // ヘッダ 1 行目: 左 3 列は空，右 3 列に "Number of basis N"
  table.header(
    table.cell(colspan: 2)[],
    table.cell(colspan: 3)[基底の数],

    // ヘッダ 2 行目
    [結合次元],[座標回転 $P$], [$N=11$], [$N=21$], [$N=41$],
  ),
  table.hline(),
  // 本文
  // M = 4
  table.cell(rowspan: 2, align: center + horizon)[$M=4$],
  [有],   [29.736], [31.043], [28.207],
  [無], [40.319], [41.251], [39.043],

  table.hline(),

  // M = 7
  table.cell(rowspan: 2, align: center + horizon)[$M=7$],
  [有],   [7.973], [9.003], [9.841],
  [無], [9.177], [9.681], [13.667],

  table.hline(),

  // M = 14
  table.cell(rowspan: 2, align: center + horizon)[$M=14$],
  [有],   [1.426], [0.836], [1.028],
  [無], [1.379], [1.082], [0.919],

  table.hline(),

  // M = 28
  table.cell(rowspan: 2, align: center + horizon)[$M=28$],
  [有],   [2.109], [3.151], [2.213],
  [無], [2.911], [1.755], [1.743],

  table.hline(),
)
) <tab:nnmpo-hyperparameter-evaluation>

#grid(
  rows: 1,
  columns: 2,
  [#figure(
    image("figures/coordinator-eps-converted-to.pdf", width: 80%),
    caption: [$N=21, M=14$ での座標回転行列 $P$ の可視化],
  ) <fig:nnmpo-coordinator>
  ],
  [#figure(
    image("figures/integral-eps-converted-to.pdf", width: 80%),
    caption: [原子核波束の基底に対する行列積演算子への変換],
    ) <fig:nnmpo-mpo>
  ],
)

最後に量子多体計算を行います。まず, この予測器を与えられた波動関数の基底についての行列積演算子に変換します。量子多体計算は潜在座標 $bold(q)$ で実行します。@eq:rotation-kinetic-energy で説明したように運動エネルギー演算子は直交直線座標系のままなら特段の配慮は必要ありません。よって, $n=f$ のときボルン・オッペンハイマー近似のもとでの原子核波束のハミルトニアンは次のようになります。
$
  hat(H)_("n") = -hbar^2/2 "d"^2/("d" bold(x)^2) + V(bold(x))
  = -hbar^2/2 "d"^2/("d" bold(q)^2) + V(bold(q))
  approx -hbar^2/2 "d"^2/("d" bold(q)^2) + tilde(V)_"NN-MPO" (bold(q))
$
いま, 原子核波束の基底関数が $ket(bold(sigma)) = ket(sigma_1) times.o ket(sigma_2) times.o dots times.o ket(sigma_f)$ で表されるとします。この基底に対する演算子は次のように表されます。
$
  hat(V) = sum_(bold(sigma), bold(sigma)^prime) 
  ket(bold(sigma)^prime)
  lr(chevron.l
  bold(sigma)^prime
  lr(| tilde(V)_"NN-MPO" |)
  bold(sigma)
  chevron.r)
  bra(bold(sigma))
$
ここで一次元積分テンソル
$
  substack(I, sigma_i^prime, rho_i, sigma_i) = 
  lr(chevron.l sigma_i^prime lr(| phi.alt_(rho_i)(q_i) |) sigma_i chevron.r)
$
を導入し, @eq:nnmpo-tt のコアテンソルを次のように変形します。
$
  cal(W)_(i)^(sigma_i, sigma_i^prime) = 
  sum_(rho_i) W_i^(rho_i) substack(I, sigma_i^prime, rho_i, sigma_i)
$
すると, 以下のように行列積演算子に変換できます。
$
  lr(chevron.l
  bold(sigma)^prime
  lr(| tilde(V)_"NN-MPO" |)
  bold(sigma)
  chevron.r)
  = cal(W)_(1)^(sigma_1, sigma_1^prime) cal(W)_(2)^(sigma_2, sigma_2^prime) dots.c cal(W)_(f)^(sigma_f, sigma_f^prime)
$
この過程を図表表現で表すと#text([@fig:nnmpo-mpo])に示したようになります。

最後に, 一自由度あたり $d=9$ 点の離散変数表示基底を用いた振動状態の密度行列繰り込み群法によって, 振動準位を計算しました。ソフトウェアは`ITensors.jl` @fishman2022stoudenmire を用いました。行列積状態の結合次元は $m=100$ としました。#text([@sec:grid-mpo])で用意した6次元の $d^6=53space 1441$ 点の厳密なポテンシャル面と調和振動子近似で得られたポテンシャル面と比較します。基底状態と第20励起状態までの振動固有エネルギーを#text([@tab:nnmpo-vibrational-energies])に示します。固有エネルギーの平均絶対誤差は$0.325space "cm"^(-1)$ で, わずか625点の計算によって分光精度 $1space "cm"^(-1)$ 以内で再現できることがわかりました。この模型の実装は #link("https://github.com/KenHino/Pompon")[`https://github.com/KenHino/Pompon`] で公開しています。

#figure(
  caption: [基底状態と第20励起状態までの振動固有エネルギー],
table(
  columns: (1fr, 1fr, 1fr, 1fr),
  align: (center, right, right, right),
  table.hline(),
  // ヘッダ
  table.header(
    [調和振動子のラベル],
    [調和振動子近似 \ ($M = 2$)],
    [NN–MPO \ ($M = 16$)],
    [厳密ポテンシャル面 \ ($M = 731$)],
  ),

  table.hline(),

  // 本文
  [ゼロ点エネルギー], [$5822.118$], [$5746.325$], [$5746.782$],
  [$nu_1$],             [$1193.495$], [$1160.715$], [$1160.463$],
  [$nu_2$],             [$1264.160$], [$1240.384$], [$1239.938$],
  [$nu_3$],             [$1529.535$], [$1494.942$], [$1494.869$],
  [$nu_4$],             [$1863.269$], [$1837.215$], [$1837.465$],
  [$2 nu_1$],           [$2386.990$], [$2194.746$], [$2194.746$],
  [$nu_1 + nu_2$],       [$2457.655$], [$2314.200$], [$2313.906$],
  [$2 nu_2$],           [$2528.320$], [$2402.863$], [$2402.158$],
  [$nu_1 + nu_3$],       [$2723.030$], [$2476.381$], [$2475.534$],
  [$nu_2 + nu_3$],       [$2793.695$], [$2654.433$], [$2654.114$],
  [$nu_5$],              [$2867.313$], [$2679.051$], [$2679.029$],
  [$nu_6$],             [$2926.465$], [$2719.202$], [$2719.858$],
  [$nu_1 + nu_4$],       [$3056.764$], [$2789.963$], [$2790.017$],
  [$2 nu_3$],           [$3059.070$], [$2989.648$], [$2989.394$],
  [$nu_2 + nu_4$],       [$3127.429$], [$2991.756$], [$2991.830$],
  [$nu_3 + nu_4$],       [$3392.804$], [$3074.818$], [$3074.684$],
  [$3 nu_1$],           [$3580.485$], [$3326.435$], [$3326.638$],
  [$2 nu_1 + nu_2$],     [$3651.150$], [$3355.461$], [$3355.209$],
  [$nu_1 + 2 nu_2$],     [$3721.815$], [$3435.130$], [$3434.684$],
  [$2 nu_4$],           [$3726.538$], [$3460.998$], [$3460.688$],
  [$3 nu_2$],           [$3792.480$], [$3557.003$], [$3556.236$],

  table.hline(),
)
 ) <tab:nnmpo-vibrational-energies>


#quote(block:true,
[*余談: 対称性の組み込みについて*\
分子のポテンシャル面はE(3)不変性を有します。すなわち入力する原子核位置 ${bold(R)}$ の平行移動, 回転移動, 鏡像移動に対して出力されるエネルギーは不変です。これに加えて, 同種原子核を置換しても出力されるエネルギーは不変です。また, 解離極限では単分子のエネルギーの和になります。機械学習ポテンシャルもこうした要請を満たすべきです。そうでないと, 対称性という帰納バイアスが使えず汎化性能が落ちるだけでなく, 機械学習ポテンシャルを用いて行う物理シミュレーションが非物理的な振る舞いを示す可能性があります。例えば, 分子動力学計算なら分子が永遠に回転し続けたり, 量子力学計算なら縮退すべき状態が縮退しないなどの非物理的な振る舞いを示します。広く使われているいわゆるBehler--Parrinello型の分子間ポテンシャルはこうした制約を満たすように設計されています。@behler2007parrinello
しかしながら, 本節で導入したNN-MPOはこうした制約を満たしていません。そこで一部の対称性を組み込む方法にも述べておきます。ここでは座標回転 $P$ は無視します。もし入力する座標に対称性がある場合, 例えば $V(+q_1, +q_2) = V(-q_1, -q_2)$ などが成り立つ場合, $V_"sym" (bold(q)) = 1/(N_"sym") sum_(n=1)^(N_"sym") cal(R)_n V(bold(q))$ のようにすべての対称操作 $cal(R)_n$ に対して平均化したような, NN-MPOの和の形式で模型を構築すれば, こうした対称性を組み込むことができます。また, 多球面座標を用いる場合 $theta$ や $phi$ に関する回転対称性は, 対応する基底関数 $phi.alt_(rho_i)(theta)$ や $phi.alt_(rho_i)(phi)$ としてフーリエ基底などを用いれば, 回転対称性を組み込むことができます。最後に, 学習データのエネルギーを事前に単原子エネルギーの和でシフトしておき, $phi.alt_(rho_i)(r)->_(r->infinity)0$ となるような基底関数を用いれば, 解離極限の物理制約を満たすことができます。
]
)

#quote(block:true,
[*余談: 励起状態の扱いについて*\
本節では電子基底状態のポテンシャル面に注目しましたが, #text([@sec:electronic-basis])や#text([@sec:system-bath-model])で説明したような透熱ポテンシャルをNN-MPOで構築すれば励起状態を含む非断熱原子核波束の計算を行うことができます。$n$ 準位系のとき透熱ポテンシャルの要素 $V_(i j)$ は $n^2$ ですが, 対称性から $(n(n-1))/2$ 個の要素を用意すれば十分です。よって, $(n(n-1))/2$ 個の独立なNN-MPOを用意して透熱化されたデータ集合を学習してもよいですが, 手書き数字の識別模型 @stoudenmire2016schwab のように, $n(n-1)/2$ の次元をもつような脚を残したテンソルトレインを用意すれば, 一つの模型ですべての透熱ポテンシャルの要素を表現できます。なお, 実用的には透熱ポテンシャルの非対角成分が「十分な」非ゼロの値をもつのはポテンシャル面が交差するような限られた領域ですから(#text([@fig:diabatic-adiabatic])参照), 非対角成分はカーネルリッジ回帰でフィッティングして, 対角成分はNN-MPOでフィッティングするといったようなアプローチも考えられます。
]
)
