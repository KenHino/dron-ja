#import "@preview/physica:0.9.7": ket, bra, braket, hbar
#import "@preview/algorithmic:1.0.6" as algorithmic: style-algorithm, algorithm-figure
#import "@preview/fletcher:0.5.8" as fletcher: diagram, node, edge


== 変分法と時間発展と厳密対角化 <sec:exact-diagonalization>

基底と解くべき問題の解像度が上がってきましたが, もう一度抽象化して, ここでは, 有限次元で基底展開された波動関数のエネルギー準位や時間発展を厳密に求める方法を考えます。規格化された試行波動関数 $psi$ のエネルギー期待値は
$
  chevron.l E chevron.r
  = braket(psi, hat(H), psi)
  = integral "d" tau psi^ast hat(H) psi
$ <eq:variational>
で与えられます。$psi$ を真の基底状態に近づけるためには, エネルギー期待値を最小化するような, $psi$ を求めればよいです。#footnote(
  [励起状態は, より下の励起状態および基底状態の直交補空間の中で再びエネルギー期待値を最小化するように再帰的に計算できます。]
)
いま, $ket(psi)$ が $n$ 個の*規格直交基底 (orthonormal basis)* で展開されているとします。#footnote(
 [簡単のため, 規格直交性 $braket(sigma_i,sigma_j)=delta_(i j)$ を仮定しますが, 電子状態計算において原子核位置を中心とするガウス型基底を用いる場合は, 重なり積分も考慮する必要があります。]
)
$
  ket(psi) = C_1 ket(sigma_1) + C_2 ket(sigma_2) + dots.c + C_n ket(sigma_n)
  \
  |C_1|^2 + |C_2|^2 + dots.c + |C_n|^2 = 1
$
@eq:variational を最小化するような複素数 $C_i$ の組は, 
$
  H_(i j) = braket(sigma_i, hat(H), sigma_j)
$
を行列要素とする表現行列の固有値問題を解くことで求められます。$H_(i j) in bb(C)^(n times n)$ の固有対 $(E_i, ket(psi_i))$ について固有値が昇順に並んでいるとすると, $ket(psi) = ket(psi_0)$ が基底状態の波動関数であり, $E_0$ が基底エネルギーに対応します。また任意の励起状態も同時に得られます。時間依存シュレディンガー方程式
$
  i hbar partial / (partial t)psi = hat(H)psi
$ <eq:tdse>
もまた, 対角化によって解くことができます。@eq:tdse の解は
$
  ket(psi(t)) = exp(hat(H)/(i hbar) t) ket(psi(0))
$
で与えられるから, 時間推進演算子 (propagator) $U(t) = exp(hat(H)/(i hbar) t)$ を有限次元で評価できればよいです。行列指数関数の定義は以下の通りです。
$
  exp(A) = I + A + A^2/2! + A^3/3! + dots.c = sum_(k=0)^(infinity) A^k / (k!)
$
前処理として, $A$ を対角化して $A = V^dagger Lambda V$ と表すと, 
$
  A^k = V^dagger Lambda V V^dagger Lambda V dots.c V^dagger Lambda V = V^dagger Lambda^k V
$
であるから, 恒等演算子の分解 (resolution of identity; RI) $ hat(bb(1)) = sum_(i=1)^N ket(psi_i) bra(psi_i)$ を時間推進演算子の前後に挿入すると, 
$
  ket(psi(t)) &= U(t) ket(psi(0)) \
  &= sum_(i=1)^n ket(psi_i) bra(psi_i) U(t) sum_(j=1)^n ket(psi_j) braket(psi_j, psi(0)) \
  &=
  sum_(i=1)^n ket(psi_i) exp(E_i/(i hbar) t) sum_(j=1)^n delta_(i j) braket(psi_j, psi(0)) \
  &= sum_(i=1)^n exp(E_i/(i hbar) t) c_i (0) ket(psi_i)
$
のように評価できます。つまり, 任意の時刻 $t$ における波動関数 $ket(psi(t))$ は, 初期波動関数 $ket(psi(0))$ の各固有状態成分 $c_i (0) = braket(psi_i, psi(0))$ の時間発展の和として表されます。また, 波動関数の時間発展は*時間依存変分原理 (time-dependent variational principle; TDVP)*
$
  braket(delta psi, i hbar partial / (partial t) - hat(H), psi) = 0
$ <eq:tdvp>
に基づいて, 変分的に求めることもできます。いま, 波動関数が時間に依存しない規格直交基底 $ket(sigma_i)$ の線形結合で表されるとします。
$
  ket(psi) = bold(c) ket(bold(sigma)) = sum_(i=1)^n c_i (t) ket(sigma_i)
$
このとき, 波動関数の変分は
$
  ket(delta psi) = delta bold(c) ket(bold(sigma))
$
で与えられるから, @eq:tdvp は
$
  delta bold(c)^dagger (i hbar dot(bold(c)) - H bold(c)) = 0
$
となり, 任意の $delta bold(c)^dagger$ に対して成立するためには, 
$
  i hbar dot(bold(c)) = H bold(c)
$
を満たす必要があります。ただし, $H$ は $hat(H)$ の基底 $ket(sigma_i)$ による表現行列です。この運動方程式を解くことによっても, 波動関数の時間発展を求めることができます。さて, 厳密解は, 表現行列の対角化により得られると述べました。しかし, ヒルベルト空間の大きさ $n$ は自由度に対して指数関数的に増大するうえ, 対角化の計算量は一般に $cal(O)(n^3)$ です。一方で, すべての励起状態が必要ない場合であったり, あるいは任意の時刻 $t$ の時間発展が必要ない場合は, 例えば, 試行ベクトル $bold(c)$ と表現行列の作用素 $H$ の積 $cal(O)(n^2)$ の反復計算によって, 基底状態や低励起状態, あるいは短時間ステップ幅での時間発展を対角化なしで効率的に求めることができます。また, 対角化は一般に表現行列の全要素を必要としますが, 変分的手法から導出される反復法では, 作用素と試行ベクトルの積 $H bold(c)$ のみを評価できればよいため, 後述するテンソルネットワークの圧縮性を活かした効率的な計算も可能となります。

== クリロフ部分空間法 <sec:krylov-subspace>

*クリロフ (Krylov) 部分空間法*はモンテカルロ (Monte Carlo) 法や高速フーリエ変換 (fast Fourier transform; FFT) と並び20世紀を代表する10大アルゴリズムの一つに数えられます。クリロフ部分空間法は主に, 巨大な疎行列 $A$ の固有値問題 $A = P^(-1) Lambda P$ や線形方程式 $A x=b$ を反復法により効率良く解くために用いられます。特に, 量子多体系においては, ハミルトニアンの表現行列 $H_(i j)$ は一般に非常に大きな疎行列となるうえ, 我々の興味のある物理は基底状態といくつかの低エネルギー励起状態に限られるため, クリロフ部分空間法が非常に有効です。また, クリロフ部分空間法は作用素と試行ベクトルの積を繰り返し計算するだけで済むため, 次章で述べるテンソルネットワークの変分最適化や時間発展に際しても, 作用素の全成分を明示的に計算する必要がないというメリットがあります。


=== レイリー・リッツ法
*レイリー・リッツ (Rayleigh--Ritz) 法*は, 部分空間内で固有対を近似的に求めるクリロフ部分空間法の基礎となる手法です。いま適当な $n times n$ の行列 $H$ の $m (<n)$ 本の固有ベクトル $bold(psi)_1, bold(psi)_2, dots.c, bold(psi)_m$ に対して, $n times m$ の行列
$
  Psi = mat(delim: "[", bold(psi)_1, bold(psi)_2, dots.c, bold(psi)_m)
$
を考えます。このとき
$
  H mat(delim: "[", bold(psi)_1, bold(psi)_2, dots.c, bold(psi)_m) = mat(delim: "[", bold(psi)_1, bold(psi)_2, dots.c, bold(psi)_m)
   mat(delim: "[", E_1, 0, dots.c, 0;
               0, E_2, dots.c, 0;
               dots.v, dots.v, dots.v, dots.v;
               0, 0, dots.c, E_m
               )
    \
    therefore H Psi = Psi E
$ <eq:eigen>
が成立します。いま, $Psi$ を長さ $n$ の $m$ 本の規格直交ベクトル $bold(v)_1, bold(v)_2, dots.c, bold(v)_m$ の空間
$
  V = mat(delim: "[", bold(v)_1, bold(v)_2, dots.c, bold(v)_m)
$
と適当な $m times m$ の回転行列 $U$ を用いて
$
  Psi = V U
$
と表します。このとき, @eq:eigen は
$
  H V U = V U E
  \
  therefore V^dagger H V U = U E
  \
  therefore tilde(H) U = U E
$ <eq:ritz>
となります。ここで, $tilde(H)$ は $H$ の $V$ による部分空間への射影であり, $m times m$ の小さな行列です。この式は, @eq:eigen において $H -> tilde(H), Psi -> U$ と置き換えたものと同じ形をしています。つまり, もし仮に, $tilde(H)$ の固有値が $E$ となるような都合の良い射影 $V$ を見つけることができれば, $tilde(H)$ の固有値問題を解くことで, $U, E$ を求めることができ, $Psi=V U$ によって元の固有ベクトルも復元できます。この都合の良い射影 $V$ の構成法こそ, クリロフ部分空間法による対角化です。次節で $H$ の最大あるいは最小固有値を求める場合を例に, クリロフ部分空間が都合の良い射影 $V$ となる理由を示します。

=== べき乗法からクリロフ部分空間へ
*べき乗法 (power method)* は, 行列の絶対値が最大となる固有値および, その固有ベクトルを求めるための反復法です。具体的には, 初期ベクトル $bold(v)_0$ を与えられたとき, 次のように反復を行います。

1. $tilde(bold(v))_(k+1) = A bold(v)_k$ を計算します。
2. $bold(v)_(k+1) = tilde(bold(v))_(k+1) / (|tilde(bold(v))_(k+1)|)$ と規格化します。
3. 収束するまで1.2.を繰り返します。収束したときの $bold(v)_k$ が最大固有値に対応する固有ベクトルの近似となります。

#figure(
  caption: [べき乗法],
  placement: top,
  diagram(
	node-stroke: 1pt,
	node((0,0), [$bold(v)_0, k=0$], shape: fletcher.shapes.rect, corner-radius: 2pt),
	edge("-|>"),
	node((1,0), [$tilde(bold(v))_(k+1) = A bold(v)_k$], corner-radius: 2pt),
	edge("-|>"),
	node((1,1), [$bold(v)_(k+1) = tilde(bold(v))_(k+1) / (|tilde(bold(v))_(k+1)|)$], corner-radius: 2pt),
	edge("-|>"),
	node((1,2), [$|bold(v)_(k+1)-bold(v)_k| < epsilon$ ?], corner-radius: 2pt, shape: fletcher.shapes.diamond),
	edge("r,u,u,l", "-|>", [No, $k=k+1$], label-pos: 0.5),
	edge("d", "-|>", [Yes], label-pos: 0.5),
  node((1,3), [$bold(psi)_(max)=bold(v)_(k+1)\ Lambda_(max) = |tilde(bold(v))_(k+1)|$], height: 4.0em, shape: fletcher.shapes.rect, corner-radius: 2pt)
)
) <fig:power-method>
簡単に理由を示すと, 初期ベクトルが
$
  bold(v)_0 = sum_(i=1)^n c_i bold(psi)_i
$
と $A$ の固有ベクトル $bold(psi)_i$ の線形結合で表されていたとき, 
$
  bold(v)_k prop (A_k)^k bold(v)_0 &= sum_(i=1)^n c_i Lambda_i^k bold(psi)_i
  \
  &= Lambda_(max)^k (c_(max) bold(psi)_(max) + sum_(i != max) c_i (Lambda_i / Lambda_(max))^k bold(psi)_i)
  ->_(k -> infinity) Lambda_(max)^k c_(max) bold(psi)_(max)
$
となるから, 規格化された $bold(v)_k$ は $A$ の最大固有値に対応する固有ベクトル $bold(psi)_(max)$ に収束し, $A bold(psi)_(max) = Lambda_(max) bold(psi)_(max)$ となるから, 最大固有値は $Lambda_(max) = |A bold(psi)_(max)|$ と評価できます。したがって, この手法は, 特にノルムが最大の固有値が他の固有値よりも大きく離れている場合に有効です。また, 固有状態は作用素の対角シフト $A' = A - sigma I$ を用いることで, 収束速度を改善したり, 最小固有値を狙い撃ちして, 求めることもできます。また, 特定のスペクトル領域 $sigma$ を狙い撃ちするには, 対角シフトした作用素の逆行列 $(A-sigma I)^(-1)$ に対してべき乗法を適用することで, $sigma$ に最も近い固有値を求めることができます。

*虚時間発展 (imaginary time propagation)* 法もまた, べき乗法の一種とみなすことができ, 時間依存シュレディンガー方程式を時間ステップ幅 $-i Delta t$ で更新します。
$
  ket(v(i Delta t)) &= exp(-A/(hbar) Delta t) ket(v(0)) \
  &= sum_(i=1)^n exp(-Lambda_i/(hbar) Delta t) c_i ket(psi_i) \
  &=
  exp(-Lambda_(min)/(hbar) Delta t) (c_(min) ket(psi_(min)) + sum_(i != min) exp(-(Lambda_i - Lambda_(min))/(hbar) Delta t) c_i ket(psi_i))
  \
  &->_(Delta t -> infinity) exp(-Lambda_(min)/(hbar) Delta t) c_(min) ket(psi_(min))
$
すると, 規格化された時刻 $i Delta t$ における状態は $A$ の最小固有値に対応する固有ベクトル $ket(psi_(min))$ に収束します。#footnote([虚時間発展法は, 基底状態を求めるのみならず, 有限温度状態を求める際に $exp(-beta H)$ の作用を効率的に評価するためにも用いられます。])
また, べき乗法は部分空間が1次元 $"span"{A^k v_0}$ であるレイリー・リッツ法とも解釈できます。

クリロフ部分空間は, べき乗法を広げた部分空間であり, 
$
  cal(K)_n (A, v) = "span"{v, A v, A^2 v, dots.c, A^(n-1) v}
$
で定義され, 最大固有値だけでなく, いくつかの周辺の固有値も同時に求めることができます。

=== アーノルディ過程
*アーノルディ (Arnoldi) 過程*は, クリロフ部分空間の基底を直交化しながら生成する手法であり, 特に量子多体系においては, ハミルトニアンの表現行列が非エルミート行列, エルミート行列を問わず適用できます。最終的には
$
  cal(K)_n (hat(A), v_0) = "span"{v_0, hat(A)v_0, hat(A)^2v_0, dots.c, hat(A)^(n-1)v_0} = "span"{v_0, v_1, dots.c, v_(n-1)}
$
を用意することが目標です。ここで, $v_i$ と $v_j$ は規格直交しています。まず, 規格化された初期ベクトル $v_0$ から始めます。このとき, 
$
  cal(K)_1 (hat(A), v_0) = "span"{v_0}
$
です。次に, 作用素 $hat(A)$ とすでに用意されたクリロフ基底 $v_0$ の積 $tilde(v)_1 = hat(A)v_0$ を計算します。このとき, クリロフ部分空間は
$
  cal(K)_2 (hat(A), v_0) = "span"{v_0, tilde(v)_1}
$
に広がります。ここで, $tilde(v)_1$ は $v_0$ は直交していませんから, グラム・シュミット直交化を行います。すなわち, $tilde(v)_1$ から $v_0$ の $tilde(v)_1$ 方向への射影, すなわち $braket(v_0,tilde(v)_1)$ を引いて規格化したものを $v_1$ とします。
$
  tilde(v)_1 ->_("orthogonalise") tilde(v)_1 - braket(v_0,tilde(v)_1) v_0 ->_"normalise" v_1
$
ここで, 内積を $h_(1, 1) = braket(v_0,tilde(v)_1) = braket(v_0,hat(A)v_0)$ と表すことにします。また, 規格化したときの系数を $h_(2, 1)=|tilde(v)_1 - h_(1, 1)v_0|$ と表すことにします。このとき, $v_0$ と $v_1$ は規格直交しており, 
$
  cal(K)_2 (hat(A), v_0) = "span"{v_0, v_1}
$
と書けます。また, 
$
  hat(A)v_0 - h_(1, 1) v_0 = h_(2, 1) v_1
  <=> hat(A) v_0 = h_(1, 1) v_0 + h_(2, 1) v_1
$
の関係から, 
$
  mat(delim: "[", v_0^dagger; v_1^dagger) hat(A)[v_0] = mat(delim: "[", h_(1, 1); h_(2, 1))
$
となります。

同様に, 作用素 $hat(A)$ とクリロフ基底 $v_1$ の積 $tilde(v)_2 = hat(A)v_1$ を計算し, グラム・シュミット直交化を行い, $v_2$ を得ます。
$
  hat(A)v_1 - h_(2, 1) v_0 - h_(2, 2) v_1 = h_(3, 2) v_2
$
の関係から, 
$
  mat(delim: "[", v_0^dagger; v_1^dagger; v_2^dagger) hat(A) mat(delim: "[", v_0, v_1) = mat(delim: "[", h_(1, 1), h_(2, 1); h_(2, 1), h_(2, 2); 0, h_(3, 2))
$
となります。

この操作を繰り返すことで, 最終的には
$
hat(A) [v_0, v_1, dots.c, v_n] = [v_0, v_1, dots.c, v_(n+1)]
mat(delim: "[", 
    h_(1, 1), h_(1, 2), dots.c, h_(1, n-1), h_(1, n);
    h_(2, 1), h_(2, 2), dots.c, h_(2, n-1), h_(2, n);
    0,        dots.down, dots.down, dots.v, dots.v;
    dots.v, dots.down, dots.down, dots.v, dots.v;
    0, 0, dots.down, h_(n, n-1), h_(n, n);
    0, 0, 0, 0, h_(n+1,n);
    )
  \
  <=> V_(n+1)^dagger hat(A) V_n = H_(n+1, n)
$ <eq:hessenberg>
を得ます。ここで, グラム・シュミット直交化のときに計算した, 内積を格納した行列 $H$ は*ヘッセンベルグ行列 (Hessenberg matrix)* とよばれ, @eq:hessenberg からもわかるように, ヘッセンベルグ行列は, 作用素 $hat(A)$ をクリロフ部分空間に射影した行列にもなっています。つまり, $hat(A)$ に関する固有値問題を解く際は, ヘッセンベルグ行列を代わりに解き, 得られた固有ベクトルをレイリー・リッツ法の@eq:ritz と同様に $V$ によって復元して上げればよいです。@alg:arnoldi に $V_n$ と $H_(n+1, n)$ を求めるアルゴリズムを示します。

#show: style-algorithm
#algorithm-figure(
  "アーノルディ過程",
  vstroke: .5pt + luma(200),
  inset: .8em, // more spacing between lines
  {
    import algorithmic: *
    Procedure(
      "Arnoldi",
      ($hat(A)$, $v_0$, $n$, $epsilon$),
      {
        For(
          $k in 1,2, dots, n$,
          {
            Comment([Extend Krylov space])
            Assign([$tilde(v)_k$], [$hat(A)v_(k-1)$])
            Comment([Gram-Schmidt Orthogonalisation])
            For(
              $i in 1,2, dots, k-1$,
              {
                Comment([この内積計算は独立なので並列化可能])
                Assign([$h_(i, k)$], [$braket(v_i,tilde(v)_k)$])
              }
            )
            For(
              $i in 1,2, dots, k-1$,
              {
                Assign([$tilde(v)_k$], [$tilde(v)_k - h_(i, k) v_i$])
              }
            )
            Assign([$h_(k+1, k)$], [$|tilde(v)_k|$])
            Assign([$v_(k+1)$], [$tilde(v)_k/h_(k+1, k)$])
          }
        )
        Return[${v}, {h}$]
      },
    )
  }
) <alg:arnoldi>

=== ランチョス法による基底状態計算
*ランチョス (Lanczos) 法*は, アーノルディ過程のエルミート行列に特化した手法であり, 量子多体系における基底状態計算に広く用いられています。作用素がエルミート行列である場合, @eq:hessenberg に示したようにヘッセンベルグ行列もまたエルミート行列になります。ヘッセンベルグ行列の $h_(i, j) (i > j+1)$ はゼロなので, エルミート行列であるとき $h_(i, j) (j > i+1)$ もまたゼロになります。また, エルミート行列の対角成分は実数なので, $h_(i, i) =: alpha_i$ は実数です。さらに, ヘッセンベルグ行列の $h_(i+1, i)$ はベクトルのノルムで定義されていたので, これも実数になります。したがって, ヘッセンベルグ行列がエルミート行列であるとき, $h_(i+1, i) = h_(i, i+1) =: beta_i$ もまた実数になります。#footnote([複素吸収ポテンシャルを加えた場合など, ハミルトニアンがエルミート行列と歪エルミート (skew-Hermitian) 行列の和で記述した場合は, $alpha_i$ が虚数になりますが, 三重対角性は維持されるはずです。それ以外の非エルミート作用素の場合は, アーノルディ過程を用いるべきです。])
したがって, $hat(A)$ がエルミート行列であるとき, ヘッセンベルグ行列 $H_n$ は帯成分に $alpha_i, beta_i$ をもつ実対称三重対角行列になります。@alg:lanczos にランチョス法によるエルミート作用素 $hat(A)$ の固有値問題を解くアルゴリズムを示します。

#show: style-algorithm
#algorithm-figure(
  "ランチョス法",
  vstroke: .5pt + luma(200),
  inset: .8em, // more spacing between lines
  {
    import algorithmic: *
    Procedure(
      "Lanczos",
      ($hat(A)$, $v_0$, $n$, $epsilon$),
      {
        Assign[$beta_0$][$|v_0|$]
        For(
          $k in 1,2, dots, n$,
          {
            Assign([$alpha_k$], [$braket(v_k,hat(A), v_k)$])
            Comment([Extend Krylov space and orthogonalisation])
            IfElseChain(
              $k=1$,
              {
                Assign[$tilde(v)_(k)$][$hat(A)v_(k-1) - alpha_(k-1)v_(k-1)$]
              },
              Assign([$tilde(v)_(k)$], [$hat(A)v_(k-1) - alpha_(k-1)v_(k-1) - beta_(k-2)v_(k-2)$]),
            )
            Assign([$beta_(k)$], [$|tilde(v)_(k)|$])
            Assign([$v_(k)$], [$tilde(v)_(k)/beta_(k)$])
            Comment([Diagonalise tridiagonal Hessenberg matrix])
            Assign([$T$], [$mat(
            alpha_1, beta_1, 0, dots, 0;
            beta_1, alpha_2, beta_2, dots, 0;
            0, beta_2, dots.down, dots.down, dots.v;
            dots.v, dots.down, dots.down, alpha_(k-1) , beta_(k-1);
            0, 0, dots, beta_(k-1), alpha_k
            )$])
            Assign([$(E, Y)$],[$"Eigen"(T)$])
          },
          If([$beta_n < epsilon$],
            {
              Break
            },
          )
        )
        Assign([$V$])[$mat(delim: "[", v_1, v_2, dots.c, v_k)$]
        Assign([$Psi$])[$V Y$]
        Return[$(E, Psi)$]
      },
    )
  }
) <alg:lanczos>

=== 固有値計算のための発展的な部分空間
ランチョス法では部分空間 $cal(K)_n$ を拡張する際に, 新しい直交基底は愚直に $hat(A) v_k$ を $cal(K)_k$ に規格直交化して追加していました。ランチョス法はヘッセンベルグ行列が作用素 $hat(A)$ をクリロフ部分空間に射影した行列になっているという性質を活かせますが, $cal(K)_n$ における近似的な固有対を求めたときに得られる情報を使っていません。

そこで, 最低固有状態の固有対を効率的に求めるために, 部分空間を改良します。*デービッドソン (Davidson) 法*では残差ベクトル
$
  r_k = hat(A) Y_0 - E_0 Y_0
$
についての修正方程式 (線形方程式)
$
  ("diag"(hat(A)) bb(1) - E bb(1)) tilde(v)_(k+1) = r_k
$ <eq:davidson>
を解いたあとに,  $tilde(v)_(k+1)$ を $cal(K)_(k)$ に対して規格直交化します。ここで, $(E_0, Y_0)$ は $k$ 反復目の部分空間で得られた最低固有対です。理想的には $hat(A)-E_0 bb(1)$ について解きたいですが, $hat(A)$ が巨大な行列のときはそれが困難になるので, $hat(A)$ の対角成分だけを取り出したもので $hat(A) approx "diag"(hat(A))$ と近似して解きます。#footnote([ランチョス法は, 修正方程式を $"diag"(hat(A)) bb(1) - theta_k bb(1) -> bb(1)$ にしたものに対応します。])
特にデービッドソン法は $hat(A)$ の対角項が支配的なときに有効であることが知られています。@davidson1975davidson

*ヤコビ--デービッドソン (Jacobi--Davidson) 法*は, 修正方程式を
$
  (bb(1) - Y_0 Y_0^dagger) (hat(A) - E_0 bb(1)) (bb(1) - Y_0 Y_0^dagger) tilde(v)_(k+1) = r_k
$
にしたものです。@sleijpen2000vandervorst この修正方程式はGMRES法 @saad1986schultz などの反復法で解かれます。$hat(A) approx "diag"(hat(A))$ のような近似は使いません。

ランチョス法, デービッドソン法, ヤコビ--デービッドソン法で, 固有値を $-1.0$ から $1.0$ の範囲に等間隔にもつような $101 times 101$ の密行列を対角化したときの様子を#text([@fig:eigenvalue-comparison])に示します。ランチョス法では, 修正方程式を解く必要がないため, 1ステップあたりの計算時間が短くなります。また, 最低固有エネルギーと最大固有エネルギーの両方の方に漸近していく様子がみえます。デービッドソン法も修正方程式はベクトルの割り算をするだけなので計算量は低いです。ただし, $hat(A)$ の対角項が支配的でないので, この系では良い結果は得られません。ヤコビ--デービッドソン法では, 早期ステップでは初期ベクトルが悪いと, なかなか最低固有エネルギー $-1.0$ に近づきませんが, 一度最低固有エネルギーに近づけば, そのあとは数ステップで計算機誤差 ($tilde 10^(-15)$) 程度に収束していくことがわかります。また, 修正方程式を解く際に反復法を用いるため計算時間が長くなります。

#figure(
  caption: [ランチョス法 (上), デービッドソン法 (中), ヤコビ--デービッドソン法 (下) で, 固有値を $10, 20, 30, dots.c, 1000$ にもつような $100 times 100$ の密行列を対角化したときの様子。],
  placement: top,
  image("figures/lanczos_davidson_jd.pdf", width: 85%),
) <fig:eigenvalue-comparison>

また電子状態計算では, 低励起状態にも興味があるため, デービッドソン法を求めたい固有状態 (根) の数だけ部分空間を用意するように拡張したデービッドソン-リウ (Davidson--Liu) 法がよく用いられます。対角化アルゴリズムを網羅的に解説した邦書として参考文献 @hasegawaDiagSVD を挙げます。

=== ランチョス法による時間発展 <sec:lanczos-time-evolution>
短い時間ステップ幅での時間発展は, ランチョス法を用いて効率的に計算できます。これは時間推進演算子が作用素のテイラー展開でうまく近似できるためです。
$
  exp(hat(H)/(i hbar) Delta t) approx sum_(n=0)^(p-1) (hat(H)/(i hbar) Delta t)^n / n!
$ <eq:taylor-expansion-propagator>
大抵の量子動力学計算の場合 $p=10$ 程度もあれば十分な精度が得られます。#text([@sec:exact-diagonalization])で示したように波動関数の時間発展は次のように与えられます。
$
  ket(psi(Delta t)) = exp(hat(H)/(i hbar) Delta t) ket(psi(0))
$ <eq:time-evolution-propagator>
@eq:time-evolution-propagator に@eq:taylor-expansion-propagator を代入すると, 
$
  ket(psi(Delta t)) approx sum_(n=0)^(p-1) ((Delta t)/ (i hbar))^n / n! hat(H)^n ket(psi(0))
$
となります。これの右辺をよく見ると, 
$
  ket(psi(Delta t)) in cal(K)_p (hat(H), ket(psi(0))) = "span"{ket(psi(0)), hat(H)ket(psi(0)), dots.c, hat(H)^(p-1)ket(psi(0))}
$
となっていることがわかります。ということは, ランチョス過程 (非エルミート作用素の場合はアーノルディ過程) を用いて, クリロフ部分空間の規格直交基底 $V = mat(delim: "[", v_0, v_1, dots.c, v_(p-1))$ を用意できれば, @eq:time-evolution-propagator に恒等演算子の分解 $hat(bb(1)) = sum_(i=0)^(p-1) ket(v_i) bra(v_i)$ を挿入して, 
$
  ket(psi(Delta t)) &approx sum_(i=0)^(p-1) ket(v_i) bra(v_i) exp(hat(H)/(i hbar) Delta t) sum_(j=0)^(p-1) ket(v_j) braket(v_j, psi(0))\
  &= V V^dagger exp(hat(H)/(i hbar) Delta t) V V^dagger ket(psi(0))
$
と書けます。@alg:arnoldi に示したように, $ket(psi(0))$ が規格化されていれば, 
クリロフ部分空間の最初の基底は $v_0 = ket(psi(0))$ であり, 
$
  braket(v_i, psi(0)) = cases(1 quad & (i=0), 0 quad& (i>0))
$
が成立します。また, $V^dagger hat(H) V in CC^(p times p)$ の固有対を $(E, U)$ とすると, 
$
  V^dagger exp(hat(H)/(i hbar) Delta t) V = U^dagger exp(E/(i hbar) Delta t) U
$
となります。したがって, 
$
  ket(psi(Delta t)) approx V U^dagger exp(E/(i hbar) Delta t) U mat(delim: "[", 1; 0; dots.v; 0)
  = V U^dagger exp(E/(i hbar) Delta t) U[1:p, 1]
$
として時間発展を評価できます。ここで, $V in CC^(n times p)$, $U^dagger exp(E/(i hbar) Delta t) U in CC^(p times p)$, $mat(delim: "[", 1, 0, dots.c, 0)^top in CC^(p times 1)$ です。このとき, ヘッセンベルグ行列の対角化は必要ですが, せいぜい $10 times 10$ 程度の小行列なので, その計算量はほぼ無視できます。計算複雑性のボトルネックはランチョス過程において, $hat(H)v_i$ を計算する部分で $psi(0)$ の長さを $N$ とすると行列--ベクトル積の計算量は $cal(O)(N^2)$ です。またGPU使用する際にはもう一つ注意すべき箇所があります。$V$ と $U^dagger exp(E/(i hbar) Delta t) U[1:p, 1]$ の積 $cal(O)(N p)$ を計算する際, 大きい配列 $V$ はGPUのVRAMに保存していることが多いですが, 小行列の対角化をCPUで実行した場合には $U^dagger exp(E/(i hbar) Delta t) U[1:p, 1]$ はCPUメモリに保存されています。したがって, この行列--ベクトル積を評価するには, どちらかを別のメモリに通信する必要があり, そこもボトルネックになりうります。この方法は特に*短反復ランチョス (short iterative Lanczos; SIL) 法*と呼ばれます。@park1986light
複素吸収ポテンシャル (complex absorbing potential; CAP) やリウヴィル空間における時間発展では, 作用素が非エルミート行列となるため, アーノルディ過程を用いる必要がありますが, 基本的な考え方は同じです。
