#import "@preview/physica:0.9.7": ket, bra, braket, hbar
#import "@preview/algorithmic:1.0.6" as algorithmic: style-algorithm, algorithm-figure
#import "@preview/fletcher:0.5.8" as fletcher: diagram, node, edge
#import "macro.typ": H1, N14, C13, F19, P31

== 基底と対応する演算子 <sec:basis-and-operator>
=== 原子基底から分子軌道基底へ <sec:ao-to-mo>
量子化学の究極の目標は, 以下に示す電子と原子核のハミルトニアンを解くことです。
$
  hat(H) = hat(T)_("e") + hat(T)_("n") + hat(V)
  \
  hat(T)_("e") = -sum_(i=1)^n hbar^2/(2 m_e) nabla_i^2 \
  hat(T)_("n") = - sum_(A=1)^N hbar^2/(2 M_A) nabla_A^2 \
  hat(V) =
  - sum_(i=1)^n sum_(A=1)^N (k_("c") Z_A e^2)/(|bold(r)_i - bold(R)_A|) + sum_(i<j) (k_("c") e^2)/(|bold(r)_i - bold(r)_j|) + sum_(A<B) (k_("c") Z_A Z_B e^2)/(|bold(R)_A - bold(R)_B|)
$
ここで, $i, j$ は電子の添字, $A, B$ は原子核の添字, $n$ は電子数, $N$ は原子核数, $m_e$ は電子質量, $M_A$ は $A$ 番目の原子核の質量, $Z_A e$ は $A$ 番目の原子核の電荷, $bold(r)_i, bold(R)_A$ はそれぞれ $i$ 番目の電子と $A$ 番目の原子核の位置ベクトル, $k_("c") = 1/(4 pi epsilon_0)$ はクーロン定数です。量子化学では, $1=hbar=e=m_e=k_("c")$ とする*原子単位系 (atomic unit; a.u.)* を用いると見通しが良くなります。#footnote([このとき長さ単位ボーア (Bohr) 半径 $a_0 = hbar^2/(m_e k_("c") e^2)$ , エネルギー単位ハートリー (Hartree) $E_h = hbar^2/(m_e a_0^2)$, 時間単位 $hbar/E_h$ を用いる。])
$
  hat(T)_("e") = -1/2 sum_(i=1)^n nabla_i^2 \
  hat(T)_("n") = - sum_(A=1)^N 1/(2 M_A) nabla_A^2 \
  hat(V) =
  - sum_(i=1)^n sum_(A=1)^N (Z_A)/(|bold(r)_i - bold(R)_A|) + sum_(i<j) 1/(|bold(r)_i - bold(r)_j|) + sum_(A<B) (Z_A Z_B)/(|bold(R)_A - bold(R)_B|)
$ <eq:full-quantum-hamiltonian>
このハミルトニアンを電子と原子核についての波動関数 $ket(Psi({bold(r_i)}, {bold(R)_A}, t))$ で解くことができれば理想ですが, 厳密解が得られるのはせいぜい水素原子など非常に限られた系であり, 数値的に解けるのも数原子数電子程度までです。そこで, *ボルン・オッペンハイマー近似*を導入します。電子の質量に比べて原子核の質量は1000倍以上と非常に大きいため, 原子核は電子に対して静止しているとみなせます。そこで波動関数を次のように分離します。
$
  ket(Psi({bold(r_i)}, {bold(R)_A}, t)) = ket(Psi_("e")({bold(r_i)}; {bold(R)_A})) ket(Psi_("n")({bold(R)_A}, t))
$
ここで,  $ket(Psi_("e")({bold(r_i)}; {bold(R)_A}))$ は原子核位置 ${bold(R)_A}$ が条件付きパラメータとして与えられたときの電子波動関数であり, $ket(Psi_("n")({bold(R)_A}, t))$ は時間に依存する原子核運動の波動関数です。後者については次節以降で詳しく述べます。まず, 前者の電子状態計算について考えます。

ボルン・オッペンハイマー近似のもとで, 電子についての解くべきハミルトニアンは以下の通りです。#footnote([原子核-原子核間のクーロン相互作用は定数項であり, 後述するポテンシャルエネルギー曲面との一貫性のため, 電子ハミルトニアンに含めておきます。])
$
  hat(H)_("e") = hat(T)_("e") + hat(V)_("e") \
  hat(V)_("e") = - sum_(i=1)^n sum_(A=1)^N (Z_A)/(|bold(r)_i - bold(R)_A|) + sum_(i<j) 1/(|bold(r)_i - bold(r)_j|) + sum_(A<B) (Z_A Z_B)/(|bold(R)_A - bold(R)_B|)
$
*分子軌道 (molecular orbital; MO) 法*における一電子近似 (平均場近似) では, 基底状態の $n$ 電子波動関数を次のように近似します。#footnote([簡単のため, $n$ が偶数で閉殻 (closed shell) であるとします。])
$
  Psi_0 &=
  |phi_1, phi_2, dots.c, phi_n| \
  &=
  |psi_1 alpha_1, psi_1 beta_1,  dots.c psi_(n/2) alpha_(n/2), psi_(n/2) beta_(n/2)| \
  \
  psi_k ({bold(r)_i}; {bold(R)_A}) &= sum_(mu=1)^m c_(k mu) chi_mu ({bold(r)_i}; {bold(R)_A})
$ <eq:slater-determinant>
ここで, $|space|$ は*スレーター (Slater) 行列式*を表し, $chi_mu (bold(r))$ は*原子軌道 (atomic orbital; AO) 基底*です。原子軌道基底は通常, STO-3Gや6-31Gなどのガウス型基底関数 (Gaussian type orbital; GTO) で表されます。また, $alpha, beta$ はそれぞれスピンアップ, スピンダウンを表すスピン関数であり, $phi_k$ は*スピン軌道 (spin orbital)* です。

#figure(
  caption: [スレーター行列式 (左) を参照とした多配置波動関数],
  diagram(
    cell-size: 0.5em,
    spacing: 0.3em,
    edge-stroke: .1em,
    for j in range(0, 20, step: 5) {
      for i in range(4) {
        edge((j,i), "r,r,r")
      }
    node(enclose: ((j, 0), (j + 3, 4.5)), corner-radius: 0.5em, fill: gray.lighten(80%))
    },
    node((1.5, 4.5), [$Psi_0$], fill: none, stroke: none),
    node((6.5, 4.5), [$Psi_1$], fill: none, stroke: none),
    node((11.5, 4.5), [$Psi_2$], fill: none, stroke: none),
    node((16.5, 4.5), [$Psi_3$], fill: none, stroke: none),
    node((-1, 1.5), [$C_0$], fill: none, stroke: none),
    node((4, 1.5), [$+C_1$], fill: none, stroke: none),
    node((9, 1.5), [$+C_2$], fill: none, stroke: none),
    node((14, 1.5), [$+C_3$], fill: none, stroke: none),
    node((19, 1.5), [$+dots.c$], fill: none, stroke: none),
    for i in range(2,4) {
    edge((1,i +0.5), "u", "->")
    edge((2,i -0.5), "d", "->")
    },
    for i in range(2,4) {
    edge((6,i +0.5), "u", "->")
    if i == 2 {
      edge((7,i -1 -0.5), "d", "->")
    } else {
      edge((7,i -0.5), "d", "->")
    }
    },
    for i in range(2,4) {
    if i == 2 {
      edge((11,i -1 +0.5), "u", "->")
    } else {
      edge((11,i +0.5), "u", "->")
    }
    edge((12,i -0.5), "d", "->")
    },
    for i in range(1,4,step: 2) {
    edge((16,i +0.5), "u", "->")
    edge((17,i -0.5), "d", "->")
    },
    node((3, 0), [$psi_(n/2+2)$], fill: none, stroke: none),
    node((3, 1), [$psi_(n/2+1)$], fill: none, stroke: none),
    node((3, 2), [$psi_(n/2)$], fill: none, stroke: none),
    node((3, 3), [$psi_(n/2-1)$], fill: none, stroke: none),
  )
) <fig:ci-wavefunction>

次に, ハートリー--フォック法で基底状態をよく近似する原子軌道基底の係数 ${c_(k mu)}$ が求まり, そのスレーター行列式を出発点として, 多体効果を取り込む方法を考えます。いま, 直交した $n$ 本のスピン軌道 $phi_k$ は $n$ 個の電子によって占有されています。一方で空間軌道 $psi_k$ は $m$ 本の原子軌道基底 $chi_mu$ の線形結合で表されるから, スピン軌道の総数は $2m$ であり, そのうち, $2m-n$ 本は空軌道 (仮想軌道)です。当然複雑に絡み合った電子状態が一電子近似で精度よく記述できるわけもなく, すべての分子軌道の重ね合わせを考慮した多重配置 (multi-configuration) で波動関数を展開すべきです。このとき, 多配置波動関数は次のように表されます。(@fig:ci-wavefunction)
$
  Psi = sum_(I in cal(P)) C_I Psi_I
$ <eq:multi-configuration-wavefunction>
ここで, $C_I$ はスレーター行列式 $Psi_I$ に対する重み係数です。$cal(P)$ は考慮するスレーター行列式の集合であり, 例えば, $2m$ 本のスピン軌道に $n$ 個の電子を詰め込むすべての組み合わせを考慮する*完全配置間相互作用 (full configuration interaction; FCI)* では, $|cal(P)| = (2m)!/(n!(2m-n)!)$ となります。また, 計算量と精度のトレードオフを考慮して, 例えば, 基底状態スレーター行列式 $Psi_0$ に対して, 一つの占有軌道 $psi_(n/2)$ を空軌道 $psi_(n/2+1)$ に置き換えたスレーター行列式を考慮するような集合 $cal(P)$ を選ぶこともできます。#footnote([この選び方こそ化学者の腕の見せ所ですが, 逆に言えば経験的な選び方に頼っている脆弱な点であるともいえます。])
原子軌道係数 ${c_(k mu)}$ を定数, 分子軌道係数 ${C_I}$ を最適化パラメータとした波動関数については第二量子化演算子を用いたハミルトニアン
$
  hat(H) = sum_(p q) braket(p, h, q) hat(a)_p^dagger hat(a)_q + 1/2 sum_(p q r s) braket(p q, r s) hat(a)_p^dagger hat(a)_q^dagger hat(a)_s hat(a)_r
$ <eq:second-quantized-hamiltonian>
を考えることで, 反対称性を自然に組み込むことができます。ここで, $hat(a)_p$ は $p$ 番目のスピン軌道に対応する消滅演算子 (annihilation operator) であり, $hat(a)_p^dagger$ はその生成演算子 (creation operator) であり, *反交換関係*
$
{hat(a)_p, hat(a)_q^dagger} = delta_(p q), {hat(a)_p, hat(a)_q} = {hat(a)_p^dagger, hat(a)_q^dagger} = 0
$
を満たします。
$"span"{ket("vac"), ket(arrow.b), ket(arrow.t), ket(arrow.b arrow.t)}$
における, 4次元ベクトル空間で具体的に第二量子化演算子を定義すると, 次のようになります。
$
  hat(a)_(arrow.b) = mat(delim: "[",
    0, 1, 0, 0;
    0, 0, 0, 0;
    0, 0, 0, 1;
    0, 0, 0, 0
  ),
  space
  hat(a)_(arrow.t) = mat(delim: "[",
    0, 0, 1, 0;
    0, 0, 0,-1;
    0, 0, 0, 0;
    0, 0, 0, 0
  ),
  hat(a)_(arrow.b)^dagger = mat(delim: "[",
    0, 0, 0, 0;
    1, 0, 0, 0;
    0, 0, 0, 0;
    0, 0, 1, 0
  ),
  space
  hat(a)_(arrow.t)^dagger = mat(delim: "[",
    0, 0, 0, 0;
    0, 0, 0, 0;
    1, 0, 0, 0;
    0,-1, 0, 0
  )
$
と表せます。また, *縮約密度行列 (reduced density matrix; RDM)* $braket(p, h, q), braket(p q, r s)$ は交換積分やクーロン積分をはじめとするガウス型基底の積分と重み係数 ${c_(k mu)}$ を縮約して算出されます。一般に電子状態計算における「多体」計算とは, この分子軌道係数 ${C_I}$ を@eq:second-quantized-hamiltonian のハミルトニアンのもとで最適化する問題であり, これもテンソルネットワークの対象の一つです。@chan2002head-gordon @chan2016white

量子化学計算の内容についてこれ以上深入りはしませんが, おおよそ解くべき多体問題の概要を掴んでいただけたなら幸いです。量子化学計算の詳細については, 例えば, 文献 @haradaQchem などを参考にしてください。第二量子化については, 例えば, 文献 @szabo2012ostlund などが詳しいです。
