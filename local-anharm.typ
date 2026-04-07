#import "@preview/physica:0.9.7": ket, bra, braket, hbar

=== 非調和振動子と座標回転 <sec:anharm-coord>

本節の内容は主論文@hino2022kurashige[]をもとに一部再計算したものです。非調和ポテンシャル@eq:qff-potential により, 量子多体計算を行う場合, 果たして基準振動座標系が最適な座標系でしょうか？
#text([@fig:svd-comparison]) (#ref(<fig:svd-comparison>, form: "page", supplement: "p.")) でみたように, 座標系を事前に回転しておくことで特異値分解による圧縮の精度が高められます。ですから, 非調和ポテンシャルの質量荷重座標系 $bold(q)$ に事前に何らかの回転 $P in "O"(f)$ を施して
$
  tilde(bold(q)) = P bold(q) <=> tilde(q)_j = sum_(i=1)^f P_(j i) q_i
$ <eq:rotation-coordinate>
としてから量子多体計算を行うことで, より高精度な計算が可能になるかもしれません。

座標回転をする際は運動エネルギー演算子 $hat(T)_("n")$ にも注意が必要です。
$
  hat(T)_("n") = -sum_(i=1)^f hbar^2/2 ("d"^2)/("d" q_i^2) = -hbar^2/2 mat(delim: "[", "d"/("d" q_1), "d"/("d" q_2), dots.c, "d"/("d" q_f)) mat(delim: "[",  "d"/("d" q_1); "d"/("d" q_2); dots.c; "d"/("d" q_f))
$
ここで, 連鎖律を用いて, 
$
  "d"/("d" q_i) = sum_(j=1)^f "d"/("d" tilde(q)_j) dot ("d" tilde(q)_j)/("d" q_i) = "d"/("d" tilde(q)_j) dot P_(i j)
$
となることから, 
$
  hat(T)_("n") = -hbar^2/2 mat(delim: "[", "d"/("d" tilde(q)_1), "d"/("d" tilde(q)_2), dots.c, "d"/("d" tilde(q)_f)) P P^top mat(delim: "[",  "d"/("d" tilde(q)_1); "d"/("d" tilde(q)_2); dots.c; "d"/("d" tilde(q)_f))
  = -hbar^2/2 sum_(j=1)^f "d"^2/("d" tilde(q)_j^2) quad (because P P^top = bb(1))
$ <eq:rotation-kinetic-energy>
となり, 直交直線座標系のままなら特段の配慮は必要ありません。

非調和ポテンシャルに対する, 最適な座標回転 $P$ を見つけるのは目的関数にも依存するヒューリスティックな問題です。八木らは, 非調和ポテンシャルに対して, *振動自己無頓着 (vibrational self-consistent field; VSCF)* 法 @bowman1986bowman すなわち, 平均場型 (ランク1) の調和振動子基底の波動関数の変分最適化エネルギーすなわち*ゼロ点振動エネルギー (zero point energy; ZPE)* を最小化するような座標回転を提案しました。@yagi2012hirata 平均場近似のゼロ点エネルギーを最小化するような座標回転を*最適化座標 (optimized coordinate)* と呼びます。最適化座標では, 振動モードを局在化するような情報を明示的に評価関数に含めていないにもかかわらず, OH伸縮振動やCH伸縮振動といった高周波振動が顕著に局在化することが知られています。

Jacob と Reiher はより明示的に分子振動モードの変位ベクトルが局在化するような目的関数を導入することで, 大規模分子の振動モードを局在化させる座標回転を提案しました。@jacob2009reiher 二つの目的関数が導入されており, 一つ目は
$
  F_("atom") = sum_(p=1)^(f_"mode") sum_(i=1)^(N_"atom") 
  (sum_(alpha in {x, y, z}) (tilde(q)_(i alpha, p))^2)^2
$ <eq:atom-objective-function>
という目的関数です。ここで $tilde(q)_(i alpha, p)$ はモード $p$ の $i$ 番目の原子の $alpha$ 方向の変位ベクトルの大きさです。二つ目は
$
  F_("mode") = sum_(p<q)^(f_"mode") (sum_(i=1)^(N_"atom") (tilde(q)_(i, p)-tilde(q)_(i, q))bold(R)_i)^2
$ <eq:mode-objective-function>
という目的関数です。ここで $tilde(q)_(i, p)$ はモード $p$ の $i$ 番目の原子の変位ベクトル (3次元ベクトル) です。$bold(R)_i$ は $bold(R)_i dot bold(R)_j = delta_(i j)$ を満たすような基底です。一つめの目的関数は, 原子それぞれにどれだけ局在化しているのかに注目しているのに対して, 二つ目の目的関数は, モード同士がどれだけ離れているのかに注目しています。式を見てもわかりにくいので二原子系を例に具体的に計算してみましょう。
$
  bold(q)_"decart" = mat(delim: "[", 
  1, 0, 0, 0, 0, 0;
  0, 1, 0, 0, 0, 0;
  0, 0, 1, 0, 0, 0;
  0, 0, 0, 1, 0, 0;
  0, 0, 0, 0, 1, 0;
  0, 0, 0, 0, 0, 1;
),
quad
bold(q)_"mode" = mat(delim: "[", 
  1/sqrt(2), 0, 0, -1/sqrt(2), 0, 0;
  1/sqrt(2), 0, 0, 1/sqrt(2), 0, 0;
  0, 1/sqrt(2), 0, 0, -1/sqrt(2), 0;
  0, 1/sqrt(2), 0, 0, 1/sqrt(2), 0;
  0, 0, 1/sqrt(2), 0, 0, -1/sqrt(2);
  0, 0, 1/sqrt(2), 0, 0, 1/sqrt(2);
)
$
の二つのうち#footnote([
ここで列方向がモード $p$ で行方向が $i times.o alpha$ を一次元にしたものです。
]), $x$ 方向の運動モード
$
  bold(q)_("decart")^x = mat(delim: "[", 1, 0, 0, 0, 0, 0;
  0, 0, 0, 1, 0, 0;
  ),
  quad
  bold(q)_("mode")^x = mat(delim: "[", 1/sqrt(2), 0, 0, -1/sqrt(2), 0, 0;
  1/sqrt(2), 0, 0, 1/sqrt(2), 0, 0;
  ),
$
について考えてみましょう。目的関数を評価すると, 
$
  F_("atom")(bold(q)_("decart")^x)
  &= 
  ((1^2 + 0^2 + 0^2)^2 + (0^2 + 0^2 + 0^2)^2) \
  &quad+ ((0^2 + 0^2 + 0^2)^2 + (1^2 + 0^2 + 0^2)^2) \
  &= 2
$
$
  F_("atom")(bold(q)_("mode")^x)
  &= 
  ((1/sqrt(2))^2 + 0^2 + 0^2)^2 + ((-1/sqrt(2))^2 + 0^2 + 0^2)^2 \
  &quad+((1/sqrt(2))^2 + 0^2 + 0^2)^2 + ((1/sqrt(2))^2 + 0^2 + 0^2)^2 \
  &= 1
$
となります。この例からわかるように, この目的関数を最大化するような, $tilde(bold(q))$ はデカルト座標をそのまま使ったようなものになってしまうので, 振動的な描像を保つような制約を課す必要があります。例えば, 基準振動座標から始めて, 調和振動子における周波数の差が閾値以下の振動モードの組に関するギブンス回転 $P_(i,j) (theta)$ のみを認めるような制約で, 
$
P=product_(|omega_i - omega_j| < delta omega) P_(i,j) (theta_(i,j))
$ 
のような多様体で反復最適化を行うことで, 振動的な描像を保つことができます。@cheng2016steele 二つ目の目的関数についても同様に計算すると, 
$
  F_("mode")(bold(q)_("decart")^x)
  &= (mat(delim: "[", 1, 0, 0) bold(R)_1 + mat(delim: "[", 1, 0, 0) bold(R)_2)^2 =2
$
$
  F_("mode")(bold(q)_("mode")^x)
  &= (mat(delim: "[", 0, 0, 0) bold(R)_1 + mat(delim: "[", -sqrt(2), 0, 0) bold(R)_2)^2 =2
$
となり, こちらの場合は二つの座標系は同じ値になりますが, この場合でも振動的な描像を保つような制約を課す必要があった方が良いでしょう。

最後に, 目的関数を設定せずに決定論的に局在化座標を作る方法を紹介します。この方法では分子に対して, 事前に局在化させる原子をグループ化して, 
$
cal(G)_i subset {1, 2, dots.c, N_"atom"}
$
を定義します。ここで
$
  union.big_(i=1)^(M_"group") cal(G)_i = {1, 2, dots.c, N_"atom"}
$
$
  cal(G)_i inter cal(G)_j = emptyset quad forall i != j
$
を満たすようにします。そして, $cal(G)_i$ の原子だけで荷重座標に対するエネルギーのヘッセ行列 $K_(cal(G)_i)$ を計算し, @eq:hessian-matrix と同様に対角化すると, $cal(G)_i$ の原子だけが変位ベクトルをもつような振動モードが得られます。この操作をすべてのグループに対して行うことで, 局在化座標が得られます。各グループのデカルト座標に対する回転行列を $P_(cal(G)_i)$ とすると, 全体のデカルト座標に対する回転行列 $P$ は
$
  P = mat(delim: "[", P_(cal(G)_1), 0, dots.c, 0;
  0, P_(cal(G)_2), dots.down, 0;
  dots.v,dots.down,dots.down,dots.v;
  0, 0, dots.c, P_(cal(G)_M_"group");
  )
$
のようなブロック対角行列になります。本書では, この方法を*部分ヘッセ行列法 (partial Hessian method)* と呼び, この方法で得られる座標系を単に*局在化座標 (local coordinate)* と呼ぶことにします。@head1997head
この方法にはいくつかの注意が必要です。基準座標系では, 平行移動と回転運動の6つの自由度を取り除くことができましたが, この方法では素直にそれらの自由度を取り除くことができません。#footnote([回転運動については, 直線座標である限り擬似的に取り除いていることに注意。])例えば, 平行移動の自由度を除くには, $N_"atom"$ 個の原子の中から一つの原子を固定するなどの工夫が必要です。

振動モードの回転の影響を調べるために, ポリアセチレン #text([$"H-(CH=CH)"_n"-H"$]) の非調和基底状態計算を行います。まず, $n=3$ の all-trans-1,3,5-hexatriene の $1100 space "cm"^(-1)$ 以上の振動モードを対象に, 
1. ヘッセ行列の対角化による基準振動座標系
2. ランク1波動関数の変分エネルギーを最小化する最適化座標系
3. 部分ヘッセ行列の対角化と@eq:atom-objective-function 最大化 (周波数の差は $300 space "cm"^(-1)$ 以下) による局在化座標系
の三つの座標系を比較します。非調和ポテンシャル@eq:qff-potential を決定するために, `SINDO`ライブラリの`RunMakePES`モジュールを使って計算しました。#footnote([#link("https://github.com/yagikiyoshi/sindo")[`https://github.com/yagikiyoshi/sindo`]])電子状態計算は, `Gaussian16`ソフトウェア @g16 で密度汎関数`B3LYP`, 原子基底関数を`cc-pVDZ`として行いました。最適化座標と局在化座標の生成も`SINDO`ライブラリを用いました。局在化座標では, ポリアセチレンを各グループが$"C=C"$とそれに付随する水素を含むような領域でグループ分けしました。(#text([@fig:c6h8-domain])参照)
#figure(
  caption: [アセチレン $"H-(CH=CH)"_3"-H"$ の局在化座標のグループ分け#footnote([Reprinted with permission from @hino2022kurashige. Copyright 2022 American Chemical Society.])],
  image("figures/c6h8_domain.pdf", width: 40%),
) <fig:c6h8-domain>

#figure(
  caption: [典型的な基準振動モード (左) と局在化振動モード (右), 上からCH変角振動 ($1100 tilde 1500 space "cm"^(-1)$), CC伸縮振動 ($1600 tilde 1800 space "cm"^(-1)$), CH伸縮振動 ($3100 tilde 3500 space "cm"^(-1)$) に対応しています。#footnote([Reprinted with permission from @hino2022kurashige. Copyright 2022 American Chemical Society.])],
  grid(
    rows: 3,
    columns: 2,
    image("figures/c6h8_CH_bend_vib.pdf", width: 60%),
    image("figures/c6h8_CH_bend_local_vib.pdf", width: 60%),
    image("figures/c6h8_CC_stretch_vib.pdf", width: 60%),
    image("figures/c6h8_CC_stretch_local_vib.pdf", width: 60%),
    image("figures/c6h8_CH_stretch_vib.pdf", width: 60%),
    image("figures/c6h8_CH_stretch_local_vib.pdf", width: 60%),
  )
) <fig:c6h8-vib>

典型的な基準振動モードと局在化座標の振動モードを#text([@fig:c6h8-vib])に示します。こうして得られた座標系で分子振動の密度行列繰り込み群法の最適化を行い振動基底状態の波動関数を得ました。このとき, 振動波動関数の基底関数は, 離散変数表示基底を1モードあたり $d=9$ 個用いて, 行列積状態の結合次元は $m=128$ としました。また, 行列積状態の格子とモードの対応については, 基準振動座標系では周波数順, 最適化座標では8つのCH伸縮モードが局在化するので, そのうち4つを左端, 残りの4つを右端に配置しました。局在化座標では, グループ分けした領域に基づいて行列積状態の左右とグループの左右が対応するように配置しました。(#text([@fig:c6h8-mps])参照)
4次多項式ポテンシャルは#text([@sec:graph-mpo])の方法で行列積演算子に変換しました。

#figure(
  caption: [局在化座標の行列積状態の配置#footnote([Reprinted with permission from @hino2022kurashige. Copyright 2022 American Chemical Society.])],
  placement: top,
  image("figures/MPS_lattice_c6h8.pdf", width: 90%),
) <fig:c6h8-mps>

得られた振動基底状態の波動関数について, 量子相互情報量
$
  I(i,j) = S(rho_i) + S(rho_j) - S(rho_(i,j))
$ <eq:quantum-mutual-information>
を計算しました。ここで, $rho_i$ は $i$ 番目の振動モードの縮約密度行列 (すなわち, @eq:1rdm-tn に示したような部分対角和), $rho_(i,j)$ は $i$ 番目と $j$ 番目の振動モードの縮約密度行列 (すなわち, 二つの脚だけ残した部分対角和), $S(rho)$ は@eq:von-neumann-entropy で定義されるフォンノイマンエントロピーです。もし, $rho_(i,j) = rho_i times.o rho_j$ のように, 二つの振動モードのエンタングルメントがない場合, エントロピーの加法性から $S(rho_(i,j)) = S(rho_i) + S(rho_j)$ となります。ですから, @eq:quantum-mutual-information は $I(i,j) = 0$ となります。逆に, $I(i,j) > 0$ の場合, 二つの振動モードはエンタングルしており, その量が大きいほどエンタングルメントが強いことを表します。量子相互情報量の計算結果を#text([@fig:c6h8-quantum-mutual-information])に示しました。基準座標系では, どの振動モードも非常に強くエンタングルしていることがわかります。最適化座標系では, 基準振動座標系に比べて, エンタングルメントが弱くなっていることがわかります。部分ヘッセ行列法では, いくつかの近接モード間では最適化座標系よりもエンタングルが強いですが, ヒートマップが帯行列のようになっていることから, 遠方のモード間ではエンタングルが弱くなっていることがわかります。この遠方のエンタングルメントを小さくするというのは, テンソルネットワークを多自由度系に拡張する際に局所性を活かせるという点で重要です。

#figure(
  caption: [量子相互情報量の計算結果。左から基準振動座標系, 最適化座標系, 局在化座標系に対応しています。],
  placement: top,
  grid(
    rows: 1,
    columns: 3,
    image("figures/c6h8_normal_rdm.pdf", width: 100%),
    image("figures/c6h8_oc_rdm.pdf", width: 100%),
    image("figures/c6h8_local_rdm.pdf", width: 100%),
  )
) <fig:c6h8-quantum-mutual-information>

局在化座標系のモード数に対するスケーリングを見るために, ポリアセチレンの長さ $n$ を増やして, 密度行列繰り込み群法の計算を同様に実行しました。結果を#text([@fig:c6h8-scaling])に示しました。興味深いことに, 局在化座標系はテンソルネットワークの局所性をいかせており, 系の大きさが大きくなっても収束に必要な結合次元はおおよそ一定であることがわかりました。

#figure(
  caption: [局在化座標系のモード数に対するスケーリング],
  placement: top,
  image("figures/delta_zpe_log10_bw.pdf", width: 90%),
) <fig:c6h8-scaling>


