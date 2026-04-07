#import "@preview/physica:0.9.7": ket, bra, braket, hbar
#import "@preview/algorithmic:1.0.6" as algorithmic: style-algorithm, algorithm-figure
#import "@preview/fletcher:0.5.8" as fletcher: diagram, node, edge

== 周波数領域と時間領域の双対性 <sec:duality>
時間依存シュレディンガー方程式による量子動力学と, 時間非依存シュレディンガー方程式による固有状態計算は表裏一体の関係にあります。すなわち, 時間発展方程式を解くことによって, 固有エネルギーを推定することもできます。時間非依存計算における静的な観測量は, 固有エネルギーや固有状態波動関数の密度, 重なり積分, 期待値などの量になります。時間依存計算の場合も同様に, 時間変数 $t$ の自由度をもった, 密度, 重なり積分, 期待値などでもよいです。時間依存計算の場合は, この他に, 相関関数を計算することで時間非依存系との対応を見出すこともできます。まず, 量子力学の教科書に登場する, フェルミの黄金律を思い出してみましょう。この式は, 一次の時間依存摂動理論から導出される遷移確率を与える式であり, 次式で与えられます。
$
  T_("f" <- "i") = (2 pi)/(hbar) |braket(psi_"f",hat(V),psi_"i")|^2 delta(E_"f" - E_"i" - hbar omega)
$ <eq:fermi-golden-rule>
ここで, $hat(V)$ は周波数 $omega$ で振動する摂動演算子 (例えば, 双極子演算子 $hat(mu) dot.c E$) で $psi_"f", psi_"i"$ はそれぞれ終状態と始状態の波動関数で, $E_"f", E_"i"$ はそれぞれの固有エネルギーです。さらに, 吸収スペクトル強度は次の式で表現できます。
#footnote([気相や液相では自由回転しているため3成分の双極子モーメントは平均化されるため, $1/3$ 倍される。入射平面波の時間平均強度が $1/2 c epsilon_0 E_0^2$ となるため, その規格化の都合で電場強度の2乗が消え, 分母に$c epsilon_0$ が現れる。本質的なのはパワースペクトルにエネルギーを乗じたものが吸収スペクトル強度に比例するという点である。])
$
  I(omega) = (pi omega) / (3 c epsilon_0 hbar^2) sum_(n) |braket(psi_n, hat(mu), psi_"i") |^2 delta (hbar omega - E_n + E_"i")
$ <eq:ir-spectrum-intensity>

この値は時間非依存計算によって, 固有対 $(E_n, psi_n)$ をすべて求め, 初期状態 $psi_"i"$ を固有状態で展開して評価することも可能です。しかしながら, 高エネルギー吸収などをみようとした場合は, クリロフ部分空間法で下の固有状態から順に計算する必要があり, 骨の折れる計算となります。特に低周波振動を多数含む場合は, 低エネルギー準位の数が膨大で現実的ではありません。一方で, 時間領域において時間依存シュレディンガー方程式を解くことによって, 吸収強度や遷移確率を評価することもできます。まず, 次式で与えられる波動関数 $Psi$ の*パワースペクトル (power spectrum)* 関数を考えてみましょう。
$
  sigma(E) = braket(Psi, delta(E - hat(H)), Psi)
$
ここで, $delta(E - hat(H))$ はデルタ関数で, $E$ はエネルギーです。いま, $Psi$ が $hat(H)$ の固有状態 $ket(psi_i)$ の線形結合で表されているとき, 
$
  Psi = sum_(i=1)^n c_i ket(psi_i)
$
となるから, 
$
  sigma(E) = sum_(i=1)^n |c_i|^2 delta(E - E_i)
$
となります。つまり, エネルギー $E$ の状態の重みの関数として表現できます。デルタ関数のフーリエ変換表示
$
  delta(omega) = (1)/(2 pi) integral_(-infinity)^(infinity) "d" t e^(i omega t)
$
を代入してみましょう。
$
  sigma(omega) &= (1)/(2 pi) integral_(-infinity)^(infinity) "d" t braket(Psi, e^(i (E-hat(H)) t), Psi)
  \
  &= (1)/(2 pi) integral_(-infinity)^(infinity) "d" t e^(i E t) braket(Psi(0), Psi(t))
  \
  &= (1)/(2 pi) integral_(-infinity)^(infinity) "d" t e^(i E t) a(t)
$
これは, *自己相関関数 (autocorrelation function)* $a(t)=braket(Psi(0), Psi(t))$ の逆フーリエ変換になっています。特に, 原子核波束動力学など, ハミルトニアンおよび初期状態が実である場合は, 以下のような変形により, 時刻 $t/2$ までの情報で時刻 $t$ の自己相関関数を評価することができます。
$
  a(t) &= braket(Psi(0), Psi(t)) \
  &= braket(Psi(0), exp(-i hat(H) t), Psi(0)) \
  &= braket(Psi(0), exp(-i hat(H) t/2) exp(-i hat(H) t/2), Psi(0)) \
  &= braket((exp(-i hat(H) t/2) Psi(0))^ast, exp(-i hat(H) t/2) Psi(0)) space (because hat(H)^dagger = hat(H)^ast, Psi(0)=Psi(0)^ast)\
  &= braket(Psi(t/2)^ast, Psi(t/2))
$ <eq:t2-trick>
非平衡系では自己相関は十分な時間発展後に消失し, ゼロになりますが, 振動状態などの場合は自己相関は周期的に振動することになります。このようなとき, $t in (-infinity, infinity)$ での積分は困難になります。そこで実用的には以下の条件を満たす窓関数 $g(t)$ を導入します。
$
  0 <= g(t) <= 1,
  g(0)= 1, g(t) = 0 "for" |t| > T,
  g(t) = g(-t)
$
例えば, 
$
  g(t) = cos^2 ((pi t) / (2 T)) theta(T - |t|)
$
などがよく用いられます。このとき, パワースペクトルは
$
a(-t) = braket(Psi(0), e^(i hat(H) t), Psi(0)) = braket(Psi(t), Psi(0)) = [a(t)]^ast
$
の関係から
$
  sigma_g (E) &= 1 / (2 pi) integral_(-T)^(T) "d" t g(t) a(t)e^(i E t)
  \
  &= 1 / pi "Re"[integral_(0)^(T) "d" t g(t) a(t)e^(i E t)]

$
と表現できます。ですから
$
  &sum_(n) |braket(psi_n, hat(mu), psi_"i") |^2 delta (hbar omega - E_n + E_"i")
  \
  &=
  sum_n braket(psi_"i", hat(mu)^dagger, psi_n) delta (hbar omega + E_"i" - E_n) braket(psi_n, hat(mu), psi_"i")
  \
  &=
  braket(psi_"i", hat(mu)^dagger delta(hbar omega + E_"i" - hat(H)) hat(mu), psi_"i")
  \
  &=
  braket(psi_mu, delta(hbar omega + E_"i" - hat(H)), psi_mu)
  \
  &=
  sigma_(psi_mu)(hbar omega + E_"i")
$ <eq:absorption-spectrum>
の形になります。ここで, $psi_mu = hat(mu) psi_"i"$ で, $sigma_(psi_mu)(E) = braket(psi_mu, delta(E - hat(H)), psi_mu)$ です。したがって, 以下のような方針で吸収スペクトルを評価することができます。重要なのは, この計算では $sum_n$ が消えていることからわかる通り, すべての固有状態を明示的に計算する必要がないことです。
1. 変分最適化などによって基底状態 $psi_"i"$ とそのエネルギー $E_"i"$ を求める。
2. 双極子演算子 $hat(mu)$ を用意する。
3. 双極子演算子を作用させた状態 $psi_mu$ を時刻 0 の波動関数として用意する。
4. $psi_mu$ を時間依存シュレディンガー方程式にしたがって時間発展させる。
5. このとき自己相関関数 $a(t)=braket(psi_mu (0), psi_mu (t)) = braket(psi_mu (t/2)^ast, psi_mu (t/2))$ を評価する。
6. 自己相関関数を逆フーリエ変換してパワースペクトル $sigma_(psi_mu)(E)$ を得る。(必要に応じて窓関数をかける。)
7. パワースペクトル関数を基底状態のエネルギー $E_"i"$ 分だけシフトする。
8. シフトしたパワースペクトル関数に周波数を乗じたものが吸収スペクトル強度に比例する。
