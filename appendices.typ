// 
= PyTDSCFライブラリの構造 <sec:pytdscf-structure>
`PyTDSCF`は著者が開発してきたテンソルトレイン形式の量子多体計算Pythonライブラリです。以下に, 典型的な量子動力学計算実行時の流れを示します。この他にも, DMRGによる緩和計算, 演算子の作用, ポテンシャル面の並列計算, 自己相関関数のスペクトル計算などもサポートしています。

#figure(
  caption: [ユーザーインターフェス],
  image("figures/flow-all.pdf", width: 80%),
) <fig:flow-all>

#figure(
  caption: [基底関数の定義。離散変数表示基底 (@sec:dvr-basis) は`Discvar`ライブラリを用いて定義しています。他にも励起子基底などは`pytdscf.basis`モジュールから利用できます。これらの基底関数は内部で典型的な一体演算子を計算するメソッドを備えています。グリッドベースのポテンシャル面の計算をする場合は, 波動関数の離散変数表示基底と定義を一貫させておく必要があります。定義した基底関数は`BasInfo`オブジェクトに格納しておきます。],
  image("figures/flow-1.pdf", width: 100%),
) <fig:flow-1>

#figure(
  caption: [MPOの構築。まず, 空の`SumOfProducts`オブジェクトを構築します。次に, 各サイトに対応する演算子を`OpSite`オブジェクトとして定義します。`SumOfProducts`オブジェクトに演算子を`+=`などで追加すると自動で積の和形式の演算子が完成します。`AssignManager`オブジェクトを用いると, 二部グラフに基づいて最適なMPOを構築します。(@sec:graph-mpo) このとき`SymPy`ライブラリを用いると数式的に構成できます。最後に, `list[numpy.ndarray]`の形式でMPOを保存します。],
  image("figures/flow-2.pdf", width: 100%),
) <fig:flow-2>

#figure(
  caption: [ハミルトニアンの構築。`list[numpy.ndarray]`の形式のMPOではどこのサイトに脚を持つかわからないのでその情報を格納した`TensorOperator`オブジェクトを構築します。さらにこれらの`TensorOperator`オブジェクトを用いて`TensorHamiltonian`オブジェクトを構築します。たとえば, 運動エネルギー演算子とポテンシャル演算子を`TensorOperator`オブジェクトとして定義しておき, `TensorHamiltonian`オブジェクトを構築するときにそれらを用いることで, ハミルトニアンを構築します。スピン基底のように運動エネルギー項が無い場合はポテンシャル項として定義しておきます。Grid-MPO (@sec:grid-mpo) を用いる場合は別のドキュメントを参照してください。],
  image("figures/flow-3.pdf", width: 100%),
) <fig:flow-3>

#figure(
  caption: [モデルの設定。`BasInfo`オブジェクトと`TensorHamiltonian`オブジェクトを用いて`Model`オブジェクトを構築します。このとき, ハミルトニアンのサイト数と基底関数のサイト数が一致していることを確認してください。また, `Model`オブジェクトを構築するときに`m_aux_max`パラメータを設定することで, MPSの結合次元を設定できます。さらに, 初期波動関数をランク1の状態として設定できます。もし, DMRGで緩和した波動関数を用いる場合はここではなく, 実行時に`restart`パラメータを`True`としてください。],
  image("figures/flow-4.pdf", width: 100%),
) <fig:flow-4>

#figure(
  caption: [計算の実行。`Model`オブジェクトと`Simulator`オブジェクトを用いて計算を実行します。このとき, `Simulator`オブジェクトを構築するときに`jobname`パラメータを設定することで, 計算結果のファイル名を設定できます。また, `Simulator`オブジェクトを構築するときに`maxstep`パラメータを設定することで, 最大ステップ数を設定できます。さらに, `Simulator`オブジェクトを構築するときに`stepsize`パラメータを設定することで, 時間刻みを設定できます。内部ではa.u.単位を用いていますが, ユーザーが触れる箇所は原子核波束を想定して`fs`や`cm-1`といった扱いやすい単位で指定できます。`Simulator`オブジェクトの内部では, まず計算に共通するパラメータを`const`オブジェクトに格納しておきます。その後, 波動関数の初期化や, ロガーの設定, 積分の準備などを行い, 実際の計算を行います。],
  image("figures/flow-5.pdf", width: 80%),
) <fig:flow-5>

#figure(
  caption: [観測量の計算。`Simulator`オブジェクトの`propagate`メソッド中の各時間ステップ毎に期待値や縮約密度行列などの観測量を計算します。ただし, 縮約密度行列はファイルのサイズが大きくなりやすいため, `netCDF4`形式で保存されます。],
  image("figures/flow-5-1.pdf", width: 80%),
) <fig:flow-5-1>

#figure(
  caption: [時間発展。`Simulator`オブジェクトの`propagate`メソッド中では時間依存変分原理に基づく時間発展(@sec:tdvp)を用いています。まず, 環境テンソルを用意し, 有効ハミルトニアンを構築します。その後, クリロフ部分空間法による時間発展を行います。],
  image("figures/flow-5-2.pdf", width: 100%),
) <fig:flow-5-2>

#figure(
  caption: [環境テンソル更新。環境テンソルは前回の掃引の結果を再利用することで冗長な計算を省いています。ただし, 時間依存ハミルトニアンであったり, MCTDH波動関数のように単粒子関数 (single particle function; SPF) を用いる場合は, 時間ステップ毎に環境テンソルをすべて更新する必要があります。],
  image("figures/flow-5-2-1.pdf", width: 100%),
) <fig:flow-5-2-1>

#figure(
  caption: [クリロフ部分空間法による時間発展。環境テンソルから構築された有効ハミルトニアンを用いて, Arnoldi法やLanczos法による時間発展を行います。この部分が最大のボトルネックで, 可能な限り高速になるように実装しました。],
  image("figures/flow-5-2-2.pdf", width: 80%),
) <fig:flow-5-2-2>

#figure(
  caption: [ゲージ変換。QR分解やLQ分解で直交中心を次のサイトに移します。],
  image("figures/flow-5-2-3.pdf", width: 100%),
) <fig:flow-5-2-3>

