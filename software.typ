== ソフトウェア

ここまでで, 本書で扱うテンソルネットワークの手法を実装できる程度まで説明してきました。しかし, すべて一から実装するのは, 時間配分という意味でも現実的ではありません。またソフトウェアの世界は移り変わりが早く, ここで挙げるライブラリも数年たてば状況が変わっている可能性があります。その点をあらかじめ断ったうえで, 2025年現在において実務的に使いやすいソフトウェア群を, レイヤー別にいくつか紹介します。

- *テンソルネットワーク実装に必要な基本演算*

テンソルネットワークを自前で実装する際に中核となるのは, 次のような基本演算です。

- 特異値分解によるテンソルの圧縮
- QR分解によるテンソルの直交化
- アインシュタイン和 (縮約)
- 多次元配列の柔軟な変形 (軸の入れ替えや, 平坦化など)

このうち, 縮約における, どのテンソルから順番に縮約するかという縮約順序の最適化は, ネットワークが複雑になるほど手計算では難しくなります。行列積状態だけを扱うのであれば, 毎回自分で縮約式を導出してもよいですが, 一般のネットワークでは縮約順序を探索してくれるライブラリを使うのが実用的です。Python言語では `opt_einsum` ライブラリ#footnote([#link("https://github.com/dgasmith/opt_einsum")[`https://github.com/dgasmith/opt_einsum`]])が, `einsum` 形式で与えた式に対して, `greedy`や`optimal`などのアルゴリズムで良い縮約順序を自動探索し, 実際の縮約を行ってくれます。Julia言語では `ITensors.jl`#footnote([#link("https://github.com/ITensor/ITensor")[`https://github.com/ITensor/ITensor`]])などが, アインシュタイン和記法によるテンソル演算と, その効率的な縮約順序探索をサポートしています。テンソルネットワークの実装を始める前に, これらの基本演算を「どのライブラリで」「どのAPIで」呼び出すのかを決めておくと, 後の設計がだいぶ楽になります。

- *CPU 向けの線形代数ライブラリ*

CPU上で計算を行う場合, 特異値分解やQR分解のような線形代数計算は, 古典的な`LAPACK`, 行列積などの基本線形代数演算は `BLAS` によって実装されていることが多いです。`BLAS`/`LAPACK`はFortran言語で実装された低レベルの線形代数ライブラリであり, `GEMM` (行列–行列積) やさまざまな分解アルゴリズムを高速に提供します。 

実際には, これらを直接叩くのではなく高水準言語の配列ライブラリ (Python言語の`Numpy`や`SciPy`ライブラリ, Julia言語の`LinearAlgebra`標準ライブラリなど) 経由で利用することが一般的です。テンソルネットワークの実装では, テンソルを一時的に行列に並べ替えて`GEMM`に帰着させることが非常に多いため, 多次元配列のメモリ配置 (C言語風 / Fortran言語風) と, `BLAS`が期待するストライドとの対応を意識しておくことが重要です。

- *GPU を前提とした配列ライブラリ*

演算子がきわめて疎である場合などの特殊な事情を除けば, 大規模なテンソルネットワーク計算は, 可能な限り GPU で実行するのが望ましいです。特にアインシュタイン和や巨大な行列積は, GPUに載せたときの高速化が顕著です。

Fortran言語やC++言語から`CUDA`のAPIを直接呼び出せば, プロセッサ・アーキテクチャを意識したきめ細かい実装が可能ですが, これは高性能コンピュータ向けの専門技術であり, 物理・化学の研究者が日常的にメンテナンスするには習得コストが高すぎます。多くの場合, 次のような`NumPy`互換のGPU配列ライブラリを利用するのが現実的です。

- `JAX` (Python言語)#footnote([#link("https://github.com/jax-ml/jax")[`https://github.com/jax-ml/jax`]])
  
  `NumPy`/`SciPy`に類似したAPIをもち, 同じコードをCPU/GPU/TPU上で動かせる配列ライブラリです。自動微分やJITコンパイル (`jax.jit`) を備え, OpenXLAのコンパイラ基盤を通して高性能なコード生成を行います。(著者の経験的に`PyTorch`よりも高速なことが多い印象です。) 

- `CuPy` (Python言語) #footnote([#link("https://github.com/cupy/cupy")[`https://github.com/cupy/cupy`]])
  
  `NumPy`/`SciPy`とほぼ互換のAPIをもつGPU配列ライブラリで, `CUDA`上で`cuBLAS`などのGPUライブラリを裏側で利用します。既存の`NumPy`/`SciPy`コードを, 最小限の変更でGPU化できることが特徴です。

- `PyTorch` (Python言語) #footnote([#link("https://github.com/pytorch/pytorch")[`https://github.com/pytorch/pytorch`]])

  本来は深層学習フレームワークですが, `NumPy`に似たテンソル計算＋GPUサポートを核としたライブラリで, `torch.Tensor`はGPU上で動作する多次元配列として利用できます。

`JAX`や`CuPy`, `PyTorch`はいずれも, SVD (`linalg.svd`), QR分解 (`linalg.qr`), アインシュタイン縮約 (`einsum`), 多次元配列の変形 (`reshape` / 軸入れ替え) といったAPIを提供しており, テンソルネットワーク用の低レベルな数値エンジンとして利用できます。純粋にテンソルネットワーク計算だけを行うのであれば, `NumPy` / `JAX` / `CuPy` のような軽量な配列ライブラリを選ぶと実装がすっきりします。一方, 機械学習との連携を視野に入れるなら `JAX`や`PyTorch`を土台にするのも自然です。また, Julia言語であれば, そもそも`Numpy`のような外部ライブラリを利用せず, 標準ライブラリのみで多次元配列の操作ができます。また, `ITensors.jl` #footnote([#link("https://github.com/ITensor/ITensors.jl")[`https://github.com/ITensor/ITensors.jl`]]) は, テンソルの縮約や「脚」の管理などをサポートしており, テンソルネットワークアルゴリズムを実装しようとしたときの最初の選択肢としても有用です。

- *DMRG / TDVP など用途別のライブラリ*

本書で扱った密度行列繰り込み群 (DMRG) や時間依存変分原理 (TDVP) を, すでに他の研究者が高レベルに実装しているパッケージも数多く存在します。特に 2025 年時点で実用性の高いものをいくつか挙げます。

- `ITensor`/`ITensorMPS.jl` (C++言語/Julia言語) #footnote([#link("https://github.com/ITensor/ITensor")[`https://github.com/ITensor/ITensor`]]) #footnote([#link("https://github.com/ITensor/ITensorMPS.jl")[`https://github.com/ITensor/ITensorMPS.jl`]])

  行列積状態を用いたDMRGやTDVPなどを提供する高水準インターフェースが用意されています。`CUDA.jl` と組み合わせたGPU計算も可能です。`ITensor`の詳細な解説論文があり, 実装の思想や典型的な使い方が整理されています。@fishman2022stoudenmire

- `TeNPy` (Python言語) #footnote([#link("https://github.com/tenpy/tenpy")[`https://github.com/tenpy/tenpy`]])

  テンソルネットワークを用いて強相関量子系をシミュレーションするための`Numpy`をバックエンドとした Python ライブラリです。DMRG基底状態探索, TEBD, TDVP時間発展など, 1次元系の多くの計算をサポートします。@hauschild2018pollmann

- `Block2` (C++言語 / Python言語) #footnote([#link("https://github.com/block-hczhai/block2-preview")[`https://github.com/block-hczhai/block2-preview`]])

  `Block2`は, 電子状態計算向けに設計されたDMRGフレームワークです。量子化学ハミルトニアン向けに最適化が行われており, `PySCF`や`OpenMolcas`など他の量子化学パッケージとの連携も視野に入れた設計になっています。@zhai2023chan またDMRGの並列化もサポートしています。@zhai2021chan

- `QUANTICS` (Fortran言語) #footnote([#link("https://www2.chem.ucl.ac.uk/quantics/")[`https://www2.chem.ucl.ac.uk/quantics/`]])

  `QUANTICS`は, 時間依存シュレーディンガー方程式の数値解法, とくに多配置時間依存ハートリー (MCTDH) およびその多階層版 (ML-MCTDH) に基づく核波束動力学に特化したパッケージです。タッカー形式や階層タッカー形式に相当する構造をもつMCTDH波動関数を用いて, 多自由度系の時間発展を効率的に扱うことができます。@worth2020worth

- `MPSDynamics.jl` (Julia言語) #footnote([#link("https://github.com/shareloqs/MPSDynamics.jl")[`https://github.com/shareloqs/MPSDynamics.jl`]])

  `MPSDynamics.jl`は, 行列積状態を用いて, 有限温度・非マルコフ開放量子系の動的シミュレーションを行うためのJuliaパッケージです。@lacroix2024chin

- `Renormalizer` (Python言語) #footnote([#link("https://github.com/shuaigroup/Renormalizer")[`https://github.com/shuaigroup/Renormalizer`]])

  `Renormalizer`は, 行列積状態や木テンソルネットワーク状態を用いた電子–フォノン系の時間依存量子動力学のためのPythonパッケージです。電子–格子相互作用を含む模型の時間発展計算によく用いられています。`CuPy`をバックエンドとしたGPU計算もサポートしています。@li2020shuai


- *本書の内容と著者実装*

最後に, 本書で導入した理論と最も直接的に対応するソフトウェアとして, 著者が開発してきた `PyTDSCF` ライブラリを挙げておきます。#footnote([#link("https://github.com/QCLovers/PyTDSCF")[`https://github.com/QCLovers/PyTDSCF`]])
`PyTDSCF`は原子核波束や励起子-熱浴模型, スピン熱浴模型など行列積状態/行列積密度演算子を用いた時間発展と基底状態計算, 演算子の作用や圧縮などを, Python言語から手軽に扱えることを目的としたライブラリです。`JAX`ライブラリをバックエンドとしたGPU計算や高速なCPU計算をサポートしているほか, 離散変数表示基底の対角性を活かした実装もされています。詳しい構造は付録A.を参照してください。

本書を読み進める過程で, まずは既存ライブラリ (`ITensor`, `TeNPy`, `Block2` など) をそのまま使い, アルゴリズムに慣れてから, `JAX` や `CuPy` を土台に自前実装へと踏み込んでいく, という二段階のアプローチをとるのが現実的でしょう。
