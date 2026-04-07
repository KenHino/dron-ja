# PyTDSCF ライブラリ構造図

## 実行時のデータフロー (詳細)

```mermaid
sequenceDiagram
    participant User as ユーザー
    participant Basis as 基底関数<br/>(discvar/pytdscf.basis)
    participant NumPy as NumPy
    participant BasInfo as BasInfo
    participant PyMPO as PyMPO<br/>SumOfProducts, OpSite,<br/>AssignManager, build_mpo
    participant TensorOp as TensorOperator
    participant TensorHam as TensorHamiltonian
    participant MPO as MatrixProductOperators
    participant Model as Model
    participant Simulator as Simulator
    participant Const as const_cls<br/>(const)
    participant Logger as _logger<br/>(setup_loggers)
    participant WaveFunc as WaveFunction<br/>(WFunc)
    participant MPSCoef as MPSCoef
    participant SiteCoef as SiteCoef
    participant Props as Properties
    participant Contraction as _contraction<br/>(テンソル縮約)
    participant Helper as _integrator<br/>(Krylov時間発展)
    participant Backend as NumPy/OptEinsum/JAX<br/>(数値計算/テンソル縮約)
    
    Note over User,Basis: 1. 基底設定
    User->>Basis: 基底関数定義<br/>(HO, Sine, Exciton等)
    Basis->>Basis: 基底関数生成<br/>grid, kinetic_matrix等
    Basis->>NumPy: 数値計算<br/>(配列操作、線形代数)
    NumPy-->>Basis: 数値計算結果
    Basis-->>User: 基底オブジェクト
    
    User->>BasInfo: BasInfo([basis])
    BasInfo->>Basis: 基底情報取得
    BasInfo-->>User: basinfoオブジェクト
    
    Note over User,PyMPO: 2. MPO作成
    User->>PyMPO: SumOfProducts()<br/>ハミルトニアン演算子構築
    User->>PyMPO: OpSite()<br/>各サイト演算子定義
    PyMPO->>PyMPO: SymPyによる<br/>シンボリック表現
    
    User->>PyMPO: .assign()<br/>AssignManagerによるマッチング
    PyMPO->>PyMPO: 二部グラフ理論による<br/>MPO自動構成（マッチング処理）
    
    User->>PyMPO: .numerical_mpo()<br/>数値代入
    PyMPO->>PyMPO: シンボリックMPOに<br/>数値を代入
    PyMPO->>NumPy: 数値配列生成<br/>(MPO cores)
    NumPy-->>PyMPO: 数値配列
    PyMPO-->>User: ham_mpo (MPO形式)
    
    Note over User,TensorHam: 3. ハミルトニアン構築
    User->>TensorOp: TensorOperator(mpo=ham_mpo)
    TensorOp->>TensorOp: MPO coresから<br/>bond_dimension計算
    TensorOp->>TensorOp: shape, legs決定
    TensorOp-->>User: TensorOperatorオブジェクト
    
    User->>TensorHam: TensorHamiltonian(potential, kinetic)
    TensorHam->>TensorOp: potential/kinetic演算子取得<br/>(TensorOperator)
    TensorHam->>MPO: MatrixProductOperators構築<br/>(nsite, operators, backend)
    MPO->>MPO: _searach_calc_point()<br/>各サイトのOperatorCore構築
    MPO->>MPO: calc_point[isite]に<br/>OperatorCoreを格納
    MPO-->>TensorHam: MatrixProductOperatorsオブジェクト<br/>(calc_point)
    TensorHam->>TensorHam: mpo属性に格納
    TensorHam-->>User: TensorHamiltonianオブジェクト<br/>(onesite, general, mpo)
    
    Note over User,Model: 4. モデル設定
    User->>Model: Model(basinfo, operators)
    Model->>BasInfo: 基底情報取得
    Model->>TensorHam: ハミルトニアン取得
    User->>Model: model.m_aux_max<br/>MPS bond dimension設定
    User->>Model: model.init_HartreeProduct<br/>初期波動関数設定
    Model-->>User: modelオブジェクト
    
    Note over User,Simulator: 5. 計算実行
    User->>Simulator: Simulator(jobname, model)
    Simulator->>Model: モデル情報取得
    Simulator-->>User: simulatorオブジェクト
    
    User->>Simulator: propagate(maxstep, stepsize)
    Simulator->>Simulator: _execute()
    Simulator->>Const: const.set_runtype()<br/>実行パラメータ設定<br/>(jobname等)
    Const-->>Simulator: 設定完了
    Simulator->>Logger: setup_loggers(jobname)<br/>ロガー設定
    Logger->>Logger: {jobname}/main.log作成<br/>メインログファイル
    Logger->>Logger: {jobname}/autocorr.dat作成<br/>自己相関データ
    Logger->>Logger: {jobname}/expectations.dat作成<br/>期待値データ
    Logger-->>Simulator: ロガー設定完了
    Simulator->>Simulator: get_primitive_integrals()<br/>PrimInts構築
    Simulator->>Simulator: get_initial_wavefunction()<br/>波動関数初期化
    Simulator->>WaveFunc: WFunc構築<br/>(init_HartreeProduct, m_aux_max使用)
    WaveFunc->>MPSCoef: MPSCoef構築<br/>(bond_dimension=m_aux_max)
    MPSCoef->>SiteCoef: SiteCoef構築<br/>各サイトの係数<br/>
    SiteCoef-->>MPSCoef: SiteCoefオブジェクト
    MPSCoef-->>WaveFunc: MPSCoefオブジェクト<br/>(superblock_states)
    WaveFunc-->>Simulator: WFuncオブジェクト<br/>(ci_coef, spf_coef, ints_prim)
    loop 各タイムステップ
        Simulator->>Props: properties.get_properties()<br/>物理量計算
        alt autocorr計算時
            Props->>WaveFunc: wf.autocorr()<br/>またはwf._ints_wf_ovlp_mpssm()<br/>自己相関関数計算
            WaveFunc->>MPSCoef: MPS間の重なり計算
            MPSCoef-->>WaveFunc: 自己相関関数
            WaveFunc-->>Props: autocorr
        end
        alt energy計算時
            Props->>WaveFunc: wf.expectation(model.hamiltonian)<br/>エネルギー計算
            WaveFunc->>MPSCoef: ハミルトニアン期待値計算
            MPSCoef-->>WaveFunc: energy
            WaveFunc-->>Props: energy
        end
        alt norm計算時
            Props->>WaveFunc: wf.norm()<br/>ノルム計算
            WaveFunc->>MPSCoef: ノルム計算
            MPSCoef-->>WaveFunc: norm
            WaveFunc-->>Props: norm
        end
        alt observables計算時
            loop 各observable
                Props->>WaveFunc: wf.expectation(matOp)<br/>観測量計算
                WaveFunc->>MPSCoef: 演算子期待値計算
                MPSCoef-->>WaveFunc: expectation
                WaveFunc-->>Props: expectations[obs_key]
            end
        end
        alt reduced_density計算時
            Props->>WaveFunc: wf.get_reduced_densities()<br/>縮約密度行列計算
            WaveFunc->>MPSCoef: get_reduced_densities()<br/>指定サイト間の縮約密度行列
            MPSCoef->>MPSCoef: テンソル縮約による<br/>部分トレース計算
            MPSCoef-->>WaveFunc: reduced density matrix
            WaveFunc-->>Props: reduced densities
            Props->>Props: _export_reduced_density()<br/>netCDF4形式で保存
        end
        Props-->>Simulator: 物理量計算完了
        Simulator->>Props: properties.export_properties()<br/>ログファイルに書き込み
        Props->>Logger: _export_autocorr()<br/>autocorr.datに書き込み
        Props->>Logger: _export_expectations()<br/>expectations.datに書き込み
        Props->>Logger: _export_properties()<br/>main.logに書き込み
        Simulator->>WaveFunc: propagate_SM()<br/>時間発展計算
        WaveFunc->>MPSCoef: propagate_along_sweep()<br/>スイープ方向の時間発展
        loop 各サイト（スイープ）
            MPSCoef->>Contraction: 環境テンソル更新<br/>(左/右環境計算)
            Contraction->>Contraction: 左環境テンソル更新<br/>(左側サイトの縮約)
            Contraction->>Backend: テンソル縮約最適化・実行<br/>(opt_einsum/JAX)
            Backend-->>Contraction: 縮約結果
            Contraction->>Contraction: 右環境テンソル更新<br/>(右側サイトの縮約)
            Contraction->>Backend: テンソル縮約最適化・実行<br/>(opt_einsum/JAX)
            Backend-->>Contraction: 縮約結果
            Contraction-->>MPSCoef: 環境テンソル<br/>(左/右)
            MPSCoef->>TensorHam: MPO cores取得<br/>(MatrixProductOperators)
            TensorHam-->>MPSCoef: MPO cores<br/>(OperatorCore list)
            MPSCoef->>MPSCoef: 有効ハミルトニアン作用素定義<br/>(multiplyH_MPS_direct関数オブジェクト)<br/>環境テンソルとMPO coresをクロージャに含める
            MPSCoef-->>MPSCoef: 有効ハミルトニアン作用素<br/>(関数オブジェクト)
            MPSCoef->>Helper: Krylov時間発展<br/>(exp(-iH_effΔt))<br/>有効ハミルトニアン作用素を渡す
            Helper->>Helper: 初期ベクトル設定<br/>(現在の波動関数|ψ⟩)
            Helper->>Helper: Krylov部分空間構築開始<br/>(Arnoldi/Lanczos法)
            loop Krylov部分空間構築ループ<br/>(i = 0 to m-1)
                Helper->>Helper: 有効ハミルトニアン作用素呼び出し<br/>(H_eff|v_i⟩計算)
                Helper->>Contraction: multiplyH_MPS_direct()<br/>有効ハミルトニアン作用素実行<br/>(MPO-MPS縮約、環境テンソル使用)
                Contraction->>Contraction: MPO-MPSテンソル縮約<br/>(環境テンソル使用)
                Contraction->>Backend: テンソル縮約最適化・実行<br/>(opt_einsum/JAX, MPO-MPS縮約)
                Backend-->>Contraction: 縮約結果
                Contraction->>Contraction: 各サイトのOperatorCoreと<br/>MPS SiteCoefの縮約
                Contraction->>Backend: テンソル縮約最適化・実行<br/>(opt_einsum/JAX)
                Backend-->>Contraction: 縮約結果
                Contraction-->>Helper: 有効ハミルトニアン適用結果<br/>(H_eff|v_i⟩)
                Helper->>Backend: 内積計算<br/>(NumPy/JAX)
                Backend-->>Helper: 内積結果
                Helper->>Helper: 直交化処理<br/>(Gram-Schmidt)
                Helper->>Helper: Krylovベクトル|v_new⟩生成
                Helper->>Helper: Krylov部分空間に追加
            end
            Helper->>Helper: Krylov部分空間内で<br/>時間発展計算<br/>(exp(-iH_effΔt))
            Helper->>Backend: 線形代数計算<br/>(行列演算、固有値分解)<br/>(NumPy/JAX)
            Backend-->>Helper: 時間発展結果
            Helper->>Helper: 結果を元の形式に変換<br/>(Krylov部分空間から元の空間へ)
            Helper-->>MPSCoef: 時間発展後の係数
            MPSCoef->>SiteCoef: QR分解による<br/>ゲージ変換
            SiteCoef->>Backend: QR分解実行<br/>(NumPy/JAX)
            Backend-->>SiteCoef: QR分解結果
            SiteCoef-->>MPSCoef: ゲージ変換後のSiteCoef
        end
        MPSCoef-->>WaveFunc: 更新されたMPSCoef
        WaveFunc-->>Simulator: 時間発展完了
    end
    Simulator->>WaveFunc: 波動関数保存
    Simulator-->>User: 結果とログ
```

## ユーザー操作フロー (簡易)

```mermaid
sequenceDiagram
    participant User as ユーザー
    participant Basis as 基底関数<br/>(discvar/pytdscf.basis)
    participant BasInfo as BasInfo
    participant PyMPO as PyMPO<br/>SumOfProducts, OpSite,<br/>AssignManager
    participant TensorOp as TensorOperator
    participant TensorHam as TensorHamiltonian
    participant Model as Model
    participant Simulator as Simulator
    
    Note over User,Basis: 1. 基底設定
    User->>Basis: 基底関数定義<br/>(HO, Sine, Exciton等)
    Basis-->>User: 基底オブジェクト
    
    User->>BasInfo: BasInfo([basis])
    BasInfo-->>User: basinfoオブジェクト
    
    Note over User,PyMPO: 2. MPO作成
    User->>PyMPO: SumOfProducts()<br/>ハミルトニアン演算子構築
    User->>PyMPO: OpSite()<br/>各サイト演算子定義
    
    User->>PyMPO: .assign()<br/>AssignManagerによるマッチング
    
    User->>PyMPO: .numerical_mpo()<br/>数値代入
    PyMPO-->>User: ham_mpo (MPO形式)
    
    Note over User,TensorHam: 3. ハミルトニアン構築
    User->>TensorOp: TensorOperator(mpo=ham_mpo)
    TensorOp-->>User: TensorOperatorオブジェクト
    
    User->>TensorHam: TensorHamiltonian(potential, kinetic)
    TensorHam-->>User: TensorHamiltonianオブジェクト
    
    Note over User,Model: 4. モデル設定
    User->>Model: Model(basinfo, operators)
    User->>Model: model.m_aux_max<br/>MPS bond dimension設定
    User->>Model: model.init_HartreeProduct<br/>初期波動関数設定
    Model-->>User: modelオブジェクト
    
    Note over User,Simulator: 5. 計算実行
    User->>Simulator: Simulator(jobname, model)
    Simulator-->>User: simulatorオブジェクト
    
    User->>Simulator: propagate(maxstep, stepsize,<br/>reduced_density, energy,<br/>autocorr, observables等)
    Simulator-->>User: 結果とログ<br/>(波動関数、ログファイル)
```

## 1. 基底設定の詳細フロー

```mermaid
sequenceDiagram
    participant User as ユーザー
    participant Basis as 基底関数<br/>(discvar/pytdscf.basis)
    participant Numpy as NumPy
    participant BasInfo as BasInfo
    
    Note over User,Basis: 1. 基底設定
    User->>Basis: 基底関数定義<br/>(HO, Sine, Exciton等)
    Basis->>Basis: 基底関数生成<br/>grid, kinetic_matrix等
    Basis->>Numpy: 数値計算<br/>(配列操作、線形代数)
    Numpy-->>Basis: 数値計算結果
    Basis-->>User: 基底オブジェクト
    
    User->>BasInfo: BasInfo([basis])
    BasInfo->>Basis: 基底情報取得
    BasInfo-->>User: basinfoオブジェクト
```

## 2. MPO作成の詳細フロー

```mermaid
sequenceDiagram
    participant User as ユーザー
    participant PyMPO as PyMPO<br/>SumOfProducts, OpSite,<br/>AssignManager
    participant Numpy as NumPy
    
    Note over User,Numpy: 1. 基底設定
    Note over User,Numpy: 2. MPO作成
    User->>PyMPO: SumOfProducts()<br/>ハミルトニアン演算子構築
    User->>PyMPO: OpSite()<br/>各サイト演算子定義
    PyMPO->>PyMPO: SymPyによる<br/>シンボリック表現
    
    User->>PyMPO: .assign()<br/>AssignManagerによるマッチング
    PyMPO->>PyMPO: 二部グラフ理論による<br/>MPO自動構成（マッチング処理）
    
    User->>PyMPO: .numerical_mpo()<br/>数値代入
    PyMPO->>PyMPO: シンボリックMPOに<br/>数値を代入
    PyMPO->>Numpy: 数値配列生成<br/>(MPO cores)
    Numpy-->>PyMPO: 数値配列
    PyMPO-->>User: ham_mpo (MPO形式)
```

## 3. ハミルトニアン構築の詳細フロー
```mermaid
sequenceDiagram
    participant User as ユーザー
    participant TensorOp as TensorOperator
    participant TensorHam as TensorHamiltonian
    participant MPO as MatrixProductOperators
    
    Note over User,MPO: 1. 基底設定
    Note over User,MPO: 2. MPO作成
    Note over User,MPO: 3. ハミルトニアン構築
    User->>TensorOp: TensorOperator(mpo=ham_mpo)
    TensorOp->>TensorOp: MPO coresから<br/>bond_dimension計算
    TensorOp->>TensorOp: shape, legs決定
    TensorOp-->>User: TensorOperatorオブジェクト
    
    User->>TensorHam: TensorHamiltonian(potential, kinetic)
    TensorHam->>TensorOp: potential/kinetic演算子取得<br/>(TensorOperator)
    TensorHam->>MPO: MatrixProductOperators構築<br/>(nsite, operators, backend)
    MPO->>MPO: _searach_calc_point()<br/>各サイトのOperatorCore構築
    MPO->>MPO: calc_point[isite]に<br/>OperatorCoreを格納
    MPO-->>TensorHam: MatrixProductOperatorsオブジェクト<br/>(calc_point)
    TensorHam->>TensorHam: mpo属性に格納
    TensorHam-->>User: TensorHamiltonianオブジェクト<br/>(onesite, general, mpo)
```

## 4. モデル設定の詳細フロー

```mermaid
sequenceDiagram
    participant User as ユーザー
    participant BasInfo as BasInfo
    participant TensorHam as TensorHamiltonian
    participant Model as Model
    Note over User,Model: 1. 基底設定
    Note over User,Model: 2. MPO作成
    Note over User,Model: 3. ハミルトニアン構築
    Note over User,Model: 4. モデル設定
    User->>Model: Model(basinfo, operators)
    Model->>BasInfo: 基底情報取得
    Model->>TensorHam: ハミルトニアン取得
    User->>Model: model.m_aux_max<br/>MPS bond dimension設定
    User->>Model: model.init_HartreeProduct<br/>初期波動関数設定
    Model-->>User: modelオブジェクト
```

## 5. 計算実行の詳細フロー

```mermaid
sequenceDiagram
    participant User as ユーザー
    participant Simulator as Simulator
    participant Model as Model
    participant Const as const_cls<br/>(const)
    participant Logger as _logger<br/>(setup_loggers)
    participant WaveFunc as WaveFunction<br/>(WFunc)
    participant MPSCoef as MPSCoef
    participant SiteCoef as SiteCoef
    participant Props as Properties
    
    Note over User,Simulator: 1. 基底設定
    Note over User,Simulator: 2. MPO作成
    Note over User,Simulator: 3. ハミルトニアン構築
    Note over User,Simulator: 4. モデル設定
    Note over User,Simulator: 5. 計算実行
    User->>Simulator: Simulator(jobname, model)
    Simulator->>Model: モデル情報取得
    Simulator-->>User: simulatorオブジェクト
    
    User->>Simulator: propagate(maxstep, stepsize)
    Simulator->>Simulator: _execute()
    Simulator->>Const: const.set_runtype()<br/>実行パラメータ設定<br/>(jobname等)
    Const-->>Simulator: 設定完了
    Simulator->>Logger: setup_loggers(jobname)<br/>ロガー設定
    Logger->>Logger: {jobname}/main.log作成<br/>メインログファイル
    Logger->>Logger: {jobname}/autocorr.dat作成<br/>自己相関データ
    Logger->>Logger: {jobname}/expectations.dat作成<br/>期待値データ
    Logger-->>Simulator: ロガー設定完了
    Simulator->>Simulator: get_primitive_integrals()<br/>PrimInts構築
    Simulator->>Simulator: get_initial_wavefunction()<br/>波動関数初期化
    Simulator->>WaveFunc: WFunc構築<br/>(init_HartreeProduct, m_aux_max使用)
    WaveFunc->>MPSCoef: MPSCoef構築<br/>(bond_dimension=m_aux_max)
    MPSCoef->>SiteCoef: SiteCoef構築<br/>各サイトの係数<br/>
    SiteCoef-->>MPSCoef: SiteCoefオブジェクト
    MPSCoef-->>WaveFunc: MPSCoefオブジェクト<br/>(superblock_states)
    WaveFunc-->>Simulator: WFuncオブジェクト<br/>(ci_coef, spf_coef, ints_prim)
    loop 各タイムステップ
        rect rgb(200, 220, 255)
            Note over Simulator,Props: 5-1. 物理量計算
            Simulator->>Props: properties.get_properties()<br/>物理量計算
            Props-->>Simulator: 物理量計算完了
        end
        Simulator->>Props: properties.export_properties()<br/>ログファイルに書き込み
        Props->>Logger: _export_autocorr()<br/>autocorr.datに書き込み
        Props->>Logger: _export_expectations()<br/>expectations.datに書き込み
        Props->>Logger: _export_properties()<br/>main.logに書き込み
        rect rgb(200, 255, 220)
            Note over Simulator,MPSCoef: 5-2. 時間発展計算
            Simulator->>WaveFunc: propagate_SM()<br/>時間発展計算
            WaveFunc->>MPSCoef: propagate_along_sweep()<br/>スイープ方向の時間発展
            MPSCoef-->>WaveFunc: 更新されたMPSCoef
            WaveFunc-->>Simulator: 時間発展完了
        end
    end
    Simulator->>WaveFunc: 波動関数保存
    Simulator-->>User: 結果とログ
```

### 5-1. 物理量計算の詳細フロー

```mermaid
sequenceDiagram
    participant Simulator as Simulator
    participant Props as Properties
    participant WaveFunc as WaveFunction<br/>(WFunc)
    participant MPSCoef as MPSCoef
    
    Simulator->>Props: properties.get_properties()<br/>物理量計算
    alt autocorr計算時
        Props->>WaveFunc: wf.autocorr()<br/>またはwf._ints_wf_ovlp_mpssm()<br/>自己相関関数計算
        WaveFunc->>MPSCoef: MPS間の重なり計算
        MPSCoef-->>WaveFunc: 自己相関関数
        WaveFunc-->>Props: autocorr
    end
    alt energy計算時
        Props->>WaveFunc: wf.expectation(model.hamiltonian)<br/>エネルギー計算
        WaveFunc->>MPSCoef: ハミルトニアン期待値計算
        MPSCoef-->>WaveFunc: energy
        WaveFunc-->>Props: energy
    end
    alt norm計算時
        Props->>WaveFunc: wf.norm()<br/>ノルム計算
        WaveFunc->>MPSCoef: ノルム計算
        MPSCoef-->>WaveFunc: norm
        WaveFunc-->>Props: norm
    end
    alt observables計算時
        loop 各observable
            Props->>WaveFunc: wf.expectation(matOp)<br/>観測量計算
            WaveFunc->>MPSCoef: 演算子期待値計算
            MPSCoef-->>WaveFunc: expectation
            WaveFunc-->>Props: expectations[obs_key]
        end
    end
    alt reduced_density計算時
        Props->>WaveFunc: wf.get_reduced_densities()<br/>縮約密度行列計算
        WaveFunc->>MPSCoef: get_reduced_densities()<br/>指定サイト間の縮約密度行列
        MPSCoef->>MPSCoef: テンソル縮約による<br/>部分トレース計算
        MPSCoef-->>WaveFunc: reduced density matrix
        WaveFunc-->>Props: reduced densities
        Props->>Props: _export_reduced_density()<br/>netCDF4形式で保存
    end
    Props-->>Simulator: 物理量計算完了
```

### 5-2. 時間発展計算の詳細フロー

```mermaid
sequenceDiagram
    participant Simulator as Simulator
    participant WaveFunc as WaveFunction<br/>(WFunc)
    participant MPSCoef as MPSCoef
    
    Simulator->>WaveFunc: propagate_SM()<br/>時間発展計算
    WaveFunc->>MPSCoef: propagate_along_sweep()<br/>スイープ方向の時間発展
    loop 各サイト（スイープ）
        rect rgb(200, 255, 220)
            Note over MPSCoef,MPSCoef: 5-2-1. 環境テンソル更新
        end
        rect rgb(220, 255, 200)
            Note over MPSCoef,MPSCoef: 5-2-2. propagate_along_sweep<br/>(有効ハミルトニアン定義、Krylov時間発展)
        end
        rect rgb(200, 220, 255)
            Note over MPSCoef,MPSCoef: 5-2-3. ゲージ変換
        end
    end
    MPSCoef-->>WaveFunc: 更新されたMPSCoef
    WaveFunc-->>Simulator: 時間発展完了
```

### 5-2-1. 環境テンソル更新の詳細フロー

```mermaid
sequenceDiagram
    participant MPSCoef as MPSCoef
    participant Contraction as _contraction<br/>(テンソル縮約)
    participant Backend as NumPy/OptEinsum/JAX<br/>(数値計算/テンソル縮約)
    participant TensorHam as TensorHamiltonian
    
    MPSCoef->>Contraction: 環境テンソル更新<br/>(左/右環境計算)
    Contraction->>Contraction: 左環境テンソル更新<br/>(左側サイトの縮約)
    Contraction->>Backend: テンソル縮約最適化・実行<br/>(opt_einsum/JAX)
    Backend-->>Contraction: 縮約結果
    Contraction->>Contraction: 右環境テンソル更新<br/>(右側サイトの縮約)
    Contraction->>Backend: テンソル縮約最適化・実行<br/>(opt_einsum/JAX)
    Backend-->>Contraction: 縮約結果
    Contraction-->>MPSCoef: 環境テンソル<br/>(左/右)
        MPSCoef->>TensorHam: MPO cores取得<br/>(MatrixProductOperators)
        TensorHam-->>MPSCoef: MPO cores<br/>(OperatorCore list)
        MPSCoef->>MPSCoef: 有効ハミルトニアン作用素定義<br/>(multiplyH_MPS_direct関数オブジェクト)<br/>環境テンソルとMPO coresをクロージャに含める
        MPSCoef-->>MPSCoef: 有効ハミルトニアン作用素<br/>(関数オブジェクト)
```


### 5-2-2. Krylov時間発展の詳細フロー

```mermaid
sequenceDiagram
    participant MPSCoef as MPSCoef
    participant Helper as _integrator<br/>(Krylov時間発展)
    participant Contraction as _contraction<br/>(テンソル縮約)
    participant Backend as NumPy/OptEinsum/JAX<br/>(数値計算/テンソル縮約)
    
    MPSCoef->>Helper: Krylov時間発展<br/>(exp(-iH_effΔt))<br/>有効ハミルトニアン作用素を渡す
    Helper->>Helper: 初期ベクトル設定<br/>(現在の波動関数|ψ⟩)
    Helper->>Helper: Krylov部分空間構築開始<br/>(Arnoldi/Lanczos法)
    loop Krylov部分空間構築ループ<br/>(i = 0 to m-1)
        Helper->>Helper: 有効ハミルトニアン作用素呼び出し<br/>(H_eff|v_i⟩計算)
        Helper->>Contraction: multiplyH_MPS_direct()<br/>有効ハミルトニアン作用素実行<br/>(MPO-MPS縮約、環境テンソル使用)
        Contraction->>Contraction: MPO-MPSテンソル縮約<br/>(環境テンソル使用)
        Contraction->>Backend: テンソル縮約最適化・実行<br/>(opt_einsum/JAX, MPO-MPS縮約)
        Backend-->>Contraction: 縮約結果
        Contraction->>Contraction: 各サイトのOperatorCoreと<br/>MPS SiteCoefの縮約
        Contraction->>Backend: テンソル縮約最適化・実行<br/>(opt_einsum/JAX)
        Backend-->>Contraction: 縮約結果
        Contraction-->>Helper: 有効ハミルトニアン適用結果<br/>(H_eff|v_i⟩)
        Helper->>Backend: 内積計算<br/>(NumPy/JAX)
        Backend-->>Helper: 内積結果
        Helper->>Helper: 直交化処理<br/>(Gram-Schmidt)
        Helper->>Helper: Krylovベクトル|v_new⟩生成
        Helper->>Helper: Krylov部分空間に追加
    end
    Helper->>Helper: Krylov部分空間内で<br/>時間発展計算<br/>(exp(-iH_effΔt))
    Helper->>Backend: 線形代数計算<br/>(行列演算、固有値分解)<br/>(NumPy/JAX)
    Backend-->>Helper: 時間発展結果
    Helper->>Helper: 結果を元の形式に変換<br/>(Krylov部分空間から元の空間へ)
    Helper-->>MPSCoef: 時間発展後の係数
```

### 5-2-3. ゲージ変換の詳細フロー

```mermaid
sequenceDiagram
    participant MPSCoef as MPSCoef
    participant SiteCoef as SiteCoef
    participant Backend as NumPy/OptEinsum/JAX<br/>(数値計算/テンソル縮約)
    
    MPSCoef->>SiteCoef: QR分解による<br/>ゲージ変換
    SiteCoef->>Backend: QR分解実行<br/>(NumPy/JAX)
    Backend-->>SiteCoef: QR分解結果
    SiteCoef-->>MPSCoef: ゲージ変換後のSiteCoef
```
