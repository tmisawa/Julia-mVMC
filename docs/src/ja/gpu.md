# CUDA による実行

変分最適化と PhysCal に、実験的な CUDA.jl 6 バックエンドを追加しました。
CPU/SFMT の既存ランナーは CUDA に依存せず、そのまま利用できます。
GPU では複数の独立 walker をまとめて処理し、配置・Pfaffian・逆行列・
観測量・変分微分・SR 行列をデバイスに保持します。

```sh
julia +1.13.5 --project=test/gpu -e 'using Pkg; Pkg.instantiate(); Pkg.build(["SFMT", "PfaPack"])'
```

```julia
using CUDA, MVMCOptimizers
CUDA.allowscalar(false)
input = "examples/inputs/hubbard_chain_real/namelist.def"
opt = run_gpu_para_opt_from_namelist(input;
    nsteps=20, walkers=256, device=0, seed=79, warmup=100, interval=20)
phys = run_gpu_phys_cal_from_namelist(input;
    nsamples=20, walkers=256, device=0, seed=79, warmup=100, interval=20)
```

`device` は 0 始まりです。`warmup` と `interval` は walker ごとの提案回数で、
明示指定時は CPU 入力の sweep 数とは異なります。省略時は
`walkers=NVMCSample`、`interval=NVMCInterval*Nsite`、
`warmup=NVMCWarmUp*NVMCInterval*Nsite` を使います。PhysCal の反復数は
`NDataQtySmp` に従います。各 walker を個別に熱平衡化します。
seed を省略すると入力の `RndSeed` に従います。
`initial_def=:auto` は隣接する `initial.def` を読み込みます。
PhysCal の `opt_para="zqp_opt.dat"` で最適化済みパラメータを指定できます。
最適化は energy の列と最終パラメータ、PhysCal は energy と入力順の Green 配列を返します。
GPU ランナーは CPU の C 形式ファイルを出力せず、計算結果を返す API です。

現時点では実数・Sz 保存・`2Sz=0`、Gutzwiller/Jastrow、固定されたスピン・並進射影、
通常の Hamiltonian、1体・直接2体・積形式2体 Green 関数、直接 SR (`NSRCG=0`) に対応します。
グランドカノニカル、BackFlow、N 体項、`InUpdateWeight`、`reweight=1`、
FSZ、複素数ランナー、RBM、doublon-holon、変分 OptTrans、Lanczos、
MPI 分割には CPU 版を使用してください。GPU での最適化では
`DSROptStepDt < 0` の対角化も対象外です。
詳細な対応範囲と転送境界は [英語版](../en/gpu.md) に記載しています。

乱数は検証環境の CUDA.jl 6.4.2 では cuRAND の XORWOW を使います。
提案ごとに UInt32 を5語 GPU 上で生成し、無効・棄却された提案でも固定の5語を消費します。
CPU の SFMT と同じ seed でも軌跡は一致しません。
共通の UInt32 列を渡す CPU 版との比較、観測量・微分・SR 更新の比較、
20ステップの同一実装再現性と将来の整数乱数列の一致で検証します。

GPU の採否判定には重なりの比を使います。分母と分子に固定値を加えると、
両方が小さいときに採択確率が変わるためです。6・64・128 サイトでペアリング行列
全体の倍率を変えても同じ提案と乱数で採否が変わらないこと、乱数と採択確率が
等しければ棄却することを検査しています。

サンプリング用の逆行列を作り直すときには、全射影成分の条件数を確認します。
精度が不足する成分があれば、電子移動の提案後の重なりを直接計算してから
採否を判定します。射影和がほぼ変わらなくても、一つの成分の Pfaffian の
絶対値が移動前の `sqrt(eps(Float64))` 倍以下になる場合には、採択後に
逆行列を作り直します。これらの処理で追加の乱数は消費しません。

## C mVMC 1.5.0 との比較

`test/gpu/mvmc150.jl` は C 版が採用した電子配置を GPU に渡します。
Hubbard・Heisenberg・Kondo の実数鎖それぞれで、8 配置の局所エネルギーと
1 体・直接 2 体・積形式 2 体 Green 関数、PhysCal の平均値を比較します。
別の 32 配置で直接 SR を 1 回実行し、エネルギーと更新後の全パラメータを比較します。
この検査は GPU テスト一式に含まれ、C 版のインストールは不要です。

`test/gpu/chain_transitions.jl` では 3 模型の全 766 配置を列挙し、移動と
受理判定に使う乱数を指定します。無効な移動を含む 95,952 通りについて、
CPU で求めた波動関数の重みに基づく採否、移動後の配置、重なりの絶対値と
相関因子を GPU の結果と照合します。

さらに `test/gpu/reference/mvmc150/verify_steps.jl` では、同じディレクトリの
README に従って用意した C 版の実行ファイル 2 本を使い、各模型で 20 ステップの
直接 SR を比較できます。各ステップで C 版の 32 配置を渡し、GPU が更新した
パラメータを引き継ぎます。RTX 3060 を 2 枚、個別に検査したときの最大絶対差は
エネルギーで `1.26e-11`、更新後のパラメータで `3.52e-9` でした。

同じ C 実行ファイルを使う `test/gpu/reference/mvmc150/verify_large.jl` では、
128 サイトの Hubbard 鎖で大きな行列用の CUDA カーネルを検査します。
各 300 配置で直接 SR を 5 回実行し、GPU が更新したパラメータを次の計算に渡します。
物理量測定では双方が C 版の最適化結果を読み、8 配置でエネルギーと
1 体・直接 2 体 Green 関数の各値と平均を比較します。

`test/gpu/reference/mvmc150/verify_sampler.jl` は同じディレクトリの README に
記載した 2 か所の記録処理を追加し、C 版から提案と判定用の乱数を取得します。
RTX 3060 の各 GPU で小規模な 3 鎖の計 824 回、128 サイトの鎖の 39,680 回について
採否と各時点の全電子の配置が一致しました。後者は逆行列の即時更新と遅延更新の
両方が対象です。

`test/gpu/reference/mvmc150/verify_standard.jl` は同じ記録用の C 実行ファイルを
使い、上流の Standard 例のうち、正方格子・三角格子・かごめ格子を含む実数 6 例を
検査します。各例で最初の 1 ステップの採否と 1,000 サンプルの直接 SR、
最適化後の 8 配置での PhysCal を比較します。複素数の一般軌道を使う
Kitaev の例では、GPU ランナーが入力を拒否することを確認します。

`test/gpu/reference/mvmc150/verify_standard_steps.jl` は同じ実数 6 例で
直接 SR を各 20 回実行します。GPU が更新したパラメータを引き継ぎ、各ステップで
C 版の新しい 1,000 配置を使います。`--full` を付けると、上流の入力に指定された
全 2,400 ステップを実行し、更新後の 403,000 個の値を比較します。

電子数が 64 未満の場合、測定と微分に使う
逆行列は Pfaffian 計算時の分解から求め、上下の三角部分が厳密に反対称になるよう
にします。これにより、射影成分の一つで Pfaffian が小さくなるときの 2 電子交換の
誤差を抑えます。直接 SR では、256 配置以下のバッチで微分値、エネルギー、
それらの積をサンプル順に加算して平均を求めます。より大きなバッチでは
並列に集計します。

```sh
JULIA_MVMC_GPU_DEVICE=0 julia +1.13.5 --project=test/gpu test/gpu/runtests.jl
JULIA_MVMC_GPU_DEVICE=1 JULIA_MVMC_GPU_PROFILE=1 \
  julia +1.13.5 --project=test/gpu test/gpu/benchmark.jl
```

## 2 台の GPU での検証

```sh
JULIA_MVMC_GPU_WALKERS=256 julia +1.13.5 --threads=2,0 --project=test/gpu test/gpu/benchmark_multi_gpu.jl
```

2台ある場合は GPU 0 をデバッグ、GPU 1 をベンチマークに分けられます。
最適化・PhysCal ランナー自体は1台の GPU で実行します。
`test/gpu/benchmark_multi_gpu.jl` は同じ固定配置バッチを2台に分割し、
永続的な Julia worker で並列に観測量・微分を計算します。
Julia 1.13.5、CUDA.jl 6.4.2、GeForce RTX 3060 を 2 枚使い、128 サイトの
Hubbard 鎖の 256 配置を等分して CPU 版と比較しました。
`abs(gpu - cpu) / max(1, abs(gpu), abs(cpu))` の最大値は、観測量 262,400 個で
`2.37e-11`、微分 197,632 個で `6.00e-11` でした。
どちらも判定基準の `1e-9` を満たしています。
ウォームアップ後の同期済み計測と
CUPTI によるループ内転送の検査を行い、[測定結果](../en/gpu_benchmark.md) に記録します。
小さなバッチでは起動・計算のコストが効くため、GPU を使えば常に高速になるとは限りません。

L128 の Hubbard 入力を `benchmark/cuda/inputs/hubbard_chain_L128` に追加しました。
大行列では Pfaffian の協調並列化、GPU 上の batched LU 逆行列、
Slater 列のキャッシュ、演算子ごとの並列化、疎な解析微分の直接縮約を使います。
測定の前に、電子配置から作った行列の無限大ノルムに基づく条件数を
射影成分ごとに GPU 上で調べます。特異行列か、条件数が
`1/sqrt(eps(Float64))` を超える場合は、その成分の Pfaffian を直接計算し、
SR 微分には小行列の Pfaffian を使います。2 電子交換の桁落ちを避け、
射影和への寄与を残すためです。測定時の判定はサンプリング用の
キャッシュを変更しません。
大きな格子では配置を GPU 上で初期化し、すべての射影行列が非特異であることを
検証します。Slater 微分基底は直接 CSC 形式で構築し、L128 では約 12.44 MB
（密行列では約 3.24 GB）です。サンプリングは Pfaffian・逆行列の更新を使い、
パラメータ更新の境界で batched LU により再計算します。観測量もこのキャッシュを使います。
SR のしきい値、パラメータのゲージ補正、ソルバー状態、エネルギー履歴は GPU に
保持し、最終結果の返却時に転送します。

大行列の hopping 更新は逆行列の上三角を計算し、反対側を符号反転で埋めます。
行列の転送には共有メモリのタイルを使います。1体演算子と対角2体演算子だけの
最適化では Slater 変換全体の計算を省きます。PhysCal は微分専用基底を作らず、
必要な変換列が少ない場合はその列だけを計算し、残りの要素は逆行列の行との
内積から求めます。一般の演算子や特異な射影行列の計算経路は保持します。
大きな PhysCal バッチの初期化は射影ごとに並列化し、射影和の順序と乱数の
消費順序を保ちます。

全体の性能は `test/gpu/benchmark_end_to_end.jl` で計測します。
入力読込・初期化・サンプリング・SR・結果返却を含み、初回コンパイルを分けます。
CPU と GPU の保存サンプル総数は揃えますが、独立 walker と単一 CPU チェーンでは
熱平衡化の提案数や軌跡が異なります。詳細は [測定結果](../en/gpu_benchmark.md) を参照してください。
`JULIA_MVMC_GPU_INVERSE=cooperative` で Gauss-Jordan の比較経路を選択できます。

Dev Container 内の L128・総320サンプルの全体計測では、最適化20ステップ／
PhysCal の初期3回中央値が CPU 1 rank で77.14秒／4.465秒、1 GPU で
12.55秒／0.934秒でした。追加高速化後の別の5回計測では、1 GPU が
10.48秒／0.761秒、MPI 16 rank が11.21秒／0.781秒でした。
この再計測では両方の GPU 中央値が下回りましたが、PhysCal の計測範囲は
重なります。CPU 比20倍の目標は未達です。各改訂の全計測値、短い熱平衡化、
提案数・チェーン・出力の違い、ソースのハッシュは
[測定結果](../en/gpu_benchmark.md) に記録しています。
