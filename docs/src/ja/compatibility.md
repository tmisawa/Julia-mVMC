# 互換性と検証

[English](../en/compatibility.md)

Julia-mVMC は C-mVMC compatibility を標準の correctness target として扱います。

## Function correspondence

| C function | Julia function | Status |
|------------|----------------|--------|
| `VMCParaOpt` | `vmc_para_opt!` | verified |
| `VMCPhysCal` | `vmc_phys_cal!` | supported paths verified |
| `VMCMainCal` | `vmc_main_cal!` | verified |
| `VMCMainCal_fsz` | `vmc_main_cal_fsz!` | verified |
| `VMCMakeSample` | `vmc_make_sample!` | verified |
| `InitParameter` | `init_parameter!` | verified |
| `ReadInitParameter` | `read_initial_def!` | verified |
| `ReadInputParameters` | `read_input_parameters!` | parser verified; block consumption depends on feature |
| `CalculateGreenFunc` | `calculate_green_func!` | supported direct/factored paths verified |

## Public test gates

repository root から実行します。

```bash
julia --project=@. test/integration/runtests.jl
julia --project=@. test/integration/ctest_equivalent.jl
julia --project=@. test/integration/phys_cal_equivalent.jl
julia --project=@. test/integration/lanczos_equivalent.jl
```

MPI smoke tests:

```bash
OMP_NUM_THREADS=1 JULIA_NUM_THREADS=1 julia --project=@. test/mpi/run_mpi_smoke.jl
```

## Reference provenance

committed reference fixture は `test/integration/reference/` 配下にあります。必要な
fixture では C commit、build flags、regeneration command を metadata に記録しています。
通常の CI では local C-mVMC build は不要です。

## C reference version

C mVMC 1.5.0（`fbe4d1da`）に部分対応しました。CPU では一般軌道でのスピン反転を含む NBodyG、
Lanczos を使わない複素数の NBodyInterAll、InUpdateWeight、OutputDir、単一サンプルの
再開用三つ組、Power-Lanczos のサポート検査を実装しました。対応する電子系とスピン系では
`NLanczosMode=1`、`NLanczosStep=2` で第2ステップを実行できます。
グランドカノニカルは複素数の一般軌道・反平行ペアリングの物理量測定と直接法 SR 最適化に対応します。
グランドカノニカルのスピン射影には、glibc を使う Linux ではシステムの三角関数を、
その他の環境では MPFR で 53 ビットに丸めた値を使います。振幅が打ち消し合う付近では
数学ライブラリの丸めの違いによってサンプリング経路が変わることがあります。
通常測定と直接法 SR のサンプリングでは、ホッピングや粒子対の増減を受理すると、
各射影成分の Pfaffian と逆行列を更新します。特異な成分は直接計算します。
`reweight 1` ではサンプルの粒子順で再分解して測定の重みを求めます。
8 サイト以下で再重み付けがなく、スピン射影と運動量射影を併用しない場合は、
占有配置ごとに振幅を再利用します。更新の検査時や、複数の射影成分を
MPI ランクに分配するときは、このキャッシュを使いません。

`MVMC_GC_B0_STATS=1` で、C 版のテスト用ビルドと同じ移動別統計を
出力します。各サンプリング連鎖の代表ランクが作業ディレクトリの
`gc-b0-stats.rankN` に追記します。`N` は全体のランク番号です。
世代番号は 0 から始まり、各世代のウォームアップと測定について、
移動の選択数、提案数、提案できなかった回数、採択数、棄却数を記録します。
スピン射影の一括移動では候補の射影成分数と採択後の再構成数も集計します。
定期再計算の判定にはウォームアップ中の採択数を引き継ぎます。基本の 6 行は
ホップ、2 粒子・4 粒子の追加と除去、配置全体の再抽選です。有限スピンへの
射影時にはスピン交換を表す `swap` 行も出力します。

グランドカノニカル計算の測定と SR でエラーの伝播を確認するには、
`MVMC_GC_FAULT_MEASURE=zero_ip:3` または
`MVMC_GC_FAULT_MEASURE=rebuild_nonfinite:3:rank=1` を指定します。
サンプル番号と省略可能な全体のランク番号は 0 始まりです。対象の連鎖では
訪問順を保存するため、同じ配置を複数回訪れた場合も指定した回で検査します。
前者は振幅ゼロ、後者は行列の再構成失敗（真空では非有限の振幅）を再現し、
全ランクで計算を停止します。

`JULIA_MVMC_INNER_THREADS=1` を設定して Julia を `-t4` などで起動すると、
グランドカノニカル計算で各ランクのスレッドが Slater 行列と測定中の配置の
逆行列を共有し、作業領域を個別に持ちます。1 体、2 体、N 体、異常グリーン関数を並列に計算します。
SR では逆行列を使えないときの Pfaffian の小行列式を並列に計算し、
勾配の加算順序を保ちます。グリーン関数はスレッドごとのキャッシュにより
丸め誤差が変わることがあります。並列化の効果は測定項の数に依存します。
`MVMC_GC_OMP_AUDIT=1` を指定すると、各ランクのスレッド数、実際に計算を
担当したスレッド数、処理件数を C テスト版と同じ書式で出力します。
`green` は 1 体、2 体、異常グリーン関数の各項を数えます。重複する配置では
測定結果を再利用することがあります。`cofactor` は電子数 4 以上で計算した
小行列式の件数です。処理のなかった経路の数値はすべて 0 です。

`MVMC_GC_DEBUG_REBUILD_INTERVAL=N`（1 から 1,000,000,000）を指定すると、
スピン射影の一括移動を除く受理 N 回ごとに、更新した Pfaffian と逆行列を
直接再計算した値と照合します。各要素の差が `1e-8 * max(1, abs(再計算値))`
を超えると停止します。標準出力の `GC component stats` はジョブ全体の集計です。
配置の再利用や測定の重複、射影振幅が 0 に近いときの MPI 加算順によって
C 版と回数が異なる場合があります。

9 サイト以上のグリーン関数の計算では、測定中の配置の逆行列を再利用します。
1 電子の移動と粒子対の生成・消滅にはサンプリングと同じ比の計算法を使い、
複数電子の同時移動では変更列から作った小さな反対称行列を分解します。
測定中の配置は変えません。射影成分が強く打ち消し合う場合は全分解で再計算します。
並進の重みの和が厳密に 0 のとき、グランドカノニカル射影は真空と完全充填を除きます。
反対称なペア行列にスピン射影を行う場合、電子数は `N/2-S` が偶数となる値に限られます。
安定化 Power-Lanczos の初期状態にもこの条件が適用されます。
BackFlow は電子数固定の系で物理量測定、直接法 SR、第1ステップの Power-Lanczos に対応します。
反平行ペアリングで t-J と二重占有のみの系の更新経路 4〜6 を使用できます。
電子数固定の安定化 Power-Lanczos は `NLanczosEstimatorMode=1` で実行します。第1ステップはグランドカノニカルと、実数系の別演算子にも対応します。
安定化推定では案内分布の重み、基底の規格化、モーメントの積、最終サンプリングで
振幅の大きさを対数で扱います。Pfaffian のピボット積、射影成分の和、
ハミルトニアンと独立演算子の作用にも同じ方法を使います。個々の行列要素と
因数分解の途中の値は倍精度で表せる必要があります。
モーメント行列にはブロックごとに補償和を使います。自己相関時間の計算では
C 版と同じ順にエネルギーの実部を足して平均を求めます。平均を引いた後の分散が
ゼロなら `tau_int = 0.5` です。全サンプルが同じ値でも平均の丸めで時間が長く
出る場合があり、その場合の有効標本数は信頼できません。
各連鎖に 8 サンプル以上を指定します。総サンプル数は各 2 サンプル以上の等長ブロック 4〜16 個に分けられる値にします。
独立演算子を使わない場合は、各連鎖のサンプル数も同じ分割条件を満たす必要があります。
全サンプルと各ジャックナイフ標本の両方で、モーメント行列と固有対を検査します。
分割条件を満たしていても、ハミルトニアンの順方向と逆方向の推定値が大きく
食い違うと計算は停止します。

グランドカノニカルの最終連鎖では、振幅と局所エネルギーの誤差上限を確認します。
初期状態を確定できない場合は、最大 1,024 回まで抽選します。サンプリング中に
候補の振幅がゼロになった場合や、振幅または局所エネルギーを確定できない場合は、
同じ候補と一様乱数を使い、Julia 内で有理数と MPFR による再計算を行います。
厳密なゼロや共通の指数を持つ単項式同士の棄却は、有理数だけで判定できます。
4,096 ビットでも判定できなければ計算を停止します。

`GC Lanczos bootstrap` は初期状態の抽選回数と再抽選の理由を全連鎖で集計します。
再計算した連鎖ごとに `GC Lanczos refinement` で再計算の回数、受理数、
厳密なゼロの数、最大精度（ビット）を表示します。`GC Lanczos energy check`
では係数から求めたエネルギーと最終連鎖の標本平均を比較できます。
打ち消し合いが強い場合は、数学ライブラリや固有値計算の丸めによって再計算の
判定が変わることがあります。統合テストでは `-DMVMC_GC_REFINEMENT=ON` で
ビルドした C 版を `MVMC_150_REFINED_BIN` に指定して照合できます。

グランドカノニカルの 1 段 Lanczos で `MVMC_GC_LANCZOS_TEST_SUMMARY` に
空でない値を指定すると、成功したビンごとに `GC_LANCZOS_SUMMARY v1` を
1 行出力します。固定した 2 つの係数とエネルギー、先頭 16 連鎖までの初期化の
統計、全連鎖の最終粒子数ヒストグラムを含みます。
C テスト版に対応する `MVMC_GC_LANCZOS_TEST_FAULT` の値は次のとおりです。
ルートランクの設定を全ランクで共有します。

- `bootstrap_numeric` は最初の候補を再試行します。`bootstrap_exhausted` は
  各連鎖で初期候補を 1,024 回棄却します。
- `final_numeric` は最終サンプリングの最初のステップで異常終了します。
  `refine_final` は有限スピンで最初の 128 ステップを高精度で再計算します。
- `allocation:rank=1` と `nonfinite:rank=1` は 2 ランク以上で
  異常の伝播を確認します。後者はランク 1 が所属する連鎖が対象です。

`MVMC_GC_B0_LANCZOS_TRACE=1` を指定すると、予備計算・係数計算・最終計算の
サンプルごとに粒子数を記録します。各連鎖の先頭ランクが作業ディレクトリの
`gc-b0-lanczos.chainN` に出力し、ビンの最初のサンプルで上書きします。
各段階の時間、移動別の提案数、配置が変わる提案の数、受理数、受理による
配置変更の回数も記録します。有限スピンの場合、最終計算の配置、受理回数、
局所エネルギー、3 つの Krylov 振幅、最終状態とそのハミルトニアン像の振幅を
出力します。識別番号は同じ実行内での状態の整合性を確認するためのものです。
C 版はソルバー内部のデータも含めて計算するため、番号が異なる場合があります。
サンプリングが成功すると末尾に `END 0` を記録します。

Standard モードの `tool/vmc.jl -s` は `MVMC_150_DRY_BIN`、PATH 上の `vmcdry.out`
の順で入力生成を試みます。どちらもない場合、Hubbard、スピン、近藤模型の入力を Julia で生成します。
対応格子は[入力ファイル](input_files.md)を参照してください。

従来の回帰テストの基準は mVMC 1.4.0 (`v1.4.0`, `e83aa6cb`; nested StdFace `6fa4ef1f`,
BLIS `a32257ee`, PFAPACK `ebaa11b7` は 1.3.0 と同じ pin) です。C-native fixture は
1.4.0 で再検証または再生成しました (`test/integration/reference/README.md` と
`MVMCOptimizers.jl/test_unit/fixtures/` の各 README)。採用した 1.4.0 の contract:

- SR-CG は C の status を返します: 収束時は iteration 数、breakdown guard
  (非有限の `delta`, `d.q`, `alpha`, `beta`、`|d.q|` または旧 `|delta|` が `1e-20` 未満)
  では `-(iter+1)`、上限到達では `-(max_iter+1)`。失敗時は既定で abort します
  (`NSRCGAbortOnFail 1`、C と同じ message の Julia error)。`NSRCGAbortOnFail 0` は近似解で
  継続し、`NSRCGFallback 1` はもう一方の CG で `x = 0` から再試行します。
- `NSRCG 2` (または `NSRCG 1` と `useDiagScale 1`) は DiagScale 前処理付き CG、
  `RescaleSmat 1` は SR-CG 前に Slater block を rescale します (`NSRCG 1` が必要)。
  負の `DSROptStepDt` と SR-CG の組合せは reject します。
- `zvo_SRinfo.dat` の CG 行は `"%5d %d"` (C の status) で終わり、header に ` info` が付きます。
- Jastrow reader は全ての有向 pair がちょうど一度現れ、`(i,j)` と `(j,i)` が同じ class で
  あることを要求します。
- real の 2電子 Pfaffian update は旧 b-site (`rbOld`) を読みます。PhysCal timer report に
  `addPhysTwist [54]` 行があります。
- 通常の粒子数固定 CPU 計算で `reweight 1` が使えます。

既定の CG tolerance では、1.4.0 で上限到達や絶対値 `1e-20` guard により既定 abort する
通常入力があります。従来の継続動作には `NSRCGAbortOnFail 0` を指定してください。

維持している deviation: real parameter の RBM は正しい RBM factor を保ちます
(C 1.4.0 は reject、Julia-mVMC#59)。OptTrans flag と real mode の OptTrans derivative slot
(#94, #55)。active parameter のない SR-CG step は no-op です (C 1.4.0 は abort し `r[0]` を
範囲外で読みます)。CPU 版では Twist と SpinJastrow を使用できます。GPU path は変更なし (direct SR のみ)。

## Floating-point tolerances

energy / spin accumulator は通常、BLAS summation-order noise の範囲で C reference と
一致します。variance のような derived quantity は cancellation により小さな差を増幅します。

`NSRCG = 1` の parameter update は bit parity ではなく tolerance gate です。truncated CG は
FMA と reduction-order difference に敏感なためです。

## Threading compatibility

Julia-mVMC は shared-memory execution に `JULIA_NUM_THREADS` を使います。C-compatible
policy は conservative です。

- sample-level Markov-chain splitting は無効。
- `VMCMakeSample` は sequential rank-local chain semantics を保つ。
- selected inner-loop threading は `JULIA_MVMC_INNER_THREADS=1` で opt-in。
- PfaPack QP-level threading は debug / benchmark triage mode のまま。

## MPI の制限

- `NSplitSize > 1` with SR-CG;
- 一般軌道の Lanczos とスピン射影または OptTrans の併用。
