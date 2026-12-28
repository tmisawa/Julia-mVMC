# パラメータ最適化

[English](../en/optimization.md)

`VMCParaOpt` (`NVMCCalMode = 0`) は Julia-mVMC で最も成熟している path です。
通常は high-level wrapper `run_para_opt_from_namelist` を使います。

## API

```julia
using MVMCOptimizers

result = run_para_opt_from_namelist(
    namelist_path;
    nsteps,
    mode,
    nsmp = nothing,
    output_dir = tempname(),
    seed = nothing,
    initial_def = :auto,
)
```

| Argument | Meaning |
|----------|---------|
| `namelist_path` | `namelist.def` への path |
| `nsteps` | SR optimization step 数 |
| `mode` | sanity label: `:real`, `:cmp`, `:fsz` |
| `nsmp` | ctest-style averaging 用 final-sample count |
| `output_dir` | `zvo_*` / `zqp_*` file の出力先 |
| `seed` | SFMT19937 seed override |
| `initial_def` | `:auto`, `:none`, または明示的な `initial.def` path |

`NVMCCalMode = 0` では C mVMC 1.5 の契約を parser と runtime entry point で
検査します: `NSROptItrStep >= 1` かつ
`1 <= NSROptItrSmp <= NSROptItrStep`。

## Pfaffian のブロック更新

通常の粒子数固定サンプリングで `VMC_BLOCK_UPDATE_SIZE=4` を指定すると、
逆行列の更新をまとめて実行します。C 版のビルドオプション
`PFAFFIAN_BLOCKED=ON` に相当します。環境変数を設定しない場合は従来の
サンプラーを使います。パラメータ最適化と物理量測定の両方で有効です。

幅は変更した電子ラベルの数です。採択した変更を蓄積し、同じラベルを
再び使うときや幅を超える前に一括で適用します。交換と 2 スピン同時反転は
幅 1 でも一つの提案として処理します。各提案の Pfaffian はブロックの開始時点を
基準に計算し、棄却した変更は次の提案までに取り消します。比が小さすぎる場合や
非有限値が生じた場合、逆行列の残差が大きい場合は全体を再分解します。
残差の最大絶対値が `1e-10` を超え `sqrt(eps(Float64))` 以下の場合は、
逆行列と更新した列の無限大ノルムの積を基準に、相対的な大きさも調べます。
小さな累積誤差はサンプラーが逆行列を返す時点で補正します。

`benchmark/compare_blocked_150.jl` では、`sDiagMax` と SR-CG の反復回数を
含む `zvo_SRinfo.dat` の全数値が C mVMC 1.5.0 と一致するか検査します。
丸めに敏感なため、再現時には BLAS と MPI の実装を揃えてください。

CPU で C 版のサンプル列を追試する場合は、次のように呼び出します。
この設定は処理が終了すると、例外が生じた場合も含めて元に戻ります。

```julia
using MVMCOptimizers

job = MVMCOptimizers.with_c_block_replay(4) do
    run_para_opt_from_namelist("namelist.def"; mode=:real, nsteps=5, nsmp=1)
end
```

追試では C 版の演算順に従い、通常の計算なら補正する有限の誤差も引き継ぎます。
例えば、幅 4 のかごめ格子では 95 ステップ目に提案の採否が変わります。
物理量を求めるときは、特異行列に近い射影成分を再分解する通常の計算を使ってください。
`benchmark/compare_block_replay_150.jl` ではエネルギー、変分パラメータ、
SR 診断値と再開用ファイルの全数値を許容誤差なしで比較します。

幅は 1 から 100 までです。範囲外では交換を含む経路で 20、ホップのみの
経路で実数なら 2、複素数なら 4 を使います。実数の一般軌道では、C 版に
合わせて環境変数の指定値によらずホップのみなら 4、それ以外なら 20 に
なります。BackFlow、グランドカノニカル、射影セクター、サンプラーの
修復処理には影響しません。

## RBM の重み

`NBlockSize_RBMRatio` は、RBM の比を計算するときに隠れ層を分割する
ブロックあたりのニューロン数です。既定値は 200 です。最後の短いブロックも含め、
ブロックごとに一次項を加算し、積の複素対数の主値を使います。ニューロン数が
8 の倍数のブロックでは、C 版の 1 スレッド実行と同じく 8 項ずつ積を取ります。
対数の分枝に依存せずに比を比較するには、指数関数で元の比に戻してください。
対数重みを計算する際は、実部の大きい入力に対してオーバーフローを避けるため
`log(cosh(z))` を変形した式を使います。

各サンプリングの開始時に、サイトとニューロンから結合を引く表を現在の
変分パラメータで作ります。ホップでは移動元の寄与を引き、次に移動先の寄与を
足します。標本ごとに、可視層のカウンタと隠れ層の入力値を保存します。
再重み付け、SR の微分、1 体・2 体グリーン関数の計算に同じ値を使います。
保存領域の要素数は `NVMCSample` と、可視層のパラメータ数と隠れ層の
ニューロン数の和との積です。

## SR の微分値の保存

`NStore = 1` の直接法では、対数微分に標本の重みの平方根を掛けた列を保存し、
実数では BLAS の `DGEMM`、複素数では `ZGEMM` で重なり行列を計算します。
グランドカノニカル、BackFlow、t-J、
二重占有対のみの更新でも、同じ配置が繰り返し現れたときの標本順と個別の
重みを保持します。連鎖を分割した場合は各ランクが担当する列だけを保存します。

エネルギー、SR の行列、グリーン関数は、C 版と同じ複素除算で求めた
総重みの逆数を掛けて正規化します。実数の重みでも、逆数の丸め方によって
再重み付けを行う SR-CG の収束判定が変わることがあります。

`NStore = 0` の直接法では列を保存せずに行列を集計します。丸め誤差の影響で、
カットオフ付近では更新対象の選択が変わる場合があります。SR-CG は常に列を保存し、
`NSplitSize = 1` が必要です。

実数の 1 電子ホップの Pfaffian 比では、比較用の x86-64 GCC/OpenMP ビルドに
合わせてスピンごとに 4 つの部分和を使います。実数のホップでは Gutzwiller と
Jastrow の各パラメータについて、カウントの変化を整数で合計してから
パラメータの値を掛けます。対角エネルギーに移動項をファイル順に加えます。
実数の 2 電子更新では行ごとに 2 つの部分和を使います。候補の評価では
各行の寄与を順番に加算し、採択時には行の間の和にも 2 つの部分和を使います。

Pfaffian と逆行列を全体から再計算するときは、反平行軌道と一般軌道で
ピボットの選び方と演算順序をそろえます。粒子数固定とグランドカノニカルの
スピン射影では、同じ積分点、重み、回転係数を使います。
複素ホップの候補では反平行軌道でスピンごとに部分和を作り、一般軌道では
全粒子を順に加算します。受理後はどちらも同じランク 2 の逆行列更新を行います。
グリーン関数と軌道微分では各環境の C の複素除算の順序に合わせます。
射影後の重なりがゼロになると絶対値の対数は `-Inf` になり、初期配置を
作り直します。下限を設けるのは Lanczos ガイドを指定した場合だけです。
数学ライブラリや BLAS が異なると、
丸めの差が長い SR-CG 計算に影響することがあります。

## 射影した系でのサンプリング

t-J 系（`NExUpdatePath = 4` または `5`）と二重占有のみの系（`6`）では、
粒子のラベルを追跡し、移動を受理すると Pfaffian と逆行列を差分更新します。
受理回数が `Nsite + 1` に達すると全体を再計算します。射影成分の行列が
特異なときは、逆行列を再計算できる状態に移るまで振幅を直接評価します。

微分列を保存する SR と SR-CG では、各サンプルのスピン軌道を粒子のラベル順に
記録し、担当するランクで同じ順に配置を復元します。射影は演算子全体を
作用させた後の配置に適用します。片方のホップだけでは禁止される対移動や
交換も扱えます。射影成分が特異な場合、軌道微分には Pfaffian の余因子を使います。

8 サイト以下の小さな系では、占有配置ごとのキャッシュも利用できます。
`reweight = 1` を指定すると、小さな系でも差分更新した振幅を保持し、
測定時に占有配置から求めた振幅との比で重みを計算します。
1 段の Power-Lanczos では、サポート判定、モーメント、モード 2 の Green 関数に
サンプルごとの重みを使います。同じ配置を複数回訪れた場合や、チェーンを
複数ランクに分割した場合も同様です。ガイド関数を使う場合は振幅を直接評価し、
`reweight = 0` が必要です。

## 検証済み model

strict public integration gate では、最初の 10 SR step を committed C-mVMC
reference と比較します。

| Fixture | Mode | Coverage |
|---------|------|----------|
| `heisenberg_chain_real` | real | spin-only Hamiltonian, real Slater |
| `heisenberg_chain_cmp` | complex | complex orbital path |
| `heisenberg_chain_fsz` | FSZ/general orbital | spin を個別追跡する path |
| `hubbard_chain_real` | real | Gutzwiller/Jastrow を含む charge fluctuation |

より広い C ctest-equivalent gate では、対応する standard fixture と
`GeneralRBM_cmp` を C の `ref_mean.dat` / `ref_std.dat` acceptance rule で確認します。

## MPI scope

MPI 並列実行で利用できる設定は次のとおりです。

- direct SR (`NSRCG = 0`) with `NSplitSize >= 1`;
- スピン保存系と一般軌道の直接法 SR では複数の OptTrans を含む射影成分も分割可能。
- `NSplitSize = 1` の standard SR-CG (`NSRCG = 1`)。

各ランクは重なり行列の使用部分（SR-CG では 2 列）とエネルギー微分の和を
連続して配置し、C 版と同じく最大 2²⁰ 要素ずつまとめて集計します。
MPI の実装によっては、通信する要素数が変わると加算順も変わります。

Smoke gate では rank0-only output、comm0 reduction、direct-SR
`NSplitSize/NStore` self-consistency、standard-projection self-consistency、
`mpiexec` 下の one-step `NSRCG = 1` C-reference behavior を確認します。

## reject される組合せ

この release では以下を意図的に reject します。

- `NSplitSize > 1` with SR-CG;
- `RescaleSmat != 0` without `NSRCG = 1`, and SR-CG with `DSROptStepDt < 0` (C 1.4.0);
- `NVMCCalMode = 0` で `NSROptItrStep < 1`、または `NSROptItrSmp` が
  `[1, NSROptItrStep]` の外にある入力 (C 1.5);
- 一般軌道ではスピン射影を適用できない。通常計算で `NSPGaussLeg > 1` を指定すると警告して 1 に補正する。

未対応の stochastic / MPI semantics が C-compatible path に混ざることを避けるためです。

## Timer output

C-compatible section timing data を書くには `MVMC_C_TIMER=1` を設定します。

```bash
MVMC_C_TIMER=1 julia --project=@. examples/heisenberg_chain_real.jl
```

timer は output directory に `zvo_CalcTimer.dat` を書きます。
