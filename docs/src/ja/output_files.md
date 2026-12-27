# 出力ファイル

[English](../en/output_files.md)

Julia-mVMC は、対応済み範囲で C-mVMC の output file naming に従います。

## Optimization output

| File | Contents |
|------|----------|
| `zvo_out.dat` | step ごとの energy, variance, spin diagnostic |
| `zvo_var.dat` | step ごとの parameter snapshot |
| `zqp_opt.dat` | final optimized parameters |
| `zqp_gutzwiller_opt.dat` | optimized Gutzwiller block |
| `zqp_jastrow_opt.dat` | optimized Jastrow block |
| `zqp_orbital_opt.dat` and related files | optimized orbital blocks |
| `zvo_SRinfo.dat` | step ごとの SR diagnostic |
| `zvo_varbin_*.dat` | `-b` で書く binary parameter record |
| `zvo_time_*.dat` | 更新ごとの試行回数と受理率 |
| `zvo_CalcTimer.dat` | C 版と同じ形式の区間別実行時間。CLI では既定で出力し、Julia API では `MVMC_C_TIMER=1` で有効化 |

エネルギーの出力は各ステップ 6 列です。

```text
real(<H>) imag(<H>) <H^2> variance <Sz> <Sz^2>
```

第 4 列には相対分散を出力します。

```math
\mathrm{variance} =
\frac{\langle H^2\rangle - \langle H\rangle^2}
     {\langle H\rangle^2}.
```

複素数の場合は除算した後で実部を取ります。エネルギーの大きさによらず同じ式を使います。
平均エネルギーがゼロに近いと、加算順序によるわずかな差がこの列で大きくなることがあります。
平均エネルギーが厳密にゼロの場合、比は未定義となり、C 版と同様にこの列が `NaN` または
`Inf` になることがあります。物理量測定の `zvo_out_*.dat` も同様です。

### SR の最大更新量

直接法の `zvo_SRinfo.dat` で、`absRmax` は絶対値が最大の更新成分を
符号付きで示します。`imax` はその成分の 0 始まりの番号です。
絶対値がほぼ等しい候補が複数あると、浮動小数点演算の丸めで選ばれる成分が変わり、
符号や番号が異なる場合があります。この場合は `zvo_var.dat` のパラメーター全体も
比較してください。

### BackFlow の SR で使うしきい値

`zvo_SRinfo.dat` の `sDiagMax` と `sDiagMin` は、固定した方向を除く前の
SR 行列の対角成分の最大値と最小値です。最適化では `sDiagMax` に
`DSROptRedCut` を掛けた値をしきい値に使います。

反平行軌道を使う複素数の BackFlow で、並進が符号のすべて正の恒等変換
1 つだけの場合、mVMC 1.5.0 は先頭の BackFlow パラメータの虚部方向も
この計算に含めます。パラメータ自体は実数のままです。
`MVMC_BF_FORCE_CANONICAL_NONFSZ=1` を指定するとこの方向がゼロになり、
しきい値と更新する方向の数が変わることがあります。

反平行軌道の BackFlow では、各標本の粒子ラベルの順序を保って SR を計算します。
順序が変わると局所エネルギーや対数微分の丸め誤差が変わり、更新量が拮抗した
ときに `imax` が変わる場合があります。射影の一部が特異で、合計の振幅が
ゼロでなければ、Pfaffian の小行列を使って微分を求めます。

恒等変換だけを使う従来方式では、BackFlow 微分の逆向きの項に、順方向の
対応する行位置の近傍殻番号を使います。`BFRange` では中心と各近傍殻が
全サイトで同じ位置になるようにしてください。一部のサイトで順序を変えると、
結合の集合が同じでも SR の更新値が変わる場合があります。

一般軌道（FSZ）の SR では、射影成分ごとに LU 分解で逆行列を求めます。
一体・二体 Green 関数では、スピンが変わるときも標本の粒子ラベルを保ちます。
更新が粒子の 3 分の 1 以上に及ぶ場合、射影成分が打ち消し合う場合、
または逆行列を使った積の反対称性が崩れた場合は、Pfaffian を全体から
計算して列更新の結果と照合します。差が許容範囲を超えると再計算値を使うため、
mVMC 1.5.0 の列更新とは末尾の桁が異なることがあります。

## PhysCal Green output

| File | Input |
|------|-------|
| `zvo_cisajs_001.dat` | `greenone.def` |
| `zvo_cisajscktalt_001.dat` | `greentwo.def` |
| `zvo_cisajscktaltex_001.dat` | `greentwoex.def` |

one-sample PhysCal run では、通常 suffix は `_001.dat` です。

## Full Lanczos output

| File | Contents |
|------|----------|
| `zvo_ls_out_001.dat` | Lanczos energy, norm, alpha |
| `zvo_ls_qqqq_001.dat` | QQQQ moments |
| `zvo_ls_cisajs_001.dat` | one-body Lanczos Green output |
| `zvo_ls_cisajscktalt_001.dat` | direct two-body Lanczos Green output |
| `zvo_ls_cisajscktaltex_001.dat` | requested 時の factored two-body Lanczos Green output |

## グランドカノニカル・N 体出力

| File | Contents |
|------|----------|
| `zvo_gc.dat` | グランドカノニカルの粒子数平均・二乗平均・分散 |
| `zvo_anomalousg_*.dat` | `AnomalousG` の相関値 |
| `zvo_NBodyG_*.dat` | `NBodyG` の相関値 |
| `zvo_twist_*.dat` | `Twist` の期待値 |

`tool/vmc.jl` は C 版と同様、`zvo_gc.dat` と `sampler_drift_rNNNN.dat` を
作業ディレクトリに書きます。`-m` では各計算のディレクトリに書き、`NNNN` に
MPI のワールドランクを使います。Julia API ではどちらも `output_dir` に出力します。
異常相関と実行時間のファイルには `CDataFileHead` と計算の出力先を使います。
CLI の実行時間出力は `MVMC_C_TIMER=0` で無効にできます。
区間の順序は 1.5.0 に合わせています。BackFlow の `[91]` は更新行の選択と
チャネルの準備、`[92]` は選択した行の再計算にかかった時間です。
歪対称な 2 要素をその場で書き込むため、行のコピーに対応する `[93]` は 0 です。

BackFlow は、中心または `BFRange` で指定した近傍でどちらかのスピンの占有数が
変わると、その行を更新します。一般軌道では各射影にこの処理を適用します。
反平行軌道では、全符号が正の恒等変換が 1 つだけの場合に `legacy` 経路で
行を更新します。それ以外の並進を使う場合や `MVMC_BF_FORCE_CANONICAL_NONFSZ=1`
を指定した場合は行列全体を再構築します。

反平行軌道の BackFlow では、占有軌道の歪対称行列を上向き・下向きスピン間の
ブロックとその負の転置で表せます。実数または複素数のピボット付き LU 分解で
このブロックの行列式を求め、符号を補正して Pfaffian を計算します。
`legacy` 経路では、ホッピング、交換、グリーン関数の計算で、保存したブロックと
変更列から候補を作ります。ブロックと逆行列を置き換えるのは採択時だけです。
特異な候補の振幅は 0 です。変更列数が電子数または 32 に達する場合は
ブロック全体を再構築します。ドリフトと再重み付けでも改めて全体を評価します。

`MVMC_BF_PF_UPDATE_CHECK=1` で `legacy` 経路の提案を独立した全分解と
照合します。各サンプリングの終了時にランク 0 がホッピングと交換の累計回数、
Pfaffian の相対差の最大値を標準エラー出力に記録します。差が許容値
`1e-6` を超えると警告します。特異な候補を採択した場合や、棄却後に保存状態が
変化していた場合は停止します。検査には追加のメモリと計算時間を使います。

`MVMC_BF_SAMPLER_REBUILD_CHECK` にパスの接頭辞を指定すると、同じ経路で
ホッピングを検査します。各ランクはビンまたは SR ステップごとに
`<接頭辞>.rank<全体ランク>` に 1 行追記します。担当する射影の範囲、採択と
棄却の回数、Slater 行列・Pfaffian・逆行列の差の最大値を記録します。
分割したチェーンでは代表ランクの集計を共有し、担当する射影がないランクでは
Pfaffian と逆行列の差を 0 とします。2 つの `row_select` はホッピング、交換、
棄却時の復元を対象に、更新対象に追加された占有軌道の行数を数えます。
空き軌道に対する要素だけが変わった行も含みます。最初に移動した電子の行は
初めから更新対象なので除きます。2 番目の値は変化した要素が `Ne` 個未満の
行数です。これらの検査は単独でも有効にできます。

反平行軌道の全再構築経路で `MVMC_BF_MULTI_QP_STATE_CHECK=1` を指定すると、
粒子ラベルと占有状態の整合性を検査し、保存した候補の振幅を再計算と照合します。
分割チェーンごとに代表ランクが一度検査し、C 版に合わせてランク数を掛けた回数を
ビンまたは SR ステップごとに標準エラー出力へ記録します。不一致がある場合と、
採択または棄却が 0 回の場合は停止します。
`MVMC_BF_MULTI_QP_INJECT_REBUILD_FAILURE=1` でも検査が有効になります。
最初の有効なホッピング候補を一度破棄し、乱数を余分に消費せずに再計算します。
該当する候補がないときは検査に失敗します。

反平行軌道の全再構築経路では、次の 2 つのテスト用環境変数も使えます。
`MVMC_BF_CANONICAL_GREEN_INJECT_FAILURE` に `real1`、`real2`、
`complex1`、`complex2` のいずれかを指定すると、対応する型と次数の Green
関数で再構築が必要なときに失敗させます。二体項の縮約でホップが 1 回に
なる場合があります。観測量のループは実数パラメータでも複素数演算を使います。
`MVMC_BF_CANONICAL_PF_INJECT_ZERO` は `0` を含む任意の値で有効になり、
更新候補では空でない各担当範囲の先頭、Green 関数では全射影の先頭の
成分をゼロにします。仮採択後は全成分を使い、同じ乱数で再判定します。
サンプリングと観測量の両方が変わるため、**本計算では両方の環境変数を
解除してください。**

`MVMC_BF_PROFILE=1` で実行時間のファイルに BackFlow の計測結果を追加します。
Julia API では `MVMC_C_TIMER=1` も指定してください。ランク 0 の設定を共有し、
計算に参加した全ランクの回数を合計します。行やペアの再利用、チャネル数、
ホップ・交換の提案と採否、一般軌道（FSZ）の変更点数と更新対象数の
ヒストグラムを出力します。

一般軌道の sample と green のヒストグラムは、提案の起点と候補の配置を
比較して集計します。両方の Pfaffian の更新と、採択時の逆行列の更新に
ついて、経路ごとの回数を出力します。`optimized` では変更された列を求め、
その列数の 2 倍の次数の反対称行列を分解します。逆行列を更新するのは
提案を採択したときだけです。特異な成分や数値的に不安定な更新を検出すると、
行列全体での評価に切り替えます（`fallback`）。全分解で計算済みの振幅が
あれば再利用できます。

`full materialize` は、グリーン関数の評価やサンプリングで行列全体を
実際に構成した回数です。キャッシュを再利用した場合は加算しません。
逆行列の更新に失敗した場合は、次にその配置を使って再構成した時点で
加算します。`oracle` には独立した検算も含めます。`sample Slater commits`
には逆行列の更新経路ごとの採択数を出力します。`inverse checks` には
逆行列の検査時間、反対称性の相対誤差、変更列の残差について、それぞれ
全ランクでの最大値を出力します。

逆行列の診断は `MVMC_BF_PROFILE` と独立に指定できます。
`MVMC_BF_FSZ_INV_GEMM_CHECK=1` で、採択時の行列積を要素ごとの積和で
検証します。スケールを考慮した差が `1e-11` を超えると計算を停止します。
実行時間のファイルには全ランクの検査回数の合計と最大誤差を出力します。

`MVMC_BF_FSZ_INV_DETAIL_PROFILE=1` でタイマー 63 の内訳を出力します。
各行はランク 0 の時間、全ランクでの最大時間、ランク 0 のタイマー 63
に対する割合を示します。Julia では提案時の行列積を再利用し、各チェーンの
代表ランクがまとめて更新するため、この段階の `w`、`small-transpose`、
`u`、`mpi-agreement` の時間は 0 です。API から計測結果を出力する場合は
`MVMC_C_TIMER=1` を指定してください。

`MVMC_BF_FSZ_C2_DETAIL_PROFILE=1` で 2 体グリーン関数の計測結果を
出力します。対象は **ランク 0** です。測定、対ホッピング、交換、InterAll
のそれぞれについて、4 つのスピン軌道添字の一致パターンを 15 通りに
分類します。添字がすべて異なるクラス 15 については、占有条件でゼロ、
セクター外でゼロ、実際に評価した移動の 3 通りに分けます。評価した移動には
計算経路ごとの回数と、変化した端点数および更新対象数のヒストグラムも
出力します。`affected_gate` の `pass=0` は更新対象数が `k_full` 以上に
なったことを示し、計算は続行します。

さらに `MVMC_BF_FSZ_C2_REUSE_CENSUS=1` を指定すると、**順序を含めて**
一致する 2 ホップを数えます。配置を訪れるたびに、測定とハミルトニアンを
別々に集計します。再利用率は評価回数を各訪問での異なる移動数の合計で
割った値で、評価がなければ 0 です。計測中は同じ配置への訪問も順番に
保持するため、メモリ使用量が増えたり、和の末尾の桁が変化したりすることが
あります。

`MVMC_BF_FSZ_PF_UPDATE_KFULL` はランク 0 で 1～32 の整数を指定します。
既定値は 32 です。変更列数がこの値または電子数に達すると、行列全体で
評価します（`direct-full`）。すべての提案を全分解で評価して比較するには
1 を指定します。サンプリングとグリーン関数に同じ閾値を適用します。

一般軌道の BackFlow では、ランク 0 で以下の環境変数を `1` に設定して
列更新の各段階を検査できます。検査では追加の全計算を行い、不一致で停止します。

| 変数 | 検査内容または動作 |
|---|---|
| `MVMC_BF_FSZ_AFFECTED_CHECK` | 変更されたペアに更新漏れがないか検査 |
| `MVMC_BF_FSZ_MATRIX_FREE_CHECK` | 選択列と更新後の Pfaffian を全計算と照合 |
| `MVMC_BF_FSZ_GREEN_REBUILD_CHECK` | 変更しなかったペアを含む候補の Slater 行列要素を照合 |
| `MVMC_BF_FSZ_PF_UPDATE_CHECK` | 各 Pfaffian と射影振幅を許容値 `1e-10` で照合 |
| `MVMC_BF_FSZ_INV_UPDATE_CHECK` | 採択時の Pfaffian と逆行列を照合。逆行列の許容値は `1e-9` |
| `MVMC_BF_FSZ_PF_UPDATE_FORCE_FALLBACK` | Pfaffian の更新を試した後に全計算を強制 |
| `MVMC_BF_FSZ_INV_UPDATE_FORCE_FALLBACK` | 採択時に逆行列を破棄し、次に使うときに再計算 |
| `MVMC_BF_FSZ_PERMUTE_PARTICLE_LABELS` | 連鎖の初期化時に先頭の粒子と最初の逆スピン粒子のラベルを交換 |
| `MVMC_BF_FSZ_SAMPLING_REJECT_CHECK` | 全提案を棄却して保存状態が変わらないか検査 |
| `MVMC_BF_FSZ_PF_UPDATE_ARGUMENT_CHECK` | 変更粒子の番号、作業領域の不足、Pfaffian 配列の重複を検査 |
| `MVMC_BF_FSZ_INV_UPDATE_ARGUMENT_CHECK` | 採択時の逆行列の作業領域と更新前の逆行列との重複を検査 |
| `MVMC_BF_FSZ_MATRIX_FREE_ARGUMENT_CHECK` | 候補列の寸法を検査し、行列全体との比較も有効化 |
| `MVMC_BF_FSZ_PF_UPDATE_EXPLICIT_STATE_CHECK` | 保存した Pfaffian と逆行列に NaN を入れ、明示的に渡したコピーから再計算 |
| `MVMC_BF_FSZ_INV_UPDATE_EXPLICIT_STATE_CHECK` | 別の入力配列で採択時の逆行列更新を再実行し、結果を比較 |
| `MVMC_BF_FSZ_MULTI_MOVE_ROW_CHECK` | 2 粒子の移動を両順序で適用し、影響を受ける近傍を含めて占有 Slater 行列全体と比較 |
| `MVMC_BF_FSZ_C2_STATE_CHECK` | 2 体演算の前後で採択済みのラベル、占有数、Pfaffian、逆行列が不変か検査 |
| `MVMC_BF_FSZ_C2_BUFFER_CHECK` | 列更新時に Slater 行列全体の作業領域に書き込まないことを検査 |
| `MVMC_BF_FSZ_C2_FORCE_SECTOR_ZERO` | 異なる 4 軌道間の 2 ホップを強制的にセクター外と扱う。2 ホップに縮約された多体演算も対象 |

**`MVMC_BF_FSZ_C2_FORCE_SECTOR_ZERO` はテスト専用です。**
2 粒子が移動するハミルトニアン項とグリーン関数の値が変わります。
1 ホップまたは数演算子に縮約できる積の値は変わりません。

引数検査では、その提案で変更する列数から必要な作業領域の下限を求めます。
C 1.5.0 の Pfaffian の自己検査では最大確保量から 1 要素を引くため、
変更列が少ない場合には領域が足りていても検査に失敗することがあります。
これらの検査は任意で、サンプリングの採否は変えません。

`MVMC_BF_FSZ_PF_UPDATE_INJECT_STATUS` は 1（厳密なゼロ）、2（LAPACK
の失敗）、3（非有限値）を指定して差分更新からの再計算を検査します。
`MVMC_BF_FSZ_PF_UPDATE_INJECT_RANK` は全体のランク番号を指定します。
Julia では該当する分割グループで共有する更新候補を再計算し、Green 関数の
検査は指定したランクだけに適用します。Pfaffian の強制再計算後も、採択時は
計算済みの変更列を使って逆行列の更新と検査を行えます。

`MVMC_BF_FSZ_INV_UPDATE_INJECT_STAGE` の 1〜5 は順に LU 分解、逆行列計算、
有限性、反対称性、残差の各段階に対応します。
`MVMC_BF_FSZ_INV_UPDATE_INJECT_RANK` は**各分割グループ内**のランク番号で、
逆行列の強制再計算にも適用されます。1 ランクでも失敗すると、共有する
逆行列を破棄します。どちらのランク指定も 0 始まりで、未設定または負の値で
全ランクを対象とします。

ラベル交換には両方向のスピンが必要です。初期配置の占有数は同じですが、
同じ乱数シードでも以降の更新で選ばれる粒子が変わることがあります。
前のビンから継続する連鎖ではラベルを保持します。

最後の設定ではサンプリングが変わります。全提案を棄却した計算結果を物理量の
推定に使わないでください。許容値との比較には絶対差を `max(1, abs(参照値))`
で割った値を使います。丸め誤差や全計算に切り替える条件によって検査結果が
異なることがあります。

回数は Julia での処理を数えます。振幅の再利用で行列計算を省いたり、
分割したチェーンの代表ランクが提案を処理したりするため、C 版と差が出ます。
C 1.5.0 で `[940]`～`[944]` が 0 のままとなる複素数のホップも集計します。

## BackFlow の微分の診断

反平行スピンの BackFlow では、次の環境変数にそれぞれ別の出力パスを
指定できます。ランク 0 が担当するサンプルを粒子ラベル順に記録します。
SR の各ステップまたは PhysCal の各ビンの先頭でファイルを上書きするため、
終了時には最後のステップまたはビンの結果が残ります。

| 変数 | 出力内容 |
|---|---|
| `MVMC_BF_IDENTITY_DUMP` | 最初のサンプルで BackFlow の有無による Slater 行列要素と Pfaffian の差の最大値。 |
| `MVMC_BF_DIFF_DUMP` | BackFlow の有無による局所エネルギーと、軌道パラメータに関する対数微分の差の最大値。 |
| `MVMC_BF_FD_DUMP` | 電子配置、チャネルのカウント、符号付き並進、Slater 行列、解析微分と中心差分の誤差。 |
| `MVMC_BF_GREEN1_DUMP` | 可能な 1 電子ホップをすべて行列の再構築と比較。 |
| `MVMC_BF_GREEN2_DUMP` | `TwoBodyG` のうち一般の 2 ホップの項を検査。リストが空なら出力しません。 |

グリーン関数の検査では、スキップした項、非ゼロの項と比較した項の数、
最大絶対誤差、採択済み状態の変化を記録します。直接計算では粒子ラベルを
移動して独立に行列を再構築します。占有条件を満たさない一般の 2 ホップの
項でも、採択済み状態が変わらないことを検査します。

中心差分の計算にはパラメータのコピーを使い、実部と虚部をそれぞれ
`1e-6` ずつ増減します。固定された `ProjBF[0]` の虚部は対象から除きます。
値を変えるたびに占有軌道の行列を再計算するので、短い計算で使ってください。
最大誤差の添字は丸めの影響で変わることがあります。Julia では軌道微分の
2 通りの比較で同じ計算順序を使います。

一般軌道の BackFlow を使う PhysCal では、`MVMC_BF_FSZ_SR_DIFF_DUMP` に
出力パスを指定すると、最初の担当サンプルで微分と呼び出し元の Slater 行列の
復元を検査します。`MVMC_BF_FSZ_SR_DIFF_FIXED_CONFIG` に任意の値を設定すると、
4 サイト、4 粒子、`Nrange = 3` の固定配置で診断します。`configuration` 行には
常にこの固定配置を表示し、実際に使ったかどうかを `fixed_configuration` に
記録します。

## BackFlow の多体演算子の標本

`MVMC_BF_NBODY_COMPONENT_DUMP` にパスを指定すると、各ビンまたは最適化の
各ステップの最初の標本で、反平行軌道の Slater 行列と Pfaffian を検査します。
出力ランクがファイルを上書きします。上向き・下向きスピン間のブロックを
ピボット付き LU 分解した結果と、歪対称行列全体を部分分解した結果を比較します。
零行列と不正な作業領域も検査し、正常なら 3 個の `pf_invalid_*_status` は
すべて 3 になります。`pf_max_abs_diff` は絶対差であり、Pfaffian の大きさに
依存します。

次の 2 つの診断では、最初のサンプルで縮約、占有による移動の禁止、
1～4 粒子の移動を検査します。該当する環境変数にファイル名を指定すると、
各最適化ステップまたはビンで出力ランクがファイルを上書きします。
粒子を独立に移動して Pfaffian を再計算し、グリーン関数と照合します。
作業領域の重複を検出できることも確認します。`MVMC_BF_NBODY_STATE_CHECK=1`
では、検査用の領域で Slater 行列、Pfaffian、逆行列を意図的に変更し、
不整合を検出できるか調べます。

- `MVMC_BF_NBODY_DISPATCH_DUMP` は反平行軌道用です。スピンごとに占有サイトと
  空きサイトの少ない側が 2 個で、通常の射影パラメーターが 1 個以上必要です。
  4 粒子の検査で非零の値が得られることも確認します。
- `MVMC_BF_FSZ_NBODY_DISPATCH_DUMP` は一般軌道用です。占有スピン軌道と
  空きスピン軌道がそれぞれ 4 個以上必要です。スピン変化の全分類が現れ、
  虚部が非零の結果が得られることも確認します。

小規模な系で使ってください。一般軌道では、異なる移動先の順序対をすべて調べ、
さらに固定した 3 粒子の移動先の順列も調べます。条件を満たさない場合や
照合誤差が `1e-11` を超えた場合は、レポートを出力して計算を停止します。

複素数の BackFlow の PhysCal で `NBodyG` または `NBodyInterAll` が 1 項以上
ある場合、`MVMC_BF_NBODY_ORACLE_DUMP` に出力先のパスを指定できます。
空文字列と `0` は出力を無効にします。各ビンでファイルを上書きします。
MPI ではランクごとに `.rank0000`、`.rank0001` などの接尾辞が付き、
標本を担当しないランクは空のファイルを作ります。

同じ配置への再訪も含めて標本順に記録します。各標本では `g` の行の後に
`h` の行が続きます。標本番号と項番号は 0 から始まります。各行には
縮約前後の次数、占有配置、独立に再計算した振幅、測定したグリーン関数、
係数を出力します。演算が途中で失敗すると `target_valid` は 0 になり、
`target_occ` には失敗した時点の占有配置が残ります。成功したときは
`conj(target_psi / base_psi)` にフェルミオンの符号を掛けた値と
グリーン関数を比較できます。

`MVMC_BF_NBODY_STATE_CHECK=1` を指定すると、各多体演算の前に、受理済みの
配置と振幅を再計算結果と照合します。逆行列を保存した差分更新では
Pfaffian と逆行列も調べます。演算後に受理済みの状態が変化していないことを
確認します。`0` を指定すると検査を無効にします。

異常終了を試験する場合は、`MVMC_BF_NBODY_INJECT_STAGE` と
`MVMC_BF_NBODY_INJECT_TERM` を対で指定します。項番号はどちらかのリストに
含まれる 0 始まりの 10 進整数です。`workspace` は該当する項で常に失敗し、
`candidate` と `pfaffian` は縮約後にホップが残る場合だけ失敗します。

## Power-Lanczos の診断出力

| File | Contents |
|------|----------|
| `zvo_ls_support_*.dat` | support 監査の統計と判定 |
| `zvo_nzguide_*.dat` | ガイド付きサンプリングの統計 |
| `zvo_pl_out_*.dat` | 安定化第1ステップのエネルギー・分散推定 |
| `zvo_ls2_out_*.dat` | 第2ステップ Power-Lanczos のエネルギーと係数 |
| `zvo_ls2_moment_*.dat` | 第2ステップの中心化モーメント行列 |
| `zvo_gc_pl_number_*.dat` | グランドカノニカル安定化推定の粒子数モーメント |

## サンプリング診断

| File | Contents |
|------|----------|
| `sampler_drift_rNNNN.dat` | rank ごとの射影成分 drift 集計 |
| `zvo_SRinfo.dat` | 直接法 SR / SR-CG の diagnostic（最適化 page 参照） |

BackFlow で Power-Lanczos の厳格な support 検査に失敗すると、
すべてのランクが次のビンに進む前に停止します。drift 記録が有効な場合は
各ランクに停止したビンの `Q`、`Z`、`R`、`B` 行が残ります。
`F refreshTotal` 行は最後のビンが成功したときに出力します。

## greenr2k による後処理

`greenr2k` は入出力ディレクトリに `zvo_corr.dat` と FermiSurfer 用の
`*.frmsf` を書きます。namelist と同じディレクトリに `kpath.gp` も書きます。
格子情報、演算子の添字、測定値ではカンマと空白のどちらも区切りに使えます。
空行は読み飛ばし、必要な数の値がそろうまで次の行から読み取ります。
例えば `1.0D+00, 2*0` はベクトル `1 0 0` を表します。
空白を含む経路上の点の名前は `"K point" 0.5 0 0` のように引用符で囲みます。
このツールでは `ModPara` と `CalcMod` の数値設定も複数行に分けられます。
標本数には `NumAve` と `NDataQtySmp` のうち最後に指定した値を使います。

### 旧形式の FermiSurfer 格子データ

4 行のヘッダーに 3 次元の等間隔格子が続く旧形式の相関データには、
`gen_frmsf.sh` に相当する Julia ツールを使えます。

```sh
julia tool/gen_frmsf.jl mesh.dat 8 6 4
```

この例では先頭の添字を最も速く変えて 192 行のデータを並べます。
第 1～3 列は原点から始まる波数の直交座標です。各軸の 1 ステップ目から
逆格子ベクトルを求めるため、各軸に 2 点以上必要です。第 4、6、8、14 列を
それぞれ `mesh.dat.up.frmsf`、`mesh.dat.down.frmsf`、
`mesh.dat.density.frmsf`、`mesh.dat.s2.frmsf` に変換します。
mVMC 1.5.0 の `zvo_corr.dat` は経路上の値です。格子データには
`greenr2k` が直接出力する `.frmsf` を使ってください。

## MPI での rank0 output

MPI run では user-facing file は rank0 だけが書きます。non-root rank は sampling と
reduction に参加しますが、output file を重複して書きません。
