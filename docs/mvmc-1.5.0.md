# C mVMC 1.5.0 への追従状況

[リリースノート](https://github.com/issp-center-dev/mVMC/releases/tag/v1.5.0)と
[タグ間の差分](https://github.com/issp-center-dev/mVMC/compare/v1.4.0...v1.5.0)を確認した。
比較元は `e83aa6cb`、比較先は `fbe4d1da`。上流の `git diff --shortstat v1.4.0 v1.5.0 -- src` は
221 ファイル、74,987 行追加、5,567 行削除。Julia への移植は部分対応である。

| 上流の変更 | Julia CPU での対応 |
|---|---|
| Expert モードの N 体演算子 | 各因子を右から順に適用する。`NBodyG` は実数・複素数で測定し、`zvo_NBodyG_001.dat` などに出力する。`NBodyInterAll` は複素パラメータかつ `NLanczosMode=0` に対応。一般軌道ではスピンを変える因子も使用可能 |
| `InUpdateWeight` | `NExUpdatePath=2` の Exchange、LocalSpinFlip、PairSpinFlip の相対重み。スピン反転は一般軌道で `2Sz=-1`、同時反転は全サイトに局在スピン 1/2 がある系に限定 |
| 入出力と検査 | 演算子の行数・列数・添字・有限値、サンプル数、近藤系の総粒子数の偶奇を検査。`OutputDir` に対応。再開用の三つ組に虚部を保持。複素 Gutzwiller・Jastrow、実数波動関数での複素 Trans・InterAll を拒否。複素局所エネルギーを使う一般軌道 BackFlow の `NLanczosMode=0` は例外 |
| 近藤系の初期状態 | 残りの電子を置けないスピン配置を再抽選し、100 回失敗したら配置可能な範囲から局在スピン数を選ぶ |
| t-J と二重占有のみの系 | 反平行ペアリングで `NExUpdatePath=4,5,6`、一般軌道で `4,5` の物理量測定と SR。電子数は経路 4 でサイト数未満、5 でサイト数以下。6 はペア数が 1 以上サイト数未満。反平行ペアリングでは第1ステップの Lanczos 測定、Green 関数、実数のガイドにも対応。通常測定と直接法 SR では MPI 分割が可能。RBM、局在スピンは対象外 |
| 全行列の歪対称分解（[上流 #188](https://github.com/issp-center-dev/mVMC/issues/188)） | 正の `INFO` が返っても、Pfaffian に必要な全ピボットが有限かつ非ゼロなら計算を継続する。逆行列を求める経路では、復旧時にその全要素が有限であることも確認する。[回帰テスト](../MVMCOptimizers.jl/test_unit/test_unit_full_skew.jl) |
| OptTrans の MPI 分割 | スピン保存系と一般軌道の直接法 SR・通常測定、スピン保存系の Lanczos で複数の OptTrans を分割できる。一般軌道では第 2 の並進以降も軌道微分に含める。実数・複素数の最適化から再開後の測定までを 4 ランクで検証 |
| 一般軌道の MPI 分割 | 第 1 ステップの Lanczos ではグループごとに 1 本の連鎖を生成し、サンプルを分担してエネルギーとモーメントを計算する。対角項と Transfer に対応。OptTrans、RBM、Twist、再重み付けは併用不可 |
| SR | SR-CG の有効成分がゼロなら解法をスキップし、SRinfo に更新量 0、添字 -1 を記録。最適化・物理量測定ともに `NSplitSize>1` では `NSRCG=0` が必要。直接法の `NSplitSize=2` と `NStore=1` の併用を 4 ランクで検証 |
| グランドカノニカル | 複素数の一般軌道と反平行ペアリングで物理量測定と直接法 SR 最適化。異常項・異常相関、粒子数モーメント、運動量射影、反周期境界、反平行ペアリングの全スピン射影と 2 ペア同時更新に対応。`NSPGaussLeg=1` では `NSPStot` にかかわらずスピン射影を行わない。射影の作業領域 `NSPGaussLeg × (2 × abs(NMPTrans) + 5)` が C の int の上限を超える入力は拒否する |
| グランドカノニカルの反平行軌道 | `Orbital` と `OrbitalAntiParallel` のどちらか一方で全サイト対と全最適化フラグを重複なく指定する。周期境界では第 4 列の整数を無視し、反周期境界では符号 ±1 を必須とする。[入力テスト](../test/integration/grand_canonical.jl) |
| グランドカノニカルの安定化推定 | 第1ステップで最終状態の粒子数分布とブロック統計も出力。最終連鎖の受理判定と局所エネルギーを有理数と MPFR で再評価 |
| Power-Lanczos 第2ステップ | `NVMCCalMode=1`、`NLanczosMode=1`、`NLanczosStep=2` で実行。スピン保存の電子系の Transfer と対角項、または全サイトに局在スピン 1/2 がある系の Exchange と対角項。後者には `2Sz=0`、`NQPFull=1` が必要 |
| サポート検査 | 第1・第2ステップで `zvo_ls_support_001.dat` などにブロック標準誤差と判定を記録。既定は検査不合格やサンプル不足で停止。`NLanczosSupportMode=1` では警告を出して診断用に継続 |
| ガイド付きサンプリング | 実数・スピン保存・RBM なしの第1ステップのエネルギー測定で `DLanczosGuideEps > 0` を指定。サンプルごとに元の重みへ補正し `zvo_nzguide_001.dat` などに統計を出力 |
| 射影成分の自動再計算 | 実数・スピン保存・RBM なしの第1ステップのエネルギー測定で `NExUpdatePath=1`、`NSplitSize=1`、ガイドなしのときに有効。受理後に必要な射影成分を再計算する |
| BackFlow | 符号付き近接結合、全行指定と `BFCompact 1`、運動量射影、実数・複素数・一般軌道の物理量測定、直接法 SR、第1ステップの Power-Lanczos。一般軌道の最適化では変分パラメータを少なくとも 1 つ最適化対象にする。物理量測定では全固定も可能 |
| ブロック更新 | 通常の粒子数固定サンプリングで `VMC_BLOCK_UPDATE_SIZE` を指定すると、C の `PFAFFIAN_BLOCKED` に対応する逆行列の遅延更新を使う。[適用範囲とブロック幅](src/ja/optimization.md) |
| 検査と再現 | グランドカノニカルの[移動別統計と Lanczos の記録](src/ja/compatibility.md)、BackFlow の[配置の保存・再生、重み、微分と更新失敗の検査](src/ja/output_files.md)、[第2ステップの状態検査](src/ja/physics_calc.md) |
| Power-Lanczos の安定化推定 | 電子数固定の電子系と純スピン系で第1・第2ステップ。別演算子 `LsTrans` と `LsInterAll` は実数・電子数固定の第1ステップで使用可能 |
| 実数 RBM | ホッピングと交換の受理判定に RBM 因子を反映。一般軌道では全 RBM、実数 RBM では Lanczos と更新経路 2 を拒否。10 サイトの GeneralRBM でエネルギー、Green 関数、SR 3 ステップと再開ファイルを比較 |
| 再重み付け | 粒子数固定およびグランドカノニカルの通常計算で `reweight 1` に対応。実数・複素数ともに各配置の保存時に対数重みを記録する。[2 電子のサイト 0 二重占有と再重み付けのテスト](../test/integration/sample_weights.jl)。グランドカノニカルの Lanczos、一般軌道の BackFlow、ガイド、安定化推定、第2ステップとの併用は対象外 |
| SpinJastrow | `SpinJastrow` と `InSpinJastrow` を読み、実数パラメータでスピン密度の積を指数に加える。SR と再開ファイルでは Jastrow の直後に置く。[テスト](../test/integration/spinjastrow.jl) |
| Twist | `Lattice` と `Twist` を使った期待値測定。実部、虚部、絶対値、偏角を `zvo_twist_001.dat` などに出力する。[テスト](../test/integration/twist.jl) |
| greenr2k | 一体相関、密度・スピン構造因子の Fourier 変換と標準誤差、FermiSurfer 向けデータの出力 |
| GPU | 実数・Sz 保存系の直接 SR と PhysCal を [C 版の電子配置で比較](src/ja/gpu.md)。複素数ランナー、グランドカノニカル、BackFlow、Lanczos、N 体項などは CPU 版で実行 |
| その他 | MPI の全組み合わせの同等性は未確認 |

## 1.4.0 の入力から移行する場合

通常の固定粒子数計算では、再開ファイルに虚部があっても、計算に使う実数・複素数の
区別は定義ファイルの `ComplexType` に従う。実数計算ではサンプリングと局所エネルギーに
実部を使う。測定する Green 関数には C 版と同様に保存された軌道の虚部も使うため、
複素数の波動関数で計算を続ける場合は元の `ComplexType = 1` を維持する。

- `Trans` と `InterAll` は係数を実部・虚部の 2 列で書く。実係数でも最後の `0` が必要。
- 1.4.0 で `NSROptItrSmp=1` として保存した旧形式の `zqp_opt.dat` は再開に必要な虚部を復元できない。同じ計算の `zvo_var.dat` の対応行を使う。
- `NVMCSample` と `NVMCInterval` はいずれも正の整数、最適化では `1 <= NSROptItrSmp <= NSROptItrStep` とする。
- 旧版の `greenr2k` を使って反周期・ツイスト境界で求めた密度・スピン構造因子は、下記の Julia 版または上流の 1.5.0 版で再計算する。

## Standard モード

Hubbard 鎖の [入力例](../test/integration/reference/mvmc150/standard/hubbard.in) を
作業ディレクトリに `stan.in` として保存し、次のように実行する。
`repo` は Julia-mVMC の絶対パスとする。

```sh
julia --project="$repo" "$repo/tool/vmc.jl" -s stan.in
```

`-s` は `MVMC_150_DRY_BIN`、PATH 上の `vmcdry.out`、Julia の順に入力生成を選ぶ。
その後は Julia で最適化または測定を実行する。MPI では各グループのランク 0 だけが生成する。
Julia での入力生成だけを行う場合は `tool/vmcdry.jl stan.in` または
`MVMCExpertModeParsers.generate_standard_inputs("stan.in"; output_dir="inputs")`
を使う。既定の出力先は作業ディレクトリで、同名の生成ファイルは上書きする。
入力ファイルのある場所とは限らない。出力は `namelist.def`、そこから読む定義ファイルと
`geometry.dat`。鎖、はしご、平面格子では `gnuplot lattice.gp` でサイト番号と
周期境界をまたぐ結合を確認できる。3 次元格子と Wannier90 では XCrySDen 用の
`lattice.xsf` に格子ベクトルとサイト座標を出力する。

Julia では `model = "Hubbard"` または `"FermionHubbard"` と `lattice = "chain"`
に対応する。長さ `L` は 2 以上、`Lsub` は `L` の約数（省略時は `L`）。
`nelec` または `ncond` で偶数の電子数を指定する。`2Sz` の既定値は 0。
ホッピング `t` と密度相互作用 `V` は第 3 近接まで（`t'`、`t''`、`V'`、`V''`）、`U`、`mu`、
`phase0`（度単位）、`ComplexType`（0 または 1）を使用できる。
`NMPTrans` の絶対値は 1 以上 `Lsub` 以下。反周期境界の符号を使う場合は負にする。
`OutputMode` は `correlation`（既定）、`none` または
[`full`](../test/integration/reference/mvmc150/standard/full.in)（別名 `all`、`raw`）。
`full` は異なる局在スピン間のホッピングを除く全 1 体演算子とその順序付きの組を
生成する。N サイトの Hubbard 模型では `greentwo.def` のデータが 16 N⁴ 行になる。
スピン反転を含む行列要素を測定する場合は一般軌道を使う。

[複素ホッピングの例](../test/integration/reference/mvmc150/standard/hopping.in)は
`t = 1, 0.25`、`t' = ,-0.5`、`phase0 = 90` である。コンマの前が実部、後ろが
虚部であり、省略した成分は 0 になる。境界を正方向にまたぐとホッピングに
位相因子が掛かり、逆向きの項はその複素共役になる。虚部が残る場合は
`ComplexType = 1` を指定する。軌道と並進の符号が変わるのは反周期境界だけである。

[スピン 1/2 鎖](../test/integration/reference/mvmc150/standard/spin.in)は
`model = "Spin"` と `2Sz` を指定し、`nelec` は省略する。`J`、`J'`、`J''`
で第 3 近接までの交換相互作用を指定できる。
[近藤格子鎖](../test/integration/reference/mvmc150/standard/kondo.in)は
`model = "Kondo"` または `"KondoLattice"` とし、`J` は各サイトの局在スピンと
伝導電子の結合、`nelec` は伝導電子数を表す。`L + nelec` は偶数でなければならない。
出力は先頭の `L` サイトが局在スピン、後半が伝導電子となる。
`L = 1`、`nelec = 1` の近藤格子も 2 サイト系として生成できる。両模型で
等方的な `J` の代わりに `Jx`、`Jy`、`Jz`（`Jx = Jy`）を指定できる。
全模型で縦磁場 `h` に対応する。未対応の模型や設定には C 版を使う。

### はしご格子

[2 本脚のスピンはしご](../test/integration/reference/mvmc150/standard/ladder.in)では
`lattice = "Ladder"`、`W = 2`、`L = 4` とする。幅方向は開境界で、
長さ方向に `phase0` と `Lsub` を指定する。横木に `J0`、脚に `J1` と `J1'`、
2 方向の対角線に `J2` と `J2'` を使う。ホッピングと密度相互作用も同じ添字を持つ。
C 版 1.5.0 と同様、共通の `J`、`t`、`V` は指定できない。この制限は
はしご格子の近藤模型のサイト内結合 `J` にも適用される。

### 正方格子と三角格子

[正方格子](../test/integration/reference/mvmc150/standard/square.in)では
`lattice = "square"` または `"tetragonal"`、
[三角格子](../test/integration/reference/mvmc150/standard/triangular.in)では
`"triangular"` とし、`W` と `L` を指定する。鎖と同じ 3 模型に対応する。
`Wsub` と `Lsub` は各方向の約数で、両方省略すると格子全体、片方を省略すると
その方向は 1 になる。`abs(NMPTrans)` の上限は `Wsub*Lsub`。
W 方向の境界条件は `phase0`、L 方向は `phase1` で指定する。
サイトは W 方向を先に数える。射影時の Jastrow パラメータは変位の順に並ぶ。

### ハニカム格子とかごめ格子

[ハニカム格子の Kitaev 模型](../test/integration/reference/mvmc150/standard/kitaev.in)は
`lattice = "Honeycomb"`、`model = "SpinGC"` とし、`J0x`、`J1y`、`J2z` に
結合を指定する。[かごめ格子の Hubbard 模型](../test/integration/reference/mvmc150/standard/kagome.in)では
`lattice = "Kagome"` とする。両格子で `W`、`L`、`Wsub`、`Lsub` は単位胞の数。
単位胞内のサイト数は順に 2、3 であり、単位胞内の各サイトを始点とした相関関数を出力する。
近藤模型では全単位胞の局在スピンの後に伝導電子のサイトが続く。

### 斜めの周期境界

[8 サイトの正方格子](../test/integration/reference/mvmc150/standard/skew.in)では
`W`、`L` を省略し、`(a0W, a0L) = (2, 2)`、`(a1W, a1L) = (-2, 2)` を使う。
`phase0` と `phase1` はその 2 方向の境界位相を指定する。
副格子のベクトルは `a0Wsub` などで指定し、省略した成分は格子全体の値を使う。
格子全体のベクトルが副格子ベクトルの整数結合にならない場合はエラーになる。
並進演算子の順序は C 版に合わせるため、恒等変換が先頭に来ない場合がある。

### 3 次元格子

斜方格子（`Orthorhombic`、`Cubic`）、面心斜方格子（`FCO`、`FCC`）、
パイロクロア格子（`Pyrochlore`）には `W`、`L`、`Height` を指定する。
副格子は `Wsub`、`Lsub`、`Hsub`、高さ方向の境界位相は `phase2` を使う。
斜めの周期境界には `(a0W, a0L, a0H)` から `(a2W, a2L, a2H)` の 3 本を使う。

[パイロクロア格子の近藤模型](../test/integration/reference/mvmc150/standard/pyrochlore.in)
は 2 単位胞、8 局在スピン、8 伝導電子の例である。
各単位胞の 4 サイトすべてに、対応する伝導電子との近藤結合 `J` がある。
ホッピングは全方向共通の `t` または方向別の `t0`、`t1`、`t2`、`t0'`、`t1'`、`t2'`
で指定する。この格子ではプライム付きの 3 方向も最近接に含まれる。

### Wannier90

RESPACK の出力は `tool/respack2wan90.jl` で変換できる。
Wannier90 の出力から格子だけを作る場合は
`julia tool/wout2geom.jl seed.wout zvo_geom.dat` を実行し、行列は別に用意する。
[2 軌道の Hubbard 模型](../test/integration/reference/mvmc150/standard/wannier90)
のように `lattice = Wannier90` と指定し、`stan.in` と同じディレクトリに
`zvo_geom.dat`（格子と軌道中心）、`zvo_hr.dat`（ホッピング）、
`zvo_ur.dat`（クーロン積分）、`zvo_jr.dat`（交換積分）を置く。
この例では `W = 4` で 8 サイトになる。`wan2site.dat` でサイト番号から
格子座標と軌道番号を確認できる。

スピン模型は `model = Spin` とし、`mu` と `nelec` を省いて `2Sz = 0` を
指定する。超交換相互作用を計算するには、ホッピングの両端でサイト内の
クーロン積分がカットオフ後にもゼロでないことが必要になる。
この入力形式で近藤模型は使えない。

[二重計数補正の例](../test/integration/reference/mvmc150/standard/wannier90/full.in)
では、スピン和を取った密度行列 `zvo_dr.dat` を別途用意する。
`doublecounting = hartree_u` はクーロン積分による対角補正、
`hartree` は交換積分を加えた対角補正、`full` はさらに非対角補正を含む。
`alpha` は 0 以上 1 以下で、既定値は 0.5 である。
補正を使うと UHF の初期密度行列 `initial.def` も出力する。
ComplexUHF で使うには UHF 用に複製した `namelist.def` に
`Initial initial.def` を追加する。このファイルは VMC の再開引数には使えない。

### 磁化と平行スピン軌道

`2Sz` に系が取り得る偶数を指定すると磁化を固定する。
[磁化のある Hubbard 鎖](../test/integration/reference/mvmc150/standard/hubmz.in)
では `2Sz = 2` を使う。`HubbardGC`、`SpinGC`、[KondoGC](../test/integration/reference/mvmc150/standard/kondogc.in)
では `2Sz` を省略し、粒子数を固定したままスピンの変化を許す。
この接尾辞は Expert モードの粒子数可変計算 `NGrandCanonical` とは別の指定である。

`2Sz` が 0 以外の場合と GC 模型には `OrbitalParallel` が加わり、
`ComplexType` の既定値は 1 になる。`NSPGaussLeg` と `NSPStot` は省略する。
一般軌道の定義 `orbitalidxgen.def` も生成する。これを使うには `namelist.def` の
`Orbital` と `OrbitalParallel` をコメントアウトし、`OrbitalGeneral` を有効にする。
平行スピンのパラメータは前者では上向きと下向きが交互、後者ではスピン別の並びになる。
再開ファイルを流用する場合は並び順に注意する。

### 交換テンソルと横磁場

[スピン鎖の例](../test/integration/reference/mvmc150/standard/spintensor.in)では、
`SpinGC` に 9 成分の交換テンソルと縦・横磁場を指定する。横磁場は `Gamma` が
x 成分、`Gamma_y` が y 成分である。スピン模型の交換相互作用と近藤模型の
局在スピンと伝導電子の結合には、等方的な `J` の代わりに各成分を指定できる。
スピン反転を扱う場合は GC 模型または `2Sz = -1` とする。
固定磁化では C 版は `InterAll` の各生成消滅対についてスピン保存を要求する。

## Expert モードのコマンドライン実行

```sh
julia --project=. tool/vmc.jl --version
julia --project=. tool/vmc.jl -e namelist.def initial.def
mpiexec -n 4 julia -t1 --project=. tool/vmc.jl -m 2 dirs namelist.def initial.def
```

MPI.jl と同じ MPI の `mpiexec` を使う。最後の例では空白区切りのディレクトリ一覧
`dirs` の先頭 2 件に 2 ランクずつ割り当てる。割り切れない場合は先頭のグループから
1 ランクずつ多く割り当てる。各グループは指定されたディレクトリに移動し、
独立に `namelist.def` と初期値を読み込む。異なる計算で出力先を共有しないこと。

Standard モードでも MultiDef を利用できる。各ディレクトリに独立した
`stan.in` を用意し、`-s` の後に `-m` を指定する。

```sh
printf '%s\n' hubbard spin > dirs
mpiexec -n 4 julia -t1 --project=. tool/vmc.jl -s -m 2 dirs stan.in
```

この例では `hubbard/stan.in` と `spin/stan.in` を使い、各ディレクトリに
定義ファイルを生成してから 2 ランクずつで計算する。C 版と同じく `-s` と
`-e` は、それ以前の `-m` 設定を解除する。一度指定した `-s` は有効なまま残る。
グループ数は 1 以上ランク数以下、ディレクトリ名は 255 バイト以内とする。

`NVMCCalMode` に従い最適化または物理量測定を実行する。`initial.def` の指定を
省略した場合は乱数初期化と `In*.def` を使う。物理量測定の Julia API では
`opt_para=nothing` がこの指定に対応する。CLI では `OutputDir` の省略時は
`output` に出力する。`-b` はパラメータをバイナリ形式で保存する。
`zvo_time_001.dat` などに更新ごとの試行回数と受理率を記録する。
`InUpdateWeight` 指定時には同時反転の `acc_psf` と `n_psf` も MPI 集計する。

CLI で `OptTrans` の射影重みを使うには C 版と同様に `-o` を指定する。
省略時は定義があっても無効になる。Julia API は既定で定義があれば使用し、
`opt_trans=false` で無効にできる。
`-F N` には正の整数を指定する。Julia では毎ステップ出力ファイルを閉じる。
`-m` と `-F` は C の `int` の範囲で先頭の十進整数を読み取り、後続の文字には
警告を出す。入力ファイルと初期値ファイルの後に続く位置引数は無視する。

一般軌道にスピン射影は適用できない。通常の粒子数固定計算で `NSPGaussLeg > 1` を
指定すると、C 版と同様に警告を出して 1 に補正する。一般軌道で Lanczos または
グランドカノニカル計算を使う場合はこの入力を拒否する。

## グランドカノニカル計算の診断出力

以下の環境変数にはファイルのパスを指定する。未設定または空文字の場合は出力しない。
相対パスの基準は実行時の作業ディレクトリとなる。

| 環境変数 | 記録内容 | 出力方法 |
|---|---|---|
| `MVMC_GC_INPUT_AUDIT` | 軌道と並進操作の添字、符号、重み | MPI 全体のランク 0 が上書き |
| `MVMC_GC_SPIN_QP_DUMP` | スピン射影点と複素重みを16進浮動小数点で記録 | 各計算グループのランク 0 が上書き |
| `MVMC_GC_STATE_DUMP` | 通常の測定と最適化で、各サンプルの電子配置、射影カウント、ビン間の保存・復元を記録 | 各ランクが `.rank0` などの接尾辞を付けて追記 |
| `MVMC_GC_SR_DUMP` | SR 更新前の演算子平均、エネルギーとの積の平均、勾配 | 各計算グループのランク 0 がステップごとに追記 |

`MVMC_GC_STATE_AMPLITUDE=1` でサンプル行に複素対数振幅 `LOGIP` を追加する。
C 版のスピン射影点と対数振幅の出力にはそれぞれテスト用ビルドと故障注入用ビルドが必要。
Julia 版は追加ビルドなしで利用できる。

`MVMC_GC_DEBUG_REBUILD_INTERVAL=N`（1 以上 1,000,000,000 以下）を指定すると、
通常測定と直接法 SR で受理 N 回ごとに Pfaffian と逆行列を再計算し、
更新値と照合してから再計算値で続行する。もともと全成分を再計算する
スピン射影の一括移動は数えない。差が `1e-8 * max(1, abs(再計算値))` を
超えたとき、または更新時に特異と判定した成分が再計算で正則なら停止する。
逆に再計算で特異になった成分は `debug_near_singular` に数える。

標準出力の `GC component stats` には、全ランクの再分解回数、逆行列を使えない
成分への遷移（`to_pfonly`）と復帰（`recover`）、射影振幅が 0 の提案の棄却
（`composite_zero`）などを集計する。小さい系で配置を再利用する場合は
各成分の Pfaffian が 0 かどうかで遷移を数える。同じ配置の測定をまとめる場合や
0 近傍での丸め誤差により C 版と回数が異なることがある。射影成分を分割する
場合は単一ノードの MPICH の短い総和と同じ順序で部分和を足す。
MPI 実装やノード構成によって加算順は変わり得る。

## SR の診断出力

最適化では各 MPI グループのランク 0 が `<CDataFileHead>_SRinfo.dat` に
各ステップの診断値を記録する。直接法は 8 列、SR-CG は末尾に `info` を加えた 9 列。
`absRmax` は絶対値が最大の成分の符号付きの値、`imax` は削減前の 0 始まりの添字。
全成分が固定または対角成分のしきい値で除外されると、いずれの解法でも更新をスキップし、
更新量 0、添字 -1 を記録する。C 版の直接法がこの場合に失敗する問題は
[Issue #110](https://github.com/tmisawa/Julia-mVMC/issues/110) に記載した。

## 補助プログラム

- ComplexUHF は入力ディレクトリから `julia --project=/path/to/Julia-mVMC /path/to/Julia-mVMC/tool/uhf.jl namelist.def` で実行する。
  `ModPara` の整数設定では `Ne 2.0` や `IterationMax 5e2` のような表記を受け付け、
  小数部は C 版と同様にゼロ方向に切り捨てる。
  固有値が縮退している場合は、同じ部分空間でも LAPACK の実装によって軌道の基底や位相が変わることがある。
- RESPACK から Wannier90 への変換は、RESPACK の出力ルートで
  `julia /path/to/Julia-mVMC/tool/respack2wan90.jl [seedname]` を実行する。
  既定のファイル接頭辞は `zvo`。最終行の後に空行がなくても末尾の行列を読み取る。
- `tool/wout2geom.jl` は `.wout` の `Final State` から軌道中心を読み、
  逆格子ベクトルで分率座標に変換する。出力先を省くと標準出力に書く。
  既定では mVMC 1.5.0 が読む座標 3 列を出力する。上流の `wout2geom.sh` と
  同じ番号列を付けるには入力ファイル名の前に `--indexed` を指定する。

## greenr2k での後処理

```sh
julia --project=. tool/greenr2k.jl path/to/namelist.def path/to/geometry.dat
```

Julia API は `MVMCOptimizers.greenr2k(namelist, geometry_file; output_dir)`。
定義ファイルと `OutputDir` の相対パスは namelist のあるディレクトリから解決する。
Julia の物理量測定で別のディレクトリに出力した場合は `output_dir=result.output_dir` で指定する。
一体相関には境界位相を掛け、電荷中性の密度・スピン構造因子には掛けない。
複数サンプルの場合、平均と実部・虚部別の標準誤差を `zvo_corr.dat` に書く。
`kpath.gp` は namelist と同じディレクトリに生成する。
上流の Fortran 版と同様に、格子情報や Green 関数のデータでは
`D` 指数、値の繰り返し（`3*0` など）、カンマ区切り、空行、行をまたぐ
入力に対応する。空白を含む k 点の名前は引用符で囲む。
この境界位相の処理と、占有数から期待値を測定する `Twist` 演算子は独立している。

旧形式の 3 次元格子上の相関表には `julia tool/gen_frmsf.jl mesh.dat 8 6 4`
のように各軸の点数を指定する。各軸は 2 点以上で、第 1 軸の添字を最も速く変える。
4 行のヘッダー後の第 4、6、8、14 列から `up`、`down`、`density`、`s2` の
FermiSurfer ファイルを作る。現行の `zvo_corr.dat` は経路データのため、
格子の表示には `greenr2k` が直接書き出す `.frmsf` を使用する。

## 使い方

通常の Julia 実行には `MVMCOptimizers` の `run_para_opt_from_namelist` と
`run_phys_cal_from_namelist` を使う。出力先の優先順位はキーワード引数
`output_dir`、入力の `OutputDir`、一時ディレクトリの順。相対パスは Julia の作業ディレクトリ基準。
入力例は [N 体演算子と更新重みのテスト](../test/integration/mvmc150.jl) にある。

`NGrandCanonical=1` では `NExUpdatePath=0`、`NSRCG=0`、
複素変分パラメータを使用する。最適化と通常測定には `NLanczosMode=0` を指定する。局在スピン、RBM、OptTrans は対象外。
`OrbitalAntiParallel` では `2Sz=0`、`OrbitalGeneral` では `2Sz=-1` を指定する。
後者はスピン軌道の上三角をサイト・スピンの組で与える。全スピン射影は前者で
`NSPGaussLeg>=2`、`0<=NSPStot<=Nsite/2` のときに利用できる。
通常測定と直接法 SR は `NSplitSize>1` でグループごとに 1 本の連鎖を生成し、配置ごとの重みを合算して測定を分担する。
連鎖の初期化、サンプリング、測定、状態の書き出しのいずれかが失敗した場合、
MPI の同じ計算に参加する全ランクで例外を返す。SR の更新で保存した配置の
振幅が 0 になった場合は、初期配置を選び直し `NVMCWarmUp` 回のウォームアップを行う。
有効な配置を引き継ぐ場合のウォームアップは 1 回。

通常測定・直接法 SR では粒子ラベルの順に射影成分ごとの Pfaffian を保持する。
ホッピングと粒子対の追加・削除には逆行列を使い、更新後は 3 本のベクトルで
残差を調べる。逆行列を使えない成分は直接分解し、正則に戻ったら更新を再開する。
受理回数が `Nsite` を超えたときや、スピン射影で複数の粒子をまとめて
移す提案を受理したときは、全成分を再計算する。`reweight 1` の重みは、
保存した粒子順で再計算した振幅とサンプリング時の振幅の比から求める。
8 サイト以下で `reweight 0` かつスピン射影と運動量射影を併用しない場合は、
全占有配置がキャッシュに収まるため、配置ごとに直接計算した振幅を再利用する。
更新の検査時と、複数の射影成分を MPI ランクに分配するときはこの再利用を無効にする。

初期粒子数の目安は `NGCInitNelec` で与える。`Ncond` は粒子数を拘束しない。
初期粒子数は偶数に切り下げる。並進の複素重みの和が厳密に 0 の場合、
真空と完全充填の射影振幅は 0 になる。この判定にはスピン積分前の重みを使う。
`NSPGaussLeg>=2` で反対称なペア行列を全スピン S に射影するときは
`N/2-S` が偶数の粒子数だけが許される。S=0 で初期粒子数がこの条件に
反すると、通常の測定・最適化と安定化 Power-Lanczos は初期化時に停止する。
S>0 で粒子数を省略した場合、許される粒子数を半充填に近い順に試す。
最適化ではペア関数の倍率を保持し、射影前の成分が特異な場合も小行列の
Pfaffian から勾配を求める。`zvo_gc.dat`（平均粒子数、二乗平均、分散）の出力先は
C 版と Julia CLI では作業ディレクトリ、Julia API では `output_dir` となる。
`AnomalousG` は測定専用で、結果は `zvo_anomalousg_001.dat` などに出力する。
[入力と SR の例](../test/integration/grand_canonical.jl) を参照。

BackFlow には `BFRange` と `BF` を組で指定する。グループ番号は 0。
`NSPGaussLeg=1` とし、局在スピンと RBM は併用できない。一般軌道では 1 成分の OptTrans を指定できる。
直接法 SR と測定は MPI 分割に対応する。SR-CG では `NSplitSize=1` とする。
反平行ペアリングは `NExUpdatePath=0,1`、一般軌道は `0` で使用する。
Lanczos は `NLanczosMode=1` で使用する。BackFlow と `NBodyG`・`NBodyInterAll` の併用には複素パラメータと `NLanczosMode=0` が必要。
[入力例](../test/integration/backflow_inputs.jl) では相関因子と軌道の間に BackFlow パラメータを挿入している。
一般軌道と、全符号が正の恒等変換を 1 つだけ使う反平行軌道では、
中心または `BFRange` の近傍の占有数が変わった行と、対応する列だけを再計算する。
棄却した提案や振幅のキャッシュを挟んでも、最後に行列を構築した配置との差を使う。
通常の提案では変更列だけを使って Pfaffian を求め、採択時に逆行列を更新する。
反平行軌道では同スピン間の要素は 0 で、異なるスピンのブロック同士は
互いに負の転置になる。変更列数が電子数または 32 に達したときや更新が
不安定なときは全分解に切り替える。一般軌道ではランク 0 の
`MVMC_BF_FSZ_PF_UPDATE_KFULL` で閾値を 1〜32 の範囲で指定できる。
反平行軌道では `MVMC_BF_FORCE_CANONICAL_NONFSZ=1` で全再構築経路を指定できる。
設定値は未指定、空文字、`0`、`1` を受け付け、MPI ではランク 0 の指定を共有する。
複素数の SR では、並進が符号のすべて正の恒等変換 1 つだけの場合、既定で
C 版と同様に `ProjBF[0]` の虚部方向も対角成分の範囲に含める。
上記の設定を `1` にすると、この方向はゼロになり、`DSROptRedCut` による
更新対象の選択が変わることがある。どちらも `ProjBF[0]` の虚部は更新しない。

`MVMC_BF_PROFILE=1` で `CalcTimer.dat` に行・ペアの再利用、提案の採否、
FSZ の変更点数などを出力する。Julia API では `MVMC_C_TIMER=1` も指定する。
回数は Julia での処理を数えるため、振幅を再利用した場合や MPI の分割方法で
C 版と差が出る。詳細は [出力ファイル](src/ja/output_files.md) を参照。

第2ステップは `zvo_ls2_moment_001.dat` に中心化したモーメント行列、
`zvo_ls2_out_001.dat` にエネルギー、相対分散、多項式係数と診断値を保存する。
入力の作成例は [テスト用の定義ファイル生成コード](../test/integration/lanczos2_inputs.jl) を参照。
`NLanczosMode=2` は従来通り第1ステップで Green 関数を出力する設定。
第2ステップの試行波動関数は RBM、BackFlow、一般軌道に対応していない。
サポート検査は有効サンプルが 32 件未満の場合に判定不能となる。
合格してもサンプルが全配置を網羅したことは保証されない。

安定化推定では `NLanczosEstimatorMode=1`、`NLanczosMode=1`、`NLanczosStep=1` または `2` を指定する。
係数の推定と最終状態のエネルギー測定に別々の連鎖を用い、標準誤差、自己相関時間、
有効サンプル数を含む 11 列を `zvo_pl_out_001.dat` などに出力する。
総サンプルを 4〜16 個の等長ブロックに分割し、各ブロックに 2 サンプル以上必要。
通常の安定化推定では各連鎖の `NVMCSample` も同じ分割条件を満たす必要がある。
独立演算子を指定した場合、各連鎖には 8 サンプル以上あればよく、分割条件は総数に適用する。
例えば 2 連鎖に各 9 サンプルを与える設定は独立演算子でのみ使用できる。
MPI ではグループごとに先頭ランクが 1 組の連鎖を担当し、全グループで共通の係数を決める。
グループ内の射影計算は分担しないため独立連鎖には `NSplitSize=1` を推奨する。
係数を求める一般化固有値問題では、全サンプルの推定とブロックを 1 つずつ
除いた推定の両方で C 版の検査を行う。例えば、対称化前のハミルトニアンの
反エルミート成分の大きさ `‖H-H†‖F / ‖H‖F` が 0.25 を超えると停止する。
ブロックの分割条件を満たしても、サンプル数が少ないとこの検査に失敗する場合がある。
重なり行列と二乗ハミルトニアンの正半定値性、固有方程式の相対残差、
係数推定時の分散も検査する。
安定化推定では振幅の位相と絶対値の対数を別々に扱う。予備サンプリングでは
MPI の各連鎖の最大値を共有してから二乗平均を合算する。モーメントは案内分布の
重みで割ってから倍精度の値に戻す。振幅の二乗が倍精度の範囲を外れる場合も計算できる。
粒子数固定とグランドカノニカルの両方で Pfaffian のピボットの絶対値を対数で加算し、
射影成分を共通のスケールで合計してから相関因子の対数を加える。
ハミルトニアンの各行では同じ配置へ移る項の係数をまとめ、
中間状態の振幅が倍精度の範囲を外れても次の作用に使えるようにする。
独立演算子を使う場合も同様で、`streamed_row_terms` は係数をまとめる前に数える。
個々の行列要素、因数分解の途中の値、遷移係数は倍精度で表せる必要がある。
ブロック内のモーメントには実部と虚部ごとに補償和を使う。固有ベクトルは
対角スケールを戻してから規格化し、最大の成分の位相をそろえる。
自己相関時間の計算では C 版と同じ順にエネルギーの実部を加算する。
平均を引いた後の分散がゼロなら `tau_int = 0.5` となる。全サンプルで値が同一でも、
平均の丸めで見かけの相関が生じる場合がある。ほぼ一定のエネルギーから得た
自己相関時間と有効標本数の解釈には注意が必要である。

グランドカノニカルの安定化推定では第1ステップを用い、スピンを保存するエルミートな
Transfer、CoulombIntra、CoulombInter、Hund を使用する。Green 関数の指定は外す。
`zvo_gc_pl_number_001.dat` に係数、粒子数の統計、ヒストグラム、各ブロックの集計を保存する。
全スピン S=2 の 5 サイトの例では GMP/MPFR を有効にした C 版を参照した。
Julia では最終連鎖の初期状態を最大 1024 回抽選し、振幅と局所エネルギーの
誤差上限を確認する。候補の振幅がゼロか、振幅または局所エネルギーを十分な精度で
計算できなければ、候補と乱数を保持して有理数と MPFR で再評価する。
指数が等しい単項式の棄却や厳密なゼロは有理数だけで判定できる。
MPFR は 128 ビットから最大 4096 ビットまで精度を上げる。判定不能のときは停止する。
標準出力には初期状態の試行回数と再試行の理由、再評価した連鎖ごとの受理数や
最大精度、係数からのエネルギーと最終推定値の差を表示する。

独立演算子の指定には `LsTrans` と `LsInterAll` の一方または両方を使用する。
物理ハミルトニアンも Trans と InterAll だけで定義し、実数、エルミート、粒子数・
スピンの z 成分保存を満たすように入力する。エルミート性の保証は入力側で行う。
`NExUpdatePath=0`、`NLanczosStep=1` とし、Green 関数の指定は外す。
[テスト](../test/integration/stabilized_lanczos.jl) は最終列の演算子適用数まで比較する。
物理ハミルトニアンの係数が 0 の項はこの列の適用数に含めない。

非 FSZ BackFlow では `NSplitSize=1` のとき、第1ステップの Lanczos でドリフトを既定で記録する。
通常測定では `MVMC_SAMPLER_DRIFT_LOG=1` で有効にできる。BackFlow の射影成分の修復は対象外。

射影成分の修復は `MVMC_SAMPLER_REPAIR=0`、ドリフト記録は
`MVMC_SAMPLER_DRIFT_LOG=0` で無効化できる。`sampler_drift_r0000.dat` などの
出力先は C 版と Julia CLI では作業ディレクトリ、Julia API では `output_dir` となる。
`-m` の各計算では MPI のワールドランクをファイル名に使う。
ガイド使用時に厳密な零点または数値上の理由によるスキップが発生した場合、
警告が出た測定のモーメントは使用しない。

MPI の `NSplitSize=1` では独立した連鎖をランク順に集め、分割時は各ランクが受け持った
サンプルだけを集計する。2 ランクの第1・第2ステップで検証した。再現するには
`mpiexec -n 2 julia -t1 --project=. test/mpi/mpi_lanczos2_smoke.jl` を実行する。

未移植の計算には、別途ビルドした C 版を明示的に呼び出せる。Julia の通常実行からの自動切り替えはない。

```sh
git clone --recursive --branch v1.5.0 https://github.com/issp-center-dev/mVMC.git mvmc-150
cmake -S mvmc-150 -B mvmc-150/build -DCMAKE_BUILD_TYPE=Release -DUSE_GEMMT=OFF -DTesting=OFF
cmake --build mvmc-150/build -j 8
export MVMC_150_BIN="$PWD/mvmc-150/build/src/mVMC/vmc.out"
```

```julia
using MVMCOptimizers
run_mvmc_150("calc/namelist.def")
run_mvmc_150("measure/namelist.def", opt_para="calc/output/zqp_opt.dat")
run_mvmc_150("standard/stan.in", standard=true)
```

各例は独立した呼び出し。入力と初期パラメータのパスは呼び出し元基準。
関数は `-v` で 1.5.0 を確認し、入力ファイルのディレクトリで C 版を実行する。
相対指定の定義ファイルと出力先はこのディレクトリ基準になる。Standard モードは定義ファイルを生成する。
上流のビルドオプションと機能の組み合わせに関する制約が適用される。

## 検証

### 上流の Standard モード全 7 例

[比較スクリプト](../benchmark/compare_standard_150.jl) は、上流の
`samples/Standard` の各入力を一時ディレクトリに複製し、C と Julia で
それぞれ入力の生成から最適化まで実行する。上流のチェックアウトに
シリアル版 `build/src/mVMC/vmc.out` を用意し、Julia のリポジトリで実行する。

```sh
julia -t1 --project=. benchmark/compare_standard_150.jl /path/to/mVMC Hubbard/square
julia -t1 --project=. benchmark/compare_standard_150.jl /path/to/mVMC
```

最初のコマンドは正方格子の Hubbard 模型だけを実行する。例の指定を省略すると
以下のすべてを比較する。実行ファイルの場所は `MVMC_150_BIN` で変更できる。

| 模型 | SR ステップ数 |
|---|---:|
| Hubbard 正方格子、三角格子 | 各 500 |
| 近藤鎖 | 300 |
| Heisenberg 鎖、正方格子 | 300、200 |
| かごめ格子 | 600 |
| Kitaev | 1,000 |

Linux x86-64、Julia 1.13.5、C 1.5.0 のシリアル版で、既定の更新方法を使い、
BLAS と OpenMP を各 1 スレッドにした。合計 3,400 ステップの `zvo_out`、
`zvo_var`、`zvo_SRinfo` と各例の `zqp_opt.dat` について、読み取った数値が
すべて一致した。数値ライブラリや並列度によって丸めとサンプル列は変わり得る。
検証時には最初に差が出た行を確認する。

### ブロック更新の SR 診断

C mVMC 1.5.0 を MPI、`PFAFFIAN_BLOCKED=ON`、`USE_GEMMT=ON` でビルドし、
Julia のワークスペースから[比較スクリプト](../benchmark/compare_blocked_150.jl)を実行する。
MPI.jl と同じ MPI 実装を使い、BLAS も揃える。

```sh
julia --project=. benchmark/compare_blocked_150.jl /path/to/blocked/vmc.out
```

再重み付けした Hubbard 鎖で対角前処理付き SR-CG を実行すると、C 版と Julia 版の
反復回数はともに幅 1 で 17 回、幅 2 で 16 回になった。実数 GeneralRBM の
幅 2 と、2 ランクの `NSplitSize=2` での幅 4 でも `sDiagMax` を含む診断値が一致した。
さらに実数 GeneralRBM の幅 2 で独立した 4 本の連鎖を使う
（`NSplitSize=1`、`NSRCG=1`）。このときも 4 ステップの反復回数と
更新量の診断値 `absRmax` を比較する。
スクリプトは `zvo_SRinfo.dat` の全数値を許容誤差なしで検査する。

Linux x86-64、Julia 1.13.5 で直列 6,947 ケース（幅 1・2・4・20・100）と
MPI 1,008 ケース（2・3・4・6 ランク、幅 2・4・20）を比較した。SR 診断を出力した
6,842 ファイルの計 34,921 行、282,937 個の数値がすべて一致した。
幅 1 の直列比較は、C 版で実行できる 1 電子更新が対象。
Julia の幅 1 での同時 2 電子更新は個別の単体テストで検査する。

別途、電荷・スピン・一般 RBM の 7 通りの組み合わせで、実数と複素数、
再重み付けの有無、MPI 2・3・4・6 ランク、幅 2・4・20 を組み合わせた。
`NSplitSize=1`、`NSRCG=1`、`NSROptCGMaxIter=512`、各 80 サンプルで
4 ステップの最適化を試みた。336 ケース中 243 件が完走し、93 件が
SR-CG の数値不安定性で停止した。C 版と Julia 版で完走・停止の別、
停止時の警告の反復回数、停止までに出力された分を含む計 1,050 行の
SR 診断値 9,450 個が一致した。

実数の 1 体・2 体 Green 関数の測定では、実数入力でも複素数用の関数を使う
C 版に合わせて積和の順序をそろえた。サンプリングと局所エネルギーでは
従来どおり実数用の順序を使う。直列比較では 1 体・2 体の出力がすべて一致した。

`NBodyG` の測定では右端の粒子数演算子を先に評価し、1 体・2 体に帰着する場合に
対応する Green 関数を使う。複素数で互いに重ならない `m` 個のホップには
条件に応じて `2m × 2m` の Pfaffian を使い、元の電子ラベル順による丸め差を避ける。

MPI で複数のジョブを同じプロセスで続けて実行すると、集団通信の加算順により
物理量や変分パラメータの末尾に差が出ることがある。MPICH 5.0.2 の 4 ランクでは、
ブロック幅 4・2・20 の実行順を逆にすると、差が出るのはどちらも最後の組だった。
幅ごとにプロセスを起動するか、検査環境で `MPIR_CVAR_COLL_SHM_LIMIT_PER_NODE` を
`131072` KiB にした場合は一致した。3・6 ランクの一括比較では `262144` KiB を
使った。Julia 版はこの設定を変更しない。

この MPI 設定での比較と直列比較を合わせた 7,955 ケースで、計 38,480 表の
有限値 8,375,432 個が一致した。さらにエネルギーとその二乗平均がともに 0 で
相対分散が未定義となる 495 箇所では、両実装が `NaN` を出力した。

#### ブロック更新での長いサンプル列の追試

通常のブロック更新では、逆行列の残差が大きい射影成分を再分解する。
特異行列に近い成分がある場合、この補正によって C 版と提案の採否が変わり得る。
例えば、幅 4 の Standard かごめ格子では 95 ステップ目に採否が分かれた。
同じ Slater 行列から 256 ビット精度で Pfaffian を計算し直すと、重み比は
0.868521586205798、判定用の乱数は 0.888705089688301 だった。
Julia 版は 0.868521586205443 で棄却し、C 版は 1.063340260288393 で採択した。

C 版の結果を追試する場合に限り、[比較スクリプト](../benchmark/compare_block_replay_150.jl)
から `MVMCOptimizers.with_c_block_replay` を使う。シリアル版の C mVMC 1.5.0 を
`PFAFFIAN_BLOCKED=ON`、`USE_GEMMT=ON` でビルドする。

```sh
export MVMC_150_BIN=/path/to/blocked/vmc.out
julia -t1 --project=. benchmark/compare_block_replay_150.jl /path/to/mVMC 4
```

この比較ではエネルギー、変分パラメータ、SR 診断値、再開用ファイルの全数値に
完全一致を要求する。128 サイトの Hubbard 鎖では、幅 1・2・4・20・100 について
各 5 ステップ、1 ステップあたり 300 サンプルの出力がすべて一致した。
Standard 7 例の追試では幅 2・4・20・100 の各 3,400 ステップ、
合計 112 表の全数値が一致した。

同じ C 実行ファイルを使って、[同梱の Expert 4 例](../benchmark/compare_expert_150.jl)
では通常のブロック更新と追試をそれぞれ検査できる。幅 2・4・20・100 の各 7,500
ステップで、再開用のパラメータ表も含めて各 622,950 個の数値が一致した。

```sh
julia -t1 --project=. benchmark/compare_expert_150.jl "$MVMC_150_BIN" 4
```

### 個別機能と参照値

`julia -t1 --project=. test/integration/runtests.jl` で
[1.5.0 の参照値](../test/integration/reference/mvmc150/README.md) と比較する。
`MVMC_150_BIN` を設定すると実数 GeneralRBM、BackFlow、グランドカノニカルの測定と最適化、N 体演算子、ガイド、射影成分の再計算、Power-Lanczos と更新経路 4〜6 の例で C 版も再実行する。
S=2 の安定化推定には `-DMVMC_GC_REFINEMENT=ON` でビルドし、`MVMC_150_REFINED_BIN` に実行ファイルを指定する。
従来のテストは 1.4.0 の参照値を維持している。
外部実行では上流の GrandCanonical の AntiParallel と FirstLanczos、BackFlow を加えた鎖、
Power-Lanczos 第2ステップの動作を確認した。
[性能比較](../benchmark/results/mvmc150.md) は Julia ネイティブの CPU 計算だけを対象とした。

GPU は Julia 1.13.5、CUDA.jl 6.4.2、GeForce RTX 3060 で検証した。
Hubbard・Heisenberg・Kondo の実数鎖で、C 版が採用した電子配置を
[参照データ](../test/gpu/reference/mvmc150/README.md)として再生した。
各配置で比較した局所エネルギーと Green 関数は合計 1,760 個で、
最大絶対差は `3.55e-15`。直接 SR を 1 回実行した後の 109 パラメータでは
最大絶対差が `6.48e-10` だった。GPU と C 版の乱数生成器と連鎖は異なる。
全 766 配置から選んだ移動と受理乱数の 95,952 通りで、GPU と Julia CPU 版の
採否と移動後の配置が一致した。C 版の配置を使って各鎖で直接 SR を 20 回
繰り返す[追加検査](../test/gpu/reference/mvmc150/verify_steps.jl)では、エネルギー
60 個の最大絶対差は `1.26e-11`、更新後の 2,180 パラメータでは `3.52e-9` だった。

[128 サイトの Hubbard 鎖](../test/gpu/reference/mvmc150/verify_large.jl)では
1 ステップあたり 300 配置、5 ステップの直接 SR を比較した。エネルギーの最大絶対差は
`2.10e-12`、更新後の 3,860 パラメータでは `1.59e-12` だった。
同一の最適化結果から 8 配置を測定したとき、エネルギーと Green 関数の
8,200 個の値の最大絶対差は `3.41e-13`、1,025 個の平均値では `1.07e-14` だった。

[採否判定の追試](../test/gpu/reference/mvmc150/verify_sampler.jl)では、C 版で
Metropolis 判定まで進んだ提案と判定用の乱数を記録し、GPU に与えた。
初期配置から 3 種類の小規模な鎖で 824 回、128 サイトの Hubbard 鎖で 39,680 回の
採否と各時点の全電子の配置が一致した。128 サイトでは即時更新と遅延更新の両方で
14,575 回を採択した。通常実行では C 版と GPU 版がそれぞれの乱数列を使う。

[上流の Standard 入力](../test/gpu/reference/mvmc150/verify_standard.jl)のうち
実数の 6 例では、最初の 1 ステップの判定 86,806 回がすべて一致し、27,805 回を
採択した。各例で C 版が保存した 1,000 配置を使い、直接 SR のエネルギー 6 個と
更新後の 812 パラメータを比較した。共通の最適化結果から各 8 配置を測定し、
PhysCal の 7,984 個の値と 998 個の平均値を比較した。複素数の一般軌道を使う
Kitaev の例では、GPU 実行が入力を拒否することを確認した。

同じ実数 6 例で[直接 SR を各 20 回](../test/gpu/reference/mvmc150/verify_standard_steps.jl)
繰り返し、毎回 C 版から新しい 1,000 配置を受け取った。変分パラメータは GPU で
更新した値を引き継いだ。エネルギー 120 個の最大絶対差は `4.83e-13`、
更新後の 16,240 パラメータの最大絶対差は `1.44e-11` だった。
同じスクリプトの `--full` では、最終ステップの結果を比較するため、
`NSROptItrSmp=1` にして上流の入力と同じステップ数で計算する。
計 240 万配置で、エネルギー 2,400 個の最大絶対差は `2.85e-11`、
更新後の 403,000 パラメータの最大絶対差は `1.27e-10` だった。

## 追加監査

リリースノートの機能追加、修正と移行時の注意を、対応する C 版の読み込み・実行・出力処理と比較した。
以下は初回移植後の再点検で確認した事項。上流の単体プログラムと Julia のライブラリ API の範囲を分けて示す。

| 対象 | 確認結果 |
|---|---|
| ModPara | C の `CheckWords` と同様にキーの大文字・小文字を区別しない。出力ディレクトリやファイル名の値は入力時の表記を保つ |
| 射影入力 | `NMPTrans` の整数表記、`NQPTrans` の大文字小文字と範囲、置換の全単射・符号を検査。反周期境界の一般軌道は 6 列で上三角を過不足なく指定する。インデックスの逆写像も確認。[テスト](../MVMCExpertModeParsers.jl/test/test_c150_reader_contracts.jl) |
| 相互作用入力 | CoulombIntra、CoulombInter、Hund、Exchange、PairHop もファイル欠落、件数、添字、列、非有限値を検査。PairHop は両方向に展開する |
| SR と再開 | `NSRCG` は 0・1・2。直接法の失敗時は全ランクに非ゼロの status を返す。再開ファイルは全レコードの妥当性を確認して最終レコードを適用 |
| バイナリ出力 | 両実行関数の `binary_output=true` で C の `-b` と同じ `zvo_varbin_007.dat` などを保存。先頭は C int のパラメータ数とレコード数、その後は実部・虚部を交互に並べた倍精度値。[実数・複素数の照合](../test/integration/binary_output.jl) |
| 混在精度の RBM | 軌道が実数でも、複素数の RBM があれば複素数演算を使う。GeneralRBM で最適化と物理量を比較 |
| 一般軌道の第1ステップ | 粒子数固定の `NLanczosMode=1` で対角項とスピン反転を含む Trans を使用可能。[テスト](../test/integration/fsz_lanczos.jl)。更新経路 0、局在スピンなし、スピン射影なし、再重み付けなし、OptTrans なし。MPI 分割時は測定を分担する。BackFlow でもこのモードは対角項と Trans に限定 |
| Lanczos サンプル診断 | `MVMC_LANCZOS_ORACLE_DUMP=1` で作業ディレクトリに `lanczos_oracle_<種別>.dat` を出力。種別は `nonfsz`、`fsz`、`bf`、`bf_fsz`。パスの直接指定も可能。未設定、空文字、`0` は無効。各ビンで上書きし、MPI 並列時は `.rank0000` 形式の接尾辞が付く。各行はサンプル番号、占有状態、第1ステップの `lslq` または第2ステップの `ls2power` と、ガイド使用時の重み・振幅比・下限適用フラグを含む |
| Lanczos の異常終了 | 第1ステップの重なり行列が特異な場合と、実数係数の判別式が負になる場合には計算を停止する |
| 一般軌道の MPI 分割 | `NSPGaussLeg=1` の並進射影で、直接法 SR と通常の物理量測定を分割できる。実数・複素数ともに 3 射影点を 1・2・4 ランクへ分配し、空の担当範囲を含むケースを検証。[テスト](../test/mpi/mpi_direct_sr_150.jl) |
| MPI | 直接法の独立連鎖で 2・4 ランクの最適化と物理量出力を比較。分割実行の対応範囲と計測条件は上記および性能記録を参照 |
| 上流固有の変更 | C のビルド・ABI、StdFace のビルド、配布用 tarball の変更は Julia 本体への移植対象に含めていない。別プログラムは該当する上流版を使用する |
| 未検証の範囲 | 非標準の射影・複数の相関因子と MPI の組み合わせ、全 RBM 種別、巨大な配置空間でのメモリ使用量 |
