# 入力ファイル

[English](../en/input_files.md)

Julia-mVMC は C-mVMC expert-mode の `.def` file を読み込みます。entry point は
`namelist.def` で、そこに書かれた path は `namelist.def` のある directory からの
相対 path として解決します。

この page では現在の v0.5.0 の対応状況をまとめます。C mVMC 1.5.0 への部分対応を
含みます。入力構文や keyword の詳細は C-mVMC manual の
[Input files for Expert mode](https://issp-center-dev.github.io/mVMC/docs/expert.html)
および [Input files for Standard mode](https://issp-center-dev.github.io/mVMC/docs/standard.html)
を参照してください。Julia-mVMC は expert-mode `.def` file を直接読み込みます。

## Standard モード

`julia --project=. tool/vmcdry.jl stan.in` で Julia が Expert 入力と `geometry.dat` を
作業ディレクトリに生成します。同名のファイルは上書きします。出力先を指定する場合は
`MVMCExpertModeParsers.generate_standard_inputs("stan.in"; output_dir="inputs")`
を使います。計算まで行う `tool/vmc.jl -s stan.in` は、`MVMC_150_DRY_BIN`、
PATH 上の `vmcdry.out`、Julia の順に入力生成を選びます。

`tool/vmcdry.jl` のバージョンは `-v` または `--version` で確認できます。
C 版の `vmcdry.out` と同様、計算前に修正が必要な設定でも定義を出力できます。
たとえば実パラメータと複素の移動積分を組み合わせた場合や、`2Sz` を固定して
スピンを変える `InterAll` を指定した場合は、ソルバーが読み込み時に拒否します。
Julia 関数は既定で出力前にこの組み合わせを検査します。
`check_hamiltonian=false` を渡すと単体の生成ツールと同じファイルを出力します。

Standard 入力ではキーワードや名前に二重引用符と空白が使えます。
例えば `model = "Fermion Hubbard"`、`lattice = Square Lattice` は正方格子の
Hubbard 模型を表します。`CParaFileHead` の空白も取り除くため、
`"My Params"` は `MyParams` になります。サイト数や反復回数は十進整数で
指定してください。StdFace と同じく整数欄では先頭の符号と数字だけを読み、
`L=4.75`、`L=4e2` はどちらも長さ 4 になります。Julia では行末の
`#` と `//` から始まるコメントも使えます。

StdFace が受理しても選択した模型と格子では使用しないキーワードを
Julia 版は警告で知らせます。たとえば正方格子の Wannier90 用カットオフ、
平面格子の `phase2`、かごめ格子の `J2''` が該当します。警告に示された項目は
削除しても出力が変わりません。未知の名前、併用できない設定、共通の結合定数と
方向別の結合定数の競合は引き続き入力エラーになります。

鎖、はしご、平面格子では、`gnuplot lattice.gp` でサイト番号と周期境界をまたぐ
結合を確認できます。Kondo 模型の番号は伝導電子のサイトを指します。
3 次元格子と Wannier90 では、格子ベクトルとサイト座標を XCrySDen 用の
`lattice.xsf` に出力します。

Julia では Hubbard 鎖の偶数電子数（`nelec` または `ncond`）、
`L` の約数の `Lsub`、第 3 近接までのホッピングと密度相互作用、
`U`、`mu`、`phase0`（度単位）、`ComplexType`（0 または 1）に対応します。
反周期境界の符号を使う場合は `NMPTrans` を負にします。

`OutputMode` の既定値は `correlation` です。`none` ならグリーン関数の定義を省略します。
`full`（別名 `all`、`raw`）では、異なる局在スピン間のホッピングを除くすべての
1 体演算子と、その順序付きの組を出力します。N サイトの Hubbard 模型では 2 体の
定義だけで 16 N⁴ 行になります。スピン反転を含む行列要素には一般軌道を使います。
反平行ペアリングでは C 版と同じく、1 体の測定で両方のスピン添字に消滅演算子の
スピンを使います。

複素ホッピングは実部と虚部をコンマで区切ります。たとえば `t = 1, 0.25` は
順方向のホッピングが `1 + 0.25im`、逆方向がその複素共役です。境界をまたぐたびに
その方向の位相因子が掛かります。軌道と並進の符号には反周期境界だけが影響します。
ハミルトニアンの係数が虚部を持つ場合は `ComplexType = 1` にします。

スピン 1/2 鎖は `model = "Spin"` と `2Sz` を指定し、`nelec` は省略します。
`J`、`J'`、`J''` で第 3 近接までの交換相互作用を指定します。近藤格子鎖は
`model = "Kondo"` として、`J` で局在スピンと伝導電子の結合を、`nelec` で
伝導電子数を指定します。`L + nelec` が偶数になるようにします。近藤格子で
`L = 1`、`nelec = 1` とすると、サイト 0 が局在スピン、サイト 1 が
伝導電子の 2 サイト系になります。いずれも
`Jx = Jy` と独立の `Jz` による XXZ 模型、縦磁場 `h` に対応します。

はしご格子（`ladder`）では脚の数を `W`、長さを `L` に指定します。幅方向は開境界です。
長さ方向に `phase0` と `Lsub` を指定し、各段の中で脚の順にサイトを数えます。
横木に `J0`、脚に沿った距離 1 と 2 の結合に `J1` と `J1'`、前後の対角線に
`J2` と `J2'` を使います。`t` と `V` も同じ添字を使います。C 版 1.5.0 と同様、
添字なしの `J`、`t`、`V` は使えません。このため、はしご格子の Standard モードでは
ゼロでないサイト内近藤結合を指定できません。

正方格子（`square`、`tetragonal`）と三角格子（`triangular`）では `W` と `L`
で大きさを指定します。座標とサイト番号は 0 から始まり、サイト番号は
`w + W*l` です。W 方向は `phase0`、L 方向は `phase1` で境界位相を度単位で
指定します。鎖と同じ 3 模型に対応し、近藤格子では先頭の `W*L` サイトが
局在スピン、後半が伝導電子です。

副格子は既定で格子全体です。`Wsub`、`Lsub` の片方だけを指定すると、もう一方は
1 になります。それぞれ `W`、`L` の約数にします。`abs(NMPTrans)` の上限は
`Wsub*Lsub` です。最近接ホッピングは一律に `t` で指定するか、方向別に `t0`
（W）、`t1`（L）、三角格子ではさらに `t2`（W − L）で指定します。`V` と
スピン模型の `J` も同様です。遠い結合にはプライムを付けます。

ハニカム格子（`honeycomb`）とかごめ格子（`kagome`）の `W` と `L` は単位胞の数です。
単位胞内のサイト数はそれぞれ 2 と 3 です。サイト番号は単位胞内、W 方向、L 方向の
順に進みます。たとえば `2 × 3` のハニカム格子には 12 スピンがあります。
`model = "SpinGC"`、`J0x = -1`、`J1y = -1`、`J2z = -1` で等方的な
Kitaev 模型を指定できます。ハニカム格子は第 3 近接、かごめ格子は第 2 近接まで
対応します。運動量射影では単位胞内の位置を保って並進します。

斜めの周期境界を使う場合は `W` と `L` を省略し、格子座標で 2 本のベクトル
`(a0W, a0L)` と `(a1W, a1L)` を指定します。たとえば `(2, 2)`、`(-2, 2)`
で単位胞数は 8 になります。境界位相はこの 2 方向に対応します。副格子のベクトルは
各成分の末尾に `sub` を付けて指定します。省略した成分は格子全体の値を引き継ぎます。
格子全体の各ベクトルが副格子ベクトルの整数結合で表せるようにします。
`abs(NMPTrans)` の上限は副格子の行列式の絶対値です。

平面格子でも `Height` と `Hsub` を指定できます。直方体の副格子で
`Wsub`、`Lsub`、`Hsub` のどれかを指定すると、未指定の長さは 1 になり、
`abs(NMPTrans)` の上限は `Wsub*Lsub*Hsub` です。副格子ベクトルには
3 軸の成分を使えます。

通常の平面格子、鎖、はしごには `Height=1` を使います。正方、三角、
ハニカム、かごめ格子で高さを増やすと、mVMC 1.5.0 は局所項を全セルに
配置し、結合を高さ 0 の面に繰り返し加算します。Julia 版はこの指定に
警告を出し、高さ 0 に結合の始点が存在しない斜めの周期境界は拒否します。
3 軸すべてに結合が必要な場合は 3 次元格子を選びます。

斜方格子（`orthorhombic`、`cubic`）、面心斜方格子（`fco`、`fcc`）、
パイロクロア格子（`pyrochlore`）では、単位胞数を `W`、`L`、`Height`、
副格子の大きさを `Wsub`、`Lsub`、`Hsub` で指定します。斜めの周期境界では
`a0W` から `a2H` までの 9 成分で 3 本のベクトルを指定します。第 3 方向の
境界位相は `phase2`、幾何情報の高さの尺度は `Hlength` です。

斜方格子では 3 軸方向、各面の対角線方向に加え、体対角線方向に共通の結合
（`t''`、`V''`、`J''`）を指定できます。面心斜方格子では基本並進ベクトルを使い、
第 2 近接まで対応します。パイロクロア格子は単位胞あたり 4 サイトです。
スピン模型の最近接結合は全方向共通の `J`、または方向別の `J0`、`J1`、`J2`、
`J0'`、`J1'`、`J2'` で指定し、`t` と `V` にも同じ添字を使います。

`lattice = Wannier90` では Hubbard 模型とスピン模型を扱えます。
格子ベクトル、軌道数、分率座標の軌道中心を記した `zvo_geom.dat` を、
出力先、Standard 入力ファイルのディレクトリの順に探します。
行列はすべてそのファイルと同じディレクトリから読み込みます。
`zvo_hr.dat`（ホッピング）、`zvo_ur.dat`（クーロン積分）、`zvo_jr.dat`（交換積分）
は省略すると該当する項がゼロになります。スピン模型で超交換相互作用を求めるには、
ホッピングの両端の軌道でゼロでないサイト内クーロン積分が必要です。
`wan2site.dat` には 0 始まりのサイト番号と単位胞、軌道の対応を出力します。

[Wannier90 の出力](https://wannier90.readthedocs.io/en/latest/user_guide/wannier90/files/)から
格子を作るには、リポジトリのルートで
`julia tool/wout2geom.jl seed.wout zvo_geom.dat` を実行します。
出力先を省くと標準出力に書き出します。格子の長さの単位は入力のままです。
逆格子ベクトルを使って最終状態の軌道中心を分率座標に変換し、単位胞外の位置も
保ちます。ホッピングや相互作用のファイルは別に用意します。
従来のシェルスクリプトと同じ 0 始まりの番号列が必要な場合は、
入力ファイル名の前に `--indexed` を指定します。mVMC 1.5.0 の入力には
既定の 3 列を使います。

相互作用の倍率は共通の `lambda`、個別の `lambda_U` と `lambda_J` で指定します。
絶対値の下限 `cutoff_t`、`cutoff_u`、`cutoff_j` の既定値は `1e-8` です。
距離の上限 `cutoff_length_t`、`cutoff_length_u`、`cutoff_length_j` の既定値は
格子ベクトルと同じ長さの単位で順に `-1`、`0.3`、`0.3` です。
0 以下を指定すると距離による制限を外せます。各積分の並進ベクトルの範囲は
既定では周期境界の各ベクトルの半分です。`cutoff_t_a0W` などで成分別に変更できます。

二重計数補正には、スピン和を取った密度行列 `zvo_dr.dat` を `zvo_hr.dat` と同じ
ブロック形式で用意します。ファイルにない並進ベクトルの密度行列はゼロです。
既定では `doublecounting = none` で補正しません。`hartree_u` はクーロン積分、
`hartree` は Hubbard 模型で交換積分も含めて対角項を補正し、
`full` はさらにホッピングを補正します。`alpha` は 0 から 1 の値で、既定値は 0.5 です。

補正時に出力される `initial.def` は ComplexUHF の初期密度行列です。
UHF 用に複製した入力リストに `Initial initial.def` を追加して使います。
VMC 最適化の再開パラメータの自動検出では、この形式を読み飛ばします。

ComplexUHF は `ModPara` の数値を浮動小数点数として読み、整数の設定では
小数部をゼロ方向に切り捨てます。例えば `Ne 1.9` は電子対 1 組、
`IterationMax 2e2` は反復上限 200 回を表します。定義ファイルのヘッダーの
件数やサイト番号には整数を指定します。

磁化を固定する場合は取り得る偶数を `2Sz` に指定します。Hubbard と Kondo では
既定値は 0 です。`HubbardGC`、`SpinGC`、`KondoGC` では `2Sz` を省略し、
粒子数を固定したままスピンの変化を許します。粒子数可変の計算は Expert の
`NGrandCanonical` で指定します。`2Sz` が 0 以外の場合と GC 模型では
`NSPGaussLeg`、`NSPStot` を省略します。`OrbitalParallel` が加わり、軌道は既定で
複素数になります。平行スピン軌道のパラメータは `OrbitalParallel` では上向きと
下向きが交互、代替の `OrbitalGeneral` ではスピン別の順序です。

スピン反転を計算するときは GC 模型または `2Sz = -1` を使います。横磁場の
x、y 成分はそれぞれ `Gamma`、`Gamma_y` です。伝導電子では各成分を 2 で
割った値の絶対値が `1e-12` 未満なら、その成分を除いてから移動積分を合成します。
局在スピンでは合成後の複素数の絶対値に同じしきい値を適用します。
近藤格子でも伝導電子と局在スピンで判定が異なります。

スピン模型の交換相互作用と
近藤模型のサイト内結合には `Jx`、`Jy`、`Jz` と非対角成分 `Jxy`、`Jyx`、
`Jxz`、`Jzx`、`Jyz`、`Jzy` を指定できます。省略した成分は 0 です。
結合の方向とプライムは `J0x`、`J1'yz` のように成分名の前に置きます。
等方的な `J` とは併用できません。スピン反転を伴う `InterAll` には磁化を
固定しない設定が必要です。係数に虚部がある場合は `ComplexType = 1` にします。

以下は Hubbard 鎖の例です。

```text
model = "Hubbard"
lattice = "chain"
L = 6
Lsub = 2
nelec = 6
t = 1
U = 4
```

## Core files

Expert モードの `modpara.def` で、`Nsite`、`NSROptItrStep`、`RndSeed`
など従来の整数項目に浮動小数点数を指定すると、小数部分をゼロ方向に
切り捨てます。例えば `Nsite 6.75` は 6 サイトを指定します。意図しない
切り捨てを避けるため、整数での指定を推奨します。Julia 版は非有限値と、
切り捨て後に符号付き 32 ビット整数の範囲を超える値を受け付けません。

`NVMCInterval` と `NVMCSample` には正の整数値が必要です。`NLanczosStep`、
`NLanczosEstimatorMode`、`NLanczosSupportMode` も整数値を指定します。
`NMPTrans` は十進整数で記述し、行末に別の項目を追加しないでください。

| File / keyword | Purpose | Status |
|----------------|---------|--------|
| `namelist.def` | 他の入力 file の一覧 | Supported |
| `modpara.def` (`ModPara`) | system size, sampling, SR setting, RNG seed | Supported |
| `locspn.def` (`LocSpin`) | local-spin site flags | Supported |
| `trans.def` (`Trans`) | hopping / transfer terms | Supported |
| `coulombintra.def` (`CoulombIntra`) | on-site Coulomb interaction | Supported |
| `coulombinter.def` (`CoulombInter`) | inter-site Coulomb interaction | Supported |
| `hund.def` (`Hund`) | Hund coupling | Supported |
| `exchange.def` (`Exchange`) | spin exchange | Supported |
| `interall.def` (`InterAll`) | 一般の 4 フェルミオン相互作用 | スピンの制限は下記参照 |
| `pairhop.def` / `pairhopp.def` (`PairHop`) | pair hopping | non-FSZ / FSZ path で supported |
| `nbodyg.def` (`NBodyG`) | N 体相関関数の測定 | supported。C 1.5 と同じ組み合わせ制限あり |
| `nbodyinterall.def` (`NBodyInterAll`) | N 体相互作用 | 複素変分パラメータと `NLanczosMode = 0` で supported |
| `anomalousterm.def` (`AnomalousTerm`) | 対生成・対消滅のハミルトニアン項 | グランドカノニカルで supported |
| `anomalousg.def` (`AnomalousG`) | 異常相関関数の測定 | グランドカノニカルの測定で supported |
| `rangebf.def` (`BFRange`) と `bf.def` (`BF`) | BackFlow の range と parameter group | CPU・粒子数固定で supported |
| `lstrans.def` (`LsTrans`) と `lsinterall.def` (`LsInterAll`) | 独立 Lanczos 演算子 | 安定化第1ステップで supported |
| `Lattice` + `Twist` | twist 演算子と境界位相 | CPU で supported |

VMC の実行には、遍歴電子のみの系でも `ModPara` と `LocSpin` が必要です。
`locspn.def` の 2 行目にはラベルと局在スピン数を書きます。
5 行のヘッダーに続けて、サイト 0 から `Nsite - 1` までを順不同で 1 回ずつ
指定してください。2 列目は局在スピンなら 1、遍歴電子のサイトなら 0 です。
合計をヘッダーの局在スピン数に合わせ、表中に空行やコメントだけの行を
入れないでください。全電子が局在する場合は `NExUpdatePath=2` を指定します。
経路 0 は全サイトのフラグが 0 のときに使えます。

`NBodyG`、`NBodyInterAll`、`AnomalousTerm`、`AnomalousG` では、
5 行のヘッダーに続く空行と、空白を除いた先頭が `#` の行を件数に含めません。
データ行の末尾にはコメントを書けません。件数が 0 でも `AnomalousTerm` と
`AnomalousG` は `NGrandCanonical = 1` が必要で、`AnomalousG` にはさらに
`NVMCCalMode = 1` が必要です。

`2Sz` を固定すると、`InterAll` と `LsInterAll` の各行で生成・消滅演算子の各組が
それぞれスピンを保存する必要があります。2 組のスピン変化が打ち消し合う場合も同じです。
スピン反転には一般軌道と `2Sz = -1` を使います。グランドカノニカル計算で
反平行ペアリングを使う場合は、相互作用全体のスピン変化を検査します。

## Variational-parameter / projection files

| File / keyword | Purpose | Status |
|----------------|---------|--------|
| `gutzwilleridx.def` (`Gutzwiller`) | Gutzwiller correlator indexing | Supported |
| `jastrowidx.def` (`Jastrow`) | Jastrow correlator indexing | Supported |
| `spinjastrowidx.def` (`SpinJastrow`) | spin density の Jastrow 因子 | 実数パラメータで supported |
| `dh2.def`, `dh4.def` (`DH2`, `DH4`) | doublon-holon projection slices | Supported |
| `orbitalidx.def` (`Orbital`) | Slater orbital indexing | Supported |
| `orbitalidxgen.def` (`OrbitalGeneral`) | FSZ/generalized orbital indexing | Supported |
| `orbitalidxpara.def` (`OrbitalParallel`) | parallel-orbital block | Supported |
| `OrbitalAntiParallel` | グランドカノニカルの反平行ペアリング | Supported |
| `qptransidx.def` (`TransSym`) | quantum-number projection symmetry | Supported |
| `opttrans.def` (`OptTrans`) | OptTrans mapping and weights | 直接法 SR・通常測定・スピン保存系の Lanczos で MPI 分割も可能。 |
| `updateweight.def` (`InUpdateWeight`) | `NExUpdatePath = 2` 更新の相対重み | Supported |
| `initial.def` | initial variational parameters, RBM triples | 存在すれば auto-detect |
| `ChargeRBM_*`, `SpinRBM_*`, `GeneralRBM_*` | RBM layer と結合 | CPU で supported。実数 RBM も supported |
| `InChargeRBM_*`, `InSpinRBM_*`, `InGeneralRBM_*` | RBM parameter overlay | Supported |

`namelist.def` に列挙した定義ファイルはすべて必要です。一般軌道や更新経路 4〜6 を
使う場合は RBM の指定を外します。対応表が空でもファイルを指定すると
RBM の制限が適用されます。

RBM の対応表の大きさは `Nsite` と隠れユニット数 `NneuronCharge`、
`NneuronSpin`、`NneuronGeneral` で決まります。可視ユニットは電荷型とスピン型で
各サイトに 1 個、一般型では各サイトの各スピンに 1 個です。`PhysLayer` には全可視ユニット、
`HiddenLayer` には全隠れユニット、`PhysHidden` には両者の全組み合わせを書きます。
続けて、宣言したパラメーター数だけ `番号 フラグ` の組を書きます。
フラグは記載順で割り当て、空白と改行を同じ区切りとして扱います。

`Gutzwiller`、`Jastrow`、`SpinJastrow`、`DH2`、`DH4` では、対応表の後に
`番号 フラグ` の組を書きます。フラグはファイル中の順に適用され、0 で固定、
1 で最適化します。空白と改行は同じ区切りとして扱います。各クラスに対して
`DH2` では 6 組、`DH4` では 10 組、ほかの 3 種類では 1 組が必要です。

`Orbital` と `OrbitalAntiParallel` は同じ反平行スピンの軌道定義です。
どちらか一方を指定し、平行スピンも扱う場合は `OrbitalParallel` を追加します。
`namelist.def` での記載順によらず、反平行ブロックの後に平行ブロックを割り当てます。
`OrbitalGeneral` は単独で使います。

軌道の最適化フラグは通常、`番号 フラグ` の組をファイル中の順に割り当てます。
番号も 0 から順に書くと、番号と実際に更新されるパラメーターが一致します。
反周期境界の `OrbitalGeneral` とグランドカノニカルの反平行ペアリングでは、
1 行に 1 組ずつ、番号の重複や欠落がないように書きます。この場合は番号で割り当てます。

`NGrandCanonical 1` では `NSPGaussLeg` と `NSPStot` に十進整数を指定します。
反平行ペアリングでは、後の行で上書きする場合も `2Sz` の各行に整数を 1 個指定します。
周期境界では軌道定義の第 4 列は省略でき、値は計算に使いません。
指定する場合は符号付き 32 ビット整数の範囲に収めてください。
反周期境界では第 4 列が必須で、指定できるのは `1` と `-1` です。

## Measurement files

| File / keyword | Output | Status |
|----------------|--------|--------|
| `greenone.def` (`OneBodyG`) | `zvo_cisajs_*.dat` | Supported |
| `greentwo.def` (`TwoBodyG`) | `zvo_cisajscktalt_*.dat` | Supported |
| `greentwoex.def` (`TwoBodyGEx`) | `zvo_cisajscktaltex_*.dat` | verified PhysCal path で supported |

## `In*.def` overlay

`In*.def` file は `initial.def` 適用後に parameter value を上書きします。これは C の
`InitParameter -> ReadInitParameter -> ReadInputParameters` の順序に対応します。
`initial.def` と overlay が同じ parameter を持つ場合、overlay が優先されます。

対応 overlay には `InGutzwiller.def`, `InJastrow.def`, `InDH2.def`,
`InDH4.def`, `InOrbital*.def`, `InOptTrans.def`, RBM layer overlay が含まれます。

本文には `番号 実部 虚部` の組を書き、0 始まりの番号で更新先を指定します。
1 組を複数行に分けたり、複数組を 1 行に並べたりできます。同じ軌道を複数のファイルで
指定すると、`namelist.def` の記載順によらず、次の順で後から適用した値が残ります。

1. `InOrbital`
2. `InOrbitalAntiParallel`
3. `InOrbitalParallel`
4. `InOrbitalGeneral`

`InOrbitalParallel` は両スピンの平行軌道を、`InOrbitalGeneral` は反平行・平行の
両ブロックを含む軌道全体を指定します。

## SpinJastrow と Twist

CPU 版では実数の `SpinJastrow` と初期値指定の `InSpinJastrow` を使用できます。
ツイスト演算子の期待値を測るには `Lattice` と `Twist` を指定します。

## RNG seed rule

`modpara.def` の `RndSeed` は C-parity rule に従います。

| Value | Meaning |
|-------|---------|
| missing | C default `11272` |
| `0` | seed `0` |
| negative | time-derived seed |
| positive | その seed value |

MPI では C-compatible な per-group offset も適用します。
