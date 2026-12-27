# 物理量計算

[English](../en/physics_calc.md)

`VMCPhysCal` (`NVMCCalMode = 1`) は現在の release の対応 path で C reference と
検証済みです。file-based workflow では `run_phys_cal_from_namelist` を使います。

## Green functions

| Input | Output | Status |
|-------|--------|--------|
| `greenone.def` (`OneBodyG`) | `zvo_cisajs_*.dat` | C-referenced |
| `greentwo.def` (`TwoBodyG`) | `zvo_cisajscktalt_*.dat` | C-referenced |
| `greentwoex.def` (`TwoBodyGEx`) | `zvo_cisajscktaltex_*.dat` | 対応 real / complex / Kondo / DH / FSZ fixture で C-referenced |

factored/product two-body quantity は C と同じ weighted-average convention に従います。

```math
G_{\mathrm{ex}} =
\frac{\sum_q w_q\,G^{(1)}_q\,\overline{G^{(2)}_q}}
     {\sum_q w_q}.
```

## Full Lanczos PhysCal

`NLanczosMode = 1/2` output は sz-conserved PhysCal run で support されています。
厳密な C-reference gate は `NSplitSize = 1` で次を比較します。

- `zvo_ls_out_001.dat`;
- `zvo_ls_qqqq_001.dat`;
- `zvo_ls_cisajs_001.dat`;
- `zvo_ls_cisajscktalt_001.dat`;
- `TwoBodyGEx` がある場合の `zvo_ls_cisajscktaltex_001.dat`。

スピン保存系の Lanczos は `NSplitSize > 1` と複数 OptTrans sector の分割にも
対応します。`OrbitalGeneral` / FSZ では Lanczos は第1ステップのエネルギー測定
のみ (`NLanczosMode = 1`, `NLanczosStep = 1`) で、対角項と Transfer の
ハミルトニアンを使います。OptTrans、Twist、再重み付け、スピン射影との併用は
できません。

### 実数波動関数での第1ステップ

通常のスピン保存系では、1 電子または 2 電子を動かした配置で
ハミルトニアンを評価し、各項の計算後に測定時の Pfaffian と逆行列を復元します。
射影成分がゼロまたは特異点に近い場合は、遷移先の重なりを直接足し合わせます。

`DLanczosGuideEps > 0` のときは、総重みが機械イプシロンより小さくても
有効なサンプルがあり得ます。エネルギーと Green 関数を全ランク共通の
総重みで正規化します。`zvo_nzguide_001.dat` の重みの合計と数値的な理由で
除外した件数、サポート判定を確認してから結果を使ってください。

Linux の glibc 環境では、通常の実数計算の出力に C mVMC 1.5.0 と同じ
演算順序を使います。判別式の 3 乗も対象です。二つの Krylov ベクトルが
ほぼ線形従属だと、モーメントの最下位ビットの違いが分散と係数の数桁に
影響する場合があります。環境による差を調べる際は、まず
`zvo_ls_qqqq_001.dat` を比較してください。ほかの演算経路では、
正の判別式で有効桁の半分以上を失う場合に、中心化した式を使います。

## サンプルの状態検査

`MVMC_LANCZOS2_STATE_CHECK=1` を指定すると、各ワーカーで 2 段目の
べき乗計算の前後に電子配置、射影カウント、Pfaffian、逆行列を照合します。

BackFlow または FSZ を使う 1 段目の測定では
`MVMC_BF_LANCZOS_STATE_CHECK=1` を指定します。べき乗計算後に占有配置、
射影カウント、占有粒子の対行列を復元して照合します。サンプリングを行う
ランクでは保持している粒子ラベルや、BackFlow の差分更新用に保存した逆行列と
Pfaffian も検査します。検査で BackFlow の行を再計算した分はプロファイルに
含まれます。

どちらも状態に変化があれば計算を停止します。環境変数を未設定、空文字列、
または `0` にすると、該当する検査を無効にできます。

## 2 段目の Lanczos 診断

通常の `NLanczosStep 2` では、C テスト版と同じく空文字列と `0` 以外の値で
次の検査を有効にできます。

- `MVMC_LANCZOS2_TEST_NONFINITE_SAMPLE=1` はランク 0 の最初のサンプルで
  3 乗の局所値に非有限値を入れます。該当ビンの出力前に全ランクで停止します。
- `MVMC_LANCZOS2_TEST_CALHCA_GUARD_AUDIT=1` は複数の射影成分を持つ
  単一ランクの計算に使います。2 回の移動が 1 回に縮約される場合も含め、
  射影後の重なりが非ゼロの移動を数えます。このうち個別成分がゼロになる
  ケースが 1 件以上必要です。Julia 版は節を含む中間配置でべき乗を直接評価します。
- `MVMC_LANCZOS2_HEISENBERG_AUDIT=1` は交換相互作用のある純スピン系を
  単一ランクで計算する場合に使います。3 回の交換までの経路を展開し、
  局所値をキャッシュを使った計算と照合します。2 体、4 体、6 体の経路数を
  出力し、重なりがゼロになる中間配置があることを確認します。

## 1 段目のサンプルの除外

FSZ と BackFlow では、候補の再構築に失敗したサンプルと Lanczos の局所
ベクトルに非有限値を含むサンプルを、モーメントと Green 関数の両方から
除外します。各ビンで親コミュニケータ全体の検査数と除外数を集計します。
除外率がちょうど 1% の場合は警告します。1% を超えた場合と検査数が
ゼロの場合はビンの平均値を出力する前に停止します。サンプル診断を有効に
している場合、各ランクで除外されなかった行はファイルに残ります。

Lanczos のサポート判定では、重みがゼロのサンプルを無視します。重みが負または
非有限の場合や、採用する行の重み付きモーメントに非有限値がある場合は、
平均を取る前に全ランクが停止します。診断ファイルにはその行の直前まで残ります。
各行の値が有限でも、ブロック和、有効サンプル数、標準誤差の計算が
オーバーフローすると、サポート判定のファイルに `result=invalid` と記録します。
厳格モードでは停止し、実験モードでは警告とともに診断用の出力であることを示します。

次の環境変数は C 版 1.5.0 のテスト用です。本計算では解除してください。

- `MVMC_LANCZOS_TEST_NONFINITE_SAMPLE` は各ビンのサンプル番号を指定します。
  `MVMC_LANCZOS_TEST_NONFINITE_PARENT_RANK` で対象を親コミュニケータ内の
  1 ランクに限定できます。番号はともに 0 始まりです。指定したサンプルを
  担当していないランクでは除外しません。
- `MVMC_LANCZOS_TEST_REBUILD_FAILURES` は全ビンを通じてプロセスごとに
  先頭から指定回数、外側のホップで再構築する候補を失敗させます。Julia が
  占有配置からべき乗を直接評価する場合も、再構築の判定は C 版に合わせます。
- `MVMC_LANCZOS_TEST_PROJECTION_BRANCH_AUDIT=1` は、小さな Pfaffian 比が
  射影によって `1e-12` を超える場合に、その寄与を照合します。

## MPI PhysCal

スピン保存系と一般軌道の通常測定、スピン保存系の Lanczos では複数の OptTrans を
含む射影成分も分割できる。一般軌道の第 1 ステップの Lanczos では、各グループが
同じ連鎖のサンプルを分担して測定する。MPI smoke gate は rank0 Green output、reduce-to-root path、
同じ chain count での `NSplitSize = 1` と `NSplitSize = 2` の self-consistency を確認します。

## 制限

次の組み合わせには対応していません。

- 一般軌道の Lanczos における第2ステップ以降。
- 一般軌道の Lanczos とスピン射影、OptTrans、Twist、再重み付け、
  `PairHop` / `Exchange` / `InterAll` / N 体ハミルトニアン項の併用。

未対応の組合せは、静かに output を出すのではなく error になります。
