# MPI ジョブ用の Julia システムイメージ

パッケージの通常の事前コンパイルに加え、短いジョブの起動時間を抑えたい場合に使う。
インストール済みの Julia-mVMC ワークスペースを対象とする。
MPI ランチャーの外でリポジトリのルートから実行する。

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'
julia --project=benchmark/sysimage -e 'using Pkg; Pkg.instantiate()'
JULIA_IMAGE_THREADS=5 julia --project=benchmark/sysimage benchmark/sysimage/build.jl /tmp/mvmc.so
```

ビルドは、同梱の 6 サイト Hubbard 鎖入力を一時作業ディレクトリに複製し、
MPI の単一プロセスで最適化と物理量測定を実行してコンパイル対象を収集する。
MPI ランチャーが標準出力や標準エラーにパイプを使う場合に備え、パイプへの出力と
SR 診断値の書式変換も [事前コンパイル対象](launcher.jl) に含める。
Julia 1.11 ではトレースに含まれる `Printf` の文字型引数をそのまま読み戻せない場合がある。
そのため、エネルギー・Green 関数・SR 診断などの書式から型を組み立て、
[出力用メソッド](io_111.jl) をイメージ生成時にコンパイルする。
この処理は Julia 1.11 で自動的に有効になる。
イメージはビルドしたマシンの CPU 命令に合わせる。異なる CPU、Julia、
MPI の構成で再利用する場合や、ソース・依存関係を更新した場合は作り直す。
実行時は同じ Julia のバージョンと MPI ライブラリを使い、イメージを全ランクから読める場所に置く。

```sh
mpiexec -n 4 julia -t1 --startup-file=no --project=. -J/tmp/mvmc.so tool/vmc.jl -e namelist.def
```

比較用の [L=128 ベンチマーク](../cpu_l128/compare_mpi.py) は
`--cli --sysimage /tmp/mvmc.so` で起動から終了までを計測する。
`--cli` のみなら通常のパッケージキャッシュを使う。

## 複素数、一般軌道、BackFlow、グランドカノニカル、Power-Lanczos を使う場合

`--extended` を指定すると、通常の実数 Hubbard 鎖に加え、これらの入力例も
同じ MPI セッションで実行し、コンパイルしたメソッドをイメージに含める。
実数 Hubbard 鎖だけを実行する場合は省略できる。

```sh
JULIA_IMAGE_THREADS=5 julia --project=benchmark/sysimage benchmark/sysimage/build.jl \
    --extended --strip-metadata --filter-stdlibs /tmp/mvmc-extended.so
mpiexec -n 2 julia -t1 --startup-file=no --project=. -J/tmp/mvmc-extended.so \
    tool/vmc.jl -e namelist.def initial.def
```

[追加の入力例](extended.jl) は複素数と一般軌道の Hubbard 鎖、
グランドカノニカルの S1 と APBC_chain、実数 BackFlow の最適化と物理量測定、
および実数 Hubbard 鎖の Power-Lanczos 第2ステップを含む。
一般軌道の Hubbard 鎖と実数 BackFlow の物理量測定では第1ステップを使用する。
ここに含まれない型や計算経路では実行時に追加コンパイルが発生しうる。
確認するには Julia の引数に `--trace-compile=stderr` を付ける。

## 短いジョブ向けに起動時間を減らす

起動時間が無視できない場合は、別のファイルに `--strip-metadata` 付きでビルドできる。

```sh
JULIA_IMAGE_THREADS=5 julia --project=benchmark/sysimage benchmark/sysimage/build.jl --strip-metadata /tmp/mvmc-small.so
mpiexec -n 8 julia -t1 --startup-file=no --project=. -J/tmp/mvmc-small.so tool/vmc.jl -e namelist.def zqp_opt.dat
```

このオプションは Julia のシステムイメージから docstring とソース位置情報を省く。
スタックトレースで行番号を追いにくくなるため、開発や不具合調査には通常版を使う。
追加の入力に応じた実行時コンパイルは有効なままになる。

単一ノード（Ryzen 9 9955HX、Julia 1.13.4、MPICH 5、1 ランク 1 スレッド）で、
イメージは 455 MiB から 364 MiB に縮小した。L=128、合計 320 サンプルの
物理量測定 1 回を通常版と交互に起動した例を示す。各版で予熱 1 回を除く 8 回の中央値で、
`mpiexec` の起動から終了までを含む。ビルド時間は含めていない。

| MPI ランク数 | 通常版 (秒) | `--strip-metadata` (秒) |
|---:|---:|---:|
| 4 | 0.491 | 0.479 |
| 8 | 0.460 | 0.430 |
| 16 | 0.639 | 0.588 |

この例ではランク数を増やすと起動コストが増え、16 ランクの所要時間が 8 ランクを上回った。
実行環境で両方のイメージを比較するには、上記ベンチマークの `--sysimage` にそれぞれのパスを渡す。

## 標準ライブラリの読み込みを絞る

`--filter-stdlibs` は Julia の既定イメージを引き継がずにビルドする。
PackageCompiler に依存関係を一括ロードさせず、MPI と MVMCOptimizers から
実際に読み込まれるモジュールを含める。`--strip-metadata` と独立に指定できる。

```sh
julia --project=benchmark/sysimage benchmark/sysimage/runtests.jl
JULIA_IMAGE_THREADS=6 julia --project=benchmark/sysimage benchmark/sysimage/build.jl \
    --strip-metadata --filter-stdlibs /tmp/mvmc-filtered.so
mpiexec -n 8 julia -t1 --startup-file=no --project=. -J/tmp/mvmc-filtered.so tool/vmc.jl -e namelist.def zqp_opt.dat
```

上記の単一ノードで PackageCompiler 2.4.5 を使用した。両方に `--strip-metadata` を指定し、
`--filter-stdlibs` を加えると 364 MiB から 307 MiB に縮小した。
MPICH の `-bind-to core` でランクを固定し、2 つの版を試行ごとに順番を入れ替えて実行した。
起動の比較には `using MPI, MVMCOptimizers`、`MPI.Init()`、`MPI.Barrier(MPI.COMM_WORLD)`、
`MPI.Finalize()` のみを実行するスクリプトを使った。
測定込みの列は L=128、全ランク合計 320 サンプルの物理量測定 1 回。
起動から終了までの中央値を秒で示す。各版で予熱 1 回を除き、起動のみは 17 回、測定込みは 9 回。

| ランク数 | 起動のみ | 起動のみ・絞り込みあり | 測定込み | 測定込み・絞り込みあり |
|---:|---:|---:|---:|---:|
| 1 | 0.145 | 0.134 | 1.072 | 1.064 |
| 4 | 0.217 | 0.198 | 0.647 | 0.624 |
| 8 | 0.242 | 0.233 | 0.500 | 0.438 |
| 16 | 0.383 | 0.342 | 0.601 | 0.554 |

全試行でエネルギーと 1 体・2 体 Green 関数のファイルが両版で一致した。
実行時間はホスト負荷やランク配置でも変動する。別の入力や追加モジュールを使うと
起動後に必要なコンパイルが増える場合があるため、実際のジョブで比較すること。

## 連続測定と単発測定の比較

`compare_mpi.py` の `--measurements` で 1 回の起動あたりの物理量測定回数
（`NDataQtySmp`、既定値 1）を設定できる。
以下では `C_BIN` と `RUST_BIN` を MPI 対応の各実行ファイル、`INPUTS` を
mvmc-rs の `benchmark/cpu_scaling_l128/inputs` に設定する。

```sh
for count in 1 4; do
    python3 benchmark/cpu_l128/compare_mpi.py "$C_BIN" "$RUST_BIN" "$INPUTS" \
        --ranks 8 --cli --sysimage /tmp/mvmc-small.so --measurements "$count" --reps 5
done
```

物理量測定の所要時間は全測定の合計で、各回のサンプル数は全ランク合計 320。
4 回なら合計 1,280 サンプルを生成し、4 組すべてのエネルギーと 1 体・2 体 Green 関数を
C 版と照合する。各回は同じジョブ内で進むため、初期状態から独立に 4 回起動する場合とは
乱数列が異なる。最適化のステップ数は `--steps` で個別に設定する。
