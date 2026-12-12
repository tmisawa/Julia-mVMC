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
イメージはビルドしたマシンの CPU 命令に合わせる。異なる CPU、Julia、
MPI の構成で再利用する場合や、ソース・依存関係を更新した場合は作り直す。
実行時は同じ Julia のバージョンと MPI ライブラリを使い、イメージを全ランクから読める場所に置く。

```sh
mpiexec -n 4 julia -t1 --startup-file=no --project=. -J/tmp/mvmc.so tool/vmc.jl -e namelist.def
```

比較用の [L=128 ベンチマーク](../cpu_l128/compare_mpi.py) は
`--cli --sysimage /tmp/mvmc.so` で起動から終了までを計測する。
`--cli` のみなら通常のパッケージキャッシュを使う。
