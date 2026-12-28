# 概要

[English](../en/index.md)

Julia-mVMC は、多変数変分モンテカルロソルバ mVMC の Julia 実装です。
C-mVMC の expert-mode `.def` 入力を読み込み、C reference 実装との再現性を
重視しています。

この v0.5.0 manual は、現在の release で公開・検証済みの範囲を説明します。
現在の release は C mVMC 1.5.0 への部分対応を目標としています。
C-mVMC の全機能を置き換えるものではありません。未対応の組合せは明示し、
静かに非互換な結果を出すのではなく、早い段階で error にする方針です。
1.5.0 の詳細な差分は
[C mVMC 1.5.0 への追従状況](https://github.com/tmisawa/Julia-mVMC/blob/main/docs/mvmc-1.5.0.md) にまとめています。

## 現在 (v0.5.0) の状態

| Component | Status | Notes |
|-----------|--------|-------|
| `VMCParaOpt` | 検証済み | first-10-step C-reference gate、C ctest-equivalent gate、serial / MPI `NSRCG = 1` first-step tolerance gate で確認済み。 |
| `VMCPhysCal` | 対応範囲は検証済み | one-body、direct two-body、factored/product two-body Green functions を対応 fixture で C reference と比較済み。 |
| Full Lanczos PhysCal | 対応範囲は検証済み | sz-conserved `NSplitSize = 1` の gate で `NLanczosMode = 1/2` output を C reference と比較済み。スピン保存系の Lanczos は `NSplitSize > 1` と複数 OptTrans sector の分割にも対応。一般軌道は第1ステップのみ。 |
| Power-Lanczos | 対応範囲は検証済み | 第1ステップの安定化推定、第2ステップ (`NLanczosStep = 2`)、support 監査、ガイド付きサンプリング、射影成分の自動修復、`LsTrans` / `LsInterAll`。 |
| グランドカノニカル VMC | CPU で対応 | 測定、直接法 SR、第1ステップの安定化 Power-Lanczos。反平行・一般ペアリング、運動量・スピン射影、異常項、`AnomalousG`。 |
| BackFlow | CPU で対応（粒子数固定） | 実数・複素パラメータ、FSZ、運動量射影・反周期境界、測定、直接法 SR、第1ステップ Power-Lanczos、`PairHop` / `Exchange` / `InterAll`、N 体項。 |
| N 体演算子 | CPU で対応 | `NBodyG` 測定と `NBodyInterAll` 相互作用。C 1.5 と同じ組み合わせ制限あり。 |
| 実数 RBM、`InUpdateWeight`、`OutputDir` | CPU で対応 | 実数 RBM 因子、`NExUpdatePath = 2` の重み付き更新、出力ディレクトリ指定。 |
| MPI parallelization | 部分検証 / smoke-tested | direct-SR split、standard-projection split、複数 OptTrans sector、SR-CG `NSplitSize = 1`、rank0 output、PhysCal split を targeted smoke gate で確認。 |
| Standard モード | 部分対応 | Hubbard、スピン、近藤模型の入力を Julia で生成できる。対応格子は[入力ファイル](input_files.md)を参照。 |
| Shared-memory threading | experimental opt-in | conservative な inner-loop opt-in のみ。C parity のため sample-level Markov-chain threading は無効。 |
| [GPU](gpu.md) | 実験的 | 実数・Sz 保存系の直接 SR と PhysCal を C 1.5.0 の固定配置で検証。グランドカノニカル、BackFlow、Lanczos、N 体項は CPU で実行。 |

## 波動関数の規約

Julia-mVMC は C-mVMC と同じ高レベルの変分波動関数を使います。

```math
|\Psi\rangle = \mathcal{P} |\Phi\rangle,
```

ここで ``|\Phi\rangle`` は Slater または generalized orbital の reference
state、``\mathcal{P}`` は Gutzwiller、Jastrow、doublon-holon、
quantum-number projection などの projection / correlation factor です。

sampling される変分エネルギーは次の形です。

```math
E = \frac{\langle \Psi | H | \Psi \rangle}
         {\langle \Psi | \Psi \rangle}.
```

現在の release の実装目標は、新しい stochastic semantics を入れることではなく、
検証済み path で C reference と文書化された浮動小数点 tolerance 内で一致する
ことです。

## Manual の構成

- [インストール](installation.md): native 依存と clone-based setup。
- [チュートリアル](tutorial.md): bundled Heisenberg-chain optimization の実行。
- [入力ファイル](input_files.md): 対応 expert-mode `.def` file。
- [最適化](optimization.md): `VMCParaOpt` の使い方と MPI scope。
- [物理量計算](physics_calc.md): `VMCPhysCal` Green / Lanczos output。
- [出力ファイル](output_files.md): 主な `zvo_*` / `zqp_*` file。
- [互換性](compatibility.md): C-reference tests と未対応機能。
