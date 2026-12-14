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
| `zvo_CalcTimer.dat` | optional C-compatible timer output |

main energy row は次の列を持ちます。

```text
real(<H>) imag(<H>) <H^2> variance <Sz> <Sz^2>
```

variance は cancellation を含む式で計算されます。

```math
\mathrm{variance} =
\frac{\langle H^2\rangle - \langle H\rangle^2}
     {\langle H\rangle^2}.
```

そのため ``\langle H\rangle`` の小さな BLAS summation-order difference が
variance column では増幅されることがあります。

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

Julia-mVMC の `zvo_gc.dat` は計算の出力ディレクトリに書きます。C mVMC は
カレントディレクトリに書きます。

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

## greenr2k による後処理

`greenr2k` は入力／出力 directory に `zvo_corr.dat` と FermiSurfer 用の
`*.frmsf` file を書きます。namelist と同じ directory に `kpath.gp` も書きます。

## MPI での rank0 output

MPI run では user-facing file は rank0 だけが書きます。non-root rank は sampling と
reduction に参加しますが、output file を重複して書きません。
