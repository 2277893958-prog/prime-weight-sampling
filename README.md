# Sharp interpolation bounds for prime-supported weighted sums

This research note computes sharp constants for positive peaks between samples at integer powers. The sums are supported on actual primes, with adjustable weights satisfying $0\le w_p\le C\log p$, $C>1$. The result is unconditional, using the short-interval prime number theorem.

For an integer $k\ge3$, assume the residual
`R(x) = Σₚ wₚ max(1/p − 1/x, 0) − log(x) − c`
vanishes at every sufficiently large $j^k$. In each gap $[A,B]=[j^k,(j+1)^k]$, normalize the largest positive residual by $((B-A)/A)^2$.

| Conditions in addition to the weight cap | Sharp asymptotic constant | At $C=2$ |
| --- | --- | --- |
| Exact samples | $(1-(2-C)_+^2/C)/8$ | $1/8$ |
| Exact samples and two matched moments per gap | $(1-1/C)/8$ | $1/16$ |

Here $u_+=\max(u,0)$. The matched moments are the total weight $B-A$ and the reciprocal-weight sum $\log(B/A)$. The two sharpness constructions solve for the weights in two bands of primes in each gap. When the only constraints are at the samples, neighboring gaps can carry different masses. The identity linking their slopes determines the new constant.

For fifth powers, some admissible weights have positive residuals of order $x^{-2/5}$ inside infinitely many gaps while all sufficiently late sampled values equal zero.

## Proof and experiment

- [Research note (PDF)](paper.pdf) and [LaTeX source](paper.tex)
- [Python experiment](experiment.py), [recorded output](experiment.csv), and [plot](peak-profile.png)

From this directory, run with Python 3.10 or newer.

```sh
python3 experiment.py --output experiment.csv
```

The default uses the 12 fifth-power gaps with left indices 40 through 51 and computes both assignments in every gap. It uses only the standard library. To regenerate the plot, install Matplotlib and add `--plot peak-profile.png`. The program checks the actual weight cap, both target moments of each construction, and the residuals at the nodes using cumulative sums. The reported within-gap maximum is evaluated on a grid. The asymptotic constants are proved in the note.

![Normalized residuals in the last even-indexed gap, with limiting midpoint values for the working band multiplier](peak-profile.png)

## Scope and prior work

The paper discusses the smoothing in the [Alpöge–Claude exposition](https://github.com/yuiyuiui/Natural-Language-Proof-Generalized-Riemann-Hypothesis), [Setiawan's preprint](https://doi.org/10.20944/preprints202611.0738.v2), [Brox's GitHub notes](https://github.com/JoseBrox/GRH_distillation/blob/main/notes/fourth-power-sampling.md), and an [rStation discussion](https://rstation.ai/r/riemann_hypothesis/posts/103) about the ordinary zeta weights. The priority of this capped-weight formulation is unverified. The model concerns adjustable weights and makes no claim about the Riemann hypothesis or generalized Riemann hypothesis.

## 中文摘要

设每个真实素数 $p$ 可取权重 $0\le w_p\le C\log p$，且平滑误差在所有充分大的整数 $k$ 次幂处恰为零。论文求出了相邻采样点之间最大正误差的两个最佳渐近常数。只要求端点为零时，逼近上界的构造在轻重相间的区间里分配权重。若每段还要精确匹配总权重和倒数加权和，误差上界更小。对五次幂，两类构造都能在无穷多个间隔内产生 $x^{-2/5}$ 量级的正误差。

This is an AI-assisted research note prepared with ChatGPT.
