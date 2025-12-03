[![Open in MATLAB Online](https://www.mathworks.com/images/responsive/global/open-in-matlab-online.svg)](https://matlab.mathworks.com/open/github/v1?repo=dnafinder/wilcoxon&file=wilcoxon.m)

# wilcoxon

Nonparametric Wilcoxon signed-rank test for paired samples, implemented in MATLAB.

The function tests whether the median of the paired differences (X2 − X1) is zero.  
Compared to MATLAB's `signrank`, it provides additional output (binomial and Hodges–Lehmann estimators with confidence intervals) useful for publications.

## Syntax

- wilcoxon(X1, X2)
- wilcoxon(X1, X2, 'Alpha', ALPHA, 'Plot', PLOT, 'Display', DISPLAY)
- stats = wilcoxon(X1, X2, ...)

## Inputs

Required:

- X1, X2  
  Paired numeric vectors (row or column), same length, real, finite, non-NaN.

Name–Value options:

- 'Alpha'  
  Significance level (scalar in (0,1), default 0.05).

- 'Plot'  
  Logical-like flag to show plots (default false).  
  If true, the function shows:
  - a paired plot (Before vs After),
  - a boxplot of the two conditions.

- 'Display'  
  Logical-like flag to control command-window output (default true).  
  If false, no text is printed; only the output structure is returned.

For 'Plot' and 'Display', the following are accepted as true/false:  
`true/false`, `1/0`, `"on"/"off"`, `"yes"/"no"`, `"true"/"false"` (case-insensitive).

## Output

If requested, the function returns a structure:

- stats.method   – 'Exact distribution' (n ≤ 15) or 'Normal approximation' (n > 15)  
- stats.n        – number of non-zero differences  
- stats.W        – Wilcoxon signed-rank statistic  
- stats.tieadj   – tie adjustment from `tiedrank`  
- stats.alpha    – significance level  

Effect-size estimators:

- stats.binomial.estimate – binomial estimator of the median difference  
- stats.binomial.CI       – [lower upper] CI for the median difference  
- stats.HL.estimate       – Hodges–Lehmann estimator  
- stats.HL.CI             – [lower upper] CI for the Hodges–Lehmann estimator  

Distribution-related quantities:

- stats.meanW  – theoretical mean of W under H0 (0)  
- stats.stdW   – standard deviation of W (NaN when exact distribution is used)  
- stats.z      – Z value for normal approximation (NaN in the exact branch)  
- stats.p_one  – one-tailed p-value  
- stats.p_two  – two-tailed p-value  

If no output argument is specified, the function (by default) prints the main results and does not return `stats`.

## Method (in breve)

- Zero differences are removed; the test is applied to non-zero `d = X2 − X1`.  
- Ranks of |d| are computed (with tie correction) and combined with the sign to form W.  
- n ≤ 15 → exact distribution of signed ranks (all 2^n sign combinations).  
- n > 15 → normal approximation with continuity correction for W.  
- Two-tailed p-values are reported.

## Example

```matlab
X1 = [77 79 79 80 80 81 81 81 81 82 82 82 82 83 83 84 84 84 84 85 85 86 86 87 87];
X2 = [82 82 83 84 84 85 85 86 86 86 86 86 86 86 86 86 87 87 87 88 88 88 89 90 90];

% Default settings (alpha = 0.05, no plots, printed output)
wilcoxon(X1, X2);

% Alpha = 0.01, with plots, no printed output
stats = wilcoxon(X1, X2, 'Alpha', 0.01, 'Plot', true, 'Display', false);
```
![](https://github.com/dnafinder/wilcoxon/blob/master/wilcoxon.jpg)

## Citation

If you use this function in a scientific publication, please cite it as:

Cardillo G. (2006). Wilcoxon test: non parametric Wilcoxon test for paired samples. Available on GitHub: https://github.com/dnafinder/wilcoxon

## License

The code is provided as-is, without any explicit warranty. Please refer to the repository for licensing details if a LICENSE file is present.
