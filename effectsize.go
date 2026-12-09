// Package effectsize computes between-group effect sizes for two independent
// samples: Cohen's d, Hedges' g with its small-sample correction, the
// approximate confidence interval for d, and three probability interpretations
// of d (U3, the common-language effect size, and the distribution-overlap
// coefficient). It is designed for evidence-first reporting: a raw group
// difference means little without a standardized magnitude and its spread.
//
// All functions assume two independent samples of a continuous outcome and a
// roughly normal distribution within each group. Pooled standard deviations
// use the n-1 (sample) convention, matching Cohen's original definition and
// the formulas used in meta-analysis software.
//
// Every function returns typed errors instead of panics: ErrEmpty when either
// sample has no observations, ErrSingleton when a sample has one observation
// (no variance can be estimated), and ErrZeroVariance when a pooled standard
// deviation of zero makes standardization undefined (identical constant
// samples). Identical inputs with nonzero variance are legal and correctly
// return an effect size of exactly zero.
package effectsize

import (
	"errors"
	"math"
)

// ErrEmpty is returned when either sample contains no observations.
var ErrEmpty = errors.New("effectsize: empty sample")

// ErrSingleton is returned when either sample has exactly one observation,
// because a standard deviation cannot be estimated from a single point.
var ErrSingleton = errors.New("effectsize: single-observation sample")

// ErrZeroVariance is returned when the pooled standard deviation is zero, so
// no standardized difference can be formed.
var ErrZeroVariance = errors.New("effectsize: zero pooled standard deviation")

// SampleStats holds the summary statistics of one group.
type SampleStats struct {
	N     int     // number of observations
	Mean  float64 // arithmetic mean
	SD    float64 // sample (n-1) standard deviation
}

// Summarize reduces a slice of observations to SampleStats.
func Summarize(xs []float64) SampleStats {
	if len(xs) == 0 {
		return SampleStats{}
	}
	var sum float64
	for _, x := range xs {
		sum += x
	}
	m := sum / float64(len(xs))
	var ss float64
	for _, x := range xs {
		d := x - m
		ss += d * d
	}
	return SampleStats{N: len(xs), Mean: m, SD: math.Sqrt(ss / float64(len(xs)-1))}
}

// PooledSD computes the pooled within-group standard deviation from two
// sample summaries. It is the square root of the weighted average of the two
// sample variances with weights n-1.
func PooledSD(a, b SampleStats) (float64, error) {
	if a.N < 1 || b.N < 1 {
		return 0, ErrEmpty
	}
	if a.N < 2 || b.N < 2 {
		return 0, ErrSingleton
	}
	df := a.N + b.N - 2
	w := (float64(a.N-1)*a.SD*a.SD + float64(b.N-1)*b.SD*b.SD) / float64(df)
	if w <= 0 {
		return 0, ErrZeroVariance
	}
	return math.Sqrt(w), nil
}

// CohensD computes Cohen's d, the pooled-standard-deviation standardized mean
// difference between groups b and a: (meanB - meanA) / pooledSD.
func CohensD(a, b SampleStats) (float64, error) {
	sd, err := PooledSD(a, b)
	if err != nil {
		return 0, err
	}
	return (b.Mean - a.Mean) / sd, nil
}

// HedgesJ is the small-sample bias correction factor for Cohen's d:
// J = 1 - 3/(4*df - 1), where df = nA + nB - 2. Multiplying d by J yields
// Hedges' g, which is unbiased for the population standardized difference.
func HedgesJ(nA, nB int) (float64, error) {
	if nA < 2 || nB < 2 {
		return 0, ErrSingleton
	}
	df := nA + nB - 2
	return 1 - 3/(4*float64(df)-1), nil
}

// HedgesG computes Hedges' g: Cohen's d scaled by the Hedges correction.
func HedgesG(a, b SampleStats) (float64, error) {
	d, err := CohensD(a, b)
	if err != nil {
		return 0, err
	}
	j, err := HedgesJ(a.N, b.N)
	if err != nil {
		return 0, err
	}
	return d * j, nil
}

// StandardError returns the large-sample standard error of Cohen's d:
// sqrt((nA+nB)/(nA*nB) + d^2/(2*(nA+nB))).
func StandardError(a, b SampleStats, d float64) (float64, error) {
	if a.N < 2 || b.N < 2 {
		return 0, ErrSingleton
	}
	nA, nB := float64(a.N), float64(b.N)
	return math.Sqrt((nA+nB)/(nA*nB) + d*d/(2*(nA+nB))), nil
}

// ConfidenceInterval returns the approximate (1-alpha) z interval for
// Cohen's d using its large-sample standard error. alpha = 0.05 gives the
// conventional 95 percent band.
func ConfidenceInterval(a, b SampleStats, d, alpha float64) (lo, hi float64, err error) {
	se, err := StandardError(a, b, d)
	if err != nil {
		return 0, 0, err
	}
	if alpha <= 0 || alpha >= 1 {
		return 0, 0, errors.New("effectsize: alpha outside (0,1)")
	}
	z := invNorm(1 - alpha/2)
	return d - z*se, d + z*se, nil
}

// U3 is the percentage of the b population that lies above the a population's
// mean, assuming two normal distributions of equal shape: Phi(d).
func U3(d float64) float64 {
	return normCDF(d)
}

// CLES is the common-language effect size: the probability that a randomly
// drawn member of group b outscored a randomly drawn member of group a,
// assuming equal normal shapes: Phi(d / sqrt(2)).
func CLES(d float64) float64 {
	return normCDF(d / math.Sqrt2)
}

// Overlap returns the approximate overlap coefficient of the two
// distributions: 2 * Phi(-|d|/2). An overlap of 1 means identical
// distributions; 0 means complete separation.
func Overlap(d float64) float64 {
	return 2 * normCDF(-math.Abs(d)/2)
}

// normCDF is the standard normal cumulative distribution function.
func normCDF(x float64) float64 {
	return 0.5 * (1 + math.Erf(x/math.Sqrt2))
}

// invNorm is the inverse standard normal CDF by bisection, accurate to about
// 1e-10 across the supported range. Acklam-style rational approximations are
// faster, but bisection is trivial to verify against Phi itself.
func invNorm(p float64) float64 {
	lo, hi := -8.0, 8.0
	for i := 0; i < 200; i++ {
		mid := (lo + hi) / 2
		if normCDF(mid) < p {
			lo = mid
		} else {
			hi = mid
		}
	}
	return (lo + hi) / 2
}
