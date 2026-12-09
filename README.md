# effectsize-go

Standardized effect sizes for two independent groups, in pure Go. Given two
samples it computes Cohen's d, Hedges' g with the small-sample correction, the
approximate 95 percent interval for d, and three probability readings of the
same number: U3, the common-language effect size, and the distribution overlap
coefficient.

The pitch, in one line: an average difference of 2.0 points means nothing
until you know whether the pooled spread was 1 point or 20, and a
standardized magnitude means nothing until you can say what fraction of one
group beats the other. This package turns raw groups into that full sentence.

## Use

```go
package main

import (
	"fmt"

	"github.com/scrapertweeter3-prog/effectsize-go/effectsize"
)

func main() {
	plan := effectsize.Summarize([]float64{4, 5, 6, 7, 8})
	done := effectsize.Summarize([]float64{6, 7, 8, 9, 10})

	d, err := effectsize.CohensD(plan, done)
	if err != nil {
		panic(err)
	}
	g, _ := effectsize.HedgesG(plan, done)
	lo, hi, _ := effectsize.ConfidenceInterval(plan, done, d, 0.05)

	fmt.Printf("d=%.3f g=%.3f 95%% CI [%.2f, %.2f]\n", d, g, lo, hi)
	fmt.Printf("U3=%.1f%%  CLES=%.1f%%  overlap=%.1f%%\n",
		100*effectsize.U3(d), 100*effectsize.CLES(d), 100*effectsize.Overlap(d))
}
```

```
d=1.265 g=1.142 95% CI [-0.09, 2.62]
U3=89.7%  CLES=81.4%  overlap=52.7%
```

Read as: the average member of `done` sits above 89.7 percent of `plan`,
a random `done` observation beats a random `plan` observation 81 percent
of the time, and the two distributions still share about half their area.
The interval crossing zero is the honest part: five observations per group
cannot rule out "no difference", which is exactly why the interval ships
next to the point estimate.

## Functions

| Function | Returns |
|---|---|
| `Summarize(xs)` | n, mean, sample SD of one group |
| `PooledSD(a, b)` | pooled within-group SD, n-1 weighted |
| `CohensD(a, b)` | pooled standardized mean difference |
| `HedgesJ(nA, nB)` | bias-correction factor 1 - 3/(4df-1) |
| `HedgesG(a, b)` | unbiased small-sample d |
| `StandardError(a, b, d)` | large-sample SE of d |
| `ConfidenceInterval(a, b, d, alpha)` | z band at 1-alpha |
| `U3(d)` | share of b above the a mean |
| `CLES(d)` | probability a b draw outscores an a draw |
| `Overlap(d)` | shared area of the two normal curves |

Errors are typed and returned, never panicked: `ErrEmpty`, `ErrSingleton`,
`ErrZeroVariance`. Identical inputs with real variance return exactly zero.

## Testing

Every number is checked against hand-worked references, including an
unequal-size case and every error path.

```
go test ./...
```

## Part of the HackedSelf tool family

Written for [HackedSelf](https://hackedself.com), where protocols and
supplement claims get audited against their effect sizes, not their
headline numbers. Distributed under the MIT license.
