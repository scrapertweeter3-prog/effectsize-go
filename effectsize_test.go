package effectsize

import (
	"errors"
	"math"
	"testing"
)

func sample() (SampleStats, SampleStats) {
	a := []float64{4, 5, 6, 7, 8}
	b := []float64{6, 7, 8, 9, 10}
	return Summarize(a), Summarize(b)
}

func almost(t *testing.T, name string, got, want, tol float64) {
	t.Helper()
	if math.Abs(got-want) > tol {
		t.Fatalf("%s = %f, want %f (tol %g)", name, got, want, tol)
	}
}

func TestSummarize(t *testing.T) {
	a, _ := sample()
	if a.N != 5 {
		t.Fatalf("N = %d, want 5", a.N)
	}
	almost(t, "mean", a.Mean, 6, 1e-12)
	almost(t, "sd", a.SD, math.Sqrt(2.5), 1e-12)
}

func TestPooledSD(t *testing.T) {
	a, b := sample()
	sp, err := PooledSD(a, b)
	if err != nil {
		t.Fatal(err)
	}
	almost(t, "pooledSD", sp, 1.581139, 1e-5)
}

func TestCohensD(t *testing.T) {
	a, b := sample()
	d, err := CohensD(a, b)
	if err != nil {
		t.Fatal(err)
	}
	almost(t, "d", d, 1.264911, 1e-5)
}

func TestHedgesJAndG(t *testing.T) {
	j, err := HedgesJ(5, 5)
	if err != nil {
		t.Fatal(err)
	}
	almost(t, "J", j, 0.903226, 1e-5)

	a, b := sample()
	g, err := HedgesG(a, b)
	if err != nil {
		t.Fatal(err)
	}
	almost(t, "g", g, 1.142500, 1e-5)
}

func TestConfidenceInterval(t *testing.T) {
	a, b := sample()
	d, _ := CohensD(a, b)
	se, err := StandardError(a, b, d)
	if err != nil {
		t.Fatal(err)
	}
	almost(t, "SE", se, 0.692820, 1e-5)

	lo, hi, err := ConfidenceInterval(a, b, d, 0.05)
	if err != nil {
		t.Fatal(err)
	}
	almost(t, "CI lo", lo, -0.0930, 1e-3)
	almost(t, "CI hi", hi, 2.6228, 1e-3)
	if lo > hi {
		t.Fatal("inverted interval")
	}
}

func TestProbabilityViews(t *testing.T) {
	d := 1.264911
	almost(t, "U3", U3(d), 0.897048, 1e-5)
	almost(t, "CLES", CLES(d), 0.814453, 1e-5)
	almost(t, "OVL", Overlap(d), 0.527089, 1e-5)

	if Overlap(0) != 1 {
		t.Fatal("identical distributions must overlap fully")
	}
	if CLES(0) != 0.5 {
		t.Fatal("d=0 must give even odds")
	}
	if U3(0) != 0.5 {
		t.Fatal("d=0 must put U3 at the median")
	}
}

func TestIdenticalSamplesZeroEffect(t *testing.T) {
	a, _ := sample()
	b, _ := sample()
	d, err := CohensD(a, b)
	if err != nil {
		t.Fatal(err)
	}
	if d != 0 {
		t.Fatalf("identical samples must give d=0, got %f", d)
	}
}

func TestUnequalSamples(t *testing.T) {
	a := Summarize([]float64{1, 2, 3, 4, 5, 6, 7, 8, 9, 10})
	b := Summarize([]float64{5, 6, 7, 8, 9, 10, 11})
	d, err := CohensD(a, b)
	if err != nil {
		t.Fatal(err)
	}
	almost(t, "unequal d", d, 0.921095, 1e-5)
}

func TestErrorPaths(t *testing.T) {
	if _, err := CohensD(Summarize(nil), Summarize([]float64{1})); !errors.Is(err, ErrEmpty) {
		t.Fatalf("want ErrEmpty, got %v", err)
	}
	if _, err := CohensD(Summarize([]float64{1}), Summarize([]float64{2, 3})); !errors.Is(err, ErrSingleton) {
		t.Fatalf("want ErrSingleton, got %v", err)
	}
	same := Summarize([]float64{7, 7, 7})
	if _, err := CohensD(same, same); !errors.Is(err, ErrZeroVariance) {
		t.Fatalf("want ErrZeroVariance, got %v", err)
	}
	a, b := sample()
	d, _ := CohensD(a, b)
	if _, _, err := ConfidenceInterval(a, b, d, 1.5); err == nil {
		t.Fatal("alpha outside (0,1) must error")
	}
}
