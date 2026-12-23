package nozzle

import (
	"math/rand/v2"
	"testing"
)

func BenchmarkNewNozzle(b *testing.B) {
	parameters := Parameters{
		EffSpeed: rand.Float64(),
		Pipi:     rand.Float64(),
	}

	for b.Loop() {
		node := Nozzle{
			Name:       "bench",
			Parameters: parameters,
		}
		_ = node
	}
}
