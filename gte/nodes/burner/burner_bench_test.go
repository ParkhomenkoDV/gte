package burner

import (
	"math/rand/v2"
	"testing"

	"github.com/ParkhomenkoDV/gte/gte/nodes"
)

func BenchmarkNewBurner(b *testing.B) {
	parameters := Parameters{
		Eff:  rand.Float64(),
		Pipi: rand.Float64(),
	}

	for b.Loop() {
		node := Burner{
			Node: nodes.Node{
				Name: "bench",
			},
			Parameters: parameters,
		}
		_ = node
	}
}
