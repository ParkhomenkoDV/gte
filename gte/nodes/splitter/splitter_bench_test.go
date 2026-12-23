package splitter

import (
	"math/rand/v2"
	"testing"

	"github.com/ParkhomenkoDV/gte/gte/nodes"
)

func BenchmarkNewSplitter(b *testing.B) {
	splits := []float64{}
	for range 2 {
		splits = append(splits, rand.Float64())
	}
	parameters := Parameters{
		Splits: splits,
	}

	for b.Loop() {
		node := Splitter{
			Node: nodes.Node{
				Name: "bench",
			},
			Parameters: parameters,
		}
		_ = node
	}
}
