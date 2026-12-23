package channel

import (
	"math/rand/v2"
	"testing"

	"github.com/ParkhomenkoDV/gte/gte/nodes"
)

func BenchmarkNewChannel(b *testing.B) {
	parameters := Parameters{
		Titi: rand.Float64(),
		Pipi: rand.Float64(),
	}

	for b.Loop() {
		node := Channel{
			Node: nodes.Node{
				Name: "bench",
			},
			Parameters: parameters,
		}
		_ = node
	}
}
