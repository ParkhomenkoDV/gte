package channel

import (
	"github.com/ParkhomenkoDV/gte/gte/nodes"
	su "github.com/ParkhomenkoDV/substance/substance"
)

type Parameters struct {
	Titi float64
	Pipi float64
}

type channel struct {
	nodes.Node
	Parameters
}

func New(name string, parameters Parameters) channel {
	return channel{
		Node: nodes.Node{
			Name:    name,
			NInlets: 1, NOutlets: 1,
		},
		Parameters: parameters,
	}
}

func (ch *channel) Predict(inlets []su.Substance) []su.Substance {
	inlet := ch.GetInlets(inlets)[ch.NInlets-1]

	outlet := su.Substance{
		Name:        inlet.Name,
		Composition: inlet.Composition,
		Parameters: su.Parameters{
			"m":  inlet.P("m"),
			"TT": inlet.P("TT") * ch.Parameters.Pipi,
			"PP": inlet.P("PP") * ch.Parameters.Titi,
		},
		Functions: inlet.Functions,
	}

	return []su.Substance{outlet}
}

func (ch *channel) Calculate(inlets []su.Substance) []su.Substance {
	return ch.Predict(inlets)
}
