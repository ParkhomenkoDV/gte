package splitter

import (
	"github.com/ParkhomenkoDV/gte/gte/nodes"
	su "github.com/ParkhomenkoDV/substance/substance"
)

type Parameters struct {
	Splits []float64
}

type splitter struct {
	nodes.Node
	Parameters
}

func New(name string, parameters Parameters) splitter {
	return splitter{
		Node: nodes.Node{
			Name:    name,
			NInlets: 1, NOutlets: 0,
		},
		Parameters: parameters,
	}
}

func (s *splitter) Predict(inlets []su.Substance) []su.Substance {
	inlet := s.GetInlets(inlets)[s.NInlets-1]

	outlet := su.Substance{
		Name:       inlet.Name,
		Parameters: su.Parameters{},
	}

	return []su.Substance{outlet}
}

func (s *splitter) Calculate(inlets []su.Substance) []su.Substance {
	return s.Predict(inlets)
}
