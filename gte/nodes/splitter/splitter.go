package splitter

import "github.com/ParkhomenkoDV/gte/gte/nodes"

type Parameters struct {
	Splits []float64
}

type Splitter struct {
	nodes.Node
	Parameters
}

func New(name string, parameters Parameters) Splitter {
	return Splitter{
		Node: nodes.Node{
			Name: name,
		},
		Parameters: parameters,
	}
}

func (s *Splitter) Predict() {

}

func (s *Splitter) Calculate() {

}
