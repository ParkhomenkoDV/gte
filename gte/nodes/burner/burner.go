package burner

import "github.com/ParkhomenkoDV/gte/gte/nodes"

type Parameters struct {
	Eff  float64
	Pipi float64
}

type burner struct {
	nodes.Node
	Parameters
}

func New(name string, parameters Parameters) burner {
	return burner{
		Node: nodes.Node{
			Name: name,
		},
		Parameters: parameters,
	}
}

func (b *burner) Predict() {

}

func (b *burner) Calculate() {

}
