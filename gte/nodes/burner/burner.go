package burner

import "github.com/ParkhomenkoDV/gte/gte/nodes"

type Parameters struct {
	Eff  float64
	Pipi float64
}

type Burner struct {
	nodes.Node
	Parameters
}

func New(name string, parameters Parameters) Burner {
	return Burner{
		Node: nodes.Node{
			Name: name,
		},
		Parameters: parameters,
	}
}

func (b *Burner) Predict() {

}

func (b *Burner) Calculate() {

}
