package channel

import "github.com/ParkhomenkoDV/gte/gte/nodes"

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
			Name: name,
		},
		Parameters: parameters,
	}
}

func (ch *channel) Predict() {

}

func (ch *channel) Calculate() {

}
