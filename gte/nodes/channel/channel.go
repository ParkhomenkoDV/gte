package channel

import "github.com/ParkhomenkoDV/gte/gte/nodes"

type Parameters struct {
	Titi float64
	Pipi float64
}

type Channel struct {
	nodes.Node
	Parameters
}

func New(name string, parameters Parameters) Channel {
	return Channel{
		Node: nodes.Node{
			Name: name,
		},
		Parameters: parameters,
	}
}

func (ch *Channel) Predict() {

}

func (ch *Channel) Calculate() {

}
