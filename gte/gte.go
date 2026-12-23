package gte

import (
	"fmt"

	node "github.com/ParkhomenkoDV/gte/gte/nodes"
)

type GTE struct {
	Name string

	nodes        map[node.Noder]struct{}     `doc:"Узлы"`
	predecessors map[node.Noder][]node.Noder `doc:"Предшественники"`
	successors   map[node.Noder][]node.Noder `doc:"Преемники"`

	shafts [][]node.Noder `doc:"Валы (механическая связь)"`
}

// Добавление узла
func (gte *GTE) AddNode(node node.Noder) {
	if _, ok := gte.nodes[node]; !ok {
		gte.nodes[node] = struct{}{}
		gte.predecessors[node], gte.successors[node] = nil, nil
	}
}

func (gte *GTE) AddEdge(from_node, to_node node.Noder, outlet_index int) {
	if _, ok := gte.nodes[from_node]; !ok {
		gte.AddNode(from_node)
	}
	if _, ok := gte.nodes[to_node]; !ok {
		gte.AddNode(to_node)
	}
	//if from_node.(type) == splitter.Splitter
	gte.predecessors[to_node] = append(gte.predecessors[to_node], from_node)
	gte.successors[from_node] = append(gte.predecessors[from_node], to_node)
}

// Добавление вала
func (gte *GTE) AddShaft(nodes ...node.Noder) error {
	if len(nodes) < 2 {
		return fmt.Errorf("len(nodes)=%v must be > 0", len(nodes))
	}
	for _, node := range nodes {
		if _, ok := gte.nodes[node]; !ok {
			gte.AddNode(node)
		}
	}
	gte.shafts = append(gte.shafts, nodes)
	return nil
}

// Узлы ГТД
func (gte *GTE) Nodes() (nodes []node.Noder) {
	nodes = make([]node.Noder, len(gte.nodes))
	for node := range gte.nodes {
		nodes = append(nodes, node)
	}
	return nodes
}

// Предшественники
func (gte *GTE) Predecessors(node node.Noder) []node.Noder {
	return gte.predecessors[node]
}

// Преемники
func (gte *GTE) Successors(node node.Noder) []node.Noder {
	return gte.successors[node]
}

// Валы
func (gte *GTE) Shafts() [][]node.Noder {
	return gte.shafts
}

func (gte *GTE) Show() {

}
