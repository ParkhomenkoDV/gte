package nodes

import su "github.com/ParkhomenkoDV/substance/substance"

type Noder interface {
	Predict([]su.Substance) []su.Substance
	Calculate([]su.Substance) ([]su.Substance, error)
	Equations() []float64
}

// Узел.
type Node struct {
	Name              string        `doc:"Название узла"`
	Parameters        Parameterser  `doc:"Параметры узла"`
	NInlets, NOutlets uint          `doc:"Количество входящих/выходящих потоков"`
	Requirements      []Requirement `doc:"Требования к потоку"`
}

func (n *Node) Imbalance() int {
	return 0
}

func (n *Node) IsSolvable() bool {
	return false
}

// Отбор необходимого количества входных веществ.
func (n *Node) GetInlets(substances []su.Substance) []su.Substance {
	return substances[:n.NInlets]
}

// Отбор необходимого количества выходных веществ.
func (n *Node) GetOutlets(substances []su.Substance) []su.Substance {
	return substances[:n.NOutlets]
}

// Добавление требования к узлу.
func (n *Node) AddRequirement(idx_substance int, parameter string, value float64) {
	n.Requirements = append(n.Requirements,
		Requirement{
			Index:     idx_substance,
			Parameter: parameter,
			Value:     value,
		})
}

func (n *Node) Validate() {

}

func (n *Node) IsReal() bool {
	return false
}

// Генератор решаемых узлов.
func (n *Node) Generate() {

}
