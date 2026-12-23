package nodes

import su "github.com/ParkhomenkoDV/substance/substance"

type Noder interface {
	IsSolvable() bool
	Predict(...su.Substance) []su.Substance
	Calculate(...su.Substance) ([]su.Substance, error)
	Validate()
	IsReal()
	Equations() []float64
}

// Узел.
type Node struct {
	Name         string        `doc:"Название узла"`
	Parameters   Parameterser  `doc:"Параметры узла"`
	NInlets      uint          `doc:"Количество входящих потоков"`
	NOutlets     uint          `doc:"Количество выходящих потоков"`
	Requirements []Requirement `doc:"Требования к потоку"`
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

// Генератор решаемых узлов.
func (n *Node) New() {

}
