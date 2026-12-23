package nodes

// Требование к потоку
type Requirement struct {
	Index     int     `doc:"Индекс парамтера"`
	Parameter string  `doc:"Название параметра"`
	Value     float64 `doc:"Значение параметра"`
}
