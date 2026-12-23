package substance

import (
	"fmt"
	"maps"
	"math"
	"slices"
	"strconv"
	"strings"
)

const (
	errCompositionNotFound = "Substance '%s': Composition '%s' not found"
	errParameterNotFound   = "Substance '%s': Parameter '%s' not found"
	errFunctionNotFound    = "Substance '%s': Function '%s' not found"
)

// Aliasess
type (
	// Параметры вещества.
	Parameters = map[string]Parameter
	// Функции вещества.
	Functions = map[string]Function
)

// Вещество.
type Substance struct {
	Name        string             `doc:"Имя"`
	Composition map[string]float64 `doc:"Химический состав смеси"`
	Parameters  `doc:"Параметры"`
	Functions   `doc:"Функции"`
}

func (s *Substance) String() string {
	var str strings.Builder
	str.Grow(128)

	str.WriteString("Name: ")
	str.WriteString(s.Name)

	str.WriteString("\nComposition:\n")
	for _, name := range slices.Sorted(maps.Keys(s.Composition)) {
		str.WriteString("\t")
		str.WriteString(name)
		str.WriteString(": ")
		str.WriteString(strconv.FormatFloat(s.Composition[name], 'g', -1, 64))
		str.WriteString("\n")
	}

	str.WriteString("Parameters:\n")
	for _, name := range slices.Sorted(maps.Keys(s.Parameters)) {
		str.WriteString("\t")
		str.WriteString(name)
		str.WriteString(": ")
		str.WriteString(strconv.FormatFloat(s.Composition[name], 'g', -1, 64))
		str.WriteString("\n")
	}

	str.WriteString("Functions:\n")
	for _, name := range slices.Sorted(maps.Keys(s.Functions)) {
		str.WriteString("\t")
		str.WriteString(name)
		str.WriteString(": ")
		str.WriteString(s.Functions[name].String())
		str.WriteString("\n")
	}

	return str.String()
}

func (s *Substance) Eq(other Substance, eps float64) bool {
	if len(s.Parameters) != len(other.Parameters) {
		return false
	}
	for parameter, value := range s.Parameters {
		v, ok := other.Parameters[parameter]
		if !ok {
			return false
		}
		if math.Abs(v-value) > math.Abs(eps*value) {
			return false
		}
	}
	return true
}

// Получение химического состава по имени.
func (s *Substance) C(name string) float64 {
	if c, ok := s.Composition[name]; ok {
		return c
	}
	panic(fmt.Sprintf(errCompositionNotFound, s.Name, name))
}

// Получение параметра по имени.
func (s *Substance) P(name string) Parameter {
	if p, ok := s.Parameters[name]; ok {
		return p
	}
	panic(fmt.Sprintf(errParameterNotFound, s.Name, name))
}

// Получение функции по имени.
func (s *Substance) F(name string) Function {
	if f, ok := s.Functions[name]; ok {
		return f
	}
	panic(fmt.Sprintf(errFunctionNotFound, s.Name, name))
}
