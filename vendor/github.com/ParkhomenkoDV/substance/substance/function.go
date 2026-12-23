package substance

import (
	"fmt"
	"maps"
	"math"
	"slices"
	"strings"
)

const errArgNotFound = "Function '%s': Arg '%s' not found"

// Собирает хэш-таблицу аргументов функции из списка.
func NewFuncArgs(args ...string) map[string]struct{} {
	funcArgs := make(map[string]struct{}, len(args))
	for _, arg := range args {
		funcArgs[arg] = struct{}{}
	}
	return funcArgs
}

// Функция вещества
type Function struct {
	Name string                     `doc:"Имя"`
	Func func(Parameters) Parameter `doc:"Исходная функция"`
	Args map[string]struct{}        `doc:"Аргументы"`
}

func (f Function) Call(ps Parameters) Parameter {
	// Валидация аргументов
	for arg := range f.Args {
		if _, ok := ps[arg]; !ok {
			panic(fmt.Sprintf(errArgNotFound, f.Name, arg))
		}
	}
	// Вызов
	return f.Func(ps)
}

func (f Function) String() string {
	var str strings.Builder
	str.WriteString(f.Name)
	str.WriteString("(")
	for i, arg := range slices.Sorted(maps.Keys(f.Args)) {
		if i > 0 {
			str.WriteString(", ")
		}
		str.WriteString(arg)
	}
	str.WriteString(")")
	return str.String()
}

// Непрерывна?
// Шаг eps по каждому параметру не должен менять функцию больше чем на tol.
func (f *Function) IsContinuity(point Parameters, eps, tol float64) bool {
	if eps <= 0 {
		return false
	}

	base := f.Call(point)

	step := maps.Clone(point)
	for name, value := range point {
		step[name] = value - eps
		lower := f.Call(step)
		step[name] = value + eps
		upper := f.Call(step)
		step[name] = value

		if math.Abs(lower-base) > tol || math.Abs(upper-base) > tol {
			return false
		}
	}

	return true
}

// Дифференцируема?
// Левая и правая первые разности по каждому параметру совпадают с точностью tol.
// Расхождение означает излом.
func (f *Function) IsDifferentiable(point Parameters, eps, tol float64) bool {
	if eps <= 0 {
		return false
	}

	base := f.Call(point)

	step := maps.Clone(point)
	for name, value := range point {
		step[name] = value - eps
		left := (base - f.Call(step)) / eps
		step[name] = value + eps
		right := (f.Call(step) - base) / eps
		step[name] = value

		if math.Abs(left-right) > tol {
			return false
		}
	}

	return true
}
