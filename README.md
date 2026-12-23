# gte = gas-turbine engine
![](./images/GE.jpg)

Library for thermodynamic calculation of the cycle of a gas turbine engine of **any** design.

# About
1. split the engine into nodes: `Rotor`, `Burner`, `Channel`, `Nozzle`, `Splitter`, `Joiner`
1. connect the nodes gas-dynamically (by method `add_edge()`) and mechanically (by method `add_shaft()`)
1. apply boundary conditions for solvability by attribute `is_solvable`
1. solve engine `solve(inlet, fuel)` method 
1. calculate engine cycle by `calculate(inlet, fuel)` method 

```
            fuel
              |
              v
         +---------+
         |         |
inlet -> |   gte   | -> outlet
         |         |
         +---------+
```

# Requirements

![requirements](requirements.txt)

# Installation

## Python
```python
pip install --upgrade git+https://github.com/ParkhomenkoDV/gte.git@main
```

# Usage

```python
from substance import Substance
from gte.utils import Function

# создаем вещества
air = Substance(
    "air",
    composition={"N2": 0.78, "O2": 0.21, "Ar": 0.009, "CO2": 0.0004},
    parameters={
        gtep.m: 50.0,
        gtep.gc: 287.14,
        gtep.TT: 300.0,
        gtep.PP: 101325.0,
        gtep.hcp: 1006.0,
        gtep.k: 1.4,
        gtep.c: 0.0,
    },
    functions={
        gtep.gc: Function(
            lambda total_temperature: gas_const("air"),
            name=gtep.gc,
            args=(gtep.TT,),
        ),
        gtep.hcp: Function(
            lambda total_temperature: heat_capacity_p("air", total_temperature),
            name=gtep.hcp,
            args=(gtep.TT,),
        ),
    },
)

kerosene = Substance(
    "kerosene",
    composition={"C": 0.85, "H": 0.15},
    parameters={
        gtep.m: 1,
        gtep.TT: 40 + T0,
        gtep.PP: 101_325,
        "stoichiometry": stoichiometry("kerosene"),
        "lower_heat": lower_heat("kerosene"),
    },
    functions={
        gtep.gc: Function(
            lambda excess_oxidizing: gas_const_exhaust_fuel(excess_oxidizing, fuel="kerosene"),  # TODO: убрать. СС должен сама считать
            name=gtep.gc,
            args=(gtep.eo,),
        ),
        gtep.hc: Function(
            lambda total_temperature: 200,
            name=gtep.hc,
            args=(gtep.TT,),
        ),
    },
)

# создаем узлы

## компрессоры
lpc1 = Rotor({gtep.effeff: 0.85, gtep.pipi: 1.15}, name="lpc1")
lpc2 = Rotor({gtep.effeff: 0.85, gtep.pipi: 1.6}, name="lpc2")

hpc = Rotor({gtep.effeff: 0.85, gtep.pipi: 6}, name="hpc")

## камеры отбора
s2 = Splitter({"splits": (0.5, 0.5)}, name="s2")
s_cool = Splitter({"splits": (0.9, 0.1)}, name="s_cool")

## камеры смешения
j2 = Joiner({}, name="j2")
j_cool = Joiner({}, name="j_cool")

## каналы
ch2 = Channel({gtep.titi: 1.05, gtep.pipi: 0.95}, name="chan2")
ch_cool = Channel({gtep.titi: 0.95, gtep.pipi: 0.95}, name="chan_cool")

## камеры сгорания
b = Burner({gtep.efficiency: 0.99, gtep.pipi: 0.95}, name="b")
ab = Burner({gtep.efficiency: 0.8, gtep.pipi: 0.95}, name="ab")

## турбины
hpt = Rotor({gtep.effeff: 1 / 0.9}, name="hpt")
lpt = Rotor({gtep.effeff: 1 / 0.9}, name="lpt")

#№ сопла
n = Nozzle({gtep.eff_speed: 0.98, gtep.pipi: 1 / 1.8}, name="n")

# создаем ГТД
gte = GTE("test")

# связываем узлы газодинамически
gte.add_edge(s2, lpc1, 0)
gte.add_edge(lpc1, hpc)
gte.add_edge(hpc, s_cool)

gte.add_edge(s2, lpc2, 1)
gte.add_edge(lpc2, ch2)
gte.add_edge(ch2, j2)

gte.add_edge(s_cool, ch_cool, 1)
gte.add_edge(ch_cool, j_cool)

gte.add_edge(s_cool, b, 0)
gte.add_edge(b, j_cool)
gte.add_edge(j_cool, hpt)
gte.add_edge(hpt, lpt)
gte.add_edge(lpt, j2)
gte.add_edge(j2, ab)
gte.add_edge(ab, n)

# связываем узлы механически
gte.add_shaft(lpc1, lpc2, lpt)
gte.add_shaft(hpc, hpt)

# визуализируем
gte.plot()
plt.show()

print(f"{gte.is_solvable=}\n")
```

![](./images/AL-31F.png)

See tutorial in `gte/examples/`

# Project structure
```
gte/
|-- docs/             # documentations
|-- examples/         # tutorial
|-- images/           # images
|-- gte/              # source code gte and gte nodes
|   └-- config/
|       |-- config.py
|       └-- config.go
|   └-- logger/
|       └-- logger.go
|   └-- nodes/
|       └-- burner/
|           |-- burner.py
|           └-- burner.go
|       └-- channel/
|           |-- channel.py
|           └-- channel.go
|       └-- joiner/
|           |-- joiner.py
|           └-- joiner.go
|       └-- nozzle.py
|           |-- nozzle.py
|           └-- nozzle.go
|       └-- splitter.py
|           |-- splitter.py
|           └-- splitter.go
|       └-- turbocompressor/
|           └-- rotor/
|               |-- rotor.py
|               └-- rotor.go
|           └-- stator/
|               |-- stator.py
|               └-- stator.go
|   └-- utils/
|       └-- utils.py
|       └-- utils.go
|   |-- checks.py
|   |-- gte_test.py
|   └-- gte.py
|-- .gitignore
|-- Makefile
|-- README.md  
|-- requirements.txt
└-- setup.py
```

# Principles of implementation
- physicality and reality
- speed
- minimum external [requirements](requirements.txt)

# Benchmarks

```
--------------------------------------------------------------------------------- benchmark: 11 tests ----------------------------------------------------------------------------------
Name (time in ns)                        Mean                         Min                         Max                    StdDev                      Median            Rounds   Outliers
----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
test_gte_add_edge                    301.2502 (2.84)             254.1492 (2.76)          78,189.6000 (187.46)         301.8885 (63.75)            291.6990 (2.77)     155861  1787;8154
test_gte_add_node[node0]             107.1468 (1.01)              92.4995 (1.00)             580.4101 (1.39)             9.6560 (2.04)             106.2499 (1.01)      93024  6682;9167
test_gte_add_node[node1]             106.9261 (1.01)              92.0898 (1.0)              566.6702 (1.36)             7.1818 (1.52)             106.2499 (1.01)      92302  5348;6500
test_gte_add_node[node2]             106.6767 (1.00)              92.5001 (1.00)             507.9200 (1.22)             5.0231 (1.06)             106.2499 (1.01)      91955  3033;4475
test_gte_add_node[node3]             106.3621 (1.00)              92.9198 (1.01)             903.3299 (2.17)             5.5512 (1.17)             105.8396 (1.00)      94118  2733;3444
test_gte_add_node[node4]             106.1953 (1.0)               92.9099 (1.01)             673.3299 (1.61)             6.6216 (1.40)             105.4199 (1.0)       74997  2488;5508
test_gte_add_node[node5]             106.4254 (1.00)              92.9198 (1.01)             417.0905 (1.0)              4.7354 (1.0)              105.8402 (1.00)      93757  2531;3188
test_gte_init                        634.8187 (5.98)             508.2984 (5.52)          10,608.2996 (25.43)           97.4373 (20.58)            629.1957 (5.97)     154847 4091;18962
test_gte_solve_ai9            26,866,906.6418 (>1000.0)   25,891,917.0010 (>1000.0)   38,500,582.9739 (>1000.0)  2,945,611.7401 (>1000.0)   26,061,917.0149 (>1000.0)      33        2;3
test_gte_solve_al31f         677,532,475.2147 (>1000.0)  673,928,625.0086 (>1000.0)  693,022,750.0270 (>1000.0)  5,582,474.5207 (>1000.0)  675,834,083.5222 (>1000.0)      10        1;1
test_gte_solve_jumo004b       26,498,041.7361 (>1000.0)   26,347,499.9811 (>1000.0)   26,771,000.0044 (>1000.0)    112,420.6700 (>1000.0)   26,481,396.5186 (>1000.0)      38       16;0
----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
```

# TODO

1. requirements (in nodes too?)
1. fuel2
1. refactoring for speed