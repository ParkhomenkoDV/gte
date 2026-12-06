from typing import Any

from numpy import nan
from scipy.optimize import root
from substance import Substance
from thermodynamics import adiabatic_index

try:
    from ....config.config import parameters as gtep
    from ....utils.utils import integral_average
    from ...node import Node
except ImportError:
    import os
    import sys

    sys.path.insert(0, os.getcwd())

    from gte.config.config import parameters as gtep
    from gte.nodes.node import Node
    from gte.utils.utils import integral_average


class Rotor(Node):
    """Ротор"""

    variables: tuple[str, str, str] = (gtep.effeff, gtep.titi, gtep.pipi)
    N_INLETS, N_OUTLETS = 1, 1

    __slots__ = ()  # нет новых атрибутов

    def __init__(self, name: str, parameters: dict[str, float]):
        Node.__init__(self, name, parameters)

    @classmethod
    def _equations(cls, x: tuple[float], kwargs: dict[str, Any]) -> tuple[float, float, float]:
        """
        (ti* - 1) * eff* = pi* ** ((k-1) / k) - 1
        """
        if 0 == len(x):
            return [nan]
        effeff, titi, pipi = kwargs.get(gtep.effeff, x[0]), kwargs.get(gtep.titi, x[0]), kwargs.get(gtep.pipi, x[0])
        inlet, outlet = kwargs["inlets"][cls.N_INLETS - 1], kwargs["outlets"][cls.N_OUTLETS - 1]

        ranges = {
            gtep.TT: (inlet.parameters[gtep.TT], inlet.parameters[gtep.TT] * titi),
            gtep.PP: (inlet.parameters[gtep.PP], inlet.parameters[gtep.PP] * pipi),
            gtep.eo: (inlet.parameters.get(gtep.eo, 0), outlet.parameters.get(gtep.eo, 0)),
        }
        gc, _ = integral_average(inlet.functions[gtep.gc], **ranges)
        hcp, _ = integral_average(inlet.functions[gtep.hcp], **ranges)
        k = adiabatic_index(gc, hcp)

        return (((titi - 1) * effeff) - (1 + (pipi ** ((k - 1) / k) - 1)),)

    def predict(self, inlets: tuple[Substance]) -> tuple[dict[str, float], tuple[Substance]]:
        """Начальные приближения"""
        inlet = self.get_inlets(inlets)[self.N_INLETS - 1]

        Node.validate_substance(inlet)

        gc_i: float = inlet.functions[gtep.gc](inlet.parameters)
        hcp_i: float = inlet.functions[gtep.hcp](inlet.parameters)
        k_i: float = adiabatic_index(gc_i, hcp_i)

        outlet = Substance(
            inlet.name,
            inlet.composition,
            parameters={
                gtep.m: inlet.parameters[gtep.m],
            },
            functions=inlet.functions,
        )
        if gtep.eo in inlet.parameters:
            outlet.parameters["oxidizer"] = inlet.parameters["oxidizer"]
            outlet.parameters[gtep.eo] = inlet.parameters[gtep.eo]

        if gtep.titi in self.parameters and gtep.pipi in self.parameters:
            outlet.parameters[gtep.TT] = inlet.parameters[gtep.TT] * self.parameters[gtep.titi]
            outlet.parameters[gtep.PP] = inlet.parameters[gtep.PP] * self.parameters[gtep.pipi]
        elif gtep.effeff in self.parameters and gtep.titi in self.parameters:
            outlet.parameters[gtep.TT] = inlet.parameters[gtep.TT] * self.parameters[gtep.titi]
            outlet.parameters[gtep.PP] = inlet.parameters[gtep.PP] * ((outlet.parameters[gtep.TT] / inlet.parameters[gtep.TT] - 1) * self.parameters[gtep.effeff] + 1) ** (k_i / (k_i - 1))
        elif gtep.effeff in self.parameters and gtep.pipi in self.parameters:
            outlet.parameters[gtep.TT] = inlet.parameters[gtep.TT] * (1 + (self.parameters[gtep.pipi] ** ((k_i - 1) / k_i) - 1) / self.parameters[gtep.effeff])
            outlet.parameters[gtep.PP] = inlet.parameters[gtep.PP] * self.parameters[gtep.pipi]
        else:
            raise ArithmeticError(f"{self.parameters=}")

        outlet = Node.calculate_substance(outlet)

        return {
            gtep.effeff: self.total_efficiency(inlets, [outlet]),
            gtep.titi: self.total_temperature_ratio(inlets, [outlet]),
            gtep.pipi: self.total_pressure_ratio(inlets, [outlet]),
        }, (outlet,)

    def calculate(self, inlets: tuple[Substance]) -> tuple[dict[str, float], tuple[Substance]]:
        prediction, _ = self.predict(inlets)

        inlet = self.get_inlets(inlets)[self.N_INLETS - 1]

        outlet = Substance(
            inlet.name,
            inlet.composition,
            parameters={
                gtep.m: inlet.parameters[gtep.m],
            },
            functions=inlet.functions,
        )

        if gtep.eo in inlet.parameters:
            outlet.parameters["oxidizer"] = inlet.parameters["oxidizer"]
            outlet.parameters[gtep.eo] = inlet.parameters[gtep.eo]

        args: dict[str, Any] = {"inlets": (inlet,), "outlets": (outlet,), **self.parameters}  # НУ
        x0 = [prediction[v] for v in self.variables if v not in self.parameters]

        result = root(self._equations, x0, args, method="hybr")

        outlet.parameters[gtep.TT], outlet.parameters[gtep.PP] = inlet.parameters[gtep.TT] * self.parameters.get(gtep.titi, float(result.x[0])), inlet.parameters[gtep.PP] * self.parameters.get(gtep.pipi, float(result.x[0]))
        outlet = Node.calculate_substance(outlet)

        effeff = self.parameters.get(gtep.effeff, self.total_efficiency(inlets, [outlet]))
        titi = self.parameters.get(gtep.titi, self.total_temperature_ratio(inlets, [outlet]))
        pipi = self.parameters.get(gtep.pipi, self.total_pressure_ratio(inlets, [outlet]))

        return {
            gtep.effeff: effeff,
            gtep.titi: titi,
            gtep.pipi: pipi,
            gtep.power: self.power(inlets, [outlet]),
        }, (outlet,)

    @classmethod
    def total_efficiency(cls, inlets: tuple[Substance], outlets: tuple[Substance]) -> float:
        """Адиабатический КПД"""
        inlet, outlet = cls.get_inlets(inlets)[cls.N_INLETS - 1], cls.get_outlets(outlets)[cls.N_OUTLETS - 1]

        titi = outlet.parameters[gtep.TT] / inlet.parameters[gtep.TT]
        pipi = outlet.parameters[gtep.PP] / inlet.parameters[gtep.PP]

        ranges = {
            gtep.TT: (inlet.parameters[gtep.TT], outlet.parameters[gtep.TT]),
            gtep.PP: (inlet.parameters[gtep.PP], outlet.parameters[gtep.PP]),
            gtep.eo: (inlet.parameters.get(gtep.eo, 0), outlet.parameters.get(gtep.eo, 0)),
        }
        gc, _ = integral_average(inlet.functions[gtep.gc], **ranges)
        hcp, _ = integral_average(inlet.functions[gtep.hcp], **ranges)
        k = adiabatic_index(gc, hcp)

        return (pipi ** ((k - 1) / k) - 1) / (titi - 1)

    @classmethod
    def total_temperature_ratio(cls, inlets: tuple[Substance], outlets: tuple[Substance]) -> float:
        """Степень повышения полной температуры"""
        inlet, outlet = cls.get_inlets(inlets)[cls.N_INLETS - 1], cls.get_outlets(outlets)[cls.N_OUTLETS - 1]

        return outlet.parameters.get(gtep.TT, nan) / inlet.parameters.get(gtep.TT, nan)

    @classmethod
    def total_pressure_ratio(cls, inlets: tuple[Substance], outlets: tuple[Substance]) -> float:
        """Степень повышения полного давления"""
        inlet, outlet = cls.get_inlets(inlets)[cls.N_INLETS - 1], cls.get_outlets(outlets)[cls.N_OUTLETS - 1]

        return outlet.parameters.get(gtep.PP, nan) / inlet.parameters.get(gtep.PP, nan)

    @classmethod
    def power(cls, inlets: tuple[Substance], outlets: tuple[Substance]) -> float:
        """Мощность"""
        inlet, outlet = cls.get_inlets(inlets)[cls.N_INLETS - 1], cls.get_outlets(outlets)[cls.N_OUTLETS - 1]

        ranges = {
            gtep.TT: (inlet.parameters[gtep.TT], outlet.parameters[gtep.TT]),
            gtep.PP: (inlet.parameters[gtep.PP], outlet.parameters[gtep.PP]),
            gtep.eo: (inlet.parameters.get(gtep.eo, 0), outlet.parameters.get(gtep.eo, 0)),
        }
        hcp, _ = integral_average(inlet.functions[gtep.hcp], **ranges)

        return inlet.parameters[gtep.m] * hcp * (outlet.parameters[gtep.TT] - inlet.parameters[gtep.TT])


if __name__ == "__main__":
    from gte.fixtures import air, exhaust

    test_cases = (
        # compressor
        {"parameters": {gtep.pipi: 6, gtep.effeff: 0.85}, "inlets": [air]},
        {"parameters": {gtep.pipi: 6, gtep.titi: 1.775}, "inlets": [air]},
        {"parameters": {gtep.effeff: 0.85, gtep.titi: 1.775}, "inlets": [air]},
        # turbine
        {"parameters": {gtep.effeff: 1 / 0.9, gtep.titi: 1 / 1.775}, "inlets": [exhaust]},
        {"parameters": {gtep.pipi: 1 / 4.0, gtep.titi: 1 / 1.775}, "inlets": [exhaust]},
        {"parameters": {gtep.effeff: 1 / 0.9, gtep.pipi: 1 / 4.0}, "inlets": [exhaust]},
    )
    for test_case in test_cases:
        r = Rotor("test", test_case["parameters"])

        print(f"{r.is_solvable=}")

        vars, outlets = r.calculate(test_case["inlets"])

        for outlet in outlets:
            for k, v in outlet.parameters.items():
                print(f"{k:25}: {v:.4f}")
        print(vars)

        print(f"{r.validate(vars, test_case["inlets"], outlets) = }")
        print(f"{r.check_real(test_case["inlets"], outlets) = }")
        print()
