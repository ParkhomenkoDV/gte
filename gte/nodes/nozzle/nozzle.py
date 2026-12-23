from typing import Any

from numpy import nan
from scipy.optimize import root
from substance import Substance
from thermodynamics import adiabatic_index

try:
    from ...config.config import parameters as gtep
    from ...utils.utils import integral_average
    from ..node import Node
except ImportError:
    import os
    import sys

    sys.path.insert(0, os.getcwd())

    from gte.config.config import parameters as gtep
    from gte.nodes.node import Node
    from gte.utils.utils import integral_average


class Nozzle(Node):
    """Выходное устройство"""

    variables: tuple[str, str] = (gtep.efficiency, gtep.pipi)
    N_INLETS, N_OUTLETS = 1, 1

    __slots__ = ()  # нет новых атрибутов

    def __init__(self, name: str, parameters: dict[str, float]):
        Node.__init__(self, name, parameters)

    @classmethod
    def _equations(cls, x: tuple[float], kwargs: dict[str, Any]) -> tuple[float, float]:
        """
        pi* = P*_outlet / P*_inlet
        """
        if not kwargs:
            return ()

        pipi = kwargs[gtep.pipi]

        (inlet,), (outlet,) = kwargs["inlets"], kwargs["outlets"]

        return (pipi - outlet.parameters[gtep.PP] / inlet.parameters[gtep.PP],)

    def predict(self, inlets: tuple[Substance]) -> tuple[dict[str, float], tuple[Substance]]:
        (inlet,) = self.get_inlets(inlets)

        Node.validate_substance(inlet)

        gc_i = inlet.functions[gtep.gc](inlet.parameters)
        hcp_i = inlet.functions[gtep.hcp](inlet.parameters)
        k_i = adiabatic_index(gc_i, hcp_i)

        outlet = Substance(
            inlet.name,
            inlet.composition,
            parameters={
                gtep.m: inlet.parameters[gtep.m],
                gtep.TT: inlet.parameters[gtep.TT],
            },
            functions=inlet.functions,
        )
        if gtep.eo in inlet.parameters:
            outlet.parameters["oxidizer"] = inlet.parameters["oxidizer"]
            outlet.parameters[gtep.eo] = inlet.parameters[gtep.eo]

        outlet.parameters[gtep.PP] = inlet.parameters[gtep.PP] * self.parameters[gtep.pipi]
        outlet.parameters[gtep.c] = self.parameters[gtep.efficiency] * (2 * hcp_i * outlet.parameters[gtep.TT] * (1 - self.parameters[gtep.pipi] ** ((k_i - 1) / k_i))) ** 0.5

        return {**self.parameters, gtep.force: inlet.parameters[gtep.m] * outlet.parameters[gtep.c]}, (outlet,)

    def calculate(self, inlets: tuple[Substance]) -> tuple[dict[str, float], tuple[Substance]]:
        prediction, outlets_ = self.predict(inlets)

        (inlet,) = self.get_inlets(inlets)

        outlet = Substance(
            inlet.name,
            inlet.composition,
            parameters={
                gtep.m: inlet.parameters[gtep.m],
                gtep.TT: inlet.parameters[gtep.TT],
                gtep.PP: inlet.parameters[gtep.PP] * self.parameters[gtep.pipi],
            },
            functions=inlet.functions,
        )
        if gtep.eo in inlet.parameters:
            outlet.parameters["oxidizer"] = inlet.parameters["oxidizer"]
            outlet.parameters[gtep.eo] = inlet.parameters[gtep.eo]

        args: dict[str, Any] = {"inlets": (inlet,), "outlets": (outlet,), **self.parameters}  # НУ
        x0 = [outlets_[0].parameters[gtep.PP]] + [prediction[v] for v in self.variables if v not in self.parameters]

        result = root(self._equations, x0, args, method="hybr")
        outlet.parameters[gtep.PP] = float(result.x[0])
        for i, v in enumerate((v for v in self.variables if v not in self.parameters), start=1):
            self.parameters[v] = float(result.x[i])

        outlet = Node.calculate_substance(outlet)

        ranges = {
            gtep.TT: (inlet.parameters[gtep.TT], outlet.parameters[gtep.TT]),
            gtep.PP: (inlet.parameters[gtep.PP], outlet.parameters[gtep.PP]),
            gtep.eo: (inlet.parameters.get(gtep.eo, 0), outlet.parameters.get(gtep.eo, 0)),
        }
        hcp, _ = integral_average(inlet.functions[gtep.hcp], **ranges)
        k = adiabatic_index(inlet.parameters[gtep.gc], hcp)

        outlet.parameters[gtep.c] = self.parameters[gtep.efficiency] * (2 * hcp * outlet.parameters[gtep.TT] * (1 - self.parameters[gtep.pipi] ** ((k - 1) / k))) ** 0.5
        outlet.parameters[gtep.T] = outlet.parameters[gtep.TT] - outlet.parameters[gtep.c] ** 2 / (2 * outlet.parameters[gtep.hcp])

        force = self.force((inlet,), (outlet,))

        return {**self.parameters, gtep.force: force}, (outlet,)

    @classmethod
    def efficiency(cls, inlets: tuple[Substance], outlets: tuple[Substance]) -> float:
        """КПД сохранения скорости"""
        (inlet,), (outlet,) = cls.get_inlets(inlets), cls.get_outlets(outlets)

        pipi = cls.total_pressure_ratio(inlets, outlets)  # + проверка
        ranges = {
            gtep.TT: (inlet.parameters[gtep.TT], outlet.parameters[gtep.TT]),
            gtep.PP: (inlet.parameters[gtep.PP], outlet.parameters[gtep.PP]),
            gtep.eo: (inlet.parameters.get(gtep.eo, 0), outlet.parameters.get(gtep.eo, 0)),
        }
        hcp, _ = integral_average(inlet.functions[gtep.hcp], **ranges)
        k = adiabatic_index(inlet.parameters[gtep.gc], hcp)

        return outlet.parameters.get(gtep.c, nan) / (2 * hcp * outlet.parameters[gtep.TT] * (1 - pipi ** ((k - 1) / k))) ** 0.5

    @classmethod
    def total_pressure_ratio(cls, inlets: tuple[Substance], outlets: tuple[Substance]) -> float:
        """Степень повышения полного давления"""
        (inlet,), (outlet,) = cls.get_inlets(inlets), cls.get_outlets(outlets)

        return outlet.parameters[gtep.PP] / inlet.parameters[gtep.PP]

    @classmethod
    def force(cls, inlets: tuple[Substance], outlets: tuple[Substance]) -> float:
        """Реактивная сила"""
        (outlet,) = cls.get_outlets(outlets)

        return outlet.parameters.get(gtep.m, nan) * outlet.parameters.get(gtep.c, nan)


if __name__ == "__main__":
    from gte.fixtures import exhaust

    exhaust.parameters[gtep.TT] = 1200
    exhaust.parameters[gtep.PP] = 101325 * 2

    inlets = [exhaust]

    n = Nozzle("test", {gtep.pipi: 1 / 1.8, gtep.efficiency: 0.99})
    print(f"{n.is_solvable=}")

    vars, outlets = n.calculate(inlets)

    for inlet in inlets:
        for k, v in inlet.parameters.items():
            print(f"{k:25}: {v:.4f}")
    print(vars)
    for outlet in outlets:
        for k, v in outlet.parameters.items():
            print(f"{k:25}: {v:.4f}")

    print(f"{n.validate(vars, inlets, outlets) = }")
    print(f"{n.check_real(inlets, outlets) = }")
    print()
