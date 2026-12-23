from typing import Any

from substance import Substance

try:
    from ...config.config import parameters as gtep
    from ..node import Node
except ImportError:
    import os
    import sys

    sys.path.insert(0, os.getcwd())

    from gte.config.config import parameters as gtep
    from gte.nodes.node import Node


class Channel(Node):
    """Канал"""

    variables: tuple[str, str] = (gtep.titi, gtep.pipi)
    N_INLETS, N_OUTLETS = 1, 1

    __slots__ = ()  # нет новых атрибутов

    def __init__(self, name: str, parameters: dict[str, float]):
        Node.__init__(self, name, parameters)

    @classmethod
    def _equations(cls, x: tuple[float], kwargs: dict[str, Any]) -> tuple[float, float]:
        """
        ti* = T*_outlet / T*_inlet
        pi* = P*_outlet / P*_inlet
        """
        if not kwargs:
            return ()

        titi, pipi = kwargs[gtep.titi], kwargs[gtep.pipi]

        (inlet,), (outlet,) = kwargs["inlets"], kwargs["outlets"]

        return (
            titi - outlet.parameters[gtep.TT] / inlet.parameters[gtep.TT],
            pipi - outlet.parameters[gtep.PP] / inlet.parameters[gtep.PP],
        )

    def predict(self, inlets: tuple[Substance]) -> tuple[dict[str, float], tuple[Substance]]:
        (inlet,) = self.get_inlets(inlets)

        Node.validate_substance(inlet)

        outlet = Substance(
            inlet.name,
            inlet.composition,
            parameters={
                gtep.m: inlet.parameters[gtep.m],
                gtep.TT: inlet.parameters[gtep.TT] * self.parameters[gtep.titi],
                gtep.PP: inlet.parameters[gtep.PP] * self.parameters[gtep.pipi],
            },
            functions=inlet.functions,
        )
        if gtep.eo in inlet.parameters:
            outlet.parameters["oxidizer"] = inlet.parameters["oxidizer"]
            outlet.parameters[gtep.eo] = inlet.parameters[gtep.eo]

        outlet = Node.calculate_substance(outlet)

        return self.parameters, (outlet,)

    def calculate(self, inlets: tuple[Substance]) -> tuple[dict[str, float], tuple[Substance]]:
        return self.predict(inlets)

    @classmethod
    def total_temperature_ratio(cls, inlets: tuple[Substance], outlets: tuple[Substance]) -> float:
        """Степень повышения полной температуры"""
        (inlet,), (outlet,) = cls.get_inlets(inlets), cls.get_outlets(outlets)

        return outlet.parameters[gtep.TT] / inlet.parameters[gtep.TT]

    @classmethod
    def total_pressure_ratio(cls, inlets: tuple[Substance], outlets: tuple[Substance]) -> float:
        """Степень повышения полного давления"""
        (inlet,), (outlet,) = cls.get_inlets(inlets), cls.get_outlets(outlets)

        return outlet.parameters[gtep.PP] / inlet.parameters[gtep.PP]


if __name__ == "__main__":
    from gte.fixtures import air

    inlets = [air]

    ch = Channel("test", {gtep.pipi: 0.95, gtep.titi: 1.05})
    print(f"{ch.is_solvable=}")

    vars, outlets = ch.calculate(inlets)

    for inlet in inlets:
        for k, v in inlet.parameters.items():
            print(f"{k:25}: {v:.4f}")
    print(vars)
    for outlet in outlets:
        for k, v in outlet.parameters.items():
            print(f"{k:<25}: {v:.4f}")

    print(f"{ch.validate(vars, inlets, outlets) = }")
    print(f"{ch.check_real(inlets, outlets) = }")
    print()
