from copy import deepcopy
from typing import Any

from substance import Substance

try:
    from ...config.config import parameters as gtep
    from ...errors import TYPE_ERROR
    from ..node import Node
except ImportError:
    import os
    import sys

    sys.path.insert(0, os.getcwd())

    from gte.config.config import parameters as gtep
    from gte.errors import TYPE_ERROR
    from gte.nodes.node import Node


class Splitter(Node):
    """Камера отбора"""

    variables: tuple[str] = ("splits",)
    N_INLETS, N_OUTLETS = 1, -1

    __slots__ = ()  # нет новых атрибутов

    def __init__(self, name: str, parameters: dict[str, float]):
        Node.__init__(self, name, parameters)

    @classmethod
    def _equations(cls, x: tuple[float], kwargs: dict[str, Any]) -> tuple[float, float, float]:
        """
        total_m = sum(m)
        """
        if not kwargs:
            return ()

        (inlet,), outlets = kwargs["inlets"], kwargs["outlets"]

        return (inlet.parameters[gtep.m] - sum(outlet.parameters[gtep.m] for outlet in outlets),)

    def predict(self, inlets: tuple[Substance]) -> tuple[dict[str, float], tuple[Substance]]:
        (inlet,) = self.get_inlets(inlets)

        Node.validate_substance(inlet)

        inlet = Node.calculate_substance(inlet)

        splits = self.parameters["splits"]
        if not isinstance(splits, (tuple, list)):
            raise TypeError(TYPE_ERROR.format(f"{type(splits)}", tuple))
        for split in splits:
            if not isinstance(split, (int, float)):
                raise TypeError(TYPE_ERROR.format(f"{type(split)}", float))

        total = sum(splits)  # общая масса

        outlets = [None] * len(splits)  # malloc
        for i, split in enumerate(splits):
            fraction = split / total  # нормализация

            outlet = deepcopy(inlet)
            outlet.parameters[gtep.m] *= fraction
            outlets[i] = outlet

        return self.parameters, tuple(outlets)

    def calculate(self, inlets: tuple[Substance]) -> tuple[dict[str, float], tuple[Substance]]:
        return self.predict(inlets)


if __name__ == "__main__":
    from gte.fixtures import air

    inlets = [air]

    s = Splitter("test", {"splits": [1, 3, 6]})
    print(f"{s.is_solvable=}")

    vars, outlets = s.calculate(inlets)

    for inlet in inlets:
        for k, v in inlet.parameters.items():
            print(f"{k:25}: {v:.4f}")
    print(vars)
    for outlet in outlets:
        for k, v in outlet.parameters.items():
            print(f"{k:25}: {v:.4f}")

    print(f"{s.validate(vars, inlets, outlets) = }")
    print(f"{s.check_real(inlets, outlets) = }")
    print()
