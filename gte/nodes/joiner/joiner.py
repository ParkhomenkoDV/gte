from typing import Any

from substance import Substance

try:
    from ...config.config import parameters as gtep
    from ...utils.utils import Function
    from ..node import Node
except ImportError:
    import os
    import sys

    sys.path.insert(0, os.getcwd())

    from gte.config.config import parameters as gtep
    from gte.nodes.node import Node
    from gte.utils.utils import Function


def mix(*substances: tuple[Substance]) -> Substance:
    names: list[str] = []
    gc_args, hcp_args = set(), set()
    oxidizer, required = 0, 0  # окислитель, теоретически необходимое количество окислителя
    m, m_hcp, m_t_hcp, m_p = 0, 0, 0, 0
    for substance in substances:
        Node.validate_substance(substance)

        gc_args.update(substance.functions[gtep.gc].args)
        hcp_args.update(substance.functions[gtep.hcp].args)

        names.append(substance.name)
        hcp = substance.functions[gtep.hcp](substance.parameters)
        m += substance.parameters[gtep.m]
        oxidizer += substance.parameters["oxidizer"] if gtep.eo in substance.parameters else substance.parameters[gtep.m]
        required += substance.parameters.get("oxidizer", 0) / substance.parameters.get(gtep.eo, 1)  # 0 for oxidizer
        m_hcp += substance.parameters[gtep.m] * hcp
        m_t_hcp += substance.parameters[gtep.m] * substance.parameters[gtep.TT] * hcp
        m_p += substance.parameters[gtep.m] * substance.parameters[gtep.PP]

    def f_gc(**kwargs) -> float:
        result = 0
        for inlet in substances:
            gc = inlet.functions[gtep.gc](kwargs)
            result += inlet.parameters[gtep.m] * gc
        return result / m

    def f_hcp(**kwargs) -> float:
        result = 0
        for inlet in substances:
            hcp = inlet.functions[gtep.hcp](kwargs)
            result += inlet.parameters[gtep.m] * inlet.parameters[gtep.TT] * hcp
        return result / m_hcp

    outlet = Substance(
        "+".join(names),
        {},  # TODO
        parameters={
            gtep.m: m,
            gtep.TT: m_t_hcp / m_hcp,
            gtep.PP: m_p / m,
        },
        functions={
            gtep.gc: Function(f_gc, name=gtep.gc, args=tuple(gc_args)),
            gtep.hcp: Function(f_hcp, name=gtep.hcp, args=tuple(hcp_args)),
        },
    )
    if required != 0:
        outlet.parameters["oxidizer"] = oxidizer
        outlet.parameters[gtep.eo] = oxidizer / required

    return Node.calculate_substance(outlet)


class Joiner(Node):
    """Камера смешения"""

    variables: tuple[str] = ()
    N_INLETS, N_OUTLETS = -1, 1

    __slots__ = ()  # нет новых атрибутов

    def __init__(self, name: str, parameters: dict[str, float]):
        Node.__init__(self, name, parameters)

    @classmethod
    def _equations(cls, x: tuple[float], kwargs: dict[str, Any]) -> tuple[float, float]:
        """
        m_outlet = m_inlet_0 + m_inlet_1 + ...
        T*_outlet = (m_inlet_0 * hcp_inlet_0 * T*_inlet_0 + m_inlet_1 * hcp_inlet_1 * T*_inlet_1 + ...) / (m_inlet_0 + m_inlet_1 + ...)
        P*_outlet = (m_inlet_0 * P*_inlet_0 + m_inlet_1 * P*_inlet_1 + ...) / (m_inlet_0 + m_inlet_1 + ...)
        """
        if not kwargs:
            return ()

        inlets, (outlet,) = kwargs["inlets"], kwargs["outlets"]

        outlet_want = mix(*inlets)

        return (
            outlet.parameters[gtep.m] - outlet_want.parameters[gtep.m],
            outlet.parameters[gtep.TT] - outlet_want.parameters[gtep.TT],
            outlet.parameters[gtep.PP] - outlet_want.parameters[gtep.PP],
        )

    def predict(self, inlets: tuple[Substance]) -> tuple[dict[str, float], tuple[Substance]]:
        inlets = self.get_inlets(inlets)
        outlet = mix(*inlets)
        return self.parameters, (outlet,)

    def calculate(self, inlets: tuple[Substance]) -> tuple[dict[str, float], tuple[Substance]]:
        return self.predict(inlets)


if __name__ == "__main__":
    from gte.fixtures import air, exhaust

    substances = [air, exhaust]

    j = Joiner("test", {})
    print(f"{j.is_solvable=}")

    vars, outlets = j.calculate(substances)

    for inlet in substances:
        for k, v in inlet.parameters.items():
            print(f"{k:25}: {v:.4f}")
    print(vars)
    for outlet in outlets:
        for k, v in outlet.parameters.items():
            print(f"{k:<25}: {v:.4f}")

    print(f"{j.validate(vars, substances, outlets) = }")
    print(f"{j.check_real(substances, outlets) = }")
    print()
