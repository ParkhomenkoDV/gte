from typing import Any

from numpy import nan
from scipy.optimize import root
from substance import Substance
from thermodynamics import T0, heat_capacity_p, heat_capacity_p_exhaust, heat_capacity_p_exhaust_eo1

try:
    from ...checks import check_temperature
    from ...config.config import parameters as gtep
    from ...errors import TYPE_ERROR
    from ...utils.utils import Function, integrate
    from ..node import Node
except ImportError:
    import os
    import sys

    sys.path.insert(0, os.getcwd())

    from gte.checks import check_temperature
    from gte.config.config import parameters as gtep
    from gte.errors import TYPE_ERROR
    from gte.nodes.node import Node
    from gte.utils.utils import Function, integrate


class Burner(Node):
    """Камера сгорания"""

    variables: tuple[str, str] = (gtep.efficiency, gtep.pipi)
    N_INLETS, N_OUTLETS = 1 + 1, 1  # fuel + inlet, outlet

    __slots__ = ()  # нет новых атрибутов

    @classmethod
    def validate_fuel(cls, fuel: Substance) -> None:
        """Проверка параметров горючего"""
        if len(fuel.composition) == 0:
            raise ValueError(f"{fuel.composition=} must be not empty")

        if not check_temperature(fuel.parameters[gtep.TT]):
            return ValueError(f"fuel {gtep.TT} {fuel.parameters[gtep.TT]}")

        stoichiometry = fuel.parameters.get("stoichiometry")
        if stoichiometry is None:
            raise KeyError("fuel has not parameter 'stoichiometry'")
        if not isinstance(stoichiometry, (int, float)):
            raise TypeError(TYPE_ERROR.format(f"{type(stoichiometry)=}", float))

        lower_heat = fuel.parameters.get("lower_heat")
        if lower_heat is None:
            raise KeyError("fuel has not parameter 'lower_heat'")
        if not isinstance(lower_heat, (int, float)):
            raise TypeError(TYPE_ERROR.format(f"{type(lower_heat)=}", float))

        if fuel.functions.get(gtep.gc) is None:
            raise KeyError(f"fuel has not function '{gtep.gc}'")

    def __init__(self, name: str, parameters: dict[str, float]):
        Node.__init__(self, name, parameters)

    @classmethod
    def _equations(cls, x: tuple[float], kwargs: dict[str, Any]) -> tuple[float, float]:
        """
        (m_i * enthalpy_i) + m_f * (Q*efficiency + enthalpy_f) = (m_i + m_f) * enthalpy_o
        pipi = P*_outlet / P*_inlet
        """
        if not kwargs:
            return ()

        (fuel, inlet), (outlet,) = kwargs["inlets"], kwargs["outlets"]

        efficiency, pipi = kwargs.get(gtep.efficiency), kwargs.get(gtep.pipi)
        outlet_TT, outlet_PP = outlet.parameters.get(gtep.TT, x[0]), outlet.parameters.get(gtep.PP, x[1])

        return (
            (
                outlet.parameters[gtep.m]
                * integrate(
                    outlet.functions[gtep.hcp],
                    **{
                        gtep.TT: (T0 + 15, outlet_TT),
                        gtep.PP: (101_325, outlet_PP),
                        gtep.eo: (outlet.parameters[gtep.eo], outlet.parameters[gtep.eo]),
                    },
                )[0]
            )
            - (inlet.parameters[gtep.m] * inlet.parameters.get("enthalpy", nan))
            - fuel.parameters[gtep.m] * (fuel.parameters.get("enthalpy", nan) + efficiency * fuel.parameters.get("lower_heat", nan)),
            outlet_PP - inlet.parameters[gtep.PP] * pipi,
        )

    def predict(self, inlets: tuple[Substance]) -> tuple[dict[str, float], tuple[Substance]]:
        (fuel, inlet) = self.get_inlets(inlets)

        Node.validate_substance(fuel)
        Node.validate_substance(inlet)
        self.validate_fuel(fuel)

        hcp_i: float = inlet.functions[gtep.hcp](inlet.parameters)
        hc_f: float = fuel.functions[gtep.hc](fuel.parameters)

        T15 = T0 + 15  # начальная температура измерения теплоемкости энтальпии

        outlet = Substance(
            "outlet",
            parameters={
                gtep.m: inlet.parameters[gtep.m] + fuel.parameters[gtep.m],
                gtep.TT: T15
                + (inlet.parameters[gtep.m] * hcp_i * (inlet.parameters[gtep.TT] - T15) + fuel.parameters[gtep.m] * (hc_f * (fuel.parameters[gtep.TT] - T15) + fuel.parameters["lower_heat"] * self.parameters[gtep.efficiency]))
                / (inlet.parameters[gtep.m] + fuel.parameters[gtep.m])
                / hcp_i,  # TODO: hcp_exhaust
                gtep.PP: inlet.parameters[gtep.PP] * self.parameters[gtep.pipi],
            },
            functions={
                gtep.gc: fuel.functions[gtep.gc],
            },
        )

        return self.parameters, (outlet,)

    def calculate(self, inlets: tuple[Substance]) -> tuple[dict[str, float], tuple[Substance]]:
        _, outlets_ = self.predict(inlets)

        (fuel, inlet) = self.get_inlets(inlets)

        outlet = Substance(
            "exhaust",
            parameters={
                gtep.m: inlet.parameters[gtep.m] + fuel.parameters[gtep.m],
                gtep.PP: inlet.parameters[gtep.PP] * self.parameters[gtep.pipi],
            },
            functions={
                gtep.gc: fuel.functions[gtep.gc],
            },
        )

        H2O = fuel.composition.get("H2O", 0)  # массовая доля волы в смеси
        outlet.functions[gtep.hcp] = Function(
            lambda total_temperature, excess_oxidizing: heat_capacity_p_exhaust(
                heat_capacity_p_exhaust_eo1(total_temperature, fuel.composition),
                inlet.functions[gtep.hcp]({gtep.eo: excess_oxidizing, gtep.TT: total_temperature, gtep.PP: outlet.parameters[gtep.PP]}),
                heat_capacity_p("H2O", total_temperature),
                excess_oxidizing,
                fuel.parameters["stoichiometry"],
                H2O,
            ),
            name=gtep.hcp,
            args=(gtep.TT, gtep.eo),
        )

        if gtep.eo in inlet.parameters:  # exhaust
            outlet.parameters["oxidizer"] = inlet.parameters["oxidizer"]
            outlet.parameters[gtep.eo] = outlet.parameters["oxidizer"] / (inlet.parameters["oxidizer"] / inlet.parameters[gtep.eo] + fuel.parameters[gtep.m] * fuel.parameters["stoichiometry"])
        else:  # oxidizer
            outlet.parameters["oxidizer"] = inlet.parameters[gtep.m]
            outlet.parameters[gtep.eo] = outlet.parameters["oxidizer"] / (fuel.parameters[gtep.m] * fuel.parameters["stoichiometry"])

        inlet.parameters["enthalpy"], _ = integrate(inlet.functions[gtep.hcp], **{gtep.TT: (T0 + 15, inlet.parameters[gtep.TT]), gtep.PP: (101325, inlet.parameters[gtep.PP]), gtep.eo: (1, inlet.parameters.get(gtep.eo, 1))})
        fuel.parameters["enthalpy"], _ = integrate(fuel.functions[gtep.hc], **{gtep.TT: (T0 + 15, fuel.parameters[gtep.TT])})

        args: dict[str, Any] = {"inlets": (fuel, inlet), "outlets": (outlet,), **self.parameters}  # НУ
        x0 = (outlets_[0].parameters[gtep.TT], outlets_[0].parameters[gtep.PP])

        result = root(self._equations, x0, args, method="hybr")

        outlet.parameters[gtep.TT], outlet.parameters[gtep.PP] = float(result.x[0]), float(result.x[1])

        outlet = Node.calculate_substance(outlet)

        efficiency = self.parameters.get(gtep.efficiency, self.efficiency(inlet, fuel, outlet))
        pipi = self.parameters.get(gtep.pipi, self.total_pressure_ratio(inlet, fuel, outlet))

        return {
            gtep.efficiency: efficiency,
            gtep.pipi: pipi,
        }, (outlet,)

    @classmethod
    def efficiency(cls, inlet: Substance, fuel: Substance, outlet: Substance) -> float:
        """КПД полноты сгорания топлива"""
        Node.validate_substance(inlet)
        Node.validate_substance(fuel)
        cls.validate_fuel(fuel)

        inlet_enthalpy, _ = integrate(inlet.functions[gtep.hcp], **{gtep.eo: (inlet.parameters.get(gtep.eo, 1), inlet.parameters.get(gtep.eo, 1)), gtep.TT: (T0 + 15, inlet.parameters[gtep.TT]), gtep.PP: (101325, inlet.parameters[gtep.PP])})
        fuel_enthalpy, _ = integrate(fuel.functions[gtep.hc], **{gtep.TT: (T0 + 15, fuel.parameters[gtep.TT])})
        outlet_enthalpy, _ = integrate(
            outlet.functions[gtep.hcp],
            **{
                gtep.eo: (outlet.parameters[gtep.eo], outlet.parameters[gtep.eo]),
                gtep.TT: (T0 + 15, outlet.parameters[gtep.TT]),
                gtep.PP: (101_325, outlet.parameters[gtep.PP]),
            },
        )

        return (outlet.parameters[gtep.m] * outlet_enthalpy - inlet.parameters[gtep.m] * inlet_enthalpy - fuel.parameters[gtep.m] * fuel_enthalpy) / (fuel.parameters[gtep.m] * fuel.parameters["lower_heat"])

    @classmethod
    def total_pressure_ratio(cls, inlet: Substance, fuel: Substance, outlet: Substance) -> float:
        """Коэф. сохранения давления"""
        Node.validate_substance(inlet)
        Node.validate_substance(fuel)
        cls.validate_fuel(fuel)

        return outlet.parameters[gtep.PP] / inlet.parameters[gtep.PP]


if __name__ == "__main__":
    from gte.fixtures import air, kerosene

    air.parameters[gtep.TT] = 600
    air.parameters[gtep.PP] = 101325 * 6

    inlets = [kerosene, air]

    b = Burner("test", {gtep.efficiency: 0.99, gtep.pipi: 0.95})
    print(f"{b.is_solvable=}")

    vars, outlets = b.calculate(inlets)

    for inlet in inlets:
        for k, v in inlet.parameters.items():
            print(f"{k:25}: {v:.4f}")
    print(vars)
    for outlet in outlets:
        for k, v in outlet.parameters.items():
            print(f"{k:25}: {v:.4f}")

    print(f"{b.validate(vars, inlets, outlets) = }")
    print(f"{b.check_real(inlets, outlets) = }")
    print()
