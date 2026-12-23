import json
from abc import ABC, abstractmethod
from collections.abc import Generator
from itertools import product
from typing import Any

from numpy import isnan
from substance import Substance
from thermodynamics import adiabatic_index, critical_sonic_velocity

try:  # Попытка относительного импорта для удаленного пакета
    from ..checks import check_efficiency, check_excess_oxidizing, check_mass_flow, check_power, check_pressure, check_pressure_ratio, check_temperature
    from ..config.config import EPSREL
    from ..config.config import parameters as gtep
    from ..errors import SUBSTANCE_ATTRIBUTE_ERROR, TYPE_ERROR
    from ..utils.utils import Function, Solvable
except ImportError:  # Резервный абсолютный импорт для локального запуска
    import os
    import sys

    sys.path.insert(0, os.getcwd())

    from gte.checks import check_efficiency, check_excess_oxidizing, check_mass_flow, check_power, check_pressure, check_pressure_ratio, check_temperature
    from gte.config.config import EPSREL
    from gte.config.config import parameters as gtep
    from gte.errors import SUBSTANCE_ATTRIBUTE_ERROR, TYPE_ERROR
    from gte.utils.utils import Function, Solvable


class Node(ABC):
    """
    Абстрактный базовый класс узла ГТД

    Attributes:
        class:
            variables: Кортеж названий переменных узла
            N_INLETS, N_OUTLETS: Обязательное количество входных/выходных веществ (-1 = любое)
        object:
            name: Имя узла
            parameters: Словарь с параметрами узла
            requirements: Требования к потоку
    """

    variables: tuple[str, ...]  # переменные узла
    N_INLETS, N_OUTLETS = -1, -1

    __slots__ = ("name", "parameters", "requirements")

    def __init__(self, name: str, parameters: dict[str, float]) -> None:
        """Инициализация объекта узла ГТД"""
        self.name: str = name
        self.parameters: dict[str, float] = parameters
        self.requirements: list = []

    def __repr__(self) -> str:
        return f"{self.__class__.__name__}={self.name}"

    def __setattr__(self, name: str, value) -> None:
        """Валидации цстановки аттрибутов"""
        if name == "name":
            if not isinstance(value, str):
                raise TypeError(TYPE_ERROR.format(f"type({name})={type(value)}", str))
        elif name == "parameters":
            if not isinstance(value, dict):
                raise TypeError(TYPE_ERROR.format(f"type({name})={type(value)}", dict))
            for parameter, v in value.items():
                if parameter not in self.variables:
                    raise ValueError(f"{parameter=} not in {self.variables}")
                if not isinstance(v, (float, int, tuple, list)):
                    raise TypeError(TYPE_ERROR.format(f"type(value)={type(v)}", "numeric"))
        elif name == "requirements":
            if not isinstance(value, list):
                raise TypeError(TYPE_ERROR.format(f"type({name})={type(value)}", list))
            for requirement in value:
                if not isinstance(requirement, dict):
                    raise TypeError(TYPE_ERROR.format(f"type(requirement)={type(requirement)}", dict))
        super().__setattr__(name, value)

    def __delattr__(self, name: str) -> None:
        if name == "name":
            self.name = self.__class__.__name__
        elif name == "parameters":
            self.parameters = {}
        elif name == "requirements":
            self.requirements = []
        else:
            super().__delattr__(name)

    @classmethod
    def get_inlets(cls, substances: tuple[Substance]) -> tuple[Substance]:
        """Отбор необходимого количества входных веществ (-1 = любое количество)"""
        if not isinstance(substances, (tuple, list)):
            raise TypeError(TYPE_ERROR.format(f"{type(substances)=}", tuple))
        if cls.N_INLETS != -1 and len(substances) != cls.N_INLETS:
            raise ValueError(f"len(inlets)={len(substances)} must be = {cls.N_INLETS}")

        if cls.N_INLETS == -1:
            return tuple(substances)
        return tuple(substances[: cls.N_INLETS])

    @classmethod
    def get_outlets(cls, substances: tuple[Substance]) -> tuple[Substance]:
        """Отбор необходимого количества выходных веществ (-1 = любое количество)"""
        if not isinstance(substances, (tuple, list)):
            raise TypeError(TYPE_ERROR.format(f"{type(substances)=}", tuple))
        if cls.N_OUTLETS != -1 and len(substances) != cls.N_OUTLETS:
            raise ValueError(f"len(outlets)={len(substances)} must be = {cls.N_OUTLETS}")

        if cls.N_OUTLETS == -1:
            return tuple(substances)
        return tuple(substances[: cls.N_OUTLETS])

    def add_requirement(self, idx_substance: int, parameter: str, value: float) -> None:
        """Добавление требования к узлу"""
        if idx_substance < 0 or (self.N_OUTLETS != -1 and idx_substance >= self.N_OUTLETS):
            raise ValueError(f"{idx_substance} must be in [0, {self.N_OUTLETS}]")
        if parameter not in gtep.values():
            raise ValueError(f"{parameter=} not in {gtep.values()=}")
        if not isinstance(value, (int, float)):
            raise TypeError(TYPE_ERROR.format(f"type(value)={type(value)}", "numeric"))

        self.requirements.append({"idx_substance": idx_substance, "parameter": parameter, "value": value})

    @classmethod
    def _equations(cls, x: tuple[float], kwargs: dict[str, Any]) -> tuple[float, ...]:
        """Система уравнений узла"""
        return ()

    @property
    def imbalance(self) -> int:
        """Количество неизветсных - количество уравнений - колиество требований - количество известных"""
        return len(self.variables) - len(self._equations([], {})) - len(self.requirements) - len(self.parameters)

    @property
    def is_solvable(self) -> Solvable:
        """Проверка возможности решения"""
        dif = self.imbalance

        if dif > 0:
            return Solvable(f"need to add {dif} parameters or requirements or equations")
        elif dif < 0:
            return Solvable(f"need to delete {-dif} parameters or requirements or equations")
        else:
            return Solvable("")

    @classmethod
    def generator(cls, **parameters) -> Generator:
        """Генератор решаемых узлов"""
        for parameter, values in parameters.items():
            if parameter not in cls.variables:
                raise KeyError(f"{parameter=} not in {cls.variables}")
            if not isinstance(values, (tuple, list)):
                raise TypeError(f"{type(values)=} must be tuple")
            if len(values) == 0:
                raise ValueError(f"{len(values)=} must be > 0")

        keys = tuple(parameters.keys())
        values = tuple(parameters[key] for key in keys)
        for name, combination in enumerate(product(*values)):
            params = dict(zip(keys, combination))
            node = cls(f"{name}", params)
            solvable = node.is_solvable
            if not solvable:
                raise ArithmeticError(solvable.reason)
            yield node

    @staticmethod
    def validate_substance(substance: Substance) -> None:
        """Проверка обязательных параметров рабочего тела"""
        if not isinstance(substance, Substance):
            raise TypeError(TYPE_ERROR.format(f"{type(substance)=}", Substance))
        # validate parameters
        if gtep.m not in substance.parameters:
            raise KeyError(SUBSTANCE_ATTRIBUTE_ERROR.format(substance.name, gtep.m))
        if gtep.TT not in substance.parameters:
            raise KeyError(SUBSTANCE_ATTRIBUTE_ERROR.format(substance.name, gtep.TT))
        if gtep.PP not in substance.parameters:
            raise KeyError(SUBSTANCE_ATTRIBUTE_ERROR.format(substance.name, gtep.PP))
        if gtep.eo in substance.parameters and "oxidizer" not in substance.parameters:  # в случае наличия избытка окислителя необходимо знать массовую долю окислителя
            raise KeyError(SUBSTANCE_ATTRIBUTE_ERROR.format(substance.name, "oxidizer"))  # для перерасчета в случае смешения
        # validate functions
        tdp_keys = gtep.values()  # разрешенный список термодинамических параметров
        for name, function in substance.functions.items():
            if name not in tdp_keys:
                raise KeyError(f"function '{name}' not in {tdp_keys}")
            if not isinstance(function, Function):
                raise TypeError(TYPE_ERROR.format(f"{type(function)=}", Function))
            for arg in function.args:
                if arg not in tdp_keys:
                    raise KeyError(f"{function=} {arg=} not in {tdp_keys}")

    @staticmethod
    def calculate_substance(substance: Substance) -> Substance:
        """Расчет термодинамических параметров вещества по массе, температуре, давлению"""
        Node.validate_substance(substance)

        substance.parameters[gtep.gc] = substance.functions[gtep.gc](substance.parameters)
        substance.parameters[gtep.hcp] = substance.functions[gtep.hcp](substance.parameters)
        substance.parameters[gtep.DD] = substance.parameters[gtep.PP] / (substance.parameters[gtep.gc] * substance.parameters[gtep.TT])
        substance.parameters[gtep.k] = adiabatic_index(substance.parameters[gtep.gc], substance.parameters[gtep.hcp])
        substance.parameters[gtep.ss_critical] = critical_sonic_velocity(substance.parameters[gtep.k], substance.parameters[gtep.gc], substance.parameters[gtep.TT])

        return substance

    @abstractmethod
    def predict(self, inlets: tuple[Substance]) -> tuple[dict[str, float], tuple[Substance]]:
        """Начальные приближения параметров узла"""
        raise NotImplementedError

    @abstractmethod
    def calculate(self, inlets: tuple[Substance]) -> tuple[dict[str, float], tuple[Substance]]:
        """Термодинамический расчет узла по уравнениям _equations"""
        raise NotImplementedError

    def validate(self, parameters: dict[str, float], inlets: tuple[Substance], outlets: tuple[Substance], epsrel: float = EPSREL) -> dict[int, float]:
        """Валиация найденного решения по уравнениям _equations"""
        x0 = tuple(parameters.values())
        args = {
            "inlets": self.get_inlets(inlets),
            "outlets": self.get_outlets(outlets),
            **parameters,
        }

        result: dict[int, float] = {}
        for i, null in enumerate(self._equations(x0, args)):
            if isnan(null) or abs(null) > epsrel:
                result[i] = null

        return result

    def check_real(self, inlets: tuple[Substance], outlets: tuple[Substance]) -> str:
        """Проверка на физичность"""
        if gtep.effeff in self.parameters and not check_efficiency(self.parameters[gtep.effeff]):
            return f"{gtep.effeff}={self.parameters[gtep.effeff]}"
        if gtep.pipi in self.parameters and not check_pressure_ratio(self.parameters[gtep.pipi]):
            return f"{gtep.pipi}={self.parameters[gtep.pipi]}"
        if gtep.power in self.parameters and not check_power(self.parameters[gtep.power]):
            return f"{gtep.power}={self.parameters[gtep.power]}"

        for i, substance in enumerate(inlets):
            if not check_mass_flow(substance.parameters[gtep.m]):
                return f"inlet[{i}] {gtep.m} {substance.parameters[gtep.m]}"
            if not check_temperature(substance.parameters[gtep.TT]):
                return f"inlet[{i}] {gtep.TT} {substance.parameters[gtep.TT]}"
            if not check_pressure(substance.parameters[gtep.PP]):
                return f"inlet[{i}] {gtep.PP} {substance.parameters[gtep.PP]}"
            if gtep.eo in substance.parameters and not check_excess_oxidizing(substance.parameters[gtep.eo]):
                return f"inlet[{i}] {gtep.eo} {substance.parameters[gtep.eo]}"
        for i, substance in enumerate(outlets):
            if not check_mass_flow(substance.parameters[gtep.m]):
                return f"outlet[{i}] {gtep.m} {substance.parameters[gtep.m]}"
            if not check_temperature(substance.parameters[gtep.TT]):
                return f"outlet[{i}] {gtep.TT} {substance.parameters[gtep.TT]}"
            if not check_pressure(substance.parameters[gtep.PP]):
                return f"outlet[{i}] {gtep.PP} {substance.parameters[gtep.PP]}"
            if gtep.eo in substance.parameters and not check_excess_oxidizing(substance.parameters[gtep.eo]):
                return f"outlet[{i}] {gtep.eo} {substance.parameters[gtep.eo]}"

        return ""

    def to_dict(self) -> dict:
        return {
            "name": self.name,
            "parameters": self.parameters,
            "requirements": self.requirements,
        }

    def dump(self, file_name: str) -> None:
        """Экспорт"""
        with open(file_name, mode="w", encoding="utf-8") as file:
            json.dump(self.to_dict(), file, ensure_ascii=False, indent=4)

    @classmethod
    def load(cls, file_name: str):
        """Импорт"""
        with open(file_name, "r", encoding="utf-8") as file:
            data = json.load(file)

        node = cls(name=data["name"], parameters=data["parameters"])
        node.requirements = data["requirements"]

        return node
