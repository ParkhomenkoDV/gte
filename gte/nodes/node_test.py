from math import prod

import pytest
from substance import Substance

try:
    from ..config.config import EPSREL
    from ..config.config import parameters as gtep
    from ..fixtures import air, exhaust, kerosene
    from .burner.burner import Burner
    from .channel.channel import Channel
    from .joiner.joiner import Joiner
    from .nozzle.nozzle import Nozzle
    from .splitter.splitter import Splitter
    from .turbocompressor.rotor.rotor import Rotor
except ImportError:
    import os
    import sys

    sys.path.insert(0, os.getcwd())

    from gte.config.config import EPSREL
    from gte.config.config import parameters as gtep
    from gte.fixtures import air, exhaust, kerosene
    from gte.nodes.burner.burner import Burner
    from gte.nodes.channel.channel import Channel
    from gte.nodes.joiner.joiner import Joiner
    from gte.nodes.nozzle import Nozzle
    from gte.nodes.splitter.splitter import Splitter
    from gte.nodes.turbocompressor.rotor.rotor import Rotor


class TestNode:
    """Тесты абстрактного класса GTENode"""

    @pytest.mark.parametrize("Node", [Rotor, Burner, Nozzle, Channel])
    def test_name(self, Node):
        node = Node(Node.__name__, {})  # empty parameters
        assert node.name == Node.__name__  # __init__
        node.name = "Test"
        assert node.name == "Test"  # reset

    @pytest.mark.parametrize(
        "Node, parameters",
        [
            # Rotor
            (Rotor, {gtep.effeff: [0.8, 0.85, 0.9], gtep.pipi: [6, 7, 8, 9, 10, 11, 12]}),
            (Rotor, {gtep.effeff: [0.8, 0.85, 0.9], gtep.titi: [1.4, 1.6, 1.8, 2.0]}),
            (Rotor, {gtep.pipi: [6, 7, 8, 9, 10, 11, 12], gtep.titi: [1.4, 1.6, 1.8, 2.0]}),
            # Burner
            (Burner, {gtep.efficiency: [0.98, 0.99], gtep.pipi: [0.94, 0.95, 0.96]}),
            # Nozzle
            (Nozzle, {gtep.efficiency: [0.98, 0.99], gtep.pipi: [1 / 1.2, 1 / 1.3, 1 / 1.4, 1 / 1.5, 1 / 1.6, 1 / 1.7, 1 / 1.8]}),
            # Channel
            (Channel, {gtep.titi: [0.8, 0.9, 1.0, 1.1, 1.2], gtep.pipi: [0.8, 0.9, 1.0, 1.1, 1.2]}),
        ],
    )
    def test_generator(self, Node, parameters):
        generator = Node.generator(**parameters)
        assert hasattr(generator, "__next__")

        result = list(generator)

        assert len(result) == prod(len(v) for v in parameters.values())

    @pytest.mark.parametrize(
        "Node, parameters",
        [
            (Channel, {gtep.titi: [0.8, 0.9, 1.0, 1.1, 1.2]}),  # недостаточно парметров
            (Channel, {gtep.titi: [0.8, 0.9, 1.0, 1.1, 1.2], gtep.pipi: [0.8, 0.9, 1.0, 1.1, 1.2], gtep.effeff: [0.8, 0.85, 0.9]}),  # предостаточно парметров
            (Channel, {"titi": 1.0, "pipi": 1.0}),  # неизвестный параметр
            (Channel, {gtep.titi: 1.0, gtep.pipi: 1.0}),  # не итерабельный параметр
            (Channel, {gtep.titi: [], gtep.pipi: [0.8, 0.9, 1.0, 1.1, 1.2]}),
        ],
    )
    def test_generator_error(self, Node, parameters):
        with pytest.raises(Exception):
            list(Node.generator(**parameters))


class TestRotor:
    """Тесты для класса Rotor"""

    def test_init(self):
        """Тест инициализации"""
        rotor = Rotor("test", {})
        assert rotor.name == "test"

    @pytest.mark.benchmark
    def test_rotor_init(self, benchmark):
        """Бенчмарк инициализации"""

        def benchfunc():
            return Rotor("bench", {})

        benchmark(benchfunc)

    @pytest.mark.parametrize(
        "node, inlets, expected_parameters, expected_outlets",
        [
            # compressor
            (
                Rotor("test", {gtep.titi: 1.8, gtep.effeff: 0.85}),  # pipi
                (air,),
                {gtep.pipi: 6.125},
                (Substance("outlet", parameters={gtep.TT: 539.245, gtep.PP: 620_668}),),
            ),
            (
                Rotor("test", {gtep.pipi: 6.0, gtep.titi: 1.8}),  # effeff
                (air,),
                {gtep.effeff: 0.822},
                (Substance("outlet", parameters={gtep.TT: 539.245, gtep.PP: 607_950.0}),),
            ),
            (
                Rotor("test", {gtep.pipi: 6.0, gtep.effeff: 0.85}),  # titi
                (air,),
                {gtep.titi: 1.8},
                (Substance("outlet", parameters={gtep.TT: 536.5, gtep.PP: 607_950.0}),),
            ),
            # turbine
            (
                Rotor("test", {gtep.titi: 1 / 1.3, gtep.effeff: 1 / 0.9}),  # pipi
                (exhaust,),
                {gtep.pipi: 1 / 3.5},
                (Substance("outlet", parameters={gtep.TT: 1153, gtep.PP: 347_798.9}),),
            ),
            (
                Rotor("test", {gtep.pipi: 1 / 3.5, gtep.titi: 1 / 1.3}),  # effeff
                (exhaust,),
                {gtep.effeff: 1 / 0.88},
                (Substance("outlet", parameters={gtep.TT: 1153.7, gtep.PP: 347_400.0}),),
            ),
            (
                Rotor("test", {gtep.pipi: 1 / 3.5, gtep.effeff: 1 / 0.9}),  # titi
                (exhaust,),
                {gtep.titi: 1 / 1.3},
                (Substance("outlet", parameters={gtep.TT: 1153.8, gtep.PP: 347_400.0}),),
            ),
        ],
    )
    def test_predict(self, node, inlets, expected_parameters, expected_outlets):
        """Тест предсказания ротора"""
        assert node.is_solvable
        vars, outlets = node.predict(inlets)
        for k, v in expected_parameters.items():
            assert vars[k] == pytest.approx(v, rel=EPSREL), AssertionError(f"{k=} {v=}")
        assert len(outlets) == len(expected_outlets)
        for k, v in expected_outlets[0].parameters.items():
            assert outlets[0].parameters[k] == pytest.approx(v, rel=EPSREL), AssertionError(f"{k=} {v=}")

    @pytest.mark.parametrize(
        "node, inlets",
        [
            # compressor
            (
                Rotor("bench", {gtep.titi: 1.8, gtep.effeff: 0.85}),  # pipi
                (air,),
            ),
            (
                Rotor("bench", {gtep.pipi: 6.0, gtep.titi: 1.8}),  # effeff
                (air,),
            ),
            (
                Rotor("bench", {gtep.pipi: 6.0, gtep.effeff: 0.85}),  # titi
                (air,),
            ),
            # turbine
            (
                Rotor("bench", {gtep.titi: 1 / 1.3, gtep.effeff: 1 / 0.9}),  # pipi
                (exhaust,),
            ),
            (
                Rotor("bench", {gtep.pipi: 1 / 3.5, gtep.titi: 1 / 1.3}),  # effeff
                (exhaust,),
            ),
            (
                Rotor("bench", {gtep.pipi: 1 / 3.5, gtep.effeff: 1 / 0.9}),  # titi
                (exhaust,),
            ),
        ],
    )
    @pytest.mark.benchmark
    def test_rotor_predict(self, benchmark, node, inlets):
        """Бенчмарк предсказания ротора"""

        def benchfunc(node, inlets):
            node.predict(inlets)

        benchmark(benchfunc, node, inlets)

    @pytest.mark.parametrize(
        "node, inlets, expected_parameters, expected_outlets",
        [
            # compressor
            (
                Rotor("test", {gtep.titi: 1.8, gtep.effeff: 0.85}),  # pipi
                (air,),
                {gtep.pipi: 6.292},
                (Substance("outlet", parameters={gtep.TT: 539.245, gtep.PP: 637_540}),),
            ),
            (
                Rotor("test", {gtep.pipi: 6.0, gtep.titi: 1.8}),  # effeff
                (air,),
                {gtep.effeff: 0.822},
                (Substance("outlet", parameters={gtep.TT: 539.245, gtep.PP: 607_950.0}),),
            ),
            (
                Rotor("test", {gtep.pipi: 6.0, gtep.effeff: 0.85}),  # titi
                (air,),
                {gtep.titi: 1.77},
                (Substance("outlet", parameters={gtep.TT: 536.5, gtep.PP: 607_950.0}),),
            ),
            # turbine
            (
                Rotor("test", {gtep.titi: 1 / 1.3, gtep.effeff: 1 / 0.9}),  # pipi
                (exhaust,),
                {gtep.pipi: 1 / 3.41},
                (Substance("outlet", parameters={gtep.TT: 1153, gtep.PP: 355_306}),),
            ),
            (
                Rotor("test", {gtep.pipi: 1 / 3.5, gtep.titi: 1 / 1.3}),  # effeff
                (exhaust,),
                {gtep.effeff: 1 / 0.88},
                (Substance("outlet", parameters={gtep.TT: 1153.7, gtep.PP: 347_400}),),
            ),
            (
                Rotor("test", {gtep.pipi: 1 / 3.5, gtep.effeff: 1 / 0.9}),  # titi
                (exhaust,),
                {gtep.titi: 1 / 1.3},
                (Substance("outlet", parameters={gtep.TT: 1153.8, gtep.PP: 347_400}),),
            ),
        ],
    )
    def test_calculate(self, node, inlets, expected_parameters, expected_outlets):
        """Тест расчета компресоора"""
        assert node.is_solvable
        vars, outlets = node.calculate(inlets)
        for k, v in expected_parameters.items():
            assert vars[k] == pytest.approx(v, rel=EPSREL), AssertionError(f"{k=} {v=}")
        assert len(outlets) == len(expected_outlets)
        for k, v in expected_outlets[0].parameters.items():
            assert outlets[0].parameters[k] == pytest.approx(v, rel=EPSREL), AssertionError(f"{k=} {v=}")

    @pytest.mark.parametrize(
        "node, inlets",
        [
            # compressor
            (
                Rotor("bench", {gtep.titi: 1.8, gtep.effeff: 0.85}),  # pipi
                (air,),
            ),
            (
                Rotor("bench", {gtep.pipi: 6.0, gtep.titi: 1.8}),  # effeff
                (air,),
            ),
            (
                Rotor("bench", {gtep.pipi: 6.0, gtep.effeff: 0.85}),  # titi
                (air,),
            ),
            # turbine
            (
                Rotor("bench", {gtep.titi: 1 / 1.3, gtep.effeff: 1 / 0.9}),  # pipi
                (exhaust,),
            ),
            (
                Rotor("bench", {gtep.pipi: 1 / 3.5, gtep.titi: 1 / 1.3}),  # effeff
                (exhaust,),
            ),
            (
                Rotor("bench", {gtep.pipi: 1 / 3.5, gtep.effeff: 1 / 0.9}),  # titi
                (exhaust,),
            ),
        ],
    )
    @pytest.mark.benchmark
    def test_rotor_calculate(self, benchmark, node, inlets):
        """Бенчмарк предсказания компрессора"""

        def benchfunc(node, inlets):
            node.calculate(inlets)

        benchmark(benchfunc, node, inlets)


class TestBurner:
    """Тесты для класса Burner"""

    def test_init(self):
        """Тест инициализации камеры сгорания"""
        burner = Burner("test", {})
        assert burner.name == "test"

    @pytest.mark.benchmark
    def test_burner_init(self, benchmark):
        """Бенчмарк инициализации камеры сгорания"""

        def benchfunc():
            return Burner("bench", {})

        benchmark(benchfunc)

    @pytest.mark.parametrize(
        "node, inlets, expected_outlets",
        [
            (
                Burner("test", {gtep.efficiency: 0.99, gtep.pipi: 0.95}),
                (kerosene, air),
                (Substance("outlet", parameters={gtep.TT: 1137.5, gtep.PP: 96_258}),),
            ),
        ],
    )
    def test_predict(self, node, inlets, expected_outlets):
        """Тест предсказания камеры сгорания"""
        assert node.is_solvable
        vars, outlets = node.predict(inlets)
        for k, v in node.parameters.items():
            assert vars[k] == pytest.approx(v, rel=EPSREL), AssertionError(f"{k=} {v=}")
        assert len(outlets) == len(expected_outlets)
        for k, v in expected_outlets[0].parameters.items():
            assert outlets[0].parameters[k] == pytest.approx(v, rel=EPSREL), AssertionError(f"{k=} {v=}")

    @pytest.mark.parametrize(
        "node, inlets",
        [
            (
                Burner("bench", {gtep.efficiency: 0.99, gtep.pipi: 0.95}),
                (kerosene, air),
            ),
        ],
    )
    @pytest.mark.benchmark
    def test_burner_predict(self, benchmark, node, inlets):
        """Бенчмарк предсказания камеры сгорания"""

        def benchfunc(node, inlets):
            node.predict(inlets)

        benchmark(benchfunc, node, inlets)

    @pytest.mark.parametrize(
        "node, inlets, expected_outlets",
        [
            (
                Burner("test", {gtep.efficiency: 0.99, gtep.pipi: 0.95}),
                (kerosene, air),
                (Substance("outlet", parameters={gtep.TT: 1079, gtep.PP: 96_258}),),
            ),
        ],
    )
    def test_calculate(self, node, inlets, expected_outlets):
        """Тест предсказания камеры сгорания"""
        assert node.is_solvable
        _, outlets = node.calculate(inlets)
        assert len(outlets) == len(expected_outlets)
        for k, v in expected_outlets[0].parameters.items():
            assert outlets[0].parameters[k] == pytest.approx(v, rel=EPSREL), AssertionError(f"{k=} {v=}")

    @pytest.mark.parametrize(
        "node, inlets",
        [
            (
                Burner("bench", {gtep.efficiency: 0.99, gtep.pipi: 0.95}),
                (kerosene, air),
            ),
        ],
    )
    @pytest.mark.benchmark
    def test_burner_calculate(self, benchmark, node, inlets):
        """Бенчмарк расчета камеры сгорания"""

        def benchfunc(node, inlets):
            node.calculate(inlets)

        benchmark(benchfunc, node, inlets)


class TestNozzle:
    """Тесты для класса Nozzle"""

    def test_init(self):
        """Тест инициализации"""
        nozzle = Nozzle("test", {})
        assert nozzle.name == "test"

    @pytest.mark.benchmark
    def test_nozzle_init(self, benchmark):
        """Бенчмарк инициализации"""

        def benchfunc():
            return Nozzle("bench", {})

        benchmark(benchfunc)

    @pytest.mark.parametrize(
        "node, inlets, expected_parameters, expected_outlets",
        [
            (
                Nozzle("test", {gtep.efficiency: 0.98, gtep.pipi: 1 / 1.8}),
                (exhaust,),
                {gtep.force: 34_439},
                (Substance("outlet", parameters={gtep.TT: exhaust.parameters[gtep.TT], gtep.PP: exhaust.parameters[gtep.PP] / 1.8}),),
            ),
        ],
    )
    def test_predict(self, node, inlets, expected_parameters, expected_outlets):
        """Тест предсказания"""
        assert node.is_solvable
        vars, outlets = node.predict(inlets)
        for k, v in expected_parameters.items():
            assert vars[k] == pytest.approx(v, rel=EPSREL), AssertionError(f"{k=} {v=}")
        assert len(outlets) == len(expected_outlets)
        for k, v in expected_outlets[0].parameters.items():
            assert outlets[0].parameters[k] == pytest.approx(v, rel=EPSREL), AssertionError(f"{k=} {v=}")

    @pytest.mark.parametrize(
        "node, inlets",
        [
            (
                Nozzle("bench", {gtep.efficiency: 0.98, gtep.pipi: 1 / 1.8}),
                (exhaust,),
            ),
        ],
    )
    @pytest.mark.benchmark
    def test_nozzle_predict(self, benchmark, node, inlets):
        def benchfunc(node, inlets):
            node.predict(inlets)

        benchmark(benchfunc, node, inlets)

    @pytest.mark.parametrize(
        "node, inlets, expected_parameters, expected_outlets",
        [
            (
                Nozzle("test", {gtep.efficiency: 0.98, gtep.pipi: 1 / 1.8}),
                (exhaust,),
                {gtep.force: 34_439},
                (Substance("outlet", parameters={gtep.TT: exhaust.parameters[gtep.TT], gtep.PP: exhaust.parameters[gtep.PP] / 1.8}),),
            ),
        ],
    )
    def test_calculate(self, node, inlets, expected_parameters, expected_outlets):
        """Тест расчетв"""
        assert node.is_solvable
        vars, outlets = node.calculate(inlets)
        for k, v in expected_parameters.items():
            assert vars[k] == pytest.approx(v, rel=EPSREL), AssertionError(f"{k=} {v=}")
        assert len(outlets) == len(expected_outlets)
        for k, v in expected_outlets[0].parameters.items():
            assert outlets[0].parameters[k] == pytest.approx(v, rel=EPSREL), AssertionError(f"{k=} {v=}")

    @pytest.mark.parametrize(
        "node, inlets",
        [
            (
                Nozzle("bench", {gtep.efficiency: 0.98, gtep.pipi: 1 / 1.8}),
                (exhaust,),
            ),
        ],
    )
    @pytest.mark.benchmark
    def test_nozzle_calculate(self, benchmark, node, inlets):
        def benchfunc(nozzle, inlet):
            nozzle.calculate(inlet)

        benchmark(benchfunc, node, inlets)


class TestChannel:
    """Тесты для класса Channel"""

    def test_init(self):
        """Тест инициализации"""
        channel = Channel("test", {})
        assert channel.name == "test"

    @pytest.mark.benchmark
    def test_channel_init(self, benchmark):
        """Бенчмарк инициализации"""

        def benchfunc():
            return Channel("bench", {})

        benchmark(benchfunc)

    @pytest.mark.parametrize(
        "node, inlets, expected_outlets",
        [
            (
                Channel("test", {gtep.titi: 1.05, gtep.pipi: 0.95}),
                (air,),
                (Substance("outlet", parameters={gtep.TT: air.parameters[gtep.TT] * 1.05, gtep.PP: air.parameters[gtep.PP] * 0.95}),),
            ),
        ],
    )
    def test_predict(self, node, inlets, expected_outlets):
        """Тест предсказания"""
        assert node.is_solvable
        _, outlets = node.predict(inlets)
        assert len(outlets) == len(expected_outlets)
        for k, v in expected_outlets[0].parameters.items():
            assert outlets[0].parameters[k] == pytest.approx(v, rel=EPSREL), AssertionError(f"{k=} {v=}")

    @pytest.mark.parametrize(
        "node, inlets",
        [
            (
                Channel("bench", {gtep.titi: 1.05, gtep.pipi: 0.95}),
                (air,),
            ),
        ],
    )
    @pytest.mark.benchmark
    def test_channel_predict(self, benchmark, node, inlets):
        def benchfunc(node, inlets):
            node.predict(inlets)

        benchmark(benchfunc, node, inlets)

    @pytest.mark.parametrize(
        "node, inlets, expected_outlets",
        [
            (
                Channel("test", {gtep.titi: 1.05, gtep.pipi: 0.95}),
                (air,),
                (Substance("outlet", parameters={gtep.TT: air.parameters[gtep.TT] * 1.05, gtep.PP: air.parameters[gtep.PP] * 0.95}),),
            )
        ],
    )
    def test_calculate(self, node, inlets, expected_outlets):
        """Тест расчетв"""
        assert node.is_solvable
        _, outlets = node.calculate(inlets)
        assert len(outlets) == len(expected_outlets)
        for k, v in expected_outlets[0].parameters.items():
            assert outlets[0].parameters[k] == pytest.approx(v, rel=EPSREL), AssertionError(f"{k=} {v=}")

    @pytest.mark.parametrize(
        "node, inlets",
        [
            (
                Channel("bench", {gtep.titi: 1.05, gtep.pipi: 0.95}),
                (air,),
            ),
        ],
    )
    @pytest.mark.benchmark
    def test_channel_calculate(self, benchmark, node, inlets):
        """Бенчмарк расчета"""

        def benchfunc(node, inlets):
            node.calculate(inlets)

        benchmark(benchfunc, node, inlets)


class TestSplitter:
    """Тесты для класса Splitter"""

    def test_init(self):
        """Тест инициализации"""
        splitter = Splitter("test", {})
        assert splitter.name == "test"

    @pytest.mark.benchmark
    def test_splitter_init(self, benchmark):
        """Бенчмарк инициализации"""

        def benchfunc():
            return Splitter("bench", {})

        benchmark(benchfunc)

    @pytest.mark.parametrize(
        "node, inlets, expected_outlets",
        [
            (
                Splitter("test", {"splits": (1, 3, 6)}),
                (air,),
                (
                    Substance("air", parameters={k: v for k, v in air.parameters.items() if k != gtep.m} | {gtep.m: 5}, functions=air.functions),
                    Substance("air", parameters={k: v for k, v in air.parameters.items() if k != gtep.m} | {gtep.m: 15}, functions=air.functions),
                    Substance("air", parameters={k: v for k, v in air.parameters.items() if k != gtep.m} | {gtep.m: 30}, functions=air.functions),
                ),
            ),
        ],
    )
    def test_predict(self, node, inlets, expected_outlets):
        """Тест предсказания"""
        _, outlets = node.predict(inlets)

        for i, outlet in enumerate(outlets):
            for k, v in expected_outlets[i].parameters.items():
                assert outlet.parameters[k] == pytest.approx(v, rel=EPSREL), AssertionError(f"{k=} {v=}")

    @pytest.mark.parametrize(
        "node, inlets",
        [
            (
                Splitter("bench", {"splits": (1, 3, 6)}),
                (air,),
            ),
        ],
    )
    @pytest.mark.benchmark
    def test_splitter_predict(self, benchmark, node, inlets):
        """Бенчмарк предсказания"""

        def benchfunc(node, inlets):
            node.predict(inlets)

        benchmark(benchfunc, node, inlets)

    @pytest.mark.parametrize(
        "node, inlets, expected_outlets",
        [
            (
                Splitter("test", {"splits": (1, 3, 6)}),
                (air,),
                (
                    Substance("air", parameters={k: v for k, v in air.parameters.items() if k != gtep.m} | {gtep.m: 5}, functions=air.functions),
                    Substance("air", parameters={k: v for k, v in air.parameters.items() if k != gtep.m} | {gtep.m: 15}, functions=air.functions),
                    Substance("air", parameters={k: v for k, v in air.parameters.items() if k != gtep.m} | {gtep.m: 30}, functions=air.functions),
                ),
            ),
        ],
    )
    def test_calculate(self, node, inlets, expected_outlets):
        """Тест расчета"""
        _, outlets = node.predict(inlets)

        for i, outlet in enumerate(outlets):
            for k, v in expected_outlets[i].parameters.items():
                assert outlet.parameters[k] == pytest.approx(v, rel=EPSREL), AssertionError(f"{k=} {v=}")

    @pytest.mark.parametrize(
        "node, inlets",
        [
            (
                Splitter("bench", {"splits": (1, 3, 6)}),
                (air,),
            ),
        ],
    )
    @pytest.mark.benchmark
    def test_splitter_calculate(self, benchmark, node, inlets):
        """Бенчмарк расчета"""

        def benchfunc(node, inlets):
            node.calculate(inlets)

        benchmark(benchfunc, node, inlets)


class TestJoiner:
    """Тесты для класса Joiner"""

    def test_init(self):
        """Тест инициализации"""
        joiner = Joiner("test", {})
        assert joiner.name == "test"

    @pytest.mark.benchmark
    def test_joiner_init(self, benchmark):
        """Бенчмарк инициализации"""

        def benchfunc():
            return Joiner("bench", {})

        benchmark(benchfunc)

    @pytest.mark.parametrize(
        "node, inlets, expected_outlets",
        [
            (
                Joiner("test", {}),
                (air, exhaust),
                (
                    Substance(
                        f"{air.name}+{exhaust.name}",
                        parameters={
                            gtep.m: air.parameters[gtep.m] + exhaust.parameters[gtep.m],
                            gtep.TT: (air.parameters[gtep.m] * air.parameters[gtep.TT] * air.parameters[gtep.hcp] + exhaust.parameters[gtep.m] * exhaust.parameters[gtep.TT] * exhaust.parameters[gtep.hcp])
                            / (air.parameters[gtep.m] * air.parameters[gtep.hcp] + exhaust.parameters[gtep.m] * exhaust.parameters[gtep.hcp]),
                            gtep.PP: (air.parameters[gtep.m] * air.parameters[gtep.PP] + exhaust.parameters[gtep.m] * exhaust.parameters[gtep.PP]) / (air.parameters[gtep.m] + exhaust.parameters[gtep.m]),
                        },
                    ),
                ),
            ),
        ],
    )
    def test_predict(self, node, inlets, expected_outlets):
        """Тест предсказания"""
        _, outlets = node.predict(inlets)

        for k, v in expected_outlets[0].parameters.items():
            assert outlets[0].parameters[k] == pytest.approx(v, rel=EPSREL * 2), AssertionError(f"{k=} {v=}")

    @pytest.mark.parametrize(
        "node, inlets",
        [
            (
                Joiner("bench", {}),
                (air, exhaust),
            ),
        ],
    )
    @pytest.mark.benchmark
    def test_joiner_predict(self, benchmark, node, inlets):
        def benchfunc(joiner, inlets):
            joiner.predict(inlets)

        benchmark(benchfunc, node, inlets)

    @pytest.mark.parametrize(
        "node, inlets, expected_outlets",
        [
            (
                Joiner("bench", {}),
                (air, exhaust),
                (
                    Substance(
                        f"{air.name}+{exhaust.name}",
                        parameters={
                            gtep.m: air.parameters[gtep.m] + exhaust.parameters[gtep.m],
                            gtep.TT: (air.parameters[gtep.m] * air.parameters[gtep.TT] * air.parameters[gtep.hcp] + exhaust.parameters[gtep.m] * exhaust.parameters[gtep.TT] * exhaust.parameters[gtep.hcp])
                            / (air.parameters[gtep.m] * air.parameters[gtep.hcp] + exhaust.parameters[gtep.m] * exhaust.parameters[gtep.hcp]),
                            gtep.PP: (air.parameters[gtep.m] * air.parameters[gtep.PP] + exhaust.parameters[gtep.m] * exhaust.parameters[gtep.PP]) / (air.parameters[gtep.m] + exhaust.parameters[gtep.m]),
                        },
                    ),
                ),
            ),
        ],
    )
    def test_calculate(self, node, inlets, expected_outlets):
        """Тест расчетв"""
        _, outlets = node.calculate(inlets)

        for k, v in expected_outlets[0].parameters.items():
            assert outlets[0].parameters[k] == pytest.approx(v, rel=EPSREL * 2), AssertionError(f"{k=} {v=}")

    @pytest.mark.parametrize(
        "node, inlets",
        [
            (
                Joiner("bench", {}),
                (air, exhaust),
            ),
        ],
    )
    @pytest.mark.benchmark
    def test_joiner_calculate(self, benchmark, node, inlets):
        """Бенчмарк расчета"""

        def benchfunc(node, inlets):
            node.calculate(inlets)

        benchmark(benchfunc, node, inlets)


if __name__ == "__main__":
    pytest.main(
        [
            __file__,
            "-v",
            "-s",
            "-x",
            "--benchmark-columns=mean,min,max,stddev,median,rounds,outliers",
            "--benchmark-sort=name",
            "--benchmark-min-rounds=10",
        ]
    )
