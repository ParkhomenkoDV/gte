try:
    from ....errors import TYPE_ERROR
    from ...turbocompressor.rotor import Rotor
    from ...turbocompressor.stator import Stator
except ImportError:
    import os
    import sys

    sys.path.insert(0, os.getcwd())

    from gte.errors import TYPE_ERROR
    from gte.nodes.turbocompressor.rotor import Rotor
    from gte.nodes.turbocompressor.stator import Stator


class Compressor:
    """Компрессор"""

    def __init__(self, *stages: Rotor | Stator) -> None:
        for i, stage in enumerate(stages):
            if not isinstance(stage, (Rotor, Stator)):
                raise TypeError(TYPE_ERROR.format(f"type(stages[{i}])={type(stage)}", (Rotor, Stator)))
        self.stages: tuple[Rotor | Stator, ...] = tuple(stages)
