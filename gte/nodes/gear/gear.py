from numpy import nan

try:  # Попытка относительного импорта для удаленного пакета
    from ...config.config import parameters as gtep

except ImportError:  # Резервный абсолютный импорт для локального запуска
    import os
    import sys

    sys.path.insert(0, os.getcwd())

    from gte.config.config import parameters as gtep


class Gear:
    """Коробка приводов"""

    variables: tuple[str, str] = (gtep.efficiency, "ratio")

    def __init__(self, name: str):
        self.name = name
        self.efficiency = nan  # КПД
        self.ratio = nan
