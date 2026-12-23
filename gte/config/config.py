import json
import os

from mathematics import Constants

HERE = os.path.dirname(os.path.abspath(__file__))

with open(os.path.join(HERE, "parameters.json"), mode="r", encoding="utf-8") as file:
    data = json.load(file)
parameters = Constants(**data)  # термодинамические параметры

EPSREL = 0.01  # относительная ошибка
NITER = 25  # количество итераций

"""
Порядок расчета ТД параметров:
mf -> excess_oxidizing -> gas_const -> T* -> P* -> D* -> hcp -> k -> a* -> c
"""
