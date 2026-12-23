import os
import time

from setuptools import find_packages, setup

HERE = os.path.dirname(os.path.abspath(__file__))


with open(os.path.join(HERE, "README.md"), "rt", encoding="utf-8") as file:
    long_description = file.read()

with open(os.path.join(HERE, "requirements.txt"), "rt", encoding="utf-8") as file:
    lines = (line.strip() for line in file)
    install_requires = [line for line in lines if line and not line.startswith("#")]

setup(
    name="gte",
    version=time.strftime("%Y.%m.%d.%H", time.localtime()),
    description="lib",
    long_description=long_description,
    long_description_content_type="text/markdown",  # если long_description = .md
    author="Daniil Andryushin",
    author_email="parkho.m.enko@mail.ru",
    url="https://github.com/ParkhomenkoDV/gte.git",
    packages=find_packages(),
    package_data={"gte": ["config/parameters.json"]},
    python_requires=">=3.10",
    install_requires=install_requires,
)
