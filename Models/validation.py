import math
from numbers import Real


def validar_parametros_finitos(**parametros):

    for nome, valor in parametros.items():

        if isinstance(valor, bool) or not isinstance(valor, Real):
            raise TypeError(
                f"O parâmetro '{nome}' deve ser um número real."
            )

        if not math.isfinite(valor):
            raise ValueError(
                f"O parâmetro '{nome}' deve possuir um valor finito."
            )


def validar_parametros_positivos(**parametros):

    for nome, valor in parametros.items():

        if valor <= 0:
            raise ValueError(
                f"O parâmetro '{nome}' deve ser maior que zero."
            )