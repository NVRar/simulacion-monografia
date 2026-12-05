"""
funcion_base.py

Función base del mapa logístico y su inversa, pasadas a Python desde el
código MATLAB que publicó el autor del artículo:

    M. F. Maritz, "A note on exact solutions of the logistic map",
    Chaos 30, 033136 (2020).
    Código original: https://github.com/mfmaritz/LogMapBaseFunction

Cada función corresponde a un archivo del repositorio original:

    serie_taylor   <-  bfuncTAY.m
    funcion_base   <-  bfunc.m
    inversa        <-  ibfunc.m

Se respetan los mismos pasos y los mismos valores que usa el autor.
"""
import math


def serie_taylor(lam, x):
    """Serie de potencias de la función base, cortada en x^14 (bfuncTAY.m).

    Solo sirve cerca de x = 0. Según el autor, para x entre 0 y 0.2
    el error es menor que 1e-14.
    """
    return (x**2
            + x**4 / (1 - lam)
            + (2 * x**6) / ((-1 + lam)**2 * (1 + lam))
            - (x**8 * (5 + lam)) / ((-1 + lam)**3 * (1 + lam) * (1 + lam + lam**2))
            + (2 * x**10 * (7 + 3*lam + 2*lam**2))
            / ((-1 + lam)**4 * (1 + lam)**2 * (1 + lam**2) * (1 + lam + lam**2))
            - (2 * x**12 * (21 + 14*lam + 14*lam**2 + 8*lam**3 + 3*lam**4))
            / ((-1 + lam)**5 * (1 + lam)**2 * (1 + lam**2) * (1 + lam + lam**2)
               * (1 + lam + lam**2 + lam**3 + lam**4))
            + (4 * x**14 * (33 + 30*lam + 37*lam**2 + 32*lam**3 + 27*lam**4
                            + 12*lam**5 + 8*lam**6 + lam**7))
            / ((-1 + lam)**6 * (1 + lam)**3 * (1 + lam + lam**2)**2
               * (1 + 2*lam**2 + lam**3 + 2*lam**4 + lam**5 + 2*lam**6 + lam**8)))


def funcion_base(lam, x):
    """Valor de la función base F_lambda(x) (bfunc.m).

    lam entre 2 y 4, x mayor o igual a 0.

    1) Retroceder: se calcula cuántas veces k hay que dividir x por la raíz
       de lambda para que quede chico (menor que eps).
    2) Ahí se usa la serie de Taylor, que cerca de 0 es precisa.
    3) Avanzar: se aplica el mapa logístico k veces para volver a x.
    """
    if x == 0:
        return 0.0  # F(0) = 0 (en MATLAB log(0) daría infinito)
    eps = 1e-10
    k = math.ceil(-2 * math.log(eps / x) / math.log(lam))  # pasos hacia atrás
    x_chico = x * lam ** (-k / 2)                           # retroceder
    y = serie_taylor(lam, x_chico)                          # serie cerca del origen
    for _ in range(k):                                      # avanzar con el mapa
        y = lam * y * (1 - y)
    return y


def inversa(lam, y):
    """Valor de x tal que F_lambda(x) = y, en el primer tramo (ibfunc.m).

    lam entre 2 y 4, y entre 0 y lam/4.

    1) Retroceder: se deshace el mapa logístico 12 veces, quedándose siempre
       con la raíz chica, así y queda muy cerca de 0.
    2) Ahí se despeja X de la serie cortada en x^4 (una cuadrática).
    3) Se multiplica por lambda^(12/2) para volver.
    """
    if y > lam / 4 or y < 0:
        raise ValueError("y tiene que estar entre 0 y lambda/4")
    Y = y
    pasos = 12
    for _ in range(pasos):                     # deshacer el mapa
        Y = (1 - math.sqrt(1 - 4 * Y / lam)) / 2
    # despejar X de la serie cortada en x^4
    X = math.sqrt((-1 + lam - math.sqrt((1 + 4 * Y - lam) * (1 - lam))) / 2)
    return X * lam ** (pasos / 2)              # volver multiplicando
