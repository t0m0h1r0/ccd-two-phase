import numpy as np
from numpy.polynomial.legendre import leggauss
from numpy.polynomial import polynomial as Pl
G={n:leggauss(n) for n in range(4,60)}
