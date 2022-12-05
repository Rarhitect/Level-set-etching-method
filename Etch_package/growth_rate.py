import numpy as np

def norma(vector):
    sum = 0.0
    for i in range(len(vector)):
        sum += vector[i] ** 2
    return np.sqrt(sum)

def vector_mpn(x, y):
    return [x[1]*y[2] - y[1]*x[2], y[0]*x[2] - x[0]*y[2], x[0]*y[2] - y[0]*x[1]]

def scalar_mpn(vector1, vector2):
    sum = 0.0
    for i in range(len(vector1)):
        sum += vector1[i] * vector2[i]
    return sum


def reflection(facet, r):
    scalar = scalar_mpn(facet, r)
    if scalar >= 0:
        r_n = (scalar / norma(facet)) * (facet / norma(facet))
        r_ref = r - 2 * r_n
        return r_ref
    else:
        r_n = (abs(scalar) / norma(facet)) * (facet / norma(facet))
        r_ref = r + 2 * r_n
        return r_ref


def rotation(axis, angle, r, fold=1):
    theta = fold * angle
    axis = axis / norma(axis)
    x = axis[0]
    y = axis[1]
    z = axis[2]

    r = np.array(r)

    R_matrix = np.array([[np.cos(theta) + (1 - np.cos(theta)) * (x ** 2),
                          (1 - np.cos(theta)) * x * y - np.sin(theta) * z,
                          (1 - np.cos(theta)) * x * z + np.sin(theta) * y],
                         [(1 - np.cos(theta)) * y * x + np.sin(theta) * z,
                          np.cos(theta) + (1 - np.cos(theta)) * (y ** 2),
                          (1 - np.cos(theta)) * y * z - np.sin(theta) * x],
                         [(1 - np.cos(theta)) * z * x - np.sin(theta) * y,
                          (1 - np.cos(theta)) * z * y + np.sin(theta) * x,
                          np.cos(theta) + (1 - np.cos(theta)) * (z ** 2)]])

    r_rotated = r.dot(R_matrix)

    return r_rotated


def angles_refresh(n, phi, theta):
    theta = np.arccos(n[2])
    if n[1] >= 0:
        phi = np.arcsin(n[1] / np.sin(theta))
    else:
        phi = np.arcsin(n[1] / np.sin(theta)) + np.pi


def if_c(n):
    phi = 0.0
    theta = 0.0
    angles_refresh(n, phi, theta)

    if (phi <= 0 and theta <= (np.pi / 2 - 4 / np.pi * (np.arccos(1 / np.sqrt(3)) - np.pi / 2) * phi) and theta >= (
            np.pi / 4 - 4 / np.pi * (np.arccos(1 / np.sqrt(3)) - np.pi / 4) * phi)):
        return True
    else:
        return False


def if_d(n):
    phi = 0.0
    theta = 0.0
    angles_refresh(n, phi, theta)

    if (phi >= 0 and theta <= (np.pi / 2 + 4 / np.pi * (np.arccos(1 / np.sqrt(3)) - np.pi / 2) * phi) and theta >= (
            np.pi / 4 + 4 / np.pi * (np.arccos(1 / np.sqrt(3)) - np.pi / 4) * phi)):
        return True
    else:
        return False


def if_e(n):
    phi = 0.0
    theta = 0.0
    angles_refresh(n, phi, theta)

    if (theta <= np.pi / 2 and phi >= -np.pi / 4 and theta >= (
            np.pi / 2 - 4 / np.pi * (np.arccos(1 / np.sqrt(3)) - np.pi / 2) * phi)):
        return True
    else:
        return False


def if_f(n):
    phi = 0.0
    theta = 0.0
    angles_refresh(n, phi, theta)

    if (theta <= np.pi / 2 and phi <= np.pi / 4 and theta >= (
            np.pi / 2 + 4 / np.pi * (np.arccos(1 / np.sqrt(3)) - np.pi / 2) * phi)):
        return True
    else:
        return False


def symmetry(n):
    pi = np.pi
    phi = 0.0
    theta = 0.0

    angles_refresh(n, phi, theta)

    if (phi > (3 * pi / 4) and phi < (7 * pi / 4)):
        reflection([-1, -1, 0], n)
        angles_refresh(n, phi, theta)

    if (phi > (pi / 4) and phi < (3 * pi / 4)):
        reflection([1, -1, 0], n)
        angles_refresh(n, phi, theta)

    if theta > (pi / 2):
        rotation([1, 0, 0], pi, n)
        angles_refresh(n, phi, theta)

    if if_f(n) == True:
        rotation([1, 1, 1], 4 * pi / 3, n)
        return n
    elif if_e(n) == True:
        rotation([1, 0, 0], pi, n)
        rotation([1, 1, 1], 4 * pi / 3, n)
        return n
    elif (if_c(n) == True or if_d(n) == True):
        reflection([1, -1, 0], n)
        rotation([1, 1, 1], 2 * pi / 3, n)
        return n
    else:
        return n

def growth_rate(n_F, v1, v2, v3, R1, R2, R3):
    K1 = [scalar_mpn(n_F, vector_mpn(v2, v3)), scalar_mpn(n_F, vector_mpn(v3, v1)), scalar_mpn(n_F, vector_mpn(v1, v2))]
    K2 = [scalar_mpn(v1, vector_mpn(v2, v3)), scalar_mpn(v2, vector_mpn(v3, v1)), scalar_mpn(v3, vector_mpn(v1, v2))]
    b = [K1[0] / K2[0], K1[1] / K2[1], K1[2] / K2[2]]
    numerator = b[0] * R1 + b[1] * R2 + b[2] * R3
    denominator = b[0] + b[1] + b[2]
    V = numerator/denominator
    return V