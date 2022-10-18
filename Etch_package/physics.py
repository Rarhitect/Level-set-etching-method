from initialise3D import *
from narrow_band import *

ERR = 1e-15
sizefact = 1
size = sizefact * 50
Gamma = 3
delta_N = 1e-6
small = 0.1

Vx = 24.0  # nm/min
Vy = 30.0  # nm/min
Vxy = 0.5  # nm/min

R100 = 30.0
R110 = 24.0
R111 = 0.5

def rate(h, k, l):
    return (h * R100 + k * (R110 - R100) + l * (R111 - R110)) / h

def etch_rate(x, y, z):
    if (abs(x) < small and abs(y) < small and abs(z) < small):
        return [0, 0, 0]
    else:
        rate_vector = [x, y, z] / np.sqrt(x * x + y * y + z * z) / 60.0

        if abs(x) < small and abs(y) < small:
            return rate_vector * R110
        elif abs(x) < small and abs(z) < small:
            return rate_vector * R100
        elif abs(y) < small and abs(z) < small:
            return rate_vector * R110
        else:
            cos_theta = y / np.sqrt(x ** 2 + y ** 2 + z ** 2)
            sin_theta = np.sqrt(x ** 2 + z ** 2) / np.sqrt(x ** 2 + y ** 2 + z ** 2)
            cos_phi = x / np.sqrt(x ** 2 + z ** 2)
            sin_phi = z / np.sqrt(x ** 2 + z ** 2)
            l = abs(cos_theta)
            h = max(abs(sin_theta * sin_phi), abs(sin_theta * cos_phi))
            k = min(abs(sin_theta * sin_phi), abs(sin_theta * cos_phi))
            return rate_vector * rate(h, k, l)

def dV_dnx(x, y, z):  # производная по направлению n_{x}
    return (etch_rate(x + delta_N, y, z) - etch_rate(x - delta_N, y, z)) / (2 * delta_N)


def dV_dny(x, y, z):  # производная по направлению n_{y}
    return (etch_rate(x, y + delta_N, z) - etch_rate(x, y - delta_N, z)) / (2 * delta_N)


def dV_dnz(x, y, z):  # производная по направлению n_{z}
    return (etch_rate(x, y, z + delta_N) - etch_rate(x, y, z - delta_N)) / (2 * delta_N)


def alpha(gradient, etch_rate, i, j, k):

    alpha_array = [0, 0, 0]

    normal = gradient[i][j][k]
    grad = gradient[i][j][k]
    Vx = dV_dnx(normal[0], normal[1], normal[2])
    Vy = dV_dny(normal[0], normal[1], normal[2])
    Vz = dV_dnz(normal[0], normal[1], normal[2])

    # print(norm(Vx), norm(Vy), norm(Vz))

    grad_denom = (grad[0] ** 2 + grad[1] ** 2 + grad[2] ** 2 + ERR)

    alpha_array[0] = norm(Vx * ((grad[1] ** 2 + grad[2] ** 2) / grad_denom) - Vy * ((grad[1] * grad[0]) / grad_denom) -
                          Vz * ((grad[2] * grad[0]) / grad_denom) + etch_rate * normal[0])

    alpha_array[1] = norm(Vy * ((grad[2] ** 2 + grad[0] ** 2) / grad_denom) - Vz * ((grad[2] * grad[1]) / grad_denom) -
                          Vx * ((grad[0] * grad[1]) / grad_denom) + etch_rate * normal[1])

    alpha_array[2] = norm(Vz * ((grad[0] ** 2 + grad[1] ** 2) / grad_denom) - Vx * ((grad[0] * grad[2]) / grad_denom) -
                          Vy * ((grad[1] * grad[2]) / grad_denom) + etch_rate * normal[2])

    return alpha_array
