from growth_rate import *

ERR = 1e-15
delta_N = 1e-15

sizefact = 6
sizeX = sizefact * 10
sizeY = sizefact * 18

def Flux_gas(i, j, grad):
    jret = j
    jret /= sizeX
    F_D = 1./np.pi # maximum direct flux in the center of the reactor
    F_D *= (1+grad[i][j][1])/2. if (grad[i][j][1] >= 0) else 0.
    F_hT = np.exp(h_T * Z_0) * np.exp(-h_T * max(i / sizefact, Z_0))
    return B * F_D + (1-B) * F_hT

def Flux_plasm(i, j, grad):
    cosy = grad[i][j][1]
    Fgy = 1./np.sqrt(np.pi)/(0.87)*np.exp(-(cosy/0.87)**2)
    F_D = 3.5 * Fgy
    F_D *= 0. if grad[i][j][1] <= 0 else 1.
    F_hT = np.exp(h_T * Z_0) * np.exp(-h_T * max(i / sizefact, Z_0))
    return B * F_D + (1 - B) * F_hT

B = 0.7
h_T = 0.5
Z_0 = 9 # 9 micrometers is the level of the highest point of the pillar

# def numerics_set_sizefact(sfact,s):
#     global sizefact,size
#     sizefact=sfact
#     size=s

def tan(point1, point2):
    if point1[0] == point2[0]:
        if point1[1] < point2[1]:
            #print("tan equals +inf")
            return 1e12
        elif point1[1] > point2[1]:
            #print("tan equals -inf")
            return -1e12
        else:
            return 0
    else:
        return (point2[1] - point1[1]) / (point2[0] - point1[0])

def dleft(profile, i, j, h):
    jnb = max(0, j - 1)
    return (profile[i][jnb+1] - profile[i][jnb]) / h


def dright(profile, i, j, h):
    jnb = min(sizeX - 1, j + 1)
    return (profile[i][jnb] - profile[i][jnb-1]) / h


def dtop(profile, i, j, h):
    inb = max(0, i - 1)
    return (profile[inb+1][j] - profile[inb][j]) / h


def dbottom(profile, i, j, h):
    inb = min(sizeY - 1, i + 1)
    return (profile[inb][j] - profile[inb-1][j]) / h


def fullidiff(profile, i, j, h):
    return (dtop(profile, i, j, h) + dbottom(profile, i, j, h)) / 2.0


def fulljdiff(profile, i, j, h):
    return (dleft(profile, i, j, h) + dright(profile, i, j, h)) / 2.0


def gradient(profile): # derivative in units nm over nm
    h = 1.0/sizefact
    g = [[[0, 0]] * sizeX for i in range(sizeY)]
    for i in range(0, sizeY):
        for j in range(0, sizeX):

            dery =  fullidiff(profile, i, j, h)
            derx =  fulljdiff(profile, i, j, h)

            g[i][j] = [
                derx,
                dery
            ]

            g[i][j] /= (norm(g[i][j]) + ERR)

    return g


def norm(vector):
    return np.sqrt(vector[0] * vector[0] + vector[1] * vector[1])

Vx = 24.0  # nm/min
Vy = 30.0  # nm/min
Vxy = 0.5  # nm/min

def etch_rate(x, y):
    #    rate_vector = 30.0 * np.array( [x, y] / np.sqrt(x * x + y * y) )
    #    return rate_vector
    if (x == 0 and y == 0):
        return [0, 0]
    rate_vector = [x, y] / np.sqrt(x * x + y * y) / 60.0
    if (x == 0):
        return rate_vector * Vy  # nm/s
    elif (y == 0):
        return rate_vector * Vx  # nm/s
    elif (abs(x / y) > 1):
        return rate_vector * ((abs(x) - abs(y)) / abs(x) * Vy + abs(y) / abs(x) * Vxy)
    else:
        return rate_vector * ((abs(y) - abs(x)) / abs(y) * Vx + abs(x) / abs(y) * Vxy)


def dV_dnx(x, y):  # производная по направлению n_{x}
    return (etch_rate(x + delta_N, y) - etch_rate(x - delta_N, y)) / (2 * delta_N)

def dV_dnx_epitaxy(x, y, i, j, g):
    vel_plus = (growth_rate(
        symmetry(rotation(np.cross([0, 1, 0], [1, 1, 1]), -np.arccos(1.0 / np.sqrt(3)), [x + delta_N, y, 0])))) * Flux_plasm(i, j, g)
    vel_minus = (growth_rate(
        symmetry(rotation(np.cross([0, 1, 0], [1, 1, 1]), -np.arccos(1.0 / np.sqrt(3)), [x - delta_N, y, 0])))) * Flux_plasm(i, j, g)
    return (vel_plus - vel_minus) / (2 * delta_N)


def dV_dny(x, y):  # производная по направлению n_{y}
    return (etch_rate(x, y + delta_N) - etch_rate(x, y - delta_N)) / (2 * delta_N)

def dV_dny_epitaxy(x, y, i, j, g):
    vel_plus = (growth_rate(
        symmetry(rotation(np.cross([0, 1, 0], [1, 1, 1]), -np.arccos(1.0 / np.sqrt(3)), [x, y + delta_N, 0])))) * Flux_plasm(i, j, g)
    vel_minus = (growth_rate(
        symmetry(rotation(np.cross([0, 1, 0], [1, 1, 1]), -np.arccos(1.0 / np.sqrt(3)), [x, y - delta_N, 0])))) * Flux_plasm(i, j, g)
    return (vel_plus - vel_minus) / (2 * delta_N)


def normal_phi(gradient, i, j):  # нормаль к поверхности в точке [i][j]
    if (norm(gradient[i][j]) == 0):
        return [0, 0]
    else:
        return [gradient[i][j][0] / norm(gradient[i][j]), -gradient[i][j][1] / norm(gradient[i][j])]


def alpha_etch(gradient, etch_rate, i, j):

    alpha_array = [0, 0]

    normal = gradient[i][j]
    grad = gradient[i][j]
    dVdnx = dV_dnx(normal[0], normal[1])
    dVdny = dV_dny(normal[0], normal[1])

    grad_denom = (grad[0] ** 2 + grad[1] ** 2 + ERR)

    alpha_array[0] = norm(dVdnx
                * ((grad[1]) ** 2) / grad_denom 
                - dVdny
                * ((grad[1] * grad[0]) / grad_denom)
                + etch_rate * normal[0])

    alpha_array[1] = norm(dVdny
                * ((grad[0]) ** 2) / grad_denom 
                - dVdnx
                * ((grad[0] * grad[1]) / grad_denom)
                + etch_rate * normal[1])

    return alpha_array

def alpha_epitaxy(gradient, growth_rate, i, j):

    alpha_array = [0, 0]

    grad = gradient[i][j]

    dVdnx = dV_dnx_epitaxy(grad[0], grad[1], i, j, gradient)
    dVdny = dV_dny_epitaxy(grad[0], grad[1], i, j, gradient)

    grad_denom = (grad[0] ** 2 + grad[1] ** 2 + ERR)

    alpha_array[0] = norm(dVdnx
                * ((grad[1]) ** 2) / grad_denom
                - dVdny
                * ((grad[1] * grad[0]) / grad_denom)
                + growth_rate * grad[0])

    alpha_array[1] = norm(dVdny
                * ((grad[0]) ** 2) / grad_denom
                - dVdnx
                * ((grad[0] * grad[1]) / grad_denom)
                + growth_rate * grad[1])

    return alpha_array