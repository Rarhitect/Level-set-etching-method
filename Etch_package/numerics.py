from growth_rate import *

ERR = 1e-15
delta_N = 1e-15

sizefact = 12
sizeX = sizefact * 10
sizeY = sizefact * 18

def cosine_distr(x, mu, s):
    return 1/(2*s) * (1 + np.cos((x - mu)/s * np.pi))

def Flux_gas(i, j):
    F_D = cosine_distr(j/sizefact, sizeX/2., 3.1)
    F_hT = np.exp(h_T * Z_0) * np.exp(-h_T * max(i / sizefact, Z_0))
    return B * F_D + (1-B) * F_hT

def Flux_plasm(i, j):
    x = j/sizefact
    mu = sizeX/2.
    s = 1/np.sqrt(np.pi)
    distr = 1./np.sqrt(np.pi)/s*np.exp(-((x-mu)/s)**2)
    F_D = 1.0 * distr
    F_hT = np.exp(h_T * Z_0) * np.exp(-h_T * max(i / sizefact, Z_0))
    return B * F_D + (1 - B) * F_hT

B = 0.7
h_T = 0.5
Z_0 = 9 # Z_0 in micrometers is the level of the highest point of the pillar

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

vel = 1.

# #Velocities for 20 percent CH4
# R100 = 0.202 * vel  # micrometers/sec
# R110 = 0.898 * vel  # micrometers/sec
# R111 = 0.746 * vel  # micrometers/sec

# # Velocities for 33 percent CH4
# R111 = 1.102   # micrometers/hr #R110
# R100 = 0.688   # micrometers/hr #R100
# R110 = 2.297  # micrometers/hr #R111

#Velocities for 40 percent CH4
R100 = 0.959 * vel  # micrometers/sec
R110 = 2.687 * vel  # micrometers/sec
R111 = 1.133 * vel  # micrometers/sec

# #Velocities for 46 percent CH4
# R100 = 1.196 * vel  # micrometers/sec
# R110 = 3.283 * vel  # micrometers/sec
# R111 = 1.196 * vel  # micrometers/sec

# # Velocities for 59 percent CH4
# R110 = 4.085   # micrometers/hr #R110
# R100 = 1.487   # micrometers/hr #R100
# R111 = 1.107  # micrometers/hr #R111

# # Velocities for 71 percent CH4
# R110 = 5.006   # micrometers/hr #R110
# R100 = 1.985   # micrometers/hr #R100
# R111 = 1.985  # micrometers/hr #R111

def diamond_rate(x, y):
    #    rate_vector = 30.0 * np.array( [x, y] / np.sqrt(x * x + y * y) )
    #    return rate_vector
    if (x == 0 and y == 0):
        return [0, 0]
    rate_vector = [x, y] / np.sqrt(x * x + y * y) / 3600.0
    if (x == 0):
        return rate_vector * R100  # micrometer/s
    elif (y == 0):
        return rate_vector * R110  # micrometer/s
    elif (abs(x / y) > 1):
        return rate_vector * ((abs(x) - abs(y)) / abs(x) * R100 + abs(y) / abs(x) * R111)
    else:
        return rate_vector * ((abs(y) - abs(x)) / abs(y) * R110 + abs(x) / abs(y) * R111)


def dV_dnx(x, y):  # производная по направлению n_{x}
    return (diamond_rate(x + delta_N, y) - diamond_rate(x - delta_N, y)) / (2 * delta_N)

def dV_dnx_epitaxy(x, y, i, j, g):
    vel_plus = (growth_rate(
        symmetry(rotation(np.cross([0, 1, 0], [1, 1, 1]), -np.arccos(1.0 / np.sqrt(3)), [x + delta_N, y, 0])))) * Flux_plasm(i, j)
    vel_minus = (growth_rate(
        symmetry(rotation(np.cross([0, 1, 0], [1, 1, 1]), -np.arccos(1.0 / np.sqrt(3)), [x - delta_N, y, 0])))) * Flux_plasm(i, j)
    return (vel_plus - vel_minus) / (2 * delta_N)


def dV_dny(x, y):  # производная по направлению n_{y}
    return (diamond_rate(x, y + delta_N) - diamond_rate(x, y - delta_N)) / (2 * delta_N)

def dV_dny_epitaxy(x, y, i, j, g):
    vel_plus = (growth_rate(
        symmetry(rotation(np.cross([0, 1, 0], [1, 1, 1]), -np.arccos(1.0 / np.sqrt(3)), [x, y + delta_N, 0])))) * Flux_plasm(i, j)
    vel_minus = (growth_rate(
        symmetry(rotation(np.cross([0, 1, 0], [1, 1, 1]), -np.arccos(1.0 / np.sqrt(3)), [x, y - delta_N, 0])))) * Flux_plasm(i, j)
    return (vel_plus - vel_minus) / (2 * delta_N)


def normal_phi(gradient, i, j):  # нормаль к поверхности в точке [i][j]
    if (norm(gradient[i][j]) == 0):
        return [0, 0]
    else:
        return [gradient[i][j][0] / norm(gradient[i][j]), -gradient[i][j][1] / norm(gradient[i][j])]


def alpha_etch(gradient, diamond_rate, i, j):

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
                + diamond_rate * normal[0])

    alpha_array[1] = norm(dVdny
                * ((grad[0]) ** 2) / grad_denom 
                - dVdnx
                * ((grad[0] * grad[1]) / grad_denom)
                + diamond_rate * normal[1])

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