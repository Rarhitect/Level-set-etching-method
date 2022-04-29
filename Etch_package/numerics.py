import numpy as np

ERR = 1e-15
delta_N = 1e-6

sizefact=0
size=0

def numerics_set_sizefact(sfact,s):
    global sizefact,size
    sizefact=sfact
    size=s


def sdf(i, j, edge):
    global sizefact
#    val = 50.0 *sizefact
    normals=[]
    kmin=0
    minvec=[0.0,0.0]
    mindist=50.0 * sizefact
    for k in range(len(edge)):
        vec = [edge[k][0] - i, edge[k][1] - j]
        dist = norm(vec) / sizefact
        if(dist<mindist):
            mindist=dist
            kmin=k
            minvec=vec
        else:
            continue
        if(norm(vec) <1e-5):
            return 0.0


    previ = max(0,kmin-10)
    nexti = min(kmin+10,len(edge)-1)
    knormal = [-(edge[nexti][1]-edge[previ][1]), (edge[nexti][0]-edge[previ][0]) ]

    sign = np.sign(minvec[0]*knormal[0] + minvec[1]*knormal[1]) #/(norm(vec)*norm(knormal))
    #print("minvec: (%g, %g); normal: (%g, %g); mindist: %g; sign: %g"%(minvec[0],minvec[1],knormal[0],knormal[1],mindist,sign))

    return mindist * sign


def minsmooth(i, j, edge):
    valij = min(distance(i, j, edge))
    # valu = min(distance(i - 1, j, edge))
    # vald = min(distance(i + 1, j, edge))
    # vall = min(distance(i, j - 1, edge))
    # valr = min(distance(i, j + 1, edge))

    return valij # + (1.0 / 8.0) * (valu + vald + vall + valr)

def dleft(profile, i, j, h):
    jnb = max(0, j - 1)
    return (profile[i][j] - profile[i][jnb]) / h


def dright(profile, i, j, h):
    jnb = min(size - 1, j + 1)
    return (profile[i][jnb] - profile[i][j]) / h


def dtop(profile, i, j, h):
    inb = max(0, i - 1)
    return (profile[i][j] - profile[inb][j]) / h


def dbottom(profile, i, j, h):
    inb = min(size - 1, i + 1)
    return (profile[inb][j] - profile[i][j]) / h


def fullidiff(profile, i, j, h):
    return (dtop(profile, i, j, h) + dbottom(profile, i, j, h)) / 2.0


def fulljdiff(profile, i, j, h):
    return (dleft(profile, i, j, h) + dright(profile, i, j, h)) / 2.0


def gradient(profile):
    h = 1
    g = [[[0, 0]] * size for i in range(size)]
    for i in range(0, size):
        for j in range(0, size):
            up = max(0, i - 1)
            down = min(size - 1, i + 1)
            left = min(0, j - 1)
            right = min(size - 1, j + 1)

            dery =  fullidiff(profile, i, j, h) # 1.0 / 2.0 *
            derx =  fulljdiff(profile, i, j, h) # 1.0 / 2.0 *

            #deruy = 1.0 / 8.0 * fullidiff(profile, up, j, h)
            #derdy = 1.0 / 8.0 * fullidiff(profile, down, j, h)
            #derly = 1.0 / 8.0 * fullidiff(profile, i, left, h)
            #derry = 1.0 / 8.0 * fullidiff(profile, i, right, h)

            #derux = 1.0 / 8.0 * fulljdiff(profile, up, j, h)
            #derdx = 1.0 / 8.0 * fulljdiff(profile, down, j, h)
            #derlx = 1.0 / 8.0 * fulljdiff(profile, i, left, h)
            #derrx = 1.0 / 8.0 * fulljdiff(profile, i, right, h)

           # if(i==2):
           #     if(j==size-3 or j==size-2):
           #         print("j=%d: derx: %f; derux: %f; derdx: %f; derlx: %f; derrx: %f"%(j, derx , derux , derdx , derlx , derrx))
            g[i][j] = [
                derx, #+ derux + derdx + derlx + derrx,
                dery #+ deruy + derdy + derly + derry
            ]

            #limit gradient
            g[i][j][0] = min( max( g[i][j][0], -0.25/h ) , 0.25/h)
            g[i][j][1] = min( max( g[i][j][1], -0.25/h ) , 0.25/h)

    # fixed gradient at the border, rather than zero gradient
    for i in range(0, size):
        g[i][0][0] = g[i][1][0]
#        g[i][0][1] = 0
        g[i][size - 1][0] = g[i][size - 2][0]
#        if(i==2):
#            print ("phi[-3]=%f dphi[-3]=%f dx[-3]=%f g[-3]=%f"%(profile[i][size-3],profile[i][size-3]-profile[i][size-4],1*sizefact,g[i][size-3][0]))
#            print ("phi[-2]=%f dphi[-2]=%f dx[-2]=%f g[-2]=%f"%(profile[i][size-2],profile[i][size-2]-profile[i][size-3],1*sizefact,g[i][size-2][0]))
#            print ("phi[-1]=%f dphi[-1]=%f dx[-1]=%f g[-1]=%f"%(profile[i][size-1],profile[i][size-1]-profile[i][size-2],1*sizefact,g[i][size-1][0]))
#        g[i][size - 1][1] = 0
        g[0][i][1] = g[1][i][1]
#        g[0][i][0] = 0
        g[size - 1][i][1] = g[size - 2][i][1]
#        g[size - 1][i][0] = 0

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
    rate_vector = [x, y] / np.sqrt(x * x + y * y) * sizefact / 60.0
    if (x == 0):
        return rate_vector * Vy  # nm/min
    elif (y == 0):
        return rate_vector * Vx  # nm/min
    elif (abs(x / y) > 1):
        return rate_vector * ((abs(x) - abs(y)) / abs(x) * Vy + abs(y) / abs(x) * Vxy)
    else:
        return rate_vector * ((abs(y) - abs(x)) / abs(y) * Vx + abs(x) / abs(y) * Vxy)


def dV_dnx(x, y):  # производная по направлению n_{x}
    return (etch_rate(x + delta_N, y) - etch_rate(x - delta_N, y)) / (2 * delta_N)


def dV_dny(x, y):  # производная по направлению n_{y}
    return (etch_rate(x, y + delta_N) - etch_rate(x, y - delta_N)) / (2 * delta_N)


def normal_phi(gradient, i, j):  # нормаль к поверхности в точке [i][j]
    if (norm(gradient[i][j]) == 0):
        return [0, 0]
    else:
        return [gradient[i][j][0] / norm(gradient[i][j]), -gradient[i][j][1] / norm(gradient[i][j])]


def alpha_local(profile, gradient, etch_rate, i, j, etch_rate_func):

    alpha_array = [0, 0]
    if(abs(profile[i][j])>=2.0):
        return alpha_array

    stencil = [ [i,j], [min(i+1,size-1),j], [max(0,i-1),j], [i,max(0,j-1)], [i,min(j+1,size-1)]]

    for st in stencil:
        alphavec = alpha(gradient,etch_rate,st[0],st[1],etch_rate_func)
        alpha_array[0] = max(alpha_array[0],alphavec[0])
        alpha_array[1] = max(alpha_array[1],alphavec[1])

    return alpha_array


def alpha(gradient, etch_rate, i, j, etch_rate_func):

    alpha_array = [0, 0]

    normal = normal_phi(gradient, i, j)
    grad = gradient[i][j]
    dVdnx = dV_dnx(normal[0], normal[1],etch_rate_func)
    dVdny = dV_dny(normal[0], normal[1],etch_rate_func)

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

def distance(i, j, edge):
    #increment()
    #print("ENTER DISTANCE: %d times" % (COUNT)) # 45000 раз
    array_of_distances = [0 for ii in range(len(edge))]
    for k in range(len(edge)):
        array_of_distances[k] = np.sqrt(
            (i - edge[k][0]) * (i - edge[k][0]) + (j - edge[k][1]) * (j - edge[k][1])) / sizefact
    return array_of_distances

def V_N(etch_rate, normal): # Возвращает проекцию веткора скорости на номральное направление
    return np.dot(etch_rate, normal) / np.linalg.norm(normal)
def H_1(etch_rate, normal, gradient): # Считает частную рпоизводную Н по phi_x в точке
    return V_N(etch_rate, normal) * gradient[0] / norm(gradient)
def H_2(etch_rate, normal, gradient): # Считает частную рпоизводную Н по phi_y в точке
    return V_N(etch_rate, normal) * gradient[1] / norm(gradient)

def alpha_with_H(gradient, etch_rate, i, j):
    alpha_array = [0, 0]

    normal = normal_phi(gradient, i, j)
    grad = gradient[i][j]

    alpha_array[0] = abs(H_1(etch_rate, normal, grad))

    alpha_array[1] = abs(H_2(etch_rate, normal, grad))

    return alpha_array

def viscosity_coeffs(V, gradient, i, j):
    alpha = [0, 0]

    normal = normal_phi(gradient, i, j)
    g = gradient[i][j]
    nabla_phi_square = norm(g)**2
    phi_x = g[0]
    phi_y = g[1]
    phi_x_square = g[0]**2
    phi_y_square = g[1]**2
    V_x = dV_dnx(normal[0], normal[1])
    V_y = dV_dny(normal[0], normal[1])

    alpha[0] = norm(V_x * phi_y_square / nabla_phi_square - V_y * phi_y * phi_x / nabla_phi_square + V * normal[0])
    alpha[1] = norm(V_y * phi_x_square / nabla_phi_square - V_x * phi_x * phi_y / nabla_phi_square + V * normal[1])

    return alpha