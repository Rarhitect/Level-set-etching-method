import numpy as np
import math
import csv
import matplotlib.pyplot as plt
import matplotlib.colors as colors
from matplotlib import cm  # This allows different color schemes

# global parameters
ERR = 1e-15
Gamma = 1e-7
delta_N = 0.01
sizefact = 2
size = sizefact * 50
material = [[1] * size for i in range(size)]
COUNT = 0

def increment():
    global COUNT
    COUNT = COUNT+1

def profile0func2(j):
    x = j / sizefact
    return -sizefact * (-59.417 * math.exp(-0.228 * x))

c1 = 34.5
c2 = 5.983393
c3 = 0.175613

def profile0func(j):
    x = j / sizefact
    return sizefact * (34.5 - math.exp(5.983393 - 0.175613 * x))


edge1 = [[profile0func(j), j] for j in range(int(14.298 * sizefact), size)]
edge2 = [[profile0func2(j), j] for j in range(int(14.298 * sizefact), 23 * sizefact)]
edge = edge1 + edge2


def print_profile(profile):  # , resistance):
    for i in range(0, size):
        for j in range(0, size):
            if (profile[i][j] > 0):
                #  if (resistance[i][j] > 1):
                #      print('X', end="")
                #  else:
                print('*', end="")
            else:
                print('0', end="")
        print("\n", end="")

def distance(i, j, edge):
    #increment()
    #print("ENTER DISTANCE: %d times" % (COUNT)) # 45000 раз
    array_of_distances = [0 for ii in range(len(edge))]
    for k in range(len(edge)):
        array_of_distances[k] = np.sqrt(
            (i - edge[k][0]) * (i - edge[k][0]) + (j - edge[k][1]) * (j - edge[k][1])) / sizefact
    return array_of_distances

def minsmooth(i, j, edge):
    valij = min(distance(i, j, edge))
    # valu = min(distance(i - 1, j, edge))
    # vald = min(distance(i + 1, j, edge))
    # vall = min(distance(i, j - 1, edge))
    # valr = min(distance(i, j + 1, edge))

    return valij # + (1.0 / 8.0) * (valu + vald + vall + valr)


def initialize(profile):
    for i in range(0, int(2.3 * sizefact)):
        for j in range(0, size):
            if (i > profile0func2(j)):
                profile[i][j] = - minsmooth(i, j, edge)
            else:
                profile[i][j] = + minsmooth(i, j, edge)

    for i in range(int(2.3 * sizefact), size):
        for j in range(0, size):
            if (i < profile0func(j)):
                profile[i][j] = - minsmooth(i, j, edge)
            else:
                profile[i][j] = + minsmooth(i, j, edge)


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

            dery = 1.0 / 2.0 * fullidiff(profile, i, j, h)
            derx = 1.0 / 2.0 * fulljdiff(profile, i, j, h)

            deruy = 1.0 / 8.0 * fullidiff(profile, up, j, h)
            derdy = 1.0 / 8.0 * fullidiff(profile, down, j, h)
            derly = 1.0 / 8.0 * fullidiff(profile, i, left, h)
            derry = 1.0 / 8.0 * fullidiff(profile, i, right, h)

            derux = 1.0 / 8.0 * fulljdiff(profile, up, j, h)
            derdx = 1.0 / 8.0 * fulljdiff(profile, down, j, h)
            derlx = 1.0 / 8.0 * fulljdiff(profile, i, left, h)
            derrx = 1.0 / 8.0 * fulljdiff(profile, i, right, h)

            g[i][j] = [
                derx + derux + derdx + derlx + derrx,
                dery + deruy + derdy + derly + derry
            ]

    # fixed gradient at the border, rather than zero gradient
    for i in range(0, size):
        g[i][0][0] = g[i][1][0]
        g[i][size - 1][0] = g[i][size - 2][0]
        g[0][i][1] = g[1][i][1]
        g[size - 1][i][1] = g[size - 2][i][1]

    return g

Vx = 24.0  # nm/min
Vy = 30.0  # nm/min
Vxy = 20  # nm/min


def etch_rate(x, y):
    if (x == 0 and y == 0):
        return [0, 0]
    rate_vector = [x, y] / np.sqrt(x * x + y * y)
    if (x == 0):
        return rate_vector * Vy  # nm/min
    elif (y == 0):
        return rate_vector * Vx  # nm/min
    elif (abs(x / y) > 1):
        return rate_vector * ((abs(x) - abs(y)) / abs(x) * Vy + abs(y) / abs(x) * Vxy)
    else:
        return rate_vector * ((abs(y) - abs(x)) / abs(y) * Vx + abs(x) / abs(y) * Vxy)


def norm(vector):
    return np.sqrt(vector[0] * vector[0] + vector[1] * vector[1])


def dV_dnx(x, y):  # производная по направлению n_{x}
    return (etch_rate(x + delta_N, y) - etch_rate(x - delta_N, y)) / (2 * delta_N)


def dV_dny(x, y):  # производная по направлению n_{y}
    return (etch_rate(x, y + delta_N) - etch_rate(x, y - delta_N)) / (2 * delta_N)


def normal_phi(gradient, i, j):  # нормаль к поверхности в точке [i][j]
    if (norm(gradient[i][j]) == 0):
        return [0, 0]
    else:
        return [gradient[i][j][0] / norm(gradient[i][j]), -gradient[i][j][1] / norm(gradient[i][j])]


def alpha(gradient, etch_rate, i, j):
    alpha_array = [0, 0]

    normal = normal_phi(gradient, i, j)
    grad = gradient[i][j]

    alpha_array[0] = norm(dV_dnx(normal[0], normal[1])
                * ((grad[1]) ** 2) / (grad[0] ** 2 + grad[1] ** 2 + ERR)
                - dV_dny(normal[0], normal[1])
                * ((grad[1] * grad[0]) / (grad[0] ** 2 + grad[1] ** 2 + ERR))
                + etch_rate * normal[0])

    alpha_array[1] = norm(dV_dny(normal[0], normal[1])
                * ((grad[0]) ** 2) / (grad[0] ** 2 + grad[1] ** 2 + ERR)
                - dV_dnx(normal[0], normal[1])
                * ((grad[0] * grad[1]) / (grad[0] ** 2 + grad[1] ** 2 + ERR))
                + etch_rate * normal[1])

    return alpha_array

def local_alpha(gradient, i, j):
    local_alpha_array = [0, 0]
    H1 = []
    H2 = []

    k = 0

    def V_ik(k):
        return np.array(etch_rate(gradient[i-k][j][0], gradient[i-k][j][1])) * sizefact / 60.0
    def Vik(k):
        return np.array(etch_rate(gradient[i+k][j][0], gradient[i+k][j][1])) * sizefact / 60.0
    def V_jk(k):
        return np.array(etch_rate(gradient[i][j-k][0], gradient[i][j-k][1])) * sizefact / 60.0
    def Vjk(k):
        return np.array(etch_rate(gradient[i][j+k][0], gradient[i][j+k][1])) * sizefact / 60.0

    while(i-k != 0):
        H1.append(abs(H_1(V_ik(k), normal_phi(gradient, i-k, j), gradient[i-k][j])))
        H2.append(abs(H_2(V_ik(k), normal_phi(gradient, i-k, j), gradient[i-k][j])))
        k+=1
        if (k == 3):
            break
    k = 0
    while(i+k != size):
        H1.append(abs(H_1(Vik(k), normal_phi(gradient, i + k, j),
                          gradient[i + k][j])))
        H2.append(abs(H_2(Vik(k), normal_phi(gradient, i + k, j),
                          gradient[i + k][j])))
        k+=1
        if (k == 3):
            break
    k = 0
    while(j-k != 0):
        H1.append(abs(H_1(V_jk(k), normal_phi(gradient, i, j-k),
                          gradient[i][j-k])))
        H2.append(abs(H_2(V_jk(k), normal_phi(gradient, i, j-k),
                          gradient[i][j-k])))
        k+=1
        if (k == 3):
            break
    k = 0
    while(j+k != size):
        H1.append(abs(H_1(Vjk(k), normal_phi(gradient, i, j + k),
                          gradient[i][j + k])))
        H2.append(abs(H_2(Vjk(k), normal_phi(gradient, i, j + k),
                          gradient[i][j + k])))
        k+=1
        if (k == 3):
            break

    local_alpha_array[0] = max(H1)
    local_alpha_array[1] = max(H2)

    return local_alpha_array

def alpha_with_H(gradient, etch_rate, i, j):
    alpha_array = [0, 0]

    normal = normal_phi(gradient, i, j)
    grad = gradient[i][j]

    alpha_array[0] = H_1(etch_rate, normal, grad)

    alpha_array[1] = H_2(etch_rate, normal, grad)

    return alpha_array

def etch(profile):
    initialize(profile)
    dt = 0.09  # in sec
    fulltime = 30  # sec
    for t in range(0, int(fulltime / dt)):  # функция etch это цикл по времени, а не одна итерация травления!

        g = gradient(profile)

        profiletmp = [[1] * size for i in range(size)]

        # if (t % 30 == 0):
        #     phivsy(profile, "phivsy%04d.png" % (t))
        #     gyvsy(g, "gvsy%04d.png" % (t))
        #     heatmap(profile, "silicon%04d.png" % (t))

        # predictor-corrector time stepping

        # predictor step
        for i in range(0, size):
            for j in range(0, size):
                V = np.array(etch_rate(g[i][j][0], g[i][j][1])) * sizefact / 60.0
                H0 = ((V[0] * g[i][j][0] + V[1] * g[i][j][1]))
                visc = - Gamma * (alpha(g, V, i, j)[0] * (dright(profile,i,j,1) - dleft(profile,i,j,1))
                                + alpha(g, V, i, j)[1] * (dbottom(profile,i,j,1) - dtop(profile,i,j,1)))
                H = H0 + visc
                # H1 = []
                # H1.append(abs(H_1(etch_rate(g[i][j][0], g[i][j][1]), normal_phi(g, i, j), g[i][j])))
                # H2 = []
                # H2.append(abs(H_2(etch_rate(g[i][j][0], g[i][j][1]), normal_phi(g, i, j), g[i][j])))
                profiletmp[i][j] = profile[i][j] + (-1) * dt * H

                if (H < 0):
                    print("Negative Hamiltonian")

        # corrector step
        gcorr = gradient(profiletmp)
        for i in range(0, size):
            for j in range(0, size):
                V = np.array(etch_rate(gcorr[i][j][0], gcorr[i][j][1])) * sizefact / 60.0
                Hcorr = ((V[0] * gcorr[i][j][0] + V[1] * gcorr[i][j][1]))
                visc = - Gamma * (alpha(g, V, i, j)[0] * (dright(profile,i,j,1) - dleft(profile,i,j,1))
                                + alpha(g, V, i, j)[1] * (dbottom(profile,i,j,1) - dtop(profile,i,j,1)))
                H = Hcorr + visc
                profile[i][j] = profile[i][j] + (-1) * dt * H

                if (H < 0):
                    print("Negative Hamiltonian")
    # print("MAX |H1| = ", max(H1))
    # print("MAX |H2| = ", max(H2))
    return profile

def etch_with_H(profile):
    initialize(profile)
    dt = 0.01  # in sec
    fulltime = 30  # sec
    for t in range(0, int(fulltime / dt)):  # функция etch это цикл по времени, а не одна итерация травления!

        g = gradient(profile)

        profiletmp = [[1] * size for i in range(size)]

        # if (t % 30 == 0):
        #     phivsy(profile, "phivsy%04d.png" % (t))
        #     gyvsy(g, "gvsy%04d.png" % (t))
        #     heatmap(profile, "silicon%04d.png" % (t))

        # predictor-corrector time stepping

        # predictor step
        for i in range(0, size):
            for j in range(0, size):
                V = np.array(etch_rate(g[i][j][0], g[i][j][1])) * sizefact / 60.0
                H0 = ((V[0] * g[i][j][0] + V[1] * g[i][j][1]))
                visc = - Gamma * (alpha_with_H(g, V, i, j)[0] * (dright(profile, i, j, 1) - dleft(profile, i, j, 1))
                                  + alpha_with_H(g, V, i, j)[1] * (dbottom(profile, i, j, 1) - dtop(profile, i, j, 1)))
                H = H0 + visc
                # H1 = []
                # H1.append(abs(H_1(etch_rate(g[i][j][0], g[i][j][1]), normal_phi(g, i, j), g[i][j])))
                # H2 = []
                # H2.append(abs(H_2(etch_rate(g[i][j][0], g[i][j][1]), normal_phi(g, i, j), g[i][j])))
                profiletmp[i][j] = profile[i][j] + (-1) * dt * H

                if (H < 0):
                    print("Negative Hamiltonian")

        # corrector step
        gcorr = gradient(profiletmp)
        for i in range(0, size):
            for j in range(0, size):
                V = np.array(etch_rate(gcorr[i][j][0], gcorr[i][j][1])) * sizefact / 60.0
                Hcorr = ((V[0] * gcorr[i][j][0] + V[1] * gcorr[i][j][1]))
                visc = - Gamma * (alpha_with_H(g, V, i, j)[0] * (dright(profile, i, j, 1) - dleft(profile, i, j, 1))
                                  + alpha_with_H(g, V, i, j)[1] * (dbottom(profile, i, j, 1) - dtop(profile, i, j, 1)))
                H = Hcorr + visc
                profile[i][j] = profile[i][j] + (-1) * dt * H

                if (H < 0):
                    print("Negative Hamiltonian")
    # print("MAX |H1| = ", max(H1))
    # print("MAX |H2| = ", max(H2))
    return profile

def local_etch(profile):
    initialize(profile)
    dt = 0.01  # in sec
    fulltime = 30  # sec
    for t in range(0, int(fulltime / dt)):  # функция etch это цикл по времени, а не одна итерация травления!

        g = gradient(profile)

        profiletmp = [[1] * size for i in range(size)]

        # if (t % 30 == 0):
        #     phivsy(profile, "phivsy%04d.png" % (t))
        #     gyvsy(g, "gvsy%04d.png" % (t))
        #     heatmap(profile, "silicon%04d.png" % (t))

        # predictor-corrector time stepping

        # predictor step
        for i in range(0, size):
            for j in range(0, size):
                V = np.array(etch_rate(g[i][j][0], g[i][j][1])) * sizefact / 60.0
                H0 = ((V[0] * g[i][j][0] + V[1] * g[i][j][1]))
                visc = - Gamma * (local_alpha(g, i, j)[0] * (dright(profile,i,j,1) - dleft(profile,i,j,1))
                                + local_alpha(g, i, j)[1] * (dbottom(profile,i,j,1) - dtop(profile,i,j,1)))
                H = H0 + visc
                # H1 = []
                # H1.append(abs(H_1(etch_rate(g[i][j][0], g[i][j][1]), normal_phi(g, i, j), g[i][j])))
                # H2 = []
                # H2.append(abs(H_2(etch_rate(g[i][j][0], g[i][j][1]), normal_phi(g, i, j), g[i][j])))
                profiletmp[i][j] = profile[i][j] + (-1) * dt * H

                if (H < 0):
                    print("Negative Hamiltonian")

        # corrector step
        gcorr = gradient(profiletmp)
        for i in range(0, size):
            for j in range(0, size):
                V = np.array(etch_rate(gcorr[i][j][0], gcorr[i][j][1])) * sizefact / 60.0
                Hcorr = ((V[0] * gcorr[i][j][0] + V[1] * gcorr[i][j][1]))
                visc = - Gamma * (local_alpha(g, i, j)[0] * (dright(profile,i,j,1) - dleft(profile,i,j,1))
                                + local_alpha(g, i, j)[1] * (dbottom(profile,i,j,1) - dtop(profile,i,j,1)))
                H = Hcorr + visc
                profile[i][j] = profile[i][j] + (-1) * dt * H

                if (H < 0):
                    print("Negative Hamiltonian")
    # print("MAX |H1| = ", max(H1))
    # print("MAX |H2| = ", max(H2))
    return profile

def fault(profile):
    fault_list = []  # список из ошибок в цикле
    best_fault = 0
    list_of_points = []  # список для точек конечного профиля (чтобы считать зависимость)
    y = []
    for i in range(0, size):
        for j in range(0, size):
            if (material[i][j] <= 0):
                list_of_points.append(
                    [float(j / sizefact), -float(i / sizefact)])  # добавили в список пару чисел -- координата точки
                y.append(float(i / sizefact))
                break
    xp = []
    yp = []
    with open('final_profile.csv') as csvfile:
        final_profile_reader = csv.reader(csvfile)
        for row in final_profile_reader:
            xp.append(float(row[0]))
            yp.append(-float(row[1]))
    x = np.interp(y, yp, xp)
    fault = 0
    for i in range(0, len(list_of_points)):
        fault += abs((list_of_points[i][0] - x[i]))
    fault_list.append(fault)
    if (len(fault_list) > 1):
        if (fault_list[-1] < best_fault):
            best_fault = fault_list[-1]
    else:
        best_fault = fault_list[0]

    print("\n", 'Result fault from expected profile:', best_fault)


def phivsy(profile, fname="phivsy.png", k0=50):
    yarr = [profile[k // size][k % size] for k in range(k0, size * size, size)]
    fig, ax = plt.subplots()
    im = ax.plot(yarr)
    ax.set_title("phi vs y (or vs i) at x=%.2f (j=%d)" % (float(k0 / sizefact), k0))
    ax.set_xlabel("y, nm")
    ax.set_ylabel("phi value (phi=0 is at the profile)")
    ax.grid()
    plt.savefig(fname)
    plt.close(fig)

#    plt.show()

def gyvsy(g, fname="phivsy.png", k0=50):
    yarr = [g[k // size][k % size][0] for k in range(k0, size * size, size)]
    fig, ax = plt.subplots()
    im = ax.plot(yarr)
    ax.set_title("grad_y vs y (or vs i) at x=%.2f (j=%d)" % (float(k0 / sizefact), k0))
    ax.set_xlabel("y, nm")
    ax.set_ylabel("grad_y value")
    ax.grid()
    plt.savefig(fname)
    plt.close(fig)

#    plt.show()

def heatmap(profile, fname="plot.png"):
    fig, ax = plt.subplots()

    bounds = np.array([-40, -20, -10.0, -5, -2.0, -0.5, 0.5, 2.0, 5, 10.0, 20, 40])
    nrm = colors.BoundaryNorm(boundaries=bounds, ncolors=256)
    im = ax.imshow(profile, interpolation='none', norm=nrm, cmap='RdBu_r')  # interpolation='nearest' , cmap=cm.inferno

    # Add a scale bar

    fig.colorbar(im, ax=ax)

    plt.savefig(fname)
    plt.close(fig)

#    plt.show()

def heatmap_grad(vec, fname="plotxy.png"):
    aa = np.arange(0.0, size * size)
    bb = np.arange(0.0, size * size)
    for i in range(size):
        for j in range(size):
            aa[i * size + j] = vec[i][j][0]
            bb[i * size + j] = vec[i][j][1]

    aa = aa.reshape(size, size)
    bb = bb.reshape(size, size)

    # Plot the heatmap using 'inferno' from the cm colour schemes

    fig, (ax1, ax2) = plt.subplots(1, 2)
    bounds = np.linspace(-2.0, 1.0, 10)
    nrm = colors.BoundaryNorm(boundaries=bounds, ncolors=256)
    im1 = ax1.imshow(aa, interpolation='none', norm=nrm, cmap='RdBu_r')  # interpolation='nearest' , cmap=cm.inferno

    # Add a scale bar

    im2 = ax2.imshow(bb, interpolation='none', norm=nrm, cmap='RdBu_r')  # interpolation='nearest' , cmap=cm.inferno
    fig.colorbar(im1, ax=ax1)
    fig.colorbar(im2, ax=ax2)

    plt.savefig(fname)
    plt.close(fig)

def V_N(etch_rate, normal): # Возвращает проекцию веткора скорости на номральное направление
    return np.dot(etch_rate, normal) / np.linalg.norm(normal)
def H_1(etch_rate, normal, gradient): # Считает частную рпоизводную Н по phi_x в точке
    return V_N(etch_rate, normal) * gradient[0] / norm(gradient)
def H_2(etch_rate, normal, gradient): # Считает частную рпоизводную Н по phi_y в точке
    return V_N(etch_rate, normal) * gradient[1] / norm(gradient)

# ==========================================================================================

print("\n", '================ INITIAL PROFILE ===============', "\n")
initialize(material)
# make_mask(1)
# print_profile(material)
# heatmap_grad(gradient(material))
# phivsy(material,"phivsy0.png")
heatmap(material, "material.png")

final_silicon = etch_with_H(material)

print("\n", '================= FINAL PROFILE =================', "\n")
# print_profile(final_silicon)
# fault(final_silicon)
heatmap(final_silicon, "final_silicon.png")
# heatmap_grad(gradient(final_silicon))
# phivsy(final_silicon,"phivsyfin.png")
