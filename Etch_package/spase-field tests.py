import numpy as np
import math
import csv
from plotting import *
from numerics import *
import seaborn as sns
import pandas as pd
import matplotlib.pyplot as plt

# global parameters:
Gamma = 3
sizefact = 15
size = sizefact * 50

Vx = 24.0  # nm/min

space = np.full(size, 1.0) # this is our 1-dimensional space

def form_the_space(space):
    edge = int(len(space)/2)
    space[edge] = 0.0
    for i in range(0, edge - 1):
        space[i] = space[edge] + (edge - i)/sizefact
        # print("space[", i, "] = ", space[i])
        space[i + edge + 1] = space[edge] - (i + 1)/sizefact
        # print("space[", i + edge + 1, "] = ", space[i + edge + 1])
    return space

profile = form_the_space(space) # generating the edge in 1D

# print(profile)

def dleft_1d(profile, i, h):
    inb = max(0, i - 1)
    return (profile[i] - profile[inb]) / h

def dright_1d(profile, i, h):
    inb = min(size - 1, i + 1)
    return (profile[inb] - profile[i]) / h

def fulljdiff_1d(profile, i, h):
    return (dleft_1d(profile, i, h) + dright_1d(profile, i, h)) / 2.0

def gradient_1d(profile):
    h = 1/sizefact
    g = np.zeros(size)
    for i in range(1, size-1):
        derx = fulljdiff_1d(profile, i, h)
        g[i] = derx

        # limit gradient
        g[i] = min(max(g[i], -0.25 / h), 0.25 / h)

    # fixed gradient at the border, rather than zero gradient
    g[0] = g[1]
    g[size - 1] = g[size - 2]

    return g

etch_rate_1d = sizefact / 60.0 * Vx  # grid points per second

def alpha_1d(V):
    alpha = Gamma * V / sizefact
    return alpha

def etch_1d(profile):
    L_0 = []  # this is our layer of active points
    L_b = []  # 'b' means backward, as this is L_{-1}
    L_f = []  # 'f' means forward, as this is L_{+1}

    for i in range(len(profile)):
        if (profile[i] >= -0.5 and profile[i] <= 0.5):
            L_0.append(i)
        if (profile[i] >= -1.5 and profile[i] < -0.5):
            L_b.append(i)
        if (profile[i] > 0.5 and profile[i] <= 1.5):
            L_f.append(i)

    # print("L_0 = ", L_0)
    # print("L_{-1} = ", L_b)
    # print("L_{+1} = ", L_f)

    # status lists:
    S_b = []
    S_f = []

    dt = 0.05  # in sec
    fulltime = 30.0  # 30 sec
    for t in range(0, int(fulltime / dt)):

        g = gradient_1d(profile)

        print("iteration number %d" % (t))

        for i in range(L_0):
            V = etch_rate_1d
            H0 = V * g[i]
            alpha = alpha_1d(V)
            visc = - alpha * fulljdiff_1d(profile, i, 1.0/sizefact)
            H = max(0, H0 + visc)
            profile[i] = profile[i] + (-1) * dt * H

            if (H < 0):
                raise Exception("Negative Hamiltonian")

    return profile

def heatmap_1d(profile):
    data = pd.DataFrame(profile, columns=["Material"])
    heatmap_plot = sns.heatmap(data, yticklabels = 200, center=0, cmap='RdBu_r', vmin = -25, vmax = 25)
    plt.show()

# ======================================================================

final_profile = etch_1d(profile)
heatmap_1d(final_profile)