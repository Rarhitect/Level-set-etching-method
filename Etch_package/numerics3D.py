import numpy as np
import csv
from operator import itemgetter

sizefact = 1
size = sizefact * 50
ERR = 1e-15

def norm(vector):
    return np.sqrt(vector[0] * vector[0] + vector[1] * vector[1] + vector[2] * vector[2])

def dleft(profile, i, j, k, h):
    jnb = max(0, j - 1)
    return (profile[i][jnb+1][k] - profile[i][jnb][k]) / h


def dright(profile, i, j, k, h):
    jnb = min(size - 1, j + 1)
    return (profile[i][jnb][k] - profile[i][jnb-1][k]) / h


def dtop(profile, i, j, k, h):
    inb = max(0, i - 1)
    return (profile[inb+1][j][k] - profile[inb][j][k]) / h


def dbottom(profile, i, j, k, h):
    inb = min(size - 1, i + 1)
    return (profile[inb][j][k] - profile[inb-1][j][k]) / h


def dback(profile, i, j, k, h):
    knb = max(0, k - 1)
    return (profile[i][j][knb+1] - profile[i][j][knb]) / h


def dforward(profile, i, j, k, h):
    knb = min(size - 1, k + 1)
    return (profile[i][j][knb] - profile[i][j][knb-1]) / h


def fullidiff(profile, i, j, k, h):
    return (dtop(profile, i, j, k, h) + dbottom(profile, i, j, k, h)) / 2.0


def fulljdiff(profile, i, j, k, h):
    return (dleft(profile, i, j, k, h) + dright(profile, i, j, k, h)) / 2.0


def fullkdiff(profile, i, j, k, h):
    return (dforward(profile, i, j, k, h) + dback(profile, i, j, k, h)) / 2.0


def gradient(profile): # derivative in units nm over nm
    h = 1.0/sizefact
    g = [[[[0.0, 0.0, 0.0] for i in range(size)] for j in range(size)] for k in range(size)]
    for i in range(0, size):
        for j in range(0, size):
            for k in range(0, size):

                dery = fullidiff(profile, i, j, k, h) # 1.0 / 2.0 *
                derx = fulljdiff(profile, i, j, k, h) # 1.0 / 2.0 *
                derz = fullkdiff(profile, i, j, k, h)

                g[i][j][k] = [
                    derx,
                    dery,
                    derz
                ]

                g[i][j][k] = g[i][j][k] / (norm(g[i][j][k]) + ERR)

    return g

def fault_2d(layer):
    error = 0.0
    xp = []
    yp = []
    with open('final_profile.csv') as csvfile:
        final_profile_reader = csv.reader(csvfile)
        for row in final_profile_reader:
            xp.append(float(row[0]) * sizefact)
            yp.append(-float(row[1]) * sizefact)
    num_of_points = len(xp)
    sorted_layer = sorted(layer, key=itemgetter(0))
    res_list = []
    layer_yp = []
    for element in sorted_layer:
        if element[0] in yp:
            layer_yp.append(element)
    # print(layer_yp)
    for k in range(len(sorted_layer)):
        if sorted_layer[k][0] not in res_list:
            if sorted_layer[k][0] not in yp:
                x = np.interp(sorted_layer[k][0], yp, xp)
                num_of_points += 1
                w = k
                delta = []
                while (sorted_layer[w][0] == sorted_layer[k][0]):
                    delta.append(abs(x - sorted_layer[w][1]))
                    if (w != (len(sorted_layer) - 1)):
                        w += 1
                    else:
                        break
                error += min(delta / x)
            else:
                for k in range(len(layer_yp)):
                    error += abs(layer_yp[k][1] - xp[k]) / xp[k]
            res_list.append(sorted_layer[k][0])
    # print(res_list)
    return error / num_of_points