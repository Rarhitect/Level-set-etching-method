import numpy as np
import copy
import math
import json
import csv
from plotting3D import *
from numerics3D import *
from PIL import Image
import matplotlib as plt
import time
from operator import itemgetter

ERR = 1e-15
sizefact = 1
size = sizefact * 50
pase = 10

def gen_edges():
    prfl = []
    xp = []
    yp = []
    with open('initial Qin.csv') as csvfile:
        final_profile_reader = csv.reader(csvfile)
        for row in final_profile_reader:
            xp.append(float(row[0]))
            yp.append(float(row[1]))
    for k in range(len(xp)):
        prfl.append([xp[k], yp[k]])

    n = 0
    xi = round(sizefact * prfl[0][0])
    eta = 0
    ret = []

    while (n + 1) < len(prfl):
        nnext = min(n + 1, len(prfl) - 1)
        n += max(0, int(np.sign(abs(xi / sizefact - prfl[n][0]) - abs(prfl[nnext][0] - prfl[n][0]) + ERR)))
        nnext = min(n + 1, len(prfl) - 1)
        etap = eta

        eta = math.floor(sizefact * abs(
            prfl[n][1] + (prfl[nnext][1] - prfl[n][1]) * (xi / sizefact - prfl[n][0]) *
            max(0, 1.0 / (prfl[nnext][0] - prfl[n][0] + ERR))))
        for i in range(etap, eta + 1):
            ret.append([i, xi])
        xi = xi + int(np.sign(prfl[nnext][0] - prfl[n][0]))

    ret_dimensional = []
    for k in range(size):
        for j in range(size):
            ret_dimensional.append([ret[k][0], ret[k][1], j])

    return ret_dimensional

def sdf(i, j, k, edge): # signed-distance function in nm scale
    global sizefact
    wmin = 0
    minvec = [0.0, 0.0, 0.0]
    mindist = 50.0 # * sizefact
    for w in range(len(edge)):
        vec = [edge[w][0] - i, edge[w][1] - j, edge[w][2] - k]
        dist = norm(vec) / sizefact
        if (dist < mindist):
            mindist = dist
            wmin = w
            minvec = vec
        else:
            continue
        if (norm(vec) < 1e-5):
            return 0.0

    edge_2d = []
    z_min = edge[wmin][2]
    for i in range(len(edge)):
        if (edge[i][2] == z_min):
            edge_2d.append([edge[i][0], edge[i][1]])

    index = 0
    for i in range(len(edge_2d)):
        if (edge_2d[i] == [edge[wmin][0], edge[wmin][1]]):
            index = i

    delta_p = min(pase, len(edge_2d) - 1 - index)
    delta_m = min(pase, index)

    x0 = edge[wmin][0]
    y0 = edge[wmin][1]
    z0 = edge[wmin][2]

    delta_z = min(pase, size - 1 - z0) + min(pase, z0)

    x1 = edge_2d[index + delta_p][0] - edge_2d[index - delta_m][0]
    y1 = edge_2d[index + delta_p][1] - edge_2d[index - delta_m][1]
    z1 = z0

    x2 = x0
    y2 = y0
    z2 = delta_z

    A = (y1 - y0) * (z2 - z0) - (z1 - z0) * (y2 - y0)
    B = (z1 - z0) * (x2 - x0) - (x1 - x0) * (z2 - z0)
    C = (x1 - x0) * (y2 - y0) - (y1 - y0) * (x2 - x0)

    knormal = [A, B, C]

    sign = np.sign(minvec[0]*knormal[0] + minvec[1]*knormal[1] + minvec[2]*knormal[2])

    return mindist * sign

def initialise(profile, edge):
    try:
        with open("ini_profile.json", "r") as openfile:
            profile_j = json.load(openfile)
            for i in range(0, size):
                for j in range(0, size):
                    for k in range(0, size):
                        profile[i][j][k] = profile_j[i][j][k]
            # profile = copy.deepcopy(profile_j)
    except:
        for i in range(0, size):
            for j in range(0, size):
                for k in range(0, size):
                    profile[i][j][k] = sdf(i, j, k, edge)
                # profile[i][j] = (200 - (i+j))/sizefact
                # profile[i][j] = (i - 50)/sizefact

        with open("ini_profile.json", "w") as outfile:
            json.dump(profile, outfile)