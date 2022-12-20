from numerics import *
from plotting import *
from narrow_band import *
from growth_rate import *
import numpy as np
import copy
import json
import csv
import time
from PIL import Image

ERR = 1e-15
sizefact = 10
sizeX = sizefact * 8
sizeY = sizefact * 10
material = [[1] * sizeX for i in range(sizeY)]

Gamma = 3
vel = 120.0 / 3600

R100 = 5.1 * vel  # micrometers/sec
R110 = 9.78 * vel  # micrometers/sec
R111 = 6.0 * vel  # micrometers/sec

v100 = [1, 0, 0] / norma([1, 0, 0])
v110 = [1, 1, 0] / norma([1, 1, 0])
v111 = [1, 1, 1] / norma([1, 1, 1])

B = 0.7
h_T = 0.5


def gen_edges():
    prfl = []
    xp = []
    yp = []
    with open('growth_task.csv') as csvfile:
        final_profile_reader = csv.reader(csvfile)
        for row in final_profile_reader:
            xp.append(float(row[0]))
            yp.append(float(row[1]))
    for k in range(len(xp)):
        prfl.append([abs(xp[k] * sizefact - 0.96*sizefact), abs(sizeY - yp[k] * sizefact)])  # prfl points are in cell units

    # prfl is a set of points, we connect them by line segments, and find cells intersecting with the segments

    ret = []

    # iterate over segments, number of segments is number of points - 1
    for n in range(len(prfl) - 1):
        # segment start and segment end in cell units
        xstart = prfl[n][0]
        ystart = prfl[n][1]

        xend = prfl[n + 1][0]
        yend = prfl[n + 1][1]

        # segment equation is y = alpha * x + beta
        alpha = (yend - ystart) / (xend - xstart + ERR)

        # length of the segment in cell units
        dS = np.sqrt((xend - xstart) ** 2 + (yend - ystart) ** 2)

        # traverse the segment from 0 to dS with a step equal to one cell size
        s = 0
        delta_s = 1.0
        sign_dx = np.sign(xend - xstart)

        x = xstart
        y = ystart
        while (s < dS):
            s += delta_s
            ret.append([round(y), round(x)])
            x = x + sign_dx * delta_s / np.sqrt(alpha ** 2 + 1)
            y = y + sign_dx * alpha * delta_s / np.sqrt(alpha ** 2 + 1)

    return ret


edge = gen_edges()


def initialize(profile):
    try:
        with open("ini_epitaxy.json", "r") as openfile:
            profile_j = json.load(openfile)
            for i in range(0, sizeY):
                for j in range(0, sizeX):
                    profile[i][j] = profile_j[i][j]
            # profile = copy.deepcopy(profile_j)
    except:
        for i in range(0, sizeY):
            for j in range(0, sizeX):
                profile[i][j] = (i-50)/sizefact
                # profile[i][j] = sdf(i, j, edge)
                # profile[i][j] = (30 - (np.sqrt(3.0) * i + 1.0 * j) / 2.0) / sizefact
                # profile[i][j] = (i - 150)/sizefact

        with open("ini_epitaxy.json", "w") as outfile:
            json.dump(profile, outfile)

number_of_der = 2

def epitaxy(profile):
    initialize(profile)

    Status = dict()
    Layers = putting_layers(profile)
    for i in range(-number_of_der-1, number_of_der+2):
        Status[i] = []

    # for i in keys:
    #     print("Layer[",i,"] = ", Layers[i])

    current_time = 0

    frames = []

    ic = 0  # iteration counter

    while (current_time < 30.0):

        print("\nIteration %d" % (ic))

        g = gradient(profile)
        profile_next = copy.deepcopy(profile)

        if (ic % 1 == 0):
            heatmap(Layers[-1], Layers[0], Layers[1], profile, "epitaxy%04d.png" % (ic)) #
            frame = Image.open(f'epitaxy%04d.png' % (ic))
            frames.append(frame)

        # sophisticated method for active set:
        dtime = []
        for [i, j] in Layers[0]:
            V_F = growth_rate(symmetry([g[i][j][0], g[i][j][1], 0]))
            V = np.array(V_F * g[i][j])
            alphavec = alpha(g, V, i, j)
            dtime.append(1.0 / ((alphavec[0] + alphavec[1]) * sizefact + ERR))
        dt = min(dtime)

        if (current_time + dt > 30.0):
            dt = 30.0 - current_time
        print("dt now is ", dt, "sec")

        # active set processing:
        for [i, j] in Layers[0]:

            V_F = growth_rate(symmetry([g[i][j][0], g[i][j][1], 0]))
            V = np.array(V_F * g[i][j])
            alphavec = alpha(g, V, i, j)
            H0 = V_F  # H0 = scalar product (V * g)
            visc = - Gamma * (
                   alphavec[0] * ((dright(profile, i, j, 1.0) - dleft(profile, i, j, 1.0)) / 2.0) + alphavec[
               1] * (dbottom(profile, i, j, 1.0) - dtop(profile, i, j, 1.0)) / 2.0)
            # visc = 0
            d_phi = + max(0, H0 + visc) * dt

            profile_next[i][j] = profile[i][j] + d_phi
            if profile_next[i][j] <= -0.5/sizefact:
                Status[-1].append([[i, j], 0])
            if profile_next[i][j] > 0.5/sizefact:
                Status[1].append([[i, j], 0])

        profile = copy.deepcopy(profile_next)

        # non-active set processing:
        for k in range(1, number_of_der+1):
            for [i, j] in Layers[k]:
                neighbors = [[min(i + 1, sizeY - 1), j], [max(i - 1, 0), j], [i, min(j + 1, sizeX - 1)],
                          [i, max(j - 1, 0)]]
                for dot in neighbors:
                    if (dot in Layers[k-1]) == False:
                        neighbors.remove(dot)

                if len(neighbors) == 0:
                    Layers[k].remove([i, j])
                    if k != number_of_der:
                        Layers[k+1].append([i, j])
                    continue

                profile[i][j] = min([profile[l][m] + 1.0/sizefact for [l,m] in neighbors])

                if profile[i][j] <= (-0.5+k)/sizefact:
                    Status[k-1].append([[i,j], k])
                if profile[i][j] > (0.5+k)/sizefact:
                    Status[k+1].append([[i,j], k])

        for k in range(-1, -number_of_der-1, -1):
            for [i, j] in Layers[k]:
                neighbors = [[min(i + 1, sizeY - 1), j], [max(i - 1, 0), j], [i, min(j + 1, sizeX - 1)],
                             [i, max(j - 1, 0)]]
                diag_neighbors = [[min(i + 1, sizeY - 1), min(j + 1, sizeX - 1)], [max(i - 1, 0), max(j - 1, 0)],
                              [max(i - 1, 0), min(j + 1, sizeX - 1)], [min(i + 1, sizeY - 1), max(j - 1, 0)]]

                for dot in neighbors:
                    if (dot in Layers[k+1]) == False:
                        neighbors.remove(dot)
                for dot in diag_neighbors:
                    if (dot in Layers[k+1]) == False:
                        diag_neighbors.remove(dot)

                if len(neighbors) == 0 and len(diag_neighbors) == 0:
                    Layers[k].remove([i, j])
                    if k != -number_of_der:
                        Layers[k-1].append([i, j])
                    continue

                profile[i][j] = max(max([profile[l][m] - 1.0/sizefact for [l,m] in neighbors]),
                                   max([profile[l][m] - np.sqrt(2.0)/sizefact for [l,m] in diag_neighbors]))

                if profile[i][j] <= (-0.5+k)/sizefact:
                    Status[k-1].append([[i,j], k])
                if profile[i][j] > (0.5+k)/sizefact:
                    Status[k+1].append([[i,j], k])

        print("Status lists = ", Status)
        print("Layers = ", Layers)

        # refreshing all the layers and status lists:
        for i in range(-number_of_der, number_of_der+1):
            for elem in Status[i]:
                if i == number_of_der+1 or i == -number_of_der-1:
                    print("Deleting points")
                    Status[i].remove(elem)
                    Layers[elem[1]].remove(elem[0])
                else:
                    Layers[elem[1]].remove(elem[0])
                    Layers[i].append(elem[0])

                neighbors = [[min(elem[0][0] + 1, sizeY - 1), elem[0][1]],
                             [max(elem[0][0] - 1, 0), elem[0][1]], [elem[0][0], min(elem[0][1] + 1, sizeX - 1)],
                             [elem[0][0], max(elem[0][1] - 1, 0)]]
                for dot in neighbors:


            # Status[i].clear()


        current_time += dt
        print("Current time: ", current_time)
        ic += 1

        if (current_time >= 30.0):
            heatmap(Layers[-1], Layers[0], Layers[1], profile, "epitaxy_final.png")
            frame = Image.open(f'epitaxy_final.png')
            frames.append(frame)

        frames[0].save(
            'epitaxy_evolution.gif',
            save_all=True,
            append_images=frames[1:],
            optimize=True,
            duration=200,
            loop=0
        )

    return profile


print("\n", '================ STARTING ===============', "\n")
program_start = time.time()
final_silicon = epitaxy(material)

print("\n", '================= FINISH =================', "\n")
print("Total work: %s seconds" % (time.time() - program_start))