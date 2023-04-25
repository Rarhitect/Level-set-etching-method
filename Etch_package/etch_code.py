from operator import itemgetter
from plotting import *
from narrow_band import *
from initialisation_etch import *
import numpy as np
import copy
import time
from PIL import Image

ERR = 1e-15

# global parameters
Gamma = 3
sizefact = 4
sizeX = sizefact * 50
sizeY = sizefact * 50
material = [[1] * sizeX for i in range(sizeY)]
material_2 = [[1] * sizeX for i in range(sizeY)]

# numerics_set_sizefact(sizefact, size)
# plotting_set_sizefact(sizefact, size)

number_of_der = 2
fulltime = 30.0 # sec

def fault(layer):
    error = 0.0
    xp = []
    yp = []
    with open('Qin2017.csv') as csvfile:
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
    return error / num_of_points

def etch(profile):

    initialize(profile)

    Status = dict()
    Layers = putting_layers(profile)
    for lvl in [-3, -2, -1, 1, 2, 3]:
        Status[lvl] = []

    current_time = 0

    frames = []

    ic = 0  # iteration counter

    while (current_time < fulltime):

        print("\nIteration %d" % (ic))

        g = gradient(profile)

        if (ic % 10 == 0):
            heatmap_etch(str(round(current_time, 1)), profile, "etch%04d.png" % (ic))
            frame = Image.open(f'./etch_frames/etch%04d.png' % (ic))
            frames.append(frame)

        # Calculating time step:
        dtime = []
        for [i, j] in Layers[0]:
            V = np.array(etch_rate(g[i][j][0], g[i][j][1]))
            alphavec = alpha_etch(g, V, i, j)
            dtime.append(1.0 / ((alphavec[0] + alphavec[1]) * sizefact + ERR))
        dt = min(dtime)

        if (current_time + dt > fulltime):
            dt = fulltime - current_time
        print("dt =", dt, "sec")

        # Active set processing:
        profile_next = copy.deepcopy(profile)
        for [i, j] in Layers[0]:
            V = np.array(etch_rate(g[i][j][0], g[i][j][1]))
            alphavec = alpha_etch(g, V, i, j)
            H0 = V[0]*g[i][j][0]+V[1]*g[i][j][1]  # H0 = scalar product (V * g)
            visc = - Gamma * (
                    alphavec[0] * ((dright(profile, i, j, 1.0) - dleft(profile, i, j, 1.0)) / 2.0) + alphavec[
                1] * (dbottom(profile, i, j, 1.0) - dtop(profile, i, j, 1.0)) / 2.0)

            d_phi = - max(0, H0 + visc) * dt

            profile_next[i][j] = profile[i][j] + d_phi

            status_refresh(profile_next, i, j, 0, Status)

        profile = copy.deepcopy(profile_next)

        # Simple updating layers plus:
        profile_next = copy.deepcopy(profile)
        for k in [1, 2]:
            for [i, j] in Layers[k]:
                neighbors = [[min(i + 1, sizeY - 1), j], [max(i - 1, 0), j], [i, min(j + 1, sizeX - 1)],
                             [i, max(j - 1, 0)]]
                diag_neighbors = [[max(0, i - 1), max(0, j - 1)], [max(0, i - 1), min(sizeX - 1, j + 1)],
                                  [min(sizeY - 1, i + 1), max(0, j - 1)],
                                  [min(sizeY - 1, i + 1), min(sizeX - 1, j + 1)]]

                neigh_copy = copy.deepcopy(neighbors)
                diag_copy = copy.deepcopy(diag_neighbors)

                for elem in neighbors:
                    if elem in Layers[k - 1] == False:
                        neigh_copy.remove(elem)
                        Status[-1].append([i, j], k)
                for elem in diag_neighbors:
                    if elem in Layers[k - 1] == False:
                        diag_copy.remove(elem)
                        Status[-1].append([i, j], k)

                # =================

                profile_next[i][j] = min([profile[l][m] + 1.0 / sizefact for [l, m] in neigh_copy])

                status_refresh(profile_next, i, j, k, Status)
            profile = copy.deepcopy(profile_next)

        # Simple updating layers minus:
        profile_next = copy.deepcopy(profile)
        for k in [-1, -2]:
            for [i, j] in Layers[k]:
                neighbors = [[min(i + 1, sizeY - 1), j], [max(i - 1, 0), j], [i, min(j + 1, sizeX - 1)],
                             [i, max(j - 1, 0)]]
                diag_neighbors = [[max(0, i - 1), max(0, j - 1)], [max(0, i - 1), min(sizeX - 1, j + 1)],
                                  [min(sizeY - 1, i + 1), max(0, j - 1)],
                                  [min(sizeY - 1, i + 1), min(sizeX - 1, j + 1)]]

                neigh_copy = copy.deepcopy(neighbors)
                diag_copy = copy.deepcopy(diag_neighbors)

                for elem in neighbors:
                    if elem in Layers[k + 1] == False:
                        neigh_copy.remove(elem)
                        Status[1].append([i, j], k)
                for elem in diag_neighbors:
                    if elem in Layers[k + 1] == False:
                        diag_copy.remove(elem)
                        Status[1].append([i, j], k)

                profile_next[i][j] = max([profile[l][m] - 1.0 / sizefact for [l, m] in neigh_copy])

                status_refresh(profile_next, i, j, k, Status)
            profile = copy.deepcopy(profile_next)

        # Dealing with changing status:
        for l in [-3, -2, -1, 1, 2, 3]:
            for elem in Status[l]:

                if abs(elem[1] + l) > number_of_der:
                    Layers[elem[1]].remove(elem[0])
                else:
                    Layers[elem[1] + l].append(elem[0])
                    Layers[elem[1]].remove(elem[0])

                if elem[1] + l == -1:
                    i = elem[0][0]
                    j = elem[0][1]
                    neighbors = [[min(i + 1, sizeY - 1), j], [max(i - 1, 0), j], [i, min(j + 1, sizeX - 1)],
                                 [i, max(j - 1, 0)]]
                    for [p, q] in neighbors:
                        if profile[p][q] <= -2.5 / sizefact:
                            profile[p][q] = profile[i][j] - 1.0 / sizefact
                            Layers[-2].append([p, q])

                if elem[1] + l == 1:
                    i = elem[0][0]
                    j = elem[0][1]
                    neighbors = [[min(i + 1, sizeY - 1), j], [max(i - 1, 0), j], [i, min(j + 1, sizeX - 1)],
                                 [i, max(j - 1, 0)]]
                    for [p, q] in neighbors:
                        if profile[p][q] >= 2.5 / sizefact:
                            profile[p][q] = profile[i][j] + 1.0 / sizefact
                            Layers[2].append([p, q])
            Status[l].clear()

        current_time += dt
        print("Current time: ", current_time)
        ic += 1

        if (current_time >= fulltime):
            heatmap_etch(str(round(fulltime, 1)), profile, "etch_final.png")
            frame = Image.open(f'etch_frames/etch_final.png')
            frames.append(frame)

        frames[0].save(
            './etch_frames/etch_evolution.gif',
            save_all=True,
            append_images=frames[1:],
            optimize=True,
            duration=200,
            loop=0
        )
    return profile

# ======================================================================#

print("\n", '================ STARTING ===============', "\n")
program_start = time.time()
final_silicon = etch(material)

print("\n", '================= FINISH =================', "\n")
initialize_for_comp(material_2)
Layers = putting_layers(material_2)
heatmap_etch(str(0.0), material_2, "etch_comp.png")
heatmap_comparison(final_silicon, Layers[0], "comparison.png")
print("Error:", fault(final_silicon) * 100, '%')
print("Total work: %s seconds" % (time.time() - program_start))