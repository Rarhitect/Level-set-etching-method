import numpy as np
import copy
import math
import json
import csv
from plotting import *
from numerics import *
from PIL import Image
import time

ERR = 1e-15

# global parameters
Gamma = 3
sizefact = 5
size = sizefact * 50
material = [[1] * size for i in range(size)]

numerics_set_sizefact(sizefact, size)
plotting_set_sizefact(sizefact, size)


def gen_edges():
    prfl = [
        [22.400000000000000, 0.00000000000000000],
        [22.365196078431374, -0.23547880690737522],
        [19.79166666666667, -0.6279434850863392],
        [17.585784313725494, -0.9419152276295097],
        [15.196078431372552, -1.883830455259023],
        [15.07352941176471, -4.7880690737833564],
        [15.747549019607849, -7.770800627943483],
        [16.05392156862745, -10.518053375196228],
        [16.66666666666667, -13.108320251177393],
        [17.585784313725494, -15.62009419152276],
        [18.56617647058824, -18.367346938775505],
        [19.607843137254907, -21.19309262166405],
        [20.83333333333334, -23.46938775510204],
        [22.30392156862745, -25.90266875981161],
        [24.142156862745104, -28.257456828885395],
        [26.102941176470594, -30.612244897959187],
        [28.860294117647065, -32.49607535321821],
        [31.556372549019613, -33.28100470957614],
        [34.742647058823536, -33.98744113029827],
        [37.56127450980392, -34.065934065934066],
        [40.563725490196084, -34.14442700156986],
        [43.50490196078432, -34.222919937205646],
        [46.568627450980394, -34.301412872841446],
        [49.387254901960794, -34.301412872841446],
        [50.000000000000001, -34.301412872841446]
    ]

    n = 0
    xi = round(sizefact * prfl[0][0])
    eta = 0
    etap = eta
    ret = []

    while (n + 1) < len(prfl):
        #       skn = math.sqrt( (prfl[n][0]-xi/sizefact)**2 + (prfl[n][1]-eta/sizefact)**2 )
        nnext = min(n + 1, len(prfl) - 1)
        #       snn = math.sqrt( (prfl[n][0]-prfl[nnext][0])**2 + (prfl[n][1]-prfl[nnext][1])**2 )
        n = n + max(0, int(np.sign(abs(xi / sizefact - prfl[n][0]) - abs(prfl[nnext][0] - prfl[n][0]) + 1e-15)))
        nnext = min(n + 1, len(prfl) - 1)
        etap = eta

        eta = math.floor(sizefact * abs(
            prfl[n][1] + (prfl[nnext][1] - prfl[n][1]) * (xi / sizefact - prfl[n][0]) * max(0, 1.0 / (prfl[nnext][0] - prfl[n][0] - 1e-15))))
        # print("etap --- eta = %d --- %d"%(etap,eta))
        for i in range(etap, eta + 1):
            ret.append([i, xi])
        xi = xi + int(np.sign(prfl[nnext][0] - prfl[n][0]))

    return ret

def gen_edges_circle(rad=10.0):
    ret = []
    for j in range(int((50 - rad) * sizefact), 50 * sizefact + 1):
        x = j / sizefact
        xp = (j - 1) / sizefact
        ysq = max(0.0, rad * rad - (50.0 - x) * (50.0 - x))
        ysqp = max(0.0, rad * rad - (50.0 - xp) * (50.0 - xp))
        yp = sizefact * np.sqrt(ysqp)
        y = sizefact * np.sqrt(ysq)
        for i in range(math.floor(yp), math.floor(y) + 1):
            ret.append([i, j])

    return ret

# edge=gen_edges_circle(30.0)
edge = gen_edges()

# print(edge)

# def initialize(profile):
#     for i in range(0, size):
#         for j in range(0, size):
#             profile[i][j] = sdf(i, j, edge)
#             # profile[i][j] = (i - 50)/sizefact

def initialize(profile):
    try:
        with open("ini_profile.json","r") as openfile:
            profile_j = json.load(openfile)
            for i in range(0, size):
                for j in range(0, size):
                    profile[i][j] = profile_j[i][j]
            # profile = copy.deepcopy(profile_j)
    except:
        for i in range(0, size):
            for j in range(0, size):
                profile[i][j] = sdf(i, j, edge)
                # profile[i][j] = (200 - (i+j))/sizefact
                # profile[i][j] = (i - 50)/sizefact

        with open("ini_profile.json","w") as outfile:
            json.dump(profile,outfile)

def putting_layers(profile):
    Layers = dict()
    # filling in the layers:
    for i in range(-size, size + 1):
        Layers[i] = []
        for j in range(0, size):
            for k in range(0, size):
                if (profile[j][k] > (-0.5 + i) / sizefact and profile[j][k] <= (0.5 + i) / sizefact):
                    Layers[i].append([j, k])
        if (np.size(Layers[i]) == 0):
            del Layers[i]
        # print(Layers)
    return Layers


def neighbor_dots(i, j):
    return [[i + 1, j], [i - 1, j], [i, j - 1], [i, j - 1]]

def status_refresh(profile, i, j, k, Status):
    for l in [-3, -2, -1, 1, 2, 3]:
        if(profile[i][j] > (-0.5 + k + l)/sizefact and profile[i][j] <= (0.5 + k + l)/sizefact):
            Status[l].append([[i, j], k])

def etch(profile):
    start = time.time()
    initialize(profile)

    Status = dict()
    Layers = putting_layers(profile)
    keys = [key for key in Layers]

    dt = 0  # time step in seconds
    current_time = 0
    fulltime = 30.0  # 30 sec

    frames = []

    print("Initialising took: %.6s seconds" % (time.time() - start))
    print('\n')

    ic = 0  # iteration counter

    while (current_time < 30.0):
        iteration_start = time.time()

        for k in [-3, -2, -1, 1, 2, 3]:
            Status[k] = []

        g = gradient(profile)
        profile_next = copy.deepcopy(profile)

        if (ic % 25 == 0):
            # phivsx(profile, "phivsx%04d.png" % (t))
            # gxvsx(g, "gvsx%04d.png" % (t))
            heatmap(Layers[0], profile, "silicon%04d.png" % (ic))
            frame = Image.open(f'silicon%04d.png' % (ic))
            frames.append(frame)

        # sophisticated etching for active set:
        V_in_zero = []
        a_in_zero = []
        dtime = []
        for [i, j] in Layers[0]:
            V = np.array(etch_rate(g[i][j][0], g[i][j][1]))
            V_in_zero.append([[i, j], V])
            alphavec = alpha(g, V, i, j)
            # alphavec = alpha_elementary(g, V, i, j)
            a_in_zero.append([[i, j], alphavec])
            dtime.append(1.0 / ((alphavec[0] + alphavec[1]) * sizefact + ERR))
        dt = min(dtime)
        print("dt now is ", dt, "sec")

        for k in [1, 0, -1]:
            for [i, j] in Layers[k]:
                if (k == 0):
                    for element in V_in_zero:
                        if ([i, j] == element[0]):
                            V = element[1]
                    for element in a_in_zero:
                        if ([i, j] == element[0]):
                            alphavec = element[1]
                    H0 = ((V[0] * g[i][j][0] + V[1] * g[i][j][1]))
                    visc = - Gamma * (
                                alphavec[0] * (dright(profile, i, j, 1.0) - dleft(profile, i, j, 1.0) / 2.0) + alphavec[
                            1] * (dbottom(profile, i, j, 1.0) - dtop(profile, i, j, 1.0)) / 2.0)
                    # visc = 0
                    d_phi = - max(0, H0 + visc) * dt
                    # print('visc = ', visc, ', dtop = ', dtop(profile, i, j, 1.0/sizefact), ', dbottom = ', dbottom(profile, i, j, 1.0/sizefact))
                    # print(profile[i-1][j], profile[i][j], profile[i+1][j])
                    profile_next[i][j] = profile[i][j] + d_phi
                    status_refresh(profile_next, i, j, k, Status)
                else:
                    V = np.array(etch_rate(g[i][j][0], g[i][j][1]))
                    alphavec = alpha(g, V, i, j)
                    # alphavec = alpha_elementary(g, V, i, j)
                    H0 = ((V[0] * g[i][j][0] + V[1] * g[i][j][1]))
                    visc = - Gamma * (
                                alphavec[0] * (dright(profile, i, j, 1.0) - dleft(profile, i, j, 1.0) / 2.0) + alphavec[
                            1] * (dbottom(profile, i, j, 1.0) - dtop(profile, i, j, 1.0)) / 2.0)
                    # visc = 0
                    d_phi = - max(0, H0 + visc) * dt
                    profile_next[i][j] = profile[i][j] + d_phi
                    status_refresh(profile_next, i, j, k, Status)

        V_in_zero.clear()
        a_in_zero.clear()
        profile = copy.deepcopy(profile_next)

        # simple etching for not active set:
        for k in range(2, max(keys) + 1):
            Dots_with_neighbors_from_previous_layer = []
            Dots_without_neighbors_from_previous_layer = []
            for [i, j] in Layers[k]:
                if (any(neighbor_dots(i, j)) in Layers[k - 1]):
                    Dots_with_neighbors_from_previous_layer.append([i, j])
                else:
                    Dots_without_neighbors_from_previous_layer.append([i, j])
            for [i, j] in Dots_with_neighbors_from_previous_layer:
                neighbors_value = []
                if ([i + 1, j] in Layers[k - 1]):
                    neighbors_value.append(profile[i + 1][j])
                if ([i - 1, j] in Layers[k - 1]):
                    neighbors_value.append(profile[i - 1, j])
                if ([i, j + 1] in Layers[k - 1]):
                    neighbors_value.append(profile[i][j - 1])
                if ([i, j - 1] in Layers[k - 1]):
                    neighbors_value.append(profile[i][j - 1])
                profile[i][j] = min(neighbors_value) + 1.0 / sizefact
                status_refresh(profile, i, j, k, Status)
            for [i, j] in Dots_without_neighbors_from_previous_layer:
                if (i == 0 and j == 0):
                    profile[i][j] = min(profile[1][0], profile[0][1]) + 1.0 / sizefact
                elif (i == 0 and j == (size - 1)):
                    profile[i][j] = min(profile[1][size - 1], profile[0][size - 2]) + 1.0 / sizefact
                elif (i == (size - 1) and j == 0):
                    profile[i][j] = min(profile[size - 1][1], profile[size - 2][0]) + 1.0 / sizefact
                elif (i == (size - 1) and j == (size - 1)):
                    profile[i][j] = min(profile[size - 1][size - 2], profile[size - 2][size - 1]) + 1.0 / sizefact
                elif (i == 0):
                    profile[i][j] = min(profile[0][j + 1], profile[0][j - 1], profile[1][j]) + 1.0 / sizefact
                elif (j == 0):
                    profile[i][j] = min(profile[i + 1][0], profile[i - 1][0], profile[i][1]) + 1.0 / sizefact
                elif (i == (size - 1)):
                    profile[i][j] = min(profile[size - 1][j - 1], profile[size - 1][j + 1],
                                        profile[size - 2][j]) + 1.0 / sizefact
                elif (j == (size - 1)):
                    profile[i][j] = min(profile[i - 1][size - 1], profile[i + 1][size - 1],
                                        profile[i][size - 2]) + 1.0 / sizefact
                else:
                    profile[i][j] = min(profile[i - 1][j], profile[i + 1][j], profile[i][j - 1],
                                        profile[i][j + 1]) + 1.0 / sizefact
                status_refresh(profile, i, j, k, Status)

        for k in range(-2, min(keys) - 1, -1):
            Dots_with_neighbors_from_previous_layer = []
            Dots_without_neighbors_from_previous_layer = []
            for [i, j] in Layers[k]:
                if (any(neighbor_dots(i, j)) in Layers[k + 1]):
                    Dots_with_neighbors_from_previous_layer.append([i, j])
                else:
                    Dots_without_neighbors_from_previous_layer.append([i, j])
            for [i, j] in Dots_with_neighbors_from_previous_layer:
                neighbors_value = []
                if ([i + 1, j] in Layers[k + 1]):
                    neighbors_value.append(profile[i + 1][j])
                if ([i - 1, j] in Layers[k + 1]):
                    neighbors_value.append(profile[i - 1, j])
                if ([i, j + 1] in Layers[k + 1]):
                    neighbors_value.append(profile[i][j - 1])
                if ([i, j - 1] in Layers[k + 1]):
                    neighbors_value.append(profile[i][j - 1])
                profile[i][j] = max(neighbors_value) - 1.0 / sizefact
                status_refresh(profile, i, j, k, Status)
            for [i, j] in Dots_without_neighbors_from_previous_layer:
                if (i == 0 and j == 0):
                    profile[i][j] = max(profile[1][0], profile[0][1]) - 1.0 / sizefact
                elif (i == 0 and j == (size - 1)):
                    profile[i][j] = max(profile[1][size - 1], profile[0][size - 2]) - 1.0 / sizefact
                elif (i == (size - 1) and j == 0):
                    profile[i][j] = max(profile[size - 1][1], profile[size - 2][0]) - 1.0 / sizefact
                elif (i == (size - 1) and j == (size - 1)):
                    profile[i][j] = max(profile[size - 1][size - 2], profile[size - 2][size - 1]) - 1.0 / sizefact
                elif (i == 0):
                    profile[i][j] = max(profile[0][j + 1], profile[0][j - 1], profile[1][j]) - 1.0 / sizefact
                elif (j == 0):
                    profile[i][j] = max(profile[i + 1][0], profile[i - 1][0], profile[i][1]) - 1.0 / sizefact
                elif (i == (size - 1)):
                    profile[i][j] = max(profile[size - 1][j - 1], profile[size - 1][j + 1],
                                        profile[size - 2][j]) - 1.0 / sizefact
                elif (j == (size - 1)):
                    profile[i][j] = max(profile[i - 1][size - 1], profile[i + 1][size - 1],
                                        profile[i][size - 2]) - 1.0 / sizefact
                else:
                    profile[i][j] = max(profile[i - 1][j], profile[i + 1][j], profile[i][j - 1],
                                        profile[i][j + 1]) - 1.0 / sizefact
                status_refresh(profile, i, j, k, Status)

        for l in [-3, -2, -1, 1, 2, 3]:
            for element in Status[l]:
                if (((element[1] + l) in keys) == False):
                    Layers[element[1]].remove(element[0])
                else:
                    Layers[element[1] + l].append(element[0])
                    Layers[element[1]].remove(element[0])

        print("Iteration %d" % (ic), "took: %.5s seconds" % (time.time() - iteration_start))
        print('\n')

    # for t in range(0, int(fulltime / dt)):
    #     iteration_start = time.time()
    #
    #     for k in [-3, -2, -1, 1, 2, 3]:
    #         Status[k] = []
    #
    #     g = gradient(profile)
    #
    #     if (t % 50 == 0):
    #         # phivsx(profile, "phivsx%04d.png" % (t))
    #         # gxvsx(g, "gvsx%04d.png" % (t))
    #         heatmap(Layers[0], profile, "silicon%04d.png" % (t))
    #         frame = Image.open(f'silicon%04d.png' % (t))
    #         frames.append(frame)
    #
    #     if (t == int(fulltime/dt) - 1):
    #         heatmap(Layers[0], profile, "final_silicon.png")
    #         frame = Image.open(f'final_silicon.png')
    #         frames.append(frame)
    #
    #     # sophisticated etching for active set:
    #     for k in [-1, 0, 1]:
    #         for [i, j] in Layers[k]:
    #             V = np.array(etch_rate(g[i][j][0], g[i][j][1]))
    #             # H0 = norm(V * norm(g[i][j]))
    #             H0 = ((V[0] * g[i][j][0] + V[1] * g[i][j][1]))
    #             alphavec = alpha(g, V, i, j)
    #             visc = - Gamma * (alphavec[0] * (dright(profile, i, j, 1) - dleft(profile, i, j, 1) / 2.0) + alphavec[1] * (dbottom(profile, i, j, 1) - dtop(profile, i, j, 1)) / 2.0)
    #             d_phi = - max(0, H0 + visc) * dt
    #             profile[i][j] = profile[i][j] + d_phi
    #             status_refresh(profile, i, j, k, Status)
    #
    #     # simple etching for not active set:
    #     for k in range(2, max(keys) + 1):
    #         Dots_with_neighbors_from_previous_layer = []
    #         Dots_without_neighbors_from_previous_layer = []
    #         for [i, j] in Layers[k]:
    #             if (any(neighbor_dots(i, j)) in Layers[k - 1]):
    #                 Dots_with_neighbors_from_previous_layer.append([i, j])
    #             else:
    #                 Dots_without_neighbors_from_previous_layer.append([i, j])
    #         for [i, j] in Dots_with_neighbors_from_previous_layer:
    #             neighbors_value = []
    #             if ([i + 1, j] in Layers[k - 1]):
    #                 neighbors_value.append(profile[i + 1][j])
    #             if ([i - 1, j] in Layers[k - 1]):
    #                 neighbors_value.append(profile[i - 1, j])
    #             if ([i, j + 1] in Layers[k - 1]):
    #                 neighbors_value.append(profile[i][j - 1])
    #             if ([i, j - 1] in Layers[k - 1]):
    #                 neighbors_value.append(profile[i][j - 1])
    #             profile[i][j] = min(neighbors_value) + 1.0 / sizefact
    #             status_refresh(profile, i, j, k, Status)
    #         for [i, j] in Dots_without_neighbors_from_previous_layer:
    #             if (i == 0 and j == 0):
    #                 profile[i][j] = min(profile[1][0], profile[0][1]) + 1.0 / sizefact
    #             elif (i == 0 and j == (size - 1)):
    #                 profile[i][j] = min(profile[1][size - 1], profile[0][size - 2]) + 1.0 / sizefact
    #             elif (i == (size - 1) and j == 0):
    #                 profile[i][j] = min(profile[size - 1][1], profile[size - 2][0]) + 1.0 / sizefact
    #             elif (i == (size - 1) and j == (size - 1)):
    #                 profile[i][j] = min(profile[size - 1][size - 2], profile[size - 2][size - 1]) + 1.0 / sizefact
    #             elif (i == 0):
    #                 profile[i][j] = min(profile[0][j + 1], profile[0][j - 1], profile[1][j]) + 1.0 / sizefact
    #             elif (j == 0):
    #                 profile[i][j] = min(profile[i + 1][0], profile[i - 1][0], profile[i][1]) + 1.0 / sizefact
    #             elif (i == (size - 1)):
    #                 profile[i][j] = min(profile[size - 1][j - 1], profile[size - 1][j + 1],
    #                                     profile[size - 2][j]) + 1.0 / sizefact
    #             elif (j == (size - 1)):
    #                 profile[i][j] = min(profile[i - 1][size - 1], profile[i + 1][size - 1],
    #                                     profile[i][size - 2]) + 1.0 / sizefact
    #             else:
    #                 profile[i][j] = min(profile[i - 1][j], profile[i + 1][j], profile[i][j - 1],
    #                                     profile[i][j + 1]) + 1.0 / sizefact
    #             status_refresh(profile, i, j, k, Status)
    #
    #     for k in range(-2, min(keys) - 1, -1):
    #         Dots_with_neighbors_from_previous_layer = []
    #         Dots_without_neighbors_from_previous_layer = []
    #         for [i, j] in Layers[k]:
    #             if (any(neighbor_dots(i, j)) in Layers[k + 1]):
    #                 Dots_with_neighbors_from_previous_layer.append([i, j])
    #             else:
    #                 Dots_without_neighbors_from_previous_layer.append([i, j])
    #         for [i, j] in Dots_with_neighbors_from_previous_layer:
    #             neighbors_value = []
    #             if ([i + 1, j] in Layers[k + 1]):
    #                 neighbors_value.append(profile[i + 1][j])
    #             if ([i - 1, j] in Layers[k + 1]):
    #                 neighbors_value.append(profile[i - 1, j])
    #             if ([i, j + 1] in Layers[k + 1]):
    #                 neighbors_value.append(profile[i][j - 1])
    #             if ([i, j - 1] in Layers[k + 1]):
    #                 neighbors_value.append(profile[i][j - 1])
    #             profile[i][j] = max(neighbors_value) - 1.0 / sizefact
    #             status_refresh(profile, i, j, k, Status)
    #         for [i, j] in Dots_without_neighbors_from_previous_layer:
    #             if (i == 0 and j == 0):
    #                 profile[i][j] = max(profile[1][0], profile[0][1]) - 1.0 / sizefact
    #             elif (i == 0 and j == (size - 1)):
    #                 profile[i][j] = max(profile[1][size - 1], profile[0][size - 2]) - 1.0 / sizefact
    #             elif (i == (size - 1) and j == 0):
    #                 profile[i][j] = max(profile[size - 1][1], profile[size - 2][0]) - 1.0 / sizefact
    #             elif (i == (size - 1) and j == (size - 1)):
    #                 profile[i][j] = max(profile[size - 1][size - 2], profile[size - 2][size - 1]) - 1.0 / sizefact
    #             elif (i == 0):
    #                 profile[i][j] = max(profile[0][j + 1], profile[0][j - 1], profile[1][j]) - 1.0 / sizefact
    #             elif (j == 0):
    #                 profile[i][j] = max(profile[i + 1][0], profile[i - 1][0], profile[i][1]) - 1.0 / sizefact
    #             elif (i == (size - 1)):
    #                 profile[i][j] = max(profile[size - 1][j - 1], profile[size - 1][j + 1],
    #                                     profile[size - 2][j]) - 1.0 / sizefact
    #             elif (j == (size - 1)):
    #                 profile[i][j] = max(profile[i - 1][size - 1], profile[i + 1][size - 1],
    #                                     profile[i][size - 2]) - 1.0 / sizefact
    #             else:
    #                 profile[i][j] = max(profile[i - 1][j], profile[i + 1][j], profile[i][j - 1],
    #                                     profile[i][j + 1]) - 1.0 / sizefact
    #             status_refresh(profile, i, j, k, Status)
    #
    #     for l in [-3, -2, -1, 1, 2, 3]:
    #         for element in Status[l]:
    #             if (((element[1] + l) in keys) == False):
    #                 Layers[element[1]].remove(element[0])
    #             else:
    #                 Layers[element[1] + l].append(element[0])
    #                 Layers[element[1]].remove(element[0])
    #
    #     print("Iteration %d" % (t), "took: %.5s seconds" % (time.time() - iteration_start))

        current_time += dt
        ic += 1

    if (current_time + dt >= 30.0):
        heatmap(Layers[0], profile, "final_silicon.png")
        frame = Image.open(f'final_silicon.png')
        frames.append(frame)

    frames[0].save(
        'etch_evolution.gif',
        save_all=True,
        append_images=frames[1:],
        optimize=True,
        duration=200,
        loop=0
    )
    return profile


def fault(profile):
    # fault_list = []
    # best_fault = 0
    list_of_points = []
    y = []
    for i in range(0, size):
        for j in range(0, size):
            if (material[i][j] <= 0):
                list_of_points.append(
                    [float(j / sizefact), -float(i / sizefact)])
                y.append(float(i / sizefact))  # конвертация номеров ячеек в координаты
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
        fault += abs((list_of_points[i][0] - x[i]) / (list_of_points[i][0]+ERR))
    # fault_list.append(fault)
    # if (len(fault_list) > 1):
    #     if (fault_list[-1] < best_fault):
    #         best_fault = fault_list[-1]
    # else:
    #     best_fault = fault_list[0]

    print("\n", 'Result fault from expected profile:',
          fault / len(list_of_points))  # вернется среднее относительное отклонение


# ======================================================================#

print("\n", '================ STARTING ===============', "\n")
program_start = time.time()
final_silicon = etch(material)

print("\n", '================= FINISH =================', "\n")
# heatmap(final_silicon, "final_silicon.png")
fault(final_silicon)
print("Total work: %s seconds" % (time.time() - program_start))