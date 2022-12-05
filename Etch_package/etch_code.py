import numpy as np
import copy
import math
import json
import csv
from plotting import *
from numerics import *
from PIL import Image
import time
import PySimpleGUI as sg
import PyInstaller as pi
from operator import itemgetter

ERR = 1e-15

# global parameters
Gamma = 3
sizefact = 3
sizeX = sizefact * 50
sizeY = sizefact * 50
material = [[1] * sizeX for i in range(sizeY)]

# numerics_set_sizefact(sizefact, size)
# plotting_set_sizefact(sizefact, size)


def gen_edges():
    prfl = []
    xp = []
    yp = []
    with open('initial Qin.csv') as csvfile:
        final_profile_reader = csv.reader(csvfile)
        for row in final_profile_reader:
            xp.append(float(row[0]))
            yp.append( - float(row[1]))
    for k in range(len(xp)):
        prfl.append([xp[k] * sizefact, yp[k] * sizefact])  # prfl points are in cell units

    # prfl is a set of points, we connect them by line segments, and find cells overlaping with the segments

    ret = []

    # iterate over segments, number of segments is number of points - 1
    for n in range(len(prfl) - 1):
        # segment start and segment end in cell units
        xstart = prfl[n][0]
        ystart = prfl[n][1]

        xend = prfl[n + 1][0]
        yend = prfl[n + 1][1]

        # print("segment %d from (%f %f) to (%f %f)"%(n,xstart,ystart,xend,yend))

        # segment equation is y = alpha * x + beta
        alpha = (yend - ystart) / (xend - xstart + ERR)

        # length of the segment in cell units
        dS = np.sqrt((xend - xstart) ** 2 + (yend - ystart) ** 2)

        # traverse the segment from 0 to dS with a step equal to one cell size
        s = 0
        delta_s = 1.0
        sign_dx = np.sign(xend - xstart)
        # sign_dy = np.sign(yend-ystart)
        x = xstart
        y = ystart
        while (s < dS):
            s += delta_s
            # print("adding (%f %f) to ret"%(round(y),round(x)))
            ret.append([round(y), round(x)])
            x = x + sign_dx * delta_s / np.sqrt(alpha ** 2 + 1)
            y = y + sign_dx * alpha * delta_s / np.sqrt(alpha ** 2 + 1)

    return ret


edge = gen_edges()


def initialize(profile):
    try:
        with open("ini_profile.json","r") as openfile:
            profile_j = json.load(openfile)
            for i in range(0, sizeY):
                for j in range(0, sizeX):
                    profile[i][j] = profile_j[i][j]
            # profile = copy.deepcopy(profile_j)
    except:
        for i in range(0, sizeY):
            for j in range(0, sizeX):
                profile[i][j] = sdf(i, j, edge)
                # profile[i][j] = (200 - (i+j))/sizefact
                # profile[i][j] = (i - 50)/sizefact

        with open("ini_profile.json","w") as outfile:
            json.dump(profile,outfile)

def putting_layers(profile):
    Layers = dict()
    # filling in the layers:
    for i in range(-max(sizeX, sizeY), max(sizeX, sizeY) + 1):
        Layers[i] = []
        for j in range(0, sizeY):
            for k in range(0, sizeX):
                if (profile[j][k] > (-0.5 + i) / sizefact and profile[j][k] <= (0.5 + i) / sizefact):
                    Layers[i].append([j, k])
        if (np.size(Layers[i]) == 0):
            del Layers[i]
        # print(Layers)
    return Layers


# def neighbor_dots(i, j):
#     return [[i + 1, j], [i - 1, j], [i, j - 1], [i, j - 1]]

def status_refresh(profile, i, j, k, Status):
    for l in [-3, -2, -1, 1, 2, 3]:
        if(profile[i][j] > (-0.5 + k + l)/sizefact and profile[i][j] <= (0.5 + k + l)/sizefact):
            Status[l].append([[i, j], k])

def fault(layer):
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

def etch(profile):
    start = time.time()
    initialize(profile)

    Status = dict()
    Layers = putting_layers(profile)
    keys = [key for key in Layers]

    current_time = 0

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
        if (current_time + dt > 30.0):
            dt = 30 - current_time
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
                                alphavec[0] * ( (dright(profile, i, j, 1.0) - dleft(profile, i, j, 1.0) ) / 2.0) + alphavec[
                            1] * (dbottom(profile, i, j, 1.0) - dtop(profile, i, j, 1.0)) / 2.0)
                    # visc = 0
                    d_phi = - max(0, H0 + visc) * dt
                    profile_next[i][j] = profile[i][j] + d_phi
                    status_refresh(profile_next, i, j, k, Status)
                else:
                    V = np.array(etch_rate(g[i][j][0], g[i][j][1]))
                    alphavec = alpha(g, V, i, j)
                    # alphavec = alpha_elementary(g, V, i, j)
                    H0 = ((V[0] * g[i][j][0] + V[1] * g[i][j][1]))
                    visc = - Gamma * (
                                alphavec[0] * ( (dright(profile, i, j, 1.0) - dleft(profile, i, j, 1.0) ) / 2.0) + alphavec[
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
            # Dots_with_neighbors_from_previous_layer = []
            # Dots_without_neighbors_from_previous_layer = []
            for [i, j] in Layers[k]:
                profile[i][j] = min(profile[min(i + 1, sizeY - 1)][j], profile[max(i - 1, 0)][j],
                                   profile[i][min(j + 1, sizeX - 1)], profile[i][max(j - 1, 0)]) + 1.0 / sizefact
                status_refresh(profile, i, j, k, Status)

        for k in range(-2, min(keys) - 1, -1):
            # Dots_with_neighbors_from_previous_layer = []
            # Dots_without_neighbors_from_previous_layer = []
            for [i, j] in Layers[k]:
                profile[i][j] = max(profile[min(i + 1, sizeY - 1)][j], profile[max(i - 1, 0)][j],
                                       profile[i][min(j + 1, sizeX - 1)], profile[i][max(j - 1, 0)]) - 1.0 / sizefact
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

        current_time += dt
        print("Current time: ", current_time)
        ic += 1

    if (current_time >= 30.0):
        heatmap(Layers[0], profile, "final_silicon.png")
        frame = Image.open(f'final_silicon.png')
        frames.append(frame)
        # print('Error =', fault(Layers[0]) * 100, '%')

    frames[0].save(
        'etch_evolution.gif',
        save_all=True,
        append_images=frames[1:],
        optimize=True,
        duration=200,
        loop=0
    )
    return profile

# ======================================================================#

# layout = [
#     [sg.Text('Initial profile'), sg.FileBrowse()],
#     [sg.Text('Etch rate function'), sg.FileBrowse()],
#     [sg.Button('Current profile'), sg.Button('Frames')],
#     [sg.Output(size=(160, 54))],
#     # [sg.ProgressBar(len(100), orientation='h', size=(90, 10), key='progressbar')],
#     [sg.Submit('Start'), sg.Button('Quit')]
# ]
#
# window = sg.Window('Etch evolution', layout)
# window.finalize()
# # progress_bar = window['progressbar']
#
# while True:                             # The Event Loop
#     event, values = window.read()
#     # print(event, values) #debug
#     if event in (None, 'Exit', 'Quit'):
#         break
#     if event == 'Start':
#         print("\n", '================ STARTING ===============', "\n")
#         program_start = time.time()
#         final_silicon = etch(material)
#         print("\n", '================= FINISH =================', "\n")
#         fault(final_silicon)
#         print("Total work: %s seconds" % (time.time() - program_start))
#     # if event == 'Current profile':

print("\n", '================ STARTING ===============', "\n")
program_start = time.time()
final_silicon = etch(material)

print("\n", '================= FINISH =================', "\n")
# heatmap(final_silicon, "final_silicon.png")
print("Total work: %s seconds" % (time.time() - program_start))