import copy
import json
import csv
from plotting import *
from numerics import *
from narrow_band import *
from PIL import Image
import time
from operator import itemgetter

ERR = 1e-15

# global parameters
Gamma = 3
sizefact = 3
sizeX = sizefact * 50
sizeY = sizefact * 50
material = [[1] * sizeX for i in range(sizeY)]
label = [[0] * sizeX for i in range(sizeY)]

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
                # profile[i][j] = sdf(i, j, edge)
                # profile[i][j] = (200 - (i+j))/sizefact
                profile[i][j] = (i - 50)/sizefact

        with open("ini_profile.json","w") as outfile:
            json.dump(profile,outfile)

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

def etch(profile, label):
    # start = time.time()
    # initialize(profile)
    #
    # Status = dict()
    # Layers = putting_layers(profile)
    # keys = [key for key in Layers]
    #
    # current_time = 0
    #
    # frames = []
    #
    # print("Initialising took: %.6s seconds" % (time.time() - start))
    # print('\n')
    #
    # ic = 0  # iteration counter
    #
    # while (current_time < 30.0):
    #     iteration_start = time.time()
    #
    #     for k in [-3, -2, -1, 1, 2, 3]:
    #         Status[k] = []
    #
    #     g = gradient(profile)
    #     profile_next = copy.deepcopy(profile)
    #
    #     if (ic % 25 == 0):
    #         heatmap(Layers[0], profile, "silicon%04d.png" % (ic))
    #         frame = Image.open(f'silicon%04d.png' % (ic))
    #         frames.append(frame)
    #
    #     # sophisticated etching for active set:
    #     V_in_zero = []
    #     a_in_zero = []
    #     dtime = []
    #     for [i, j] in Layers[0]:
    #         V = np.array(etch_rate(g[i][j][0], g[i][j][1]))
    #         V_in_zero.append([[i, j], V])
    #         alphavec = alpha(g, V, i, j)
    #         # alphavec = alpha_elementary(g, V, i, j)
    #         a_in_zero.append([[i, j], alphavec])
    #         dtime.append(1.0 / ((alphavec[0] + alphavec[1]) * sizefact + ERR))
    #     dt = min(dtime)
    #     if (current_time + dt > 30.0):
    #         dt = 30 - current_time
    #     print("dt now is ", dt, "sec")
    #
    #     for k in [1, 0, -1]:
    #         for [i, j] in Layers[k]:
    #             if (k == 0):
    #                 for element in V_in_zero:
    #                     if ([i, j] == element[0]):
    #                         V = element[1]
    #                 for element in a_in_zero:
    #                     if ([i, j] == element[0]):
    #                         alphavec = element[1]
    #                 H0 = ((V[0] * g[i][j][0] + V[1] * g[i][j][1]))
    #                 visc = - Gamma * (
    #                             alphavec[0] * ( (dright(profile, i, j, 1.0) - dleft(profile, i, j, 1.0) ) / 2.0) + alphavec[
    #                         1] * (dbottom(profile, i, j, 1.0) - dtop(profile, i, j, 1.0)) / 2.0)
    #                 # visc = 0
    #                 d_phi = - max(0, H0 + visc) * dt
    #                 profile_next[i][j] = profile[i][j] + d_phi
    #                 status_refresh(profile_next, i, j, k, Status)
    #             else:
    #                 V = np.array(etch_rate(g[i][j][0], g[i][j][1]))
    #                 alphavec = alpha(g, V, i, j)
    #                 # alphavec = alpha_elementary(g, V, i, j)
    #                 H0 = ((V[0] * g[i][j][0] + V[1] * g[i][j][1]))
    #                 visc = - Gamma * (
    #                             alphavec[0] * ( (dright(profile, i, j, 1.0) - dleft(profile, i, j, 1.0) ) / 2.0) + alphavec[
    #                         1] * (dbottom(profile, i, j, 1.0) - dtop(profile, i, j, 1.0)) / 2.0)
    #                 # visc = 0
    #                 d_phi = - max(0, H0 + visc) * dt
    #                 profile_next[i][j] = profile[i][j] + d_phi
    #                 status_refresh(profile_next, i, j, k, Status)
    #
    #     V_in_zero.clear()
    #     a_in_zero.clear()
    #     profile = copy.deepcopy(profile_next)
    #
    #     # simple etching for not active set:
    #     for k in range(2, max(keys) + 1):
    #         # Dots_with_neighbors_from_previous_layer = []
    #         # Dots_without_neighbors_from_previous_layer = []
    #         for [i, j] in Layers[k]:
    #             profile[i][j] = min(profile[min(i + 1, sizeY - 1)][j], profile[max(i - 1, 0)][j],
    #                                profile[i][min(j + 1, sizeX - 1)], profile[i][max(j - 1, 0)]) + 1.0 / sizefact
    #             status_refresh(profile, i, j, k, Status)
    #
    #     for k in range(-2, min(keys) - 1, -1):
    #         # Dots_with_neighbors_from_previous_layer = []
    #         # Dots_without_neighbors_from_previous_layer = []
    #         for [i, j] in Layers[k]:
    #             profile[i][j] = max(profile[min(i + 1, sizeY - 1)][j], profile[max(i - 1, 0)][j],
    #                                    profile[i][min(j + 1, sizeX - 1)], profile[i][max(j - 1, 0)]) - 1.0 / sizefact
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
    #     print("Iteration %d" % (ic), "took: %.5s seconds" % (time.time() - iteration_start))
    #     print('\n')
    #
    #     current_time += dt
    #     print("Current time: ", current_time)
    #     ic += 1

    initialize(profile)

    Status = dict()
    Layers = putting_layers(profile)
    for i in range(-number_of_der, number_of_der + 1):
        Status[i] = []

    for i in range(sizeY):
        for j in range(sizeX):
            if [i, j] in Layers[2]:
                label[i][j] = 2
            elif [i, j] in Layers[1]:
                label[i][j] = 1
            elif [i, j] in Layers[0]:
                label[i][j] = 0
            elif [i, j] in Layers[-1]:
                label[i][j] = -1
            elif [i, j] in Layers[-2]:
                label[i][j] = -2
            elif profile[i][j] < 0:
                label[i][j] = -3
            else:
                label[i][j] = 3

    current_time = 0

    frames = []

    ic = 0  # iteration counter

    while (current_time < 30.0):

        print("\nIteration %d" % (ic))

        g = gradient(profile)
        profile_next = copy.deepcopy(profile)

        if (ic % 1 == 0):
            heatmap(Layers[-1], Layers[0], Layers[1], profile, "silicon%04d.png" % (ic))  #
            frame = Image.open(f'silicon%04d.png' % (ic))
            frames.append(frame)

        # sophisticated method for active set:
        dtime = []
        for [i, j] in Layers[0]:
            V = np.array(etch_rate(g[i][j][0], g[i][j][1]))
            alphavec = alpha(g, V, i, j)
            dtime.append(1.0 / ((alphavec[0] + alphavec[1]) * sizefact + ERR))
        dt = min(dtime)

        if (current_time + dt > 30.0):
            dt = 30.0 - current_time
        print("dt =", dt, "sec")

        # active set processing:
        for [i, j] in Layers[0]:

            # V = np.array(etch_rate(g[i][j][0], g[i][j][1]))
            V = 10 * g[i][j]
            alphavec = alpha(g, V, i, j)
            H0 = V[0]*g[i][j][0] + V[1]*g[i][j][1]  # H0 = scalar product (V * g)
            visc = - Gamma * (
                    alphavec[0] * ((dright(profile, i, j, 1.0) - dleft(profile, i, j, 1.0)) / 2.0) + alphavec[
                1] * (dbottom(profile, i, j, 1.0) - dtop(profile, i, j, 1.0)) / 2.0)
            visc = 0
            d_phi = - max(0, H0 + visc) * dt

            profile_next[i][j] = profile[i][j] + d_phi
            if profile_next[i][j] <= -0.5 / sizefact:
                Layers[0].remove([i, j])
                Status[-1].append([i, j])
            if profile_next[i][j] > 0.5 / sizefact:
                Layers[0].remove([i, j])
                Status[1].append([i, j])

        profile = copy.deepcopy(profile_next)

        # Updating Layer1:
        profile_next = copy.deepcopy(profile)
        for [i, j] in Layers[1]:
            neighbors = [[min(i + 1, sizeY - 1), j], [max(i - 1, 0), j], [i, min(j + 1, sizeX - 1)],
                         [i, max(j - 1, 0)]]
            for dot in neighbors:
                if (dot in Layers[0]) == False:
                    neighbors.remove(dot)

            if len(neighbors) == 0:
                Layers[1].remove([i, j])
                Status[2].append([i, j])
            else:
                profile_next[i][j] = min([profile[l][m] + 1.0 / sizefact for [l, m] in neighbors])

                if profile_next[i][j] <= (0.5) / sizefact:
                    Layers[1].remove([i, j])
                    Status[0].append([i, j])
                if profile_next[i][j] > (1.5) / sizefact:
                    Layers[1].remove([i, j])
                    Status[2].append([i, j])

        profile = copy.deepcopy(profile_next)

        # Updating Layer-1:
        profile_next = copy.deepcopy(profile)
        for [i, j] in Layers[-1]:
            neighbors = [[min(i + 1, sizeY - 1), j], [max(i - 1, 0), j], [i, min(j + 1, sizeX - 1)],
                         [i, max(j - 1, 0)]]
            for dot in neighbors:
                if (dot in Layers[0]) == False:
                    neighbors.remove(dot)

            if len(neighbors) == 0:
                Layers[-1].remove([i, j])
                Status[-2].append([i, j])
            else:
                profile_next[i][j] = max([profile[l][m] - 1.0 / sizefact for [l, m] in neighbors])

                if profile_next[i][j] < (-1.5) / sizefact:
                    Layers[-1].remove([i, j])
                    Status[-2].append([i, j])
                if profile_next[i][j] >= (-0.5) / sizefact:
                    Layers[-1].remove([i, j])
                    Status[0].append([i, j])

        profile  = copy.deepcopy(profile_next)

        # Updating Layer2:
        profile_next = copy.deepcopy(profile)
        for [i, j] in Layers[2]:
            neighbors = [[min(i + 1, sizeY - 1), j], [max(i - 1, 0), j], [i, min(j + 1, sizeX - 1)],
                         [i, max(j - 1, 0)]]
            for dot in neighbors:
                if (dot in Layers[1]) == False:
                    neighbors.remove(dot)

            if len(neighbors) == 0:
                Layers[2].remove([i, j])
                label[i][j] = 3
                profile_next[i][j] = 3.0 / sizefact
            else:
                profile_next[i][j] = min([profile[l][m] + 1.0 / sizefact for [l, m] in neighbors])

                if profile_next[i][j] <= (1.5) / sizefact:
                    Layers[2].remove([i, j])
                    Status[1].append([i, j])
                if profile_next[i][j] > (2.5) / sizefact:
                    Layers[2].remove([i, j])
                    label[i][j] = 3
                    profile_next[i][j] = 3.0 / sizefact

        profile = copy.deepcopy(profile_next)

        # Updating Layer-2:
        profile_next = copy.deepcopy(profile)
        for [i, j] in Layers[-2]:
            neighbors = [[min(i + 1, sizeY - 1), j], [max(i - 1, 0), j], [i, min(j + 1, sizeX - 1)],
                         [i, max(j - 1, 0)]]
            for dot in neighbors:
                if (dot in Layers[-1]) == False:
                    neighbors.remove(dot)

            if len(neighbors) == 0:
                Layers[-2].remove([i, j])
                label[i][j] = -3
                profile_next[i][j] = -3.0 / sizefact
            else:
                profile_next[i][j] = max([profile[l][m] - 1.0 / sizefact for [l, m] in neighbors])

                if profile_next[i][j] < (-2.5) / sizefact:
                    Layers[-2].remove([i, j])
                    label[i][j] = -3
                    profile_next[i][j] = -3.0 / sizefact
                if profile_next[i][j] >= (-1.5) / sizefact:
                    Layers[-2].remove([i, j])
                    Status[-1].append([i, j])

        profile = copy.deepcopy(profile_next)

        # print("Status lists = ", Status)
        # print("Layers = ", Layers)

        # Dealing with changing status:
        for dot in Status[0]:
            label[dot[0]][dot[1]] = 0
            Layers[0].append(dot)
            Status[0].remove(dot)
        for dot in Status[1]:
            label[dot[0]][dot[1]] = 1
            Layers[1].append(dot)
            Status[1].remove(dot)
            neighbors = [[min(dot[0] + 1, sizeY - 1), dot[1]], [max(dot[0] - 1, 0), dot[1]],
                         [dot[0], min(dot[1] + 1, sizeX - 1)], [dot[0], max(dot[1] - 1, 0)]]
            for [l, m] in neighbors:
                if profile[l][m] == 3:
                    profile[l][m] = profile[dot[0]][dot[1]] + 1.0 / sizefact
                    Status[2].append([l, m])
        for dot in Status[-1]:
            label[dot[0]][dot[1]] = -1
            Layers[-1].append(dot)
            Status[-1].remove(dot)
            neighbors = [[min(dot[0] + 1, sizeY - 1), dot[1]], [max(dot[0] - 1, 0), dot[1]],
                         [dot[0], min(dot[1] + 1, sizeX - 1)], [dot[0], max(dot[1] - 1, 0)]]
            for [l, m] in neighbors:
                if profile[l][m] == -3:
                    profile[l][m] = profile[dot[0]][dot[1]] - 1.0 / sizefact
                    Status[-2].append([l, m])
        for dot in Status[2]:
            label[dot[0]][dot[1]] = 2
            Layers[2].append(dot)
            Status[2].remove(dot)
        for dot in Status[-2]:
            label[dot[0]][dot[1]] = -2
            Layers[-2].append(dot)
            Status[-2].remove(dot)

        current_time += dt
        print("Current time: ", current_time)
        ic += 1

    if (current_time >= 30.0):
        heatmap(Layers[-1], Layers[0], Layers[1], profile, "final_silicon.png")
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
final_silicon = etch(material, label)

print("\n", '================= FINISH =================', "\n")
# heatmap(final_silicon, "final_silicon.png")
print("Total work: %s seconds" % (time.time() - program_start))