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

# numerics_set_sizefact(sizefact, size)
# plotting_set_sizefact(sizefact, size)

number_of_der = 2
fulltime = 30.0 # sec

def fault(layer):
    error = 0.0
    xp = []
    yp = []
    with open('final_etch_profile.csv') as csvfile:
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
        # dt = 0.02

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

                # POSSIBLY, IT'S WORTH RELYING ON THE PREVIOUS LAYER!!!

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

                # POSSIBLY, IT'S WORTH RELYING ON THE PREVIOUS LAYER!!!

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
    # initialize(profile)
    #
    # Status = dict()
    # Layers = putting_layers(profile)
    # for lvl in [-3, -2, -1, 1, 2, 3]:
    #     Status[lvl] = []
    #
    # current_time = 0.0
    #
    # frames = []
    #
    # ic = 0  # iteration counter
    #
    # while (current_time < 30.0):
    #
    #     print("\nIteration %d" % (ic))
    #
    #     g = gradient(profile)
    #
    #     # Saving frames:
    #     if (ic % 15 == 0):
    #         heatmap(Layers[-1], Layers[0], Layers[1], profile, "silicon%04d.png" % (ic))  #
    #         frame = Image.open(f'silicon%04d.png' % (ic))
    #         frames.append(frame)
    #
    #     # Calculating time step:
    #     dtime = []
    #     for [i, j] in Layers[0]:
    #         V = np.array(etch_rate(g[i][j][0], g[i][j][1]))
    #         alphavec = alpha(g, V, i, j)
    #         dtime.append(1.0 / ((alphavec[0] + alphavec[1]) * sizefact + ERR))
    #     dt = min(dtime)
    #
    #     if (current_time + dt > 30.0):
    #         dt = 30.0 - current_time
    #     print("dt =", dt, "sec")
    #
    #     # Active set processing:
    #     profile_next = copy.deepcopy(profile)
    #
    #     for [i, j] in Layers[0]:
    #         # print("Point [%d, %d] = %f has neighbour [%d, %d] = %f" % (i, j, profile[i][j], max(i - 1, 0), j, profile[max(i - 1, 0)][j]))
    #         V = np.array(etch_rate(g[i][j][0], g[i][j][1]))
    #         # V = 25*g[i][j]
    #         alphavec = alpha(g, V, i, j)
    #         H0 = V[0]*g[i][j][0] + V[1]*g[i][j][1]  # H0 = scalar product (V * g)
    #         visc = - Gamma * (
    #                 alphavec[0] * ((dright(profile, i, j, 1.0) - dleft(profile, i, j, 1.0)) / 2.0) + alphavec[
    #             1] * (dbottom(profile, i, j, 1.0) - dtop(profile, i, j, 1.0)) / 2.0)
    #         # visc = 0
    #         d_phi = - max(0, H0 + visc) * dt
    #         # print("profile[%d][%d] = %f and has d_phi = %f" % (i, j, profile[i][j], d_phi))
    #         profile_next[i][j] = profile[i][j] + d_phi
    #
    #         status_refresh(profile_next, i, j, 0, Status)
    #
    #     profile = copy.deepcopy(profile_next)
    #
    #     # Simple updating Layers plus:
    #     profile_next = copy.deepcopy(profile)
    #     for k in [1,2]:
    #         for [i, j] in Layers[k]:
    #             neighbors = [ [min(i + 1, sizeY - 1), j], [max(i - 1, 0), j], [i, min(j + 1, sizeX - 1)],
    #                          [i, max(j - 1, 0)] ]
    #             diag_neighbors = [ [max(0, i-1), max(0, j-1)], [max(0, i-1), min(sizeX-1, j+1)],
    #                                [min(sizeY-1, i+1), max(0, j-1)], [min(sizeY-1, i+1), min(sizeX-1, j+1)] ]
    #             # POSSIBLY, IT'S WORTH RELYING ON THE PREVIOUS LAYER!!!
    #             profile_next[i][j] = min(min([profile[l][m] + 1.0/sizefact for [l, m] in neighbors]),
    #                                      min([profile[p][q] + np.sqrt(2.0)/sizefact for [p, q] in diag_neighbors]))
    #
    #             if k == 2:
    #                 print("point [%d,%d] = %f -> %f; neighbor_up [%d, %d] = %f -> %f; neighbor_down [%d, %d] = %f -> %f" %
    #                       (i,j,profile[i][j], profile_next[i][j], max(i-1, 0), j, profile[max(i-1,0)][j],
    #                        profile_next[max(i-1,0)][j], min(i+1, sizeY-1), j,
    #                        profile[min(i+1, sizeY-1)][j], profile_next[min(i+1, sizeY-1)][j]))
    #             # print("phi_before =", profile[i][j], "phi_after =", profile_next[i][j], "upper neighbor =", profile[max(i-1,0)][j])
    #             status_refresh(profile_next, i, j, k, Status)
    #         profile = copy.deepcopy(profile_next)
    #
    #
    #     # Simple updating Layers minus:
    #     profile_next = copy.deepcopy(profile)
    #     for k in [-1,-2]:
    #         for [i, j] in Layers[k]:
    #             neighbors = [[min(i + 1, sizeY - 1), j], [max(i - 1, 0), j], [i, min(j + 1, sizeX - 1)],
    #                          [i, max(j - 1, 0)]]
    #             diag_neighbors = [[max(0, i - 1), max(0, j - 1)], [max(0, i - 1), min(sizeX - 1, j + 1)],
    #                               [min(sizeY - 1, i + 1), max(0, j - 1)], [min(sizeY - 1, i + 1), min(sizeX - 1, j + 1)]]
    #             # POSSIBLY, IT'S WORTH RELYING ON THE PREVIOUS LAYER!!!
    #             profile_next[i][j] = max(max([profile[l][m] - 1.0 / sizefact for [l, m] in neighbors]),
    #                                      max([profile[l][m] - np.sqrt(2.0) / sizefact for [l, m] in diag_neighbors]))
    #             status_refresh(profile_next, i, j, k, Status)
    #         profile = copy.deepcopy(profile_next)
    #
    #     # for l in [1,2,3]:
    #     #     print("Status[%d] = " %(l), Status[l])
    #
    #     print("Before change Layer[2] =", Layers[2])
    #
    #     # Dealing with changing status:
    #     for l in [-2, -1, 1, 2]:
    #         for elem in Status[l]:
    #             if abs(elem[1]+l) > number_of_der:
    #                 Layers[elem[1]].remove(elem[0])
    #             else:
    #                 Layers[elem[1]+l].append(elem[0])
    #                 Layers[elem[1]].remove(elem[0])
    #
    #             if elem[1]+l == -1:
    #                 i = elem[0][0]
    #                 j = elem[0][1]
    #                 neighbors = [[min(i + 1, sizeY - 1), j], [max(i - 1, 0), j], [i, min(j + 1, sizeX - 1)],
    #                              [i, max(j - 1, 0)]]
    #                 for [p, q] in neighbors:
    #                     if profile[p][q] <= -2.5 / sizefact:
    #                         profile[p][q] = profile[i][j] - 1.0 / sizefact
    #                         Layers[-2].append([p, q])
    #
    #             if elem[1]+l == 1:
    #                 i = elem[0][0]
    #                 j = elem[0][1]
    #                 neighbors = [[min(i + 1, sizeY - 1), j], [max(i - 1, 0), j], [i, min(j + 1, sizeX - 1)],
    #                              [i, max(j - 1, 0)]]
    #                 for [p, q] in neighbors:
    #                     if profile[p][q] >= 2.5 / sizefact:
    #                         profile[p][q] = profile[i][j] + 1.0 / sizefact
    #                         Layers[2].append([p, q])
    #         Status[l].clear()
    #
    #     print("After change Layer[1] =", Layers[1])
    #
    #     current_time += dt
    #     print("Current time: ", current_time)
    #     ic += 1
    #
    # if (current_time >= 30.0):
    #     heatmap(Layers[-1], Layers[0], Layers[1], profile, "final_silicon.png")
    #     frame = Image.open(f'final_silicon.png')
    #     frames.append(frame)
    #
    # frames[0].save(
    #     'etch_evolution.gif',
    #     save_all=True,
    #     append_images=frames[1:],
    #     optimize=True,
    #     duration=200,
    #     loop=0
    # )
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
print("Error:", fault(final_silicon) * 100, '%')
print("Total work: %s seconds" % (time.time() - program_start))