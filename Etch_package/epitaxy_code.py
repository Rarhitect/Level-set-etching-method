from plotting import *
from narrow_band import *
from growth_rate import *
from initialisation import *
import numpy as np
import copy
import time
from PIL import Image

ERR = 1e-15
sizefact = 10
sizeX = sizefact * 10
sizeY = sizefact * 18
material = [[1] * sizeX for i in range(sizeY)]

Gamma = 3
vel = 1.0 / 3600

R100 = 5.1 * vel  # micrometers/sec
R110 = 9.78 * vel  # micrometers/sec
R111 = 6.0 * vel  # micrometers/sec

v100 = [1 / norma([1, 0, 0]), 0 / norma([1, 0, 0]), 0 / norma([1, 0, 0])]
v110 = [1 / norma([1, 1, 0]), 1 / norma([1, 1, 0]), 0 / norma([1, 1, 0])]
v111 = [1 / norma([1, 1, 1]), 1 / norma([1, 1, 1]), 1 / norma([1, 1, 1])]

B = 0.7
h_T = 0.5
Z_0 = 90/sizefact

number_of_der = 2

# ret = gen_edges()

def epitaxy(profile):
    initialize(profile)

    Status = dict()
    Layers = putting_layers(profile)
    for lvl in [-3, -2, -1, 1, 2, 3]:
        Status[lvl] = []

    current_time = 0

    frames = []

    ic = 0  # iteration counter

    # x = np.arange(0, 400, 1) * 2 * np.pi / 400
    #
    # s2 = [growth_rate(symmetry(rotation(vector_mpn([0,1,0],[1,1,1]), -np.arccos(1.0/np.sqrt(3)), [np.cos(yy), np.sin(yy), 0])))
    #       *(B*8e-3+(1-B)*np.exp(h_T*Z_0)*np.exp(-h_T*yy)) for yy in x]
    #
    # fig, ax = plt.subplots(subplot_kw={'projection': 'polar'})
    # # ax.plot(x, s)
    # ax.plot(x, s2)
    #
    # ax.set(title='Direction diagram')
    # # ax.set_rmax(0.05)
    # ax.grid(True)
    #
    # # fig.savefig("gradient_diagram.png")
    # plt.show()

    while (current_time < 30.0):

        print("\nIteration %d" % (ic))

        g = gradient(profile)

        if (ic % 100 == 0):
            heatmap(Layers[-1], Layers[0], Layers[1], profile, "epitaxy%04d.png" % (ic))
            frame = Image.open(f'./epitaxy_frames/epitaxy%04d.png' % (ic))
            frames.append(frame)

        # Calculating time step:
        # dtime = []
        # H_arr = []
        # for [i, j] in Layers[0]:
        #     V_F = growth_rate(symmetry(rotation(vector_mpn([0, 1, 0], [1, 1, 1]), -np.arccos(1.0 / np.sqrt(3)),
        #                                         [g[i][j][0], g[i][j][1], 0]))) * (np.exp(h_T * Z_0) * np.exp(-h_T * max(i / sizefact, Z_0)))
        #     H_arr.append(V_F)
        #     V = np.array(V_F * g[i][j])
        #     alphavec = alpha_epitaxy(g, V, i, j)
        #     dtime.append(1.0 / ((alphavec[0] + alphavec[1]) * sizefact + ERR))
        # dt = min(min(dtime), 0.1/max(H_arr)/sizefact)
        # dt = (0.1/max(H_arr)/sizefact)
        dt = 0.02

        if (current_time + dt > 30.0):
            dt = 30.0 - current_time
        print("dt =", dt, "sec")

        # Active set processing:
        profile_next = copy.deepcopy(profile)
        for [i, j] in Layers[0]:
            V_F = growth_rate(symmetry(rotation(vector_mpn([0, 1, 0], [1, 1, 1]), -np.arccos(1.0 / np.sqrt(3)),
                                                [g[i][j][0], g[i][j][1], 0]))) * (np.exp(h_T * Z_0) * np.exp(-h_T * max(i / sizefact, Z_0)))
            V_F *= 40
            V = np.array(V_F * g[i][j])
            alphavec = alpha_epitaxy(g, V, i, j)
            H0 = V_F  # H0 = scalar product (V * g)
            visc = - Gamma * (
                   alphavec[0] * ((dright(profile, i, j, 1.0) - dleft(profile, i, j, 1.0)) / 2.0) + alphavec[
               1] * (dbottom(profile, i, j, 1.0) - dtop(profile, i, j, 1.0)) / 2.0)
            # visc = 0

            d_phi = + max(0, H0 + visc) * dt
            # if j == 50:
            #     print(H0,'\n', visc, '\n', d_phi)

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

                #=================

                profile_next[i][j] = min([profile[l][m] + 1.0 / sizefact for [l, m] in neigh_copy])

                # print("phi_before =", profile[i][j], "phi_after =", profile_next[i][j], "upper neighbor =", profile[max(i-1,0)][j])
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

        if (current_time >= 30.0):
            heatmap(Layers[-1], Layers[0], Layers[1], profile, "epitaxy_final.png")
            frame = Image.open(f'epitaxy_frames/epitaxy_final.png')
            frames.append(frame)

        frames[0].save(
            './epitaxy_frames/epitaxy_evolution.gif',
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