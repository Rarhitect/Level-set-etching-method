from plotting import *
from initialisation_epitaxy import *
import time
from PIL import Image
from parallel_coding import *
from operator import itemgetter

ERR = 1e-15
sizefact = 6
sizeX = sizefact * 10
sizeY = sizefact * 18

material = [[1] * sizeX for i in range(sizeY)]
material_2 = [[1] * sizeX for i in range(sizeY)]

Gamma = 3.
vel = 1.0 / 3600

R100 = 2.0 * vel  # micrometers/sec
R110 = 5.0 * vel  # micrometers/sec
R111 = 2.0 * vel  # micrometers/sec

v100 = [1 / LA.norm([1, 0, 0]), 0 / LA.norm([1, 0, 0]), 0 / LA.norm([1, 0, 0])]
v110 = [1 / LA.norm([1, 1, 0]), 1 / LA.norm([1, 1, 0]), 0 / LA.norm([1, 1, 0])]
v111 = [1 / LA.norm([1, 1, 1]), 1 / LA.norm([1, 1, 1]), 1 / LA.norm([1, 1, 1])]

B = 0.7
h_T = 0.5
Z_0 = 9 # Z_0 in micrometers is the level of the highest point of the pillar

number_of_der = 2

velocity_multiplier = 40.0

fulltime = 30.0 # sec

def cosine_distr(x, mu, s):
    return 1/(2*s) * (1 + np.cos((x - mu)/s * np.pi))

def Flux_gas(i, j):
    F_D = cosine_distr(j/sizefact, sizeX/2., 3.1)
    F_hT = np.exp(h_T * Z_0) * np.exp(-h_T * max(i / sizefact, Z_0))
    return B * F_D + (1-B) * F_hT

def Flux_plasm(i, j):
    x = j/sizefact
    mu = sizeX/2.
    s = 1/np.sqrt(np.pi)
    distr = 1. / np.sqrt(np.pi) / s * np.exp(-((x - mu) / s) ** 2)
    F_D = 3.5 * distr
    F_hT = np.exp(h_T * Z_0) * np.exp(-h_T * max(i / sizefact, Z_0))
    return B * F_D + (1 - B) * F_hT

def epitaxy(profile):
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

        if (ic % 50 == 0):
            heatmap_epitaxy(str(round(current_time * velocity_multiplier, 1)), profile, "epitaxy%04d.png" % (ic))
            frame = Image.open(f'./epitaxy_frames/epitaxy%04d.png' % (ic))
            frames.append(frame)

        # Calculating time step:
        dtime = []
        for [i, j] in Layers[0]:
            # n_corrected = rotation(np.cross([0, 1, 0], [1, 1, 1]), -np.arccos(1.0 / np.sqrt(3)),
            #                        [g[i][j][0], g[i][j][1], 0])
            # n_F = symmetry(n_corrected)
            V = np.array(diamond_rate(g[i][j][0], g[i][j][1]))* Flux_plasm(i, j) * velocity_multiplier
            # V_F = growth_rate(n_F) * Flux_plasm(i, j) * velocity_multiplier
            # print("Point [%d, %d]:" %(i,j))
            # print("Velocity = %g; \nFlux = %g;" %(V_F, Flux(i,j)))
            # V = np.array(V_F * g[i][j])
            alphavec = alpha_epitaxy(g, V, i, j)
            # print("Viscosity = [%g, %g]" %(alphavec[0], alphavec[1]))
            new_dt = 1.0 / ((alphavec[0] + alphavec[1]) * sizefact + ERR)
            # print("New dt = %f" %(new_dt))
            dtime.append(new_dt)
        dt = min(min(dtime), 0.05)
        # dt = 0.01

        if (current_time + dt > fulltime):
            dt = fulltime - current_time
        print("dt =", dt, "sec")

        # Active set processing:
        profile_next = copy.deepcopy(profile)
        for [i, j] in Layers[0]:
            V = np.array(diamond_rate(g[i][j][0], g[i][j][1])) * Flux_plasm(i, j) * velocity_multiplier
            alphavec = alpha_epitaxy(g, V, i, j)
            H0 = V[0]*g[i][j][0]+V[1]*g[i][j][1]  # H0 = scalar product (V * g)
            visc = - Gamma * (
                   alphavec[0] * ((dright(profile, i, j, 1.0) - dleft(profile, i, j, 1.0)) / 2.0) + alphavec[
               1] * (dbottom(profile, i, j, 1.0) - dtop(profile, i, j, 1.0)) / 2.0)

            d_phi = + max(0, H0 + visc) * dt

            profile_next[i][j] = profile[i][j] + d_phi

            status_refresh(profile_next, i, j, 0, Status)

        # Layers_0_parts = []
        # for n in range(8):
        #     Layers_0_parts.append(Layers[0][ 8*n/len(Layers[0]) : 8*(n+1)/len(Layers[0]):1])
        #
        # for part in Layers_0_parts:
        #     p = mp.Process(target=Active_process, args=(profile, g, part, Status, dt))
        #     p.start()
        #     p.join()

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

        if (current_time >= fulltime):
            heatmap_epitaxy(str(round(fulltime * velocity_multiplier, 1)), profile, "epitaxy_final.png")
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

def fault_ep(layer):
    error = 0.0
    xp = []
    yp = []
    with open('20min.csv') as csvfile:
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


print("\n", '================ STARTING ===============', "\n")
initialize_for_comp_ep(material_2)
Layers = putting_layers(material_2)
heatmap_epitaxy(str(0.0), material_2, "epitaxy_comp.png")
program_start = time.time()
final_silicon = epitaxy(material)

print("\n", '================= FINISH =================', "\n")
heatmap_comparison_epitaxy(final_silicon, Layers[0], "comparison_ep.png")
print("Error:", fault_ep(final_silicon) * 100, '%')
print("Total work: %s seconds" % (time.time() - program_start))