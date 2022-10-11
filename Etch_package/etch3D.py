from physics import *
from PIL import Image
import time

ERR = 1e-15
sizefact = 1
size = sizefact * 50
Gamma = 3
material = [[[[1] for i in range(size)] for j in range(size)] for k in range(size)]


def etch(profile):
    start = time.time()
    edge = gen_edges()
    initialise(profile, edge)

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