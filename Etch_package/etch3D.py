from physics import *
from PIL import Image
import time
import timeit
import copy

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

    while current_time < 30.0:
        iteration_start = time.time()

        for n in [-3, -2, -1, 1, 2, 3]:
            Status[n] = []

        g = gradient(profile)
        profile_next = copy.deepcopy(profile)

        if ic % 25 == 0:
            heatmap(Layers[0], "silicon%04d.png" % ic)
            frame = Image.open(f'silicon%04d.png' % ic)
            frames.append(frame)

        # sophisticated etching for active set:
        V_in_zero = []
        a_in_zero = []
        dtime = []

        dtdefinition = time.time()
        for [i, j, k] in Layers[0]:
            V = np.array(etch_rate(g[i][j][k][0], g[i][j][k][1], g[i][j][k][2]))
            if (norm(V) > 1e3):
                print(g[i][j][k][0], g[i][j][k][1], g[i][j][k][2])
                #     boom.append([i, j, k])
                print('[', i, j, k, ']; V = ', V)
            V_in_zero.append([[i, j, k], V])
            alphavec = alpha(g, V, i, j, k)
            # print(alphavec)
            a_in_zero.append([[i, j, k], alphavec])
            dtime.append(1.0 / ((alphavec[0] + alphavec[1] + alphavec[2]) * sizefact + ERR))
        dt = min(dtime)
        print("Time for dt definintion = ", time.time()-dtdefinition)

        if current_time + dt > 30.0:
            dt = 30.0 - current_time
        print("dt now is ", dt, "sec")


        sophisticatedetchingtime = time.time()
        for l in [1, 0, -1]:
            for [i, j, k] in Layers[l]:
                if l == 0:
                    for element in V_in_zero:
                        if [i, j, k] == element[0]:
                            V = element[1]
                    for element in a_in_zero:
                        if [i, j, k] == element[0]:
                            alphavec = element[1]
                    H0 = (V[0] * g[i][j][k][0] + V[1] * g[i][j][k][1] + V[2] * g[i][j][k][2])
                    visc = - Gamma * (
                            alphavec[0] * ((dright(profile, i, j, k, 1.0) - dleft(profile, i, j, k, 1.0)) / 2.0) +
                            alphavec[
                                1] * (dbottom(profile, i, j, k, 1.0) - dtop(profile, i, j, k, 1.0)) / 2.0 + alphavec[
                                2] *
                            (dforward(profile, i, j, k, 1.0) - dback(profile, i, j, k, 1.0)) / 2.0)
                    d_phi = - max(0, H0 + visc) * dt
                    profile_next[i][j][k] = profile[i][j][k] + d_phi
                    status_refresh(profile_next, i, j, k, l, Status)
                else:
                    V = np.array(etch_rate(g[i][j][k][0], g[i][j][k][1], g[i][j][k][2]))
                    alphavec = alpha(g, V, i, j, k)
                    H0 = (V[0] * g[i][j][k][0] + V[1] * g[i][j][k][1] + V[2] * g[i][j][k][2])
                    visc = - Gamma * (
                            alphavec[0] * ((dright(profile, i, j, k, 1.0) - dleft(profile, i, j, k, 1.0)) / 2.0) +
                            alphavec[
                                1] * (dbottom(profile, i, j, k, 1.0) - dtop(profile, i, j, k, 1.0)) / 2.0 + alphavec[
                                2] *
                            (dforward(profile, i, j, k, 1.0) - dback(profile, i, j, k, 1.0)) / 2.0)
                    d_phi = - max(0, H0 + visc) * dt
                    profile_next[i][j][k] = profile[i][j][k] + d_phi
                    status_refresh(profile_next, i, j, k, l, Status)

        V_in_zero.clear()
        a_in_zero.clear()
        profile = copy.deepcopy(profile_next)

        print("Time for sophisticated etching = ", time.time() - sophisticatedetchingtime)

        simpleetchingtime = time.time()
        # simple etching for not active set:
        for l in range(2, max(keys) + 1):
            # Dots_with_neighbors_from_previous_layer = []
            # Dots_without_neighbors_from_previous_layer = []
            for [i, j, k] in Layers[l]:
            #     if any(neighbor_dots(i, j, k)) in Layers[l - 1]:
            #         Dots_with_neighbors_from_previous_layer.append([i, j, k])
            #     else:
            #         Dots_without_neighbors_from_previous_layer.append([i, j, k])
            # for [i, j, k] in Dots_with_neighbors_from_previous_layer:
            #     neighbors_value = []
            #     if [i + 1, j, k] in Layers[l - 1]:
            #         neighbors_value.append(profile[i + 1][j][k])
            #     if [i - 1, j, k] in Layers[l - 1]:
            #         neighbors_value.append(profile[i - 1][j][k])
            #     if [i, j + 1, k] in Layers[l - 1]:
            #         neighbors_value.append(profile[i][j - 1][k])
            #     if [i, j - 1, k] in Layers[l - 1]:
            #         neighbors_value.append(profile[i][j - 1][k])
            #     if [i, j, k + 1] in Layers[l - 1]:
            #         neighbors_value.append(profile[i][j][k + 1])
            #     if [i, j, k - 1] in Layers[l - 1]:
            #         neighbors_value.append(profile[i][j][k - 1])
            #     profile[i][j][k] = min(neighbors_value) + 1.0 / sizefact
            #     status_refresh(profile, i, j, k, l, Status)
            # for [i, j, k] in Dots_without_neighbors_from_previous_layer:
                profile[i][j][k] = min(profile[min(i + 1, size - 1)][j][k], profile[max(i - 1, 0)][j][k],
                                       profile[i][min(j + 1, size - 1)][k], profile[i][max(j - 1, 0)][k],
                                       profile[i][j][min(k + 1, size - 1)],
                                       profile[i][j][max(k - 1, 0)]) + 1.0 / sizefact
                status_refresh(profile, i, j, k, l, Status)

        for l in range(-2, min(keys) - 1, -1):
            # Dots_with_neighbors_from_previous_layer = []
            # Dots_without_neighbors_from_previous_layer = []
            for [i, j, k] in Layers[l]:
            #     if any(neighbor_dots(i, j, k)) in Layers[l + 1]:
            #         Dots_with_neighbors_from_previous_layer.append([i, j, k])
            #     else:
            #         Dots_without_neighbors_from_previous_layer.append([i, j, k])
            # for [i, j, k] in Dots_with_neighbors_from_previous_layer:
            #     neighbors_value = []
            #     if [i + 1, j, k] in Layers[l + 1]:
            #         neighbors_value.append(profile[i + 1][j][k])
            #     if [i - 1, j, k] in Layers[l + 1]:
            #         neighbors_value.append(profile[i - 1][j][k])
            #     if [i, j + 1, k] in Layers[l + 1]:
            #         neighbors_value.append(profile[i][j - 1][k])
            #     if [i, j - 1, k] in Layers[l + 1]:
            #         neighbors_value.append(profile[i][j - 1][k])
            #     if [i, j, k + 1] in Layers[l + 1]:
            #         neighbors_value.append(profile[i][j][k + 1])
            #     if [i, j, k - 1] in Layers[l + 1]:
            #         neighbors_value.append(profile[i][j][k - 1])
            #     profile[i][j][k] = max(neighbors_value) - 1.0 / sizefact
            #     status_refresh(profile, i, j, k, l, Status)
            # for [i, j, k] in Dots_without_neighbors_from_previous_layer:
                profile[i][j][k] = max(profile[min(i + 1, size - 1)][j][k], profile[max(i - 1, 0)][j][k],
                                       profile[i][min(j + 1, size - 1)][k], profile[i][max(j - 1, 0)][k],
                                       profile[i][j][min(k + 1, size - 1)],
                                       profile[i][j][max(k - 1, 0)]) - 1.0 / sizefact
                status_refresh(profile, i, j, k, l, Status)

        print("Time for simple etching = ", time.time() - simpleetchingtime)

        refreshtime = time.time()
        for n in [-3, -2, -1, 1, 2, 3]:
            for element in Status[n]:
                if ((element[1] + n) in keys) == False:
                    Layers[element[1]].remove(element[0])
                else:
                    Layers[element[1] + n].append(element[0])
                    Layers[element[1]].remove(element[0])
        print("Time for refreshing layers = ", time.time() - refreshtime)

        print("Iteration %d" % ic, "took: %.5s seconds" % (time.time() - iteration_start))
        print('\n')

        current_time += dt
        print("Current time: ", current_time)
        ic += 1

    if current_time == 30.0:
        heatmap(Layers[0], "final_silicon.png")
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
