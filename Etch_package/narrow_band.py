import numpy as np

ERR = 1e-15
sizefact = 1
size = sizefact * 50

def putting_layers(profile):
    Layers = dict()
    # filling in the layers:
    for i in range(-size, size + 1):
        Layers[i] = []
        for j in range(0, size):
            for k in range(0, size):
                for l in range(0, size):
                    if (profile[j][k][l] > (-0.5 + i) / sizefact and profile[j][k][l] <= (0.5 + i) / sizefact):
                        Layers[i].append([j, k, l])
        if (np.size(Layers[i]) == 0):
            del Layers[i]
        # print(Layers)
    return Layers


def neighbor_dots(i, j, k):
    return [[i + 1, j, k], [i - 1, j, k], [i, j + 1, k], [i, j - 1, k], [i, j, k + 1], [i, j, k - 1]]

def status_refresh(profile, i, j, k, l, Status):
    for n in [-3, -2, -1, 1, 2, 3]:
        if (profile[i][j][k] > (-0.5 + l + n)/sizefact and profile[i][j][k] <= (0.5 + l + n)/sizefact):
            Status[n].append([[i, j, k], l])
