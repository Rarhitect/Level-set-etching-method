import numpy as np

sizefact = 20
sizeX = sizefact * 10
sizeY = sizefact * 10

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