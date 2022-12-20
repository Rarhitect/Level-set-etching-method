import numpy as np

sizefact = 10
sizeX = sizefact * 8
sizeY = sizefact * 10

number_of_der = 2

def putting_layers(profile):
    Layers = dict()
    # filling in the layers:
    i = -number_of_der
    while i < (number_of_der + 1):
        Layers[i] = []
        for j in range(0, sizeY):
            for k in range(0, sizeX):
                if (profile[j][k] > (-0.5 + i) / sizefact and profile[j][k] <= (0.5 + i) / sizefact):
                    Layers[i].append([j, k])
        if len(Layers[i]) == 0:
            del Layers[i]
            break
        i += 1

    return Layers

def status_refresh(profile, i, j, k, Status):
    if profile[i][j] >= (k + 0.5)/sizefact:
        Status[1].append([[i,j],k])
        return
    if profile[i][j] < (k - 0.5)/sizefact:
        Status[-1].append([[i,j],k])
        return