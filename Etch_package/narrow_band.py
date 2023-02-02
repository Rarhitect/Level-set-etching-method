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

# def status_refresh(profile, i, j, k, Status):
#     if profile[i][j] >= (k + 0.5)/sizefact:
#         Status[1].append([[i,j],k])
#         return
#     if profile[i][j] < (k - 0.5)/sizefact:
#         Status[-1].append([[i,j],k])
#         return

def status_refresh(profile, i, j, layer_key, Status):
    for lvl_up in [-3, -2, -1, 1, 2, 3]:
        if (profile[i][j] > (-0.5 + layer_key + lvl_up)/sizefact
                and profile[i][j] <= (0.5 + layer_key + lvl_up)/sizefact):
            Status[lvl_up].append([[i, j], layer_key])
            # if layer_key == 2:
            #     print("appending [%d, %d] to Status[%d] from Layer[%d]" % (i, j, lvl_up, layer_key))