import numpy as np

sizefact = 20
sizeX = sizefact * 10
sizeY = sizefact * 10

def putting_layers(profile):
    Layers = dict()
    # filling in the layers:
    i = 0
    while True:
        Layers[i] = []
        for j in range(0, sizeY):
            for k in range(0, sizeX):
                if (profile[j][k] > (-0.5 + i) / sizefact and profile[j][k] <= (0.5 + i) / sizefact):
                    Layers[i].append([j, k])
        if len(Layers[i]) == 0:
            del Layers[i]
            break
        i += 1

    i = -1
    while True:
        Layers[i] = []
        for j in range(0, sizeY):
            for k in range(0, sizeX):
                if (profile[j][k] > (-0.5 + i) / sizefact and profile[j][k] <= (0.5 + i) / sizefact):
                    Layers[i].append([j, k])
        if len(Layers[i]) == 0:
            del Layers[i]
            break
        i -= 1

    for k in range(-7,7,1):
        if [75,55] in Layers[k]:
            print("ref point (75,55) is in layer %d" %(k))
        # print(Layers)
    return Layers


# def neighbor_dots(i, j):
#     return [[i + 1, j], [i - 1, j], [i, j - 1], [i, j - 1]]

def status_refresh(profile, i, j, k, Status):
    if i==75 and j==55:
        print("test refresh of ref point")
    for l in [-1,1]:
        if (profile[i][j] >= (-0.5 + k + l)/sizefact and profile[i][j] < (0.5 + k + l)/sizefact):
            Status[l].append([[i, j], k])
            if i==75 and j==55:
                print("appended ref point to status list %d, range val=%g in [%g,%g]"%(l,profile[i][j],(-0.5 + k + l)/sizefact,(0.5 + k + l)/sizefact))
            return
    if i==75 and j==55:
        print("no status list change identified, tested val=%g for ranges [%g,%g] and [%g,%g]"%(profile[i][j],(-0.5 + k - 1)/sizefact,(0.5 + k - 1)/sizefact,(-0.5 + k + 1)/sizefact,(0.5 + k + 1)/sizefact))
