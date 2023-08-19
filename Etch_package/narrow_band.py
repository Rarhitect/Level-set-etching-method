sizefact = 12
sizeX = sizefact * 10
sizeY = sizefact * 18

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

def status_refresh(profile, i, j, layer_key, Status):
    for lvl_up in [-3, -2, -1, 1, 2, 3]:
        if (profile[i][j] > (-0.5 + layer_key + lvl_up)/sizefact
                and profile[i][j] <= (0.5 + layer_key + lvl_up)/sizefact):
            Status[lvl_up].append([[i, j], layer_key])

def status_refresh_stateless(profile_val, Status):
    layer_key = 0
    for lvl_up in [-3, -2, -1, 1, 2, 3]:
        if (profile_val > (-0.5 + layer_key + lvl_up)/sizefact
                and profile_val <= (0.5 + layer_key + lvl_up)/sizefact):
            return (lvl_up,layer_key)
        else:
            return (0,layer_key)