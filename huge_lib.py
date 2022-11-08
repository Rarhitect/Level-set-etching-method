import matplotlib.pyplot as plt
import matplotlib.colors as colors
import numpy as np
from PIL import Image
import time
import json
import csv
from operator import itemgetter
import copy

ERR = 1e-15
sizefact = 1
size = sizefact * 50
Gamma = 3
pase = 3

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

        # dtdefinition = time.time()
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
        # print("Time for dt definintion = ", time.time()-dtdefinition)

        if current_time + dt > 30.0:
            dt = 30.0 - current_time
        print("dt now is ", dt, "sec")


        # sophisticatedetchingtime = time.time()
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

        # print("Time for sophisticated etching = ", time.time() - sophisticatedetchingtime)

        # simpleetchingtime = time.time()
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

        # print("Time for simple etching = ", time.time() - simpleetchingtime)

        # refreshtime = time.time()
        for n in [-3, -2, -1, 1, 2, 3]:
            for element in Status[n]:
                if ((element[1] + n) in keys) == False:
                    Layers[element[1]].remove(element[0])
                else:
                    Layers[element[1] + n].append(element[0])
                    Layers[element[1]].remove(element[0])
        # print("Time for refreshing layers = ", time.time() - refreshtime)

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


def gen_edges():
    prfl = []
    xp = []
    yp = []
    with open('Cython development/initial Qin.csv') as csvfile:
        final_profile_reader = csv.reader(csvfile)
        for row in final_profile_reader:
            xp.append(float(row[0]))
            yp.append(float(row[1]))
    for k in range(len(xp)):
        prfl.append([xp[k] * sizefact, -yp[k] * sizefact])  # prfl points are in cell units

    # prfl is a set of points, we connect them by line segments, and find cells overlaping with the segments

    ret = []

    # iterate over segments, number of segments is number of points - 1
    for n in range(len(prfl) - 1):
        # segment start and segment end in cell units
        xstart = prfl[n][0]
        ystart = prfl[n][1]

        xend = prfl[n + 1][0]
        yend = prfl[n + 1][1]

        # print("segment %d from (%f %f) to (%f %f)"%(n,xstart,ystart,xend,yend))

        # segment equation is y = alpha * x + beta
        alpha = (yend - ystart) / (xend - xstart + ERR)

        # length of the segment in cell units
        dS = np.sqrt((xend - xstart) ** 2 + (yend - ystart) ** 2)

        # traverse the segment from 0 to dS with a step equal to one cell size
        s = 0
        delta_s = 1.0
        sign_dx = np.sign(xend - xstart)
        # sign_dy = np.sign(yend-ystart)
        x = xstart
        y = ystart
        while (s < dS):
            s += delta_s
            # print("adding (%f %f) to ret"%(round(y),round(x)))
            ret.append([round(y), round(x)])
            x = x + sign_dx * delta_s / np.sqrt(alpha ** 2 + 1)
            y = y + sign_dx * alpha * delta_s / np.sqrt(alpha ** 2 + 1)

    #

    # print(ret)
    # heatmap_l(ret,[[[1] for i in range(size)] for j in range(size)])
    # print("heatmap updated")

    ret_dimensional = []
    for k in range(len(ret)):
        for j in range(size):
            ret_dimensional.append([ret[k][0], ret[k][1], j])

    return ret_dimensional


def distance_to_surface(i0, j0, k0, edge_2d):
    def f(n, k):
        return np.sqrt((edge_2d[n][0] - i0) ** 2 + (edge_2d[n][1] - j0) ** 2 + (k - k0) ** 2)

    L = len(edge_2d) - 1
    array_of_distances = []
    for k in range(size):
        n = 0
        dsmooth = 8
        for it in range(7):

            fr = f(max(dsmooth * 2, min(n + dsmooth, L - 1)),
                   k)  # сглаживаем на dsmooth, поэтому нужны ограничители слева и справа
            fl = f(min(L - 1 - 2 * dsmooth, max(n - dsmooth, 0)),
                   k)  # сглаживаем на dsmooth, поэтому нужны ограничители слева и справа
            fmid = f(min(L - 1 - dsmooth, max(n, dsmooth)),
                     k)  # должна быть данная точка, но если вблизи границы, то шагать некуда, поэтому отступаем

            dn = 2 * dsmooth

            der1 = (fr - fl) / dn
            der2 = (fr - 2 * fmid + fl) / 2 / dn
            if der2 == 0:
                n += 1
                continue
            # print("k=",k,"f=",f(n,k),"fl=",fl,"fr=",fr,"fmid=",fmid,"der1=",der1,"der2=",der2,"L=",L)
            n = round(n - der1 / der2)
            # n = round(n - f(n, k) / (f()))
            # print("n получиалсь ", n)
            if (n < 0):
                n = 0
            if (n > L):
                n = L
        dist = f(n, k)
        array_of_distances.append([dist, n, k])
    print(array_of_distances)
    array_of_distances = sorted(array_of_distances, key=itemgetter(0))
    # print("Distance = ", dist, "; initial pt = [", i0, ',', j0, ',', k0, '] ; surface pt = [', edge_2d[n][0], ',', edge_2d[n][1], ',', k, ']')
    # if (array_of_distances[0][0] <= 0.5 and array_of_distances[0][0] >= -0.5):
    #     print("Distance = ", array_of_distances[0][0], "; initial pt = [", i0, ',', j0, ',', k0, '] ; surface pt = [', edge_2d[array_of_distances[0][1]][0], ',',
    #       edge_2d[array_of_distances[0][1]][0], ',', array_of_distances[0][2], ']')
    return array_of_distances[0]


def sdf_2d(i, j, edge):  # signed-distance function in nm scale
    global sizefact
    #    val = 50.0 * sizefact
    normals = []

    def normal(vector):
        return np.sqrt(vector[0] ** 2 + vector[1] ** 2)

    kmin = 0
    minvec = [0.0, 0.0]
    mindist = 50.0  # * sizefact
    for k in range(len(edge)):
        vec = [edge[k][0] - i, edge[k][1] - j]
        dist = normal(vec) / sizefact
        if (dist < mindist):
            mindist = dist
            kmin = k
            minvec = vec
        else:
            continue
        if (normal(vec) < 1e-5):
            return 0.0

    previ = max(0, kmin - 10)
    nexti = min(kmin + 10, len(edge) - 1)
    knormal = [-(edge[nexti][1] - edge[previ][1]), (edge[nexti][0] - edge[previ][0])]

    sign = np.sign(minvec[0] * knormal[0] + minvec[1] * knormal[1])  # /(norm(vec)*norm(knormal))
    # print("minvec: (%g, %g); normal: (%g, %g); mindist: %g; sign: %g"%(minvec[0],minvec[1],knormal[0],knormal[1],mindist,sign))

    return mindist * sign


def sdf_3d(i, j, edge):
    global sizefact

    edge_2d = []
    for c in range(len(edge)):
        if (edge[c][2] == 0):
            edge_2d.append([edge[c][0], edge[c][1]])

    return sdf_2d(i, j, edge_2d)


def sdf(i, j, k, edge):  # signed-distance function in nm scale
    global sizefact

    edge_2d = []
    for c in range(len(edge)):
        if (edge[c][2] == 0):
            edge_2d.append([edge[c][0], edge[c][1]])

    information = distance_to_surface(i, j, k, edge_2d)
    distance = information[0] / sizefact

    # wmin = 0
    # minvec = [0.0, 0.0, 0.0]
    # mindist = 50.0 # * sizefact
    # for w in range(len(edge)):
    #     vec = [edge[w][0] - i, edge[w][1] - j, edge[w][2] - k]
    #     dist = norm(vec) / sizefact
    #     if (dist < mindist):
    #         mindist = dist
    #         wmin = w
    #         minvec = vec
    #     else:
    #         continue
    #     if (norm(vec) < 1e-5):
    #         return 0.0
    #
    # edge_2d = []
    # z_min = edge[wmin][2]
    # for i in range(len(edge)):
    #     if (edge[i][2] == z_min):
    #         edge_2d.append([edge[i][0], edge[i][1]])

    index = information[1]

    delta_p = min(pase, len(edge_2d) - index - 1)
    delta_m = min(pase, index)

    x0 = edge_2d[information[1]][0]
    y0 = edge_2d[information[1]][1]
    z0 = information[2]

    #    delta_z = min(pase, size - 1 - z0) + min(pase, z0)
    delta_z = pase * (2 * np.heaviside(size - z0 - pase, 0) - 1)

    x1 = edge_2d[index + delta_p][0] - edge_2d[index - delta_m][0]
    y1 = edge_2d[index + delta_p][1] - edge_2d[index - delta_m][1]
    z1 = z0

    x2 = x0
    y2 = y0
    z2 = z0 + delta_z

    # if(i==2):
    #    print("(x0 y0 z0)=(%f %f %f); (x1 y1 z1)=(%f %f %f); (x2 y2 z2)=(%f %f %f); (delta_p delta_m delta_z)=(%d %d %d)"%
    #            (x0,y0,z0,x1,y1,z1,x2,y2,z2,delta_p,delta_m,delta_z))

    A = (y1 - y0) * (z2 - z0) - (z1 - z0) * (y2 - y0)
    B = (z1 - z0) * (x2 - x0) - (x1 - x0) * (z2 - z0)
    C = (x1 - x0) * (y2 - y0) - (y1 - y0) * (x2 - x0)

    knormal = [A, B, C]

    minvec = [x0 - i, y0 - j, z0 - k]

    sign = np.sign(minvec[0] * knormal[0] + minvec[1] * knormal[1] + minvec[2] * knormal[2])

    # if(i==2):
    #    print("(i j k)=(%d %d %d); knormal=(%f %f %f); minvec=(%f %f %f); sign=%f; mindist=%f "%(i,j,k,knormal[0],knormal[1],knormal[2],minvec[0],minvec[1],minvec[2],sign,mindist))

    return distance * sign


def initialise(profile, edge):
    try:
        with open("Cython development/ini_profile.json", "r") as openfile:
            profile_j = json.load(openfile)
            for i in range(0, size):
                for j in range(0, size):
                    for k in range(0, size):
                        profile[i][j][k] = profile_j[i][j][k]
            # profile = copy.deepcopy(profile_j)
    except:
        for i in range(0, size):
            for j in range(0, size):
                for k in range(0, size):
                    profile[i][j][k] = sdf_3d(i, j, edge)
                # profile[i][j] = (200 - (i+j))/sizefact
                # profile[i][j] = (i - 50)/sizefact

        with open("Cython development/ini_profile.json", "w") as outfile:
            json.dump(profile, outfile)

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

def norm(vector):
    return np.sqrt(vector[0] * vector[0] + vector[1] * vector[1] + vector[2] * vector[2])

def dleft(profile, i, j, k, h):
    jnb = max(0, j - 1)
    return (profile[i][jnb+1][k] - profile[i][jnb][k]) / h


def dright(profile, i, j, k, h):
    jnb = min(size - 1, j + 1)
    return (profile[i][jnb][k] - profile[i][jnb-1][k]) / h


def dtop(profile, i, j, k, h):
    inb = max(0, i - 1)
    return (profile[inb+1][j][k] - profile[inb][j][k]) / h


def dbottom(profile, i, j, k, h):
    inb = min(size - 1, i + 1)
    return (profile[inb][j][k] - profile[inb-1][j][k]) / h


def dback(profile, i, j, k, h):
    knb = max(0, k - 1)
    return (profile[i][j][knb+1] - profile[i][j][knb]) / h


def dforward(profile, i, j, k, h):
    knb = min(size - 1, k + 1)
    return (profile[i][j][knb] - profile[i][j][knb-1]) / h


def fullidiff(profile, i, j, k, h):
    return (dtop(profile, i, j, k, h) + dbottom(profile, i, j, k, h)) / 2.0


def fulljdiff(profile, i, j, k, h):
    return (dleft(profile, i, j, k, h) + dright(profile, i, j, k, h)) / 2.0


def fullkdiff(profile, i, j, k, h):
    return (dforward(profile, i, j, k, h) + dback(profile, i, j, k, h)) / 2.0


def gradient(profile): # derivative in units nm over nm
    h = 1.0/sizefact
    g = [[[[0.0, 0.0, 0.0] for i in range(size)] for j in range(size)] for k in range(size)]
    for i in range(0, size):
        for j in range(0, size):
            for k in range(0, size):

                dery = fullidiff(profile, i, j, k, h) # 1.0 / 2.0 *
                derx = fulljdiff(profile, i, j, k, h) # 1.0 / 2.0 *
                derz = fullkdiff(profile, i, j, k, h)

                g[i][j][k] = [
                    derx,
                    dery,
                    derz
                ]

                g[i][j][k] = g[i][j][k] / (norm(g[i][j][k]) + ERR)

    return g

def fault_2d(layer):
    error = 0.0
    xp = []
    yp = []
    with open('final_profile.csv') as csvfile:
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
    # print(res_list)
    return error / num_of_points

delta_N = 1e-6
small = 0.1

Vx = 24.0  # nm/min
Vy = 30.0  # nm/min
Vxy = 0.5  # nm/min

R100 = 30.0
R110 = 24.0
R111 = 0.5

def rate(h, k, l):
    return (h * R100 + k * (R110 - R100) + l * (R111 - R110)) / h

def etch_rate(x, y, z):
    if (abs(x) < small and abs(y) < small and abs(z) < small):
        return [0, 0, 0]
    else:
        rate_vector = [x, y, z] / np.sqrt(x * x + y * y + z * z) / 60.0

        if abs(x) < small and abs(y) < small:
            return rate_vector * R110
        elif abs(x) < small and abs(z) < small:
            return rate_vector * R100
        elif abs(y) < small and abs(z) < small:
            return rate_vector * R110
        else:
            cos_theta = y / np.sqrt(x ** 2 + y ** 2 + z ** 2)
            sin_theta = np.sqrt(x ** 2 + z ** 2) / np.sqrt(x ** 2 + y ** 2 + z ** 2)
            cos_phi = x / np.sqrt(x ** 2 + z ** 2)
            sin_phi = z / np.sqrt(x ** 2 + z ** 2)
            l = abs(cos_theta)
            h = max(abs(sin_theta * sin_phi), abs(sin_theta * cos_phi))
            k = min(abs(sin_theta * sin_phi), abs(sin_theta * cos_phi))
            return rate_vector * rate(h, k, l)

def dV_dnx(x, y, z):  # производная по направлению n_{x}
    return (etch_rate(x + delta_N, y, z) - etch_rate(x - delta_N, y, z)) / (2 * delta_N)


def dV_dny(x, y, z):  # производная по направлению n_{y}
    return (etch_rate(x, y + delta_N, z) - etch_rate(x, y - delta_N, z)) / (2 * delta_N)


def dV_dnz(x, y, z):  # производная по направлению n_{z}
    return (etch_rate(x, y, z + delta_N) - etch_rate(x, y, z - delta_N)) / (2 * delta_N)


def alpha(gradient, etch_rate, i, j, k):

    alpha_array = [0, 0, 0]

    normal = gradient[i][j][k]
    grad = gradient[i][j][k]
    Vx = dV_dnx(normal[0], normal[1], normal[2])
    Vy = dV_dny(normal[0], normal[1], normal[2])
    Vz = dV_dnz(normal[0], normal[1], normal[2])

    # print(norm(Vx), norm(Vy), norm(Vz))

    grad_denom = (grad[0] ** 2 + grad[1] ** 2 + grad[2] ** 2 + ERR)

    alpha_array[0] = norm(Vx * ((grad[1] ** 2 + grad[2] ** 2) / grad_denom) - Vy * ((grad[1] * grad[0]) / grad_denom) -
                          Vz * ((grad[2] * grad[0]) / grad_denom) + etch_rate * normal[0])

    alpha_array[1] = norm(Vy * ((grad[2] ** 2 + grad[0] ** 2) / grad_denom) - Vz * ((grad[2] * grad[1]) / grad_denom) -
                          Vx * ((grad[0] * grad[1]) / grad_denom) + etch_rate * normal[1])

    alpha_array[2] = norm(Vz * ((grad[0] ** 2 + grad[1] ** 2) / grad_denom) - Vx * ((grad[0] * grad[2]) / grad_denom) -
                          Vy * ((grad[1] * grad[2]) / grad_denom) + etch_rate * normal[2])

    return alpha_array

def heatmap_layer(L0, profile, fname="plot.png"):
    L0_x = []
    L0_y = []
    for element in L0:
        L0_x.append(element[1])
        L0_y.append(element[0])

    fig, ax = plt.subplots()

    bounds = np.array([-40, -30, -20, -15, -10.0, -5, -2.0, -0.5, 0.5, 2.0, 5, 10.0, 15, 20, 30, 40])
    nrm = colors.BoundaryNorm(boundaries=bounds, ncolors=256)
    im = ax.imshow(profile, interpolation='none', norm=nrm, cmap='RdBu_r')  # interpolation='nearest' , cmap=cm.inferno

    ax.plot(L0_x, L0_y, 'go')

    # Add a scale bar

    fig.colorbar(im, ax=ax)

    plt.savefig(fname)
    plt.close(fig)

def heatmap(layer, fname="plot.png"):
    x = []
    y = []
    z = []
    ax = plt.axes(projection='3d')
    ax.set_title('3D profile')
    for element in layer:
        x.append(element[1])
        y.append(element[0])
        z.append(element[2])
    ax.scatter(x, y, z, s = 3, color = 'blue')
    ax.set_xlim(0, 50)
    ax.set_ylim(0, 50)
    ax.set_zlim(0, 50)
    ax.set_xlabel('X Label')
    ax.set_ylabel('Y Label')
    ax.set_zlabel('Z Label')
    ax.view_init(90, 90)
    plt.savefig(fname)
    # plt.show()

def heatmap_pts(profile, fname="plot.png"):
    x = []
    y = []
    z = []
    fig = plt.figure()
    ax = plt.axes(projection='3d')
    ax.set_title('3D profile')
    for i in range(len(profile)):
        x.append(profile[i][1])
        y.append(profile[i][0])
        z.append(profile[i][2])
    ax.scatter(x, y, z, s=3, color='blue')
    ax.set_xlim(0, 50)
    ax.set_ylim(0, 50)
    ax.set_zlim(0, 50)
    ax.set_xlabel('X Label')
    ax.set_ylabel('Y Label')
    ax.set_zlabel('Z Label')
    plt.savefig(fname)
    plt.show()