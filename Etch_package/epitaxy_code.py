from numerics import *
from plotting import *
from narrow_band import *
from growth_rate import *
import numpy as np
import copy
import json
import csv
import time
from PIL import Image

ERR = 1e-15
sizefact = 20
sizeX = sizefact * 10
sizeY = sizefact * 10
material = [[1] * sizeX for i in range(sizeY)]

Gamma = 1

R100 = 5.1 / 3600 * 100 # micrometers/sec
R110 = 9.78 / 3600 * 100# micrometers/sec
R111 = 6.0 / 3600 * 100# micrometers/sec

v100 = [1,0,0] / norma([1,0,0])
v110 = [1,1,0] / norma([1,1,0])
v111 = [1,1,1] / norma([1,1,1])

B = 0.7
h_T = 0.5

def gen_edges():
    prfl = []
    xp = []
    yp = []
    with open('growth_task.csv') as csvfile:
        final_profile_reader = csv.reader(csvfile)
        for row in final_profile_reader:
            xp.append(float(row[0]))
            yp.append( - float(row[1]))
    for k in range(len(xp)):
        prfl.append([xp[k] * sizefact, yp[k] * sizefact])  # prfl points are in cell units

    # prfl is a set of points, we connect them by line segments, and find cells intersecting with the segments

    ret = []

    # iterate over segments, number of segments is number of points - 1
    for n in range(len(prfl) - 1):
        # segment start and segment end in cell units
        xstart = prfl[n][0]
        ystart = prfl[n][1]

        xend = prfl[n + 1][0]
        yend = prfl[n + 1][1]

        # segment equation is y = alpha * x + beta
        alpha = (yend - ystart) / (xend - xstart + ERR)

        # length of the segment in cell units
        dS = np.sqrt((xend - xstart) ** 2 + (yend - ystart) ** 2)

        # traverse the segment from 0 to dS with a step equal to one cell size
        s = 0
        delta_s = 1.0
        sign_dx = np.sign(xend - xstart)

        x = xstart
        y = ystart
        while (s < dS):
            s += delta_s
            ret.append([round(y), round(x)])
            x = x + sign_dx * delta_s / np.sqrt(alpha ** 2 + 1)
            y = y + sign_dx * alpha * delta_s / np.sqrt(alpha ** 2 + 1)

    return ret

edge = gen_edges()


def initialize(profile):
    try:
        with open("ini_epitaxy.json","r") as openfile:
            profile_j = json.load(openfile)
            for i in range(0, sizeY):
                for j in range(0, sizeX):
                    profile[i][j] = profile_j[i][j]
            # profile = copy.deepcopy(profile_j)
    except:
        for i in range(0, sizeY):
            for j in range(0, sizeX):
                # profile[i][j] = sdf(i, j, edge)
                profile[i][j] = (100 - (np.sqrt(3.0)*i + 1.0*j)/2.0)/sizefact
                if i==75 and j==55:
                    print("ref point val is %g"%(profile[i][j]))
                    print("top neibr val is %g"%(profile[i-1][j]))
                    print("left neibr val is %g"%(profile[i][j-1]))
                # profile[i][j] = (i - 150)/sizefact

        for i in range(0, sizeY):
            for j in range(0, sizeX):
                if(profile[i][j]>=2/sizefact):
                    profile[i][j] = min(profile[min(i + 1, sizeY - 1)][j], profile[max(i - 1, 0)][j],
                                    profile[i][min(j + 1, sizeX - 1)], profile[i][max(j - 1, 0)]) + 1.0 / sizefact
                if(profile[i][j]<=-2/sizefact):
                    profile[i][j] = max(profile[min(i + 1, sizeY - 1)][j], profile[max(i - 1, 0)][j],
                                    profile[i][min(j + 1, sizeX - 1)], profile[i][max(j - 1, 0)]) - 1.0 / sizefact
                if i==75 and j==55:
                    print("ref point val is %g"%(profile[i][j]))
                    print("top neibr val is %g"%(profile[i-1][j]))
                    print("left neibr val is %g"%(profile[i][j-1]))


        with open("ini_epitaxy.json","w") as outfile:
            json.dump(profile,outfile)

def epitaxy(profile):
    initialize(profile)

    Status = dict()
    Layers = putting_layers(profile)
    keys = [key for key in Layers]

    # for i in keys:
    #     print("Layer[",i,"] = ", Layers[i])

    current_time = 0

    frames = []

    ic = 0  # iteration counter

    dt_default = 0.01 # time pace

    while (current_time < 30.0):
        for k in [-1,1]:
            Status[k] = []

        g = gradient(profile)
        profile_next = copy.deepcopy(profile)

        if (ic % 1 == 0):
            heatmap(Layers[-1], Layers[0], Layers[1], profile, "epitaxy%04d.png" % (ic))
            frame = Image.open(f'epitaxy%04d.png' % (ic))
            frames.append(frame)

        # for i in [-1, 0, 1]:
        #     print("Layer[",i,"] = ", Layers[i])

        # sophisticated method for active set:
        dtime = []
        for [i, j] in Layers[0]:
            V_F = growth_rate(symmetry([g[i][j][0], g[i][j][1], 0]))
            V = np.array( V_F * g[i][j])
            alphavec = alpha(g, V, i, j)
            dtime.append(1.0 / ((alphavec[0] + alphavec[1]) * sizefact + ERR))
        if len(dtime) > 0:
            print("dtime min/max: %g/%g"%(min(dtime),max(dtime)))
            dt = min(dtime)
        else:
            dt = dt_default

        dt_default = dt

        if (current_time + dt > 30.0):
            dt = 30 - current_time
        print("dt now is ", dt, "sec")

        dphiminmax = [1000,-1000]
        for k in [1, 0, -1]:
            for [i, j] in Layers[k]:
                if (i==0 or j==0) and k==0:
                    print("layer 0 i=0 grad: [%g,%g]"%(g[i][j][0],g[i][j][1]))
                if (i==1 or j==1) and k==0:
                    print("layer 0 i=1 grad: [%g,%g]"%(g[i][j][0],g[i][j][1]))
                if (i==10 or j==10) and k==0:
                    print("layer 0 i=10 grad: [%g,%g]"%(g[i][j][0],g[i][j][1]))
                V_F = growth_rate(symmetry([g[i][j][0], g[i][j][1], 0]))
                V = np.array(V_F * g[i][j])
                alphavec = alpha(g, V, i, j)
                H0 = V_F # H0 = scalar product (V * g)
                visc = - Gamma * (
                        alphavec[0] * ((dright(profile, i, j, 1.0) - dleft(profile, i, j, 1.0)) / 2.0) + alphavec[
                    1] * (dbottom(profile, i, j, 1.0) - dtop(profile, i, j, 1.0)) / 2.0)
                #visc = 0
                d_phi = + max(0, H0 + visc) * dt
                dphiminmax = [min(dphiminmax[0],d_phi),max(dphiminmax[1],d_phi)]
                profile_next[i][j] = profile[i][j] + d_phi
                status_refresh(profile_next, i, j, k, Status)
            # print("\n")

        print("min/max d_phi: %g/%g"%(dphiminmax[0],dphiminmax[1]))

        profile = copy.deepcopy(profile_next)

        # simple method for not active set:
        for k in range(2, max(keys) + 1):
            for [i, j] in Layers[k]:
                profile[i][j] = min(profile[min(i + 1, sizeY - 1)][j], profile[max(i - 1, 0)][j],
                                    profile[i][min(j + 1, sizeX - 1)], profile[i][max(j - 1, 0)]) + 1.0 / sizefact
                status_refresh(profile, i, j, k, Status)

        for k in range(-2, min(keys) - 1, -1):
            for [i, j] in Layers[k]:
                if [i,j] == [75,55]:
                    print("ref point profile pre-step: %g"%(profile[i][j]))
                profile[i][j] = max(profile[min(i + 1, sizeY - 1)][j], profile[max(i - 1, 0)][j],
                                    profile[i][min(j + 1, sizeX - 1)], profile[i][max(j - 1, 0)]) - 1.0 / sizefact
                if [i,j] == [75,55]:
                    print("ref point profile post-step: %g"%(profile[i][j]))
                status_refresh(profile, i, j, k, Status)

        # print("Status[-1] = ", Status[-1])

        for l in [-1,1]:
            for element in Status[l]:
                if (((element[1] + l) in keys) == False):
                    #print("Deleting points:", element)
                    Layers[element[1]].remove(element[0])
                else:
                    Layers[element[1] + l].append(element[0])
                    Layers[element[1]].remove(element[0])

        for k in keys:
            if ([75, 55] in Layers[k]) == True:
                print("ref point ([75,55]) is in layer %d" %(k))

        print("Iteration %d" % (ic))

        current_time += dt
        print("Current time: ", current_time)
        ic += 1

        if (current_time >= 30.0):
            heatmap(Layers[-1], Layers[0], Layers[1], profile, "epitaxy_final.png")
            frame = Image.open(f'epitaxy_final.png')
            frames.append(frame)

        frames[0].save(
            'epitaxy_evolution.gif',
            save_all=True,
            append_images=frames[1:],
            optimize=True,
            duration=200,
            loop=0
        )

    return profile

print("\n", '================ STARTING ===============', "\n")
program_start = time.time()
final_silicon = epitaxy(material)

print("\n", '================= FINISH =================', "\n")
# heatmap(final_silicon, "final_silicon.png")
print("Total work: %s seconds" % (time.time() - program_start))
