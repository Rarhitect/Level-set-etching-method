import numpy as np
import copy
import math
import json
import csv
from plotting3D import *
from numerics3D import *
from PIL import Image
import matplotlib as plt
import time
from operator import itemgetter

ERR = 1e-15
sizefact = 1
size = sizefact * 50
pase = 3

def gen_edges():
    prfl = []
    xp = []
    yp = []
    with open('initial Qin.csv') as csvfile:
        final_profile_reader = csv.reader(csvfile)
        for row in final_profile_reader:
            xp.append(float(row[0]))
            yp.append(float(row[1]))
    for k in range(len(xp)):
        prfl.append([xp[k]*sizefact, -yp[k]*sizefact]) #prfl points are in cell units

    #prfl is a set of points, we connect them by line segments, and find cells overlaping with the segments 

    ret=[]

    #iterate over segments, number of segments is number of points - 1
    for n in range(len(prfl)-1):
        #segment start and segment end in cell units
        xstart = prfl[n][0]
        ystart = prfl[n][1]

        xend = prfl[n+1][0]
        yend = prfl[n+1][1]

        #print("segment %d from (%f %f) to (%f %f)"%(n,xstart,ystart,xend,yend))

        #segment equation is y = alpha * x + beta
        alpha = (yend-ystart)/(xend-xstart+ERR)
        
        #length of the segment in cell units
        dS = np.sqrt( (xend-xstart)**2 + (yend-ystart)**2 )

        #traverse the segment from 0 to dS with a step equal to one cell size
        s=0
        delta_s = 1.0
        sign_dx = np.sign(xend-xstart)
        #sign_dy = np.sign(yend-ystart)
        x=xstart
        y=ystart
        while (s<dS) :
            s += delta_s
            #print("adding (%f %f) to ret"%(round(y),round(x)))
            ret.append([round(y),round(x)])
            x = x + sign_dx*delta_s/np.sqrt(alpha**2 + 1)
            y = y + sign_dx*alpha*delta_s/np.sqrt(alpha**2 + 1)

    #

    #print(ret)
    #heatmap_l(ret,[[[1] for i in range(size)] for j in range(size)])
    #print("heatmap updated")

    ret_dimensional = []
    for k in range(len(ret)):
        for j in range(size):
            ret_dimensional.append([ret[k][0], ret[k][1], j])

    return ret_dimensional

def distance_to_surface(i0, j0, k0, edge_2d):
    def f(n, k):
        return np.sqrt((edge_2d[n][0] - i0)**2 + (edge_2d[n][1] - j0)**2 + (k - k0)**2)
    L = len(edge_2d) - 1
    array_of_distances = []
    for k in range(size):
        n = 0
        dsmooth=8
        for it in range(7):

            fr =   f(  max( dsmooth*2    , min(n+dsmooth, L-1) ),  k) # сглаживаем на dsmooth, поэтому нужны ограничители слева и справа
            fl =   f(  min( L-1-2*dsmooth, max(n-dsmooth, 0)   ),  k) # сглаживаем на dsmooth, поэтому нужны ограничители слева и справа
            fmid = f(  min( L-1-dsmooth  , max(n,   dsmooth)   ),  k) # должна быть данная точка, но если вблизи границы, то шагать некуда, поэтому отступаем

            dn = 2*dsmooth

            der1 = (fr - fl)/dn
            der2 = (fr - 2*fmid + fl)/2/dn
            if der2 == 0:
                n += 1
                continue
            # print("k=",k,"f=",f(n,k),"fl=",fl,"fr=",fr,"fmid=",fmid,"der1=",der1,"der2=",der2,"L=",L)
            n = round(n - der1/der2)
            # n = round(n - f(n, k) / (f()))
            # print("n получиалсь ", n)
            if (n < 0):
                n = 0
            if (n > L):
                n = L
        dist = f(n, k)
        array_of_distances.append([dist, n, k])
    print(array_of_distances)
    array_of_distances = sorted(array_of_distances, key = itemgetter(0))
    # print("Distance = ", dist, "; initial pt = [", i0, ',', j0, ',', k0, '] ; surface pt = [', edge_2d[n][0], ',', edge_2d[n][1], ',', k, ']')
    # if (array_of_distances[0][0] <= 0.5 and array_of_distances[0][0] >= -0.5):
    #     print("Distance = ", array_of_distances[0][0], "; initial pt = [", i0, ',', j0, ',', k0, '] ; surface pt = [', edge_2d[array_of_distances[0][1]][0], ',',
    #       edge_2d[array_of_distances[0][1]][0], ',', array_of_distances[0][2], ']')
    return array_of_distances[0]

def sdf_2d(i, j, edge): # signed-distance function in nm scale
    global sizefact
#    val = 50.0 * sizefact
    normals = []

    def normal(vector):
        return np.sqrt(vector[0]**2 + vector[1]**2)

    kmin=0
    minvec = [0.0, 0.0]
    mindist = 50.0 # * sizefact
    for k in range(len(edge)):
        vec = [edge[k][0] - i, edge[k][1] - j]
        dist = normal(vec) / sizefact
        if(dist < mindist):
            mindist = dist
            kmin = k
            minvec = vec
        else:
            continue
        if(normal(vec) < 1e-5):
            return 0.0


    previ = max(0, kmin-10)
    nexti = min(kmin+10, len(edge)-1)
    knormal = [-(edge[nexti][1]-edge[previ][1]), (edge[nexti][0]-edge[previ][0])]

    sign = np.sign(minvec[0]*knormal[0] + minvec[1]*knormal[1]) #/(norm(vec)*norm(knormal))
    #print("minvec: (%g, %g); normal: (%g, %g); mindist: %g; sign: %g"%(minvec[0],minvec[1],knormal[0],knormal[1],mindist,sign))

    return mindist * sign

def sdf_3d(i, j, edge):
    global sizefact

    edge_2d = []
    for c in range(len(edge)):
        if (edge[c][2] == 0):
            edge_2d.append([edge[c][0], edge[c][1]])

    return sdf_2d(i, j, edge_2d)

def sdf(i, j, k, edge): # signed-distance function in nm scale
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
    delta_z = pase*(2*np.heaviside(size - z0 - pase, 0) - 1)

    x1 = edge_2d[index + delta_p][0] - edge_2d[index - delta_m][0]
    y1 = edge_2d[index + delta_p][1] - edge_2d[index - delta_m][1]
    z1 = z0

    x2 = x0
    y2 = y0
    z2 = z0 + delta_z

    #if(i==2):
    #    print("(x0 y0 z0)=(%f %f %f); (x1 y1 z1)=(%f %f %f); (x2 y2 z2)=(%f %f %f); (delta_p delta_m delta_z)=(%d %d %d)"%
    #            (x0,y0,z0,x1,y1,z1,x2,y2,z2,delta_p,delta_m,delta_z))

    A = (y1 - y0) * (z2 - z0) - (z1 - z0) * (y2 - y0)
    B = (z1 - z0) * (x2 - x0) - (x1 - x0) * (z2 - z0)
    C = (x1 - x0) * (y2 - y0) - (y1 - y0) * (x2 - x0)

    knormal = [A, B, C]

    minvec = [x0 - i, y0 - j, z0 - k]

    sign = np.sign(minvec[0]*knormal[0] + minvec[1]*knormal[1] + minvec[2]*knormal[2])

    #if(i==2):
    #    print("(i j k)=(%d %d %d); knormal=(%f %f %f); minvec=(%f %f %f); sign=%f; mindist=%f "%(i,j,k,knormal[0],knormal[1],knormal[2],minvec[0],minvec[1],minvec[2],sign,mindist))

    return distance * sign

def initialise(profile, edge):
    try:
        with open("ini_profile.json", "r") as openfile:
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

        with open("ini_profile.json", "w") as outfile:
            json.dump(profile, outfile)
