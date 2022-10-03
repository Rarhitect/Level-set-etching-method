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
        beta = ystart - alpha * xstart
        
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

def sdf(i, j, k, edge): # signed-distance function in nm scale
    global sizefact
    wmin = 0
    minvec = [0.0, 0.0, 0.0]
    mindist = 50.0 # * sizefact
    for w in range(len(edge)):
        vec = [edge[w][0] - i, edge[w][1] - j, edge[w][2] - k]
        dist = norm(vec) / sizefact
        if (dist < mindist):
            mindist = dist
            wmin = w
            minvec = vec
        else:
            continue
        if (norm(vec) < 1e-5):
            return 0.0

    edge_2d = []
    z_min = edge[wmin][2]
    for i in range(len(edge)):
        if (edge[i][2] == z_min):
            edge_2d.append([edge[i][0], edge[i][1]])

    index = 0
    for i in range(len(edge_2d)):
        if (edge_2d[i] == [edge[wmin][0], edge[wmin][1]]):
            index = i

    delta_p = min(pase, len(edge_2d) - index - 1)
    delta_m = min(pase, index)

    x0 = edge[wmin][0]
    y0 = edge[wmin][1]
    z0 = edge[wmin][2]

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

    sign = np.sign(minvec[0]*knormal[0] + minvec[1]*knormal[1] + minvec[2]*knormal[2])

    #if(i==2):
    #    print("(i j k)=(%d %d %d); knormal=(%f %f %f); minvec=(%f %f %f); sign=%f; mindist=%f "%(i,j,k,knormal[0],knormal[1],knormal[2],minvec[0],minvec[1],minvec[2],sign,mindist))

    return mindist * sign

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
                    profile[i][j][k] = sdf(i, j, k, edge)
                # profile[i][j] = (200 - (i+j))/sizefact
                # profile[i][j] = (i - 50)/sizefact

        with open("ini_profile.json", "w") as outfile:
            json.dump(profile, outfile)
