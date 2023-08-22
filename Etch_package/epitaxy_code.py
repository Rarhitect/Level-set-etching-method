import numpy as np

from plotting import *
from initialisation_epitaxy import *
import time
from PIL import Image
from parallel_coding import *
from operator import itemgetter
import pandas as pd
import cmath

ERR = 1e-15
sizefact = 12
sizeX = sizefact * 10
sizeY = sizefact * 18

material = [[1] * sizeX for i in range(sizeY)]
material_2 = [[1] * sizeX for i in range(sizeY)]

Gamma = 3.
vel = 1.0 / 3600

# #Velocities for 20 percent CH4
# R100 = 0.202 * vel  # micrometers/sec
# R110 = 0.898 * vel  # micrometers/sec
# R111 = 0.746 * vel  # micrometers/sec

# #Velocities for 33 percent CH4
# R100 = 0.688 * vel  # micrometers/sec
# R111 = 1.102 * vel  # micrometers/sec
# R110 = 2.297 * vel  # micrometers/sec

# #Velocities for 40 percent CH4
# R100 = 0.959 * vel  # micrometers/sec
# R110 = 2.687 * vel  # micrometers/sec
# R111 = 1.133 * vel  # micrometers/sec

# #Velocities for 46 percent CH4
# R100 = 1.196 * vel  # micrometers/sec
# R110 = 3.283 * vel  # micrometers/sec
# R111 = 1.196 * vel  # micrometers/sec

# #Velocities for 59 percent CH4
# R110 = 4.085 * vel  # micrometers/sec
# R100 = 1.487 * vel  # micrometers/sec
# R111 = 1.107 * vel  # micrometers/sec

#Velocities for 71 percent CH4
R110 = 5.006 * vel  # micrometers/sec
R100 = 1.985 * vel  # micrometers/sec
R111 = 1.985 * vel  # micrometers/sec

v100 = [1 / LA.norm([1, 0, 0]), 0 / LA.norm([1, 0, 0]), 0 / LA.norm([1, 0, 0])]
v110 = [1 / LA.norm([1, 1, 0]), 1 / LA.norm([1, 1, 0]), 0 / LA.norm([1, 1, 0])]
v111 = [1 / LA.norm([1, 1, 1]), 1 / LA.norm([1, 1, 1]), 1 / LA.norm([1, 1, 1])]

B = 0.7
h_T = 0.5
Z_0 = 9 # Z_0 in micrometers is the level of the highest point of the pillar

number_of_der = 2

velocity_multiplier = 40.0

fulltime = 30.0 # sec

def cosine_distr(x, mu, s):
    return 1/(2*s) * (1 + np.cos((x - mu)/s * np.pi))

def Flux_gas(i, j):
    F_D = cosine_distr(j/sizefact, sizeX/2., 3.1)
    F_hT = np.exp(h_T * Z_0) * np.exp(-h_T * max(i / sizefact, Z_0))
    return B * F_D + (1-B) * F_hT

def Flux_plasm(i, j):
    x = j/sizefact
    mu = sizeX/2.
    s = 1/np.sqrt(np.pi)
    distr = 1. / np.sqrt(np.pi) / s * np.exp(-((x - mu) / s) ** 2)
    F_D = 1.0 * distr
    F_hT = np.exp(h_T * Z_0) * np.exp(-h_T * max(i / sizefact, Z_0))
    return B * F_D + (1 - B) * F_hT


from functools import cmp_to_key

# A class used to store the x and y coordinates of points
class Point:
    def __init__(self, x=None, y=None):
        self.x = x
        self.y = y

# A global point needed for sorting points with reference
# to the first point
p0 = Point(0, 0)

# A utility function to find next to top in a stack
def nextToTop(S):
    return S[-2]

# A utility function to return square of distance
# between p1 and p2
def distSq(p1, p2):
    return ((p1.x - p2.x) * (p1.x - p2.x) +
            (p1.y - p2.y) * (p1.y - p2.y))

# To find orientation of ordered triplet (p, q, r).
# The function returns following values
# 0 --> p, q and r are collinear
# 1 --> Clockwise
# 2 --> Counterclockwise
def orientation(p, q, r):
    val = ((q.y - p.y) * (r.x - q.x) -
           (q.x - p.x) * (r.y - q.y))
    if val == 0:
        return 0  # collinear
    elif val > 0:
        return 1  # clock wise
    else:
        return 2  # counterclock wise

# A function used by cmp_to_key function to sort an array of
# points with respect to the first point
def compare(p1, p2):
    # Find orientation
    o = orientation(p0, p1, p2)
    if o == 0:
        if distSq(p0, p2) >= distSq(p0, p1):
            return -1
        else:
            return 1
    else:
        if o == 2:
            return -1
        else:
            return 1

# Prints convex hull of a set of n points.
def convexHull(points, n):
    # Find the bottommost point
    ymin = points[0].y
    min = 0
    for i in range(1, n):
        y = points[i].y

        # Pick the bottom-most or choose the left
        # most point in case of tie
        if ((y < ymin) or
                (ymin == y and points[i].x < points[min].x)):
            ymin = points[i].y
            min = i

    # Place the bottom-most point at first position
    points[0], points[min] = points[min], points[0]

    # Sort n-1 points with respect to the first point.
    # A point p1 comes before p2 in sorted output if p2
    # has larger polar angle (in counterclockwise
    # direction) than p1
    p0 = points[0]
    points = sorted(points, key=cmp_to_key(compare))

    # If two or more points make same angle with p0,
    # Remove all but the one that is farthest from p0
    # Remember that, in above sorting, our criteria was
    # to keep the farthest point at the end when more than
    # one points have same angle.

    m = n  # Initialize size of modified array
    # for i in range(1, n):
    #
    #     # Keep removing i while angle of i and i+1 is same
    #     # with respect to p0
    #     while ((i < n - 1) and (orientation(p0, points[i], points[i + 1]) == 0)):
    #         i += 1
    #
    #     points[m] = points[i]
    #     m += 1  # Update size of modified array

    # If modified array of points has less than 3 points,
    # convex hull is not possible
    if m < 3:
        return

    # Create an empty stack and push first three points
    # to it.
    S = []
    S.append(points[0])
    S.append(points[1])
    S.append(points[2])

    # Process remaining n-3 points
    for i in range(3, m):

        # Keep removing top while the angle formed by
        # points next-to-top, top, and points[i] makes
        # a non-left turn

        # while ((len(S) > 1) and
        #        (orientation(nextToTop(S), S[-1], points[i]) != 2)):
        #     S.pop()

        S.append(points[i])

    # Now stack has the output points,
    # print contents of stack
    sorted_arr = []
    while S:
        p = S[-1]
        sorted_arr.append([p.y, p.x])
        # print("(" + str(p.x) + ", " + str(p.y) + ")")
        S.pop()
    return sorted_arr

def Length(layer):
    L = 0
    # print(L)
    # print(layer)
    for i in range(len(layer)-1):
        L += np.sqrt((layer[i][0] - layer[i+1][0])**2 + (layer[i][1]-layer[i+1][1])**2)
        # print(L)
    return L

def compare_Xminus(p1, p2):
    if p1[1] < p2[1]:
        return -1
    else:
        return 1
def compare_Xplus(p1, p2):
    if p1[1] < p2[1]:
        return 1
    else:
        return -1

def layersort(layer):
    sorted_layer_left = []
    sorted_layer_right = []
    layer_left = []
    layer_right = []

    for element in layer:
        if element[1] < 5 * sizefact:
            layer_left.append(element)
        else:
            layer_right.append(element)

    for i in range(sizeY-1, 0, -1):
        row = []
        for element in layer_left:
            if element[0] == i:
                row.append(element)
                Xpts_in_sorted = []
                for item in sorted_layer_left:
                    if item[1] >= element[1]:
                        Xpts_in_sorted.append(item[1])
                Ypts_in_sorted = []
                for item in sorted_layer_left:
                    Ypts_in_sorted.append(item[0])
                index = -1
                for p in Xpts_in_sorted:
                    for q in Ypts_in_sorted:
                        if [q, p] in sorted_layer_left and q > element[0]:
                            index = sorted_layer_left.index([q, p])
                            np.insert(sorted_layer_left, index, element, axis=0)
                            print("I inserted a dot left")
                            # row.remove(element)
                            break
                    if index != -1:
                        break

        sorted_row = sorted(row, key=cmp_to_key(compare_Xminus))
        for element in sorted_row:
            sorted_layer_left.append(element)

    for i in range(sizeY-1, 0, -1):
        row = []
        for element in layer_right:
            if element[0] == i:
                row.append(element)
                Xpts_in_sorted = []
                for item in sorted_layer_right:
                    if item[1] <= element[1]:
                        Xpts_in_sorted.append(item[1])
                Ypts_in_sorted = []
                for item in sorted_layer_right:
                    Ypts_in_sorted.append(item[0])
                index = -1
                for p in Xpts_in_sorted:
                    for q in Ypts_in_sorted:
                        if [q, p] in sorted_layer_right and q > element[0]:
                            index = sorted_layer_right.index([q, p])
                            np.insert(sorted_layer_right, index, element, axis=0)
                            print("I inserted a dot right")
                            # row.remove(element)
                            break
                    if index != -1:
                        break

        sorted_row = sorted(row, key=cmp_to_key(compare_Xplus))
        for element in sorted_row:
            sorted_layer_right.append(element)

    sorted_layer_right.reverse()

    unique_left = []
    unique_right = []
    for item in sorted_layer_left:
        if item not in unique_left:
            unique_left.append(item)
    for item in sorted_layer_right:
        if item not in unique_right:
            unique_right.append(item)

    sorted_layer = []
    for element in unique_left:
        sorted_layer.append(element)
    for element in unique_right:
        sorted_layer.append(element)

    return sorted_layer


def layersort_convex(layer):
    layer_left = []
    layer_right = []
    for element in layer:
        if element[1] < 5 * sizefact:
            layer_left.append(element)
        else:
            layer_right.append(element)
    UR_arr = []
    DR_arr = []
    UL_arr = []
    DL_arr = []
    for element in layer_left:
        if element[0] > 11 * sizefact:
            DL_arr.append(element)
        else:
            UL_arr.append(element)
    for element in layer_right:
        if element[0] > 11 * sizefact:
            DR_arr.append(element)
        else:
            UR_arr.append(element)

    points = []
    for point in UR_arr:
        points.append(Point(point[0], point[1]))
    n = len(points)
    sorted_UR = convexHull(points, n)

    points = []
    for point in UL_arr:
        points.append(Point(point[0], point[1]))
    n = len(points)
    sorted_UL = convexHull(points, n)

    points = []
    for point in DR_arr:
        points.append(Point(point[0], point[1]))
    n = len(points)
    sorted_DR = convexHull(points, n)

    points = []
    for point in DL_arr:
        points.append(Point(point[0], point[1]))
    n = len(points)
    sorted_DL = convexHull(points, n)

    sorted_layer = []

    for element in sorted_UL:
        sorted_layer.append(element)
    for element in sorted_DL:
        sorted_layer.append(element)
    for element in sorted_DR:
        sorted_layer.append(element)
    for element in sorted_UR:
        sorted_layer.append(element)

    return sorted_layer


def epitaxy(profile):
    initialize(profile)

    Status = dict()
    Layers = putting_layers(profile)

    # # Driver Code
    # input_points = [(0, 3), (1, 1), (2, 2), (4, 4),
    #                 (0, 0), (1, 2), (3, 1), (3, 3)]
    # points = []
    # for point in input_points:
    #     points.append(Point(point[0], point[1]))
    # n = len(points)
    # convexHull(points, n)

    sorted_layer = layersort(Layers[0])
    print("initial Length = ", Length(sorted_layer))

    print("Initial layer is:\n", sorted_layer)

    Dataframe = pd.DataFrame(sorted_layer)
    Dataframe.to_csv("epitaxy_frames/start_layer.csv")

    for lvl in [-3, -2, -1, 1, 2, 3]:
        Status[lvl] = []

    current_time = 0

    frames = []

    ic = 0  # iteration counter

    while (current_time < fulltime):

        print("\nIteration %d" % (ic))

        g = gradient(profile)

        if (ic % 50 == 0):
            heatmap_epitaxy(str(round(current_time * velocity_multiplier, 1)), profile, "epitaxy%04d.png" % (ic))
            frame = Image.open(f'./epitaxy_frames/epitaxy%04d.png' % (ic))
            frames.append(frame)

        # Calculating time step:
        dtime = []
        for [i, j] in Layers[0]:
            # n_corrected = rotation(np.cross([0, 1, 0], [1, 1, 1]), -np.arccos(1.0 / np.sqrt(3)),
            #                        [g[i][j][0], g[i][j][1], 0])
            # n_F = symmetry(n_corrected)
            V = np.array(diamond_rate(g[i][j][0], g[i][j][1]))* Flux_plasm(i, j) * velocity_multiplier
            # V_F = growth_rate(n_F) * Flux_plasm(i, j) * velocity_multiplier
            # print("Point [%d, %d]:" %(i,j))
            # print("Velocity = %g; \nFlux = %g;" %(V_F, Flux(i,j)))
            # V = np.array(V_F * g[i][j])
            alphavec = alpha_epitaxy(g, V, i, j)
            # print("Viscosity = [%g, %g]" %(alphavec[0], alphavec[1]))
            new_dt = 1.0 / ((alphavec[0] + alphavec[1]) * sizefact + ERR)
            # print("New dt = %f" %(new_dt))
            dtime.append(new_dt)
        dt = min(min(dtime), 0.05)
        # dt = 0.01

        if (current_time + dt > fulltime):
            dt = fulltime - current_time
        print("dt =", dt, "sec")

        # Active set processing:
        profile_next = copy.deepcopy(profile)
        for [i, j] in Layers[0]:
            V = np.array(diamond_rate(g[i][j][0], g[i][j][1])) * Flux_plasm(i, j) * velocity_multiplier
            alphavec = alpha_epitaxy(g, V, i, j)
            H0 = V[0]*g[i][j][0]+V[1]*g[i][j][1]  # H0 = scalar product (V * g)
            visc = - Gamma * (
                   alphavec[0] * ((dright(profile, i, j, 1.0) - dleft(profile, i, j, 1.0)) / 2.0) + alphavec[
               1] * (dbottom(profile, i, j, 1.0) - dtop(profile, i, j, 1.0)) / 2.0)

            d_phi = + max(0, H0 + visc) * dt

            profile_next[i][j] = profile[i][j] + d_phi

            status_refresh(profile_next, i, j, 0, Status)

        # Layers_0_parts = []
        # for n in range(8):
        #     Layers_0_parts.append(Layers[0][ 8*n/len(Layers[0]) : 8*(n+1)/len(Layers[0]):1])
        #
        # for part in Layers_0_parts:
        #     p = mp.Process(target=Active_process, args=(profile, g, part, Status, dt))
        #     p.start()
        #     p.join()

        profile = copy.deepcopy(profile_next)

       # Simple updating layers plus:
        profile_next = copy.deepcopy(profile)
        for k in [1, 2]:
            for [i, j] in Layers[k]:
                neighbors = [[min(i + 1, sizeY - 1), j], [max(i - 1, 0), j], [i, min(j + 1, sizeX - 1)],
                             [i, max(j - 1, 0)]]
                diag_neighbors = [[max(0, i - 1), max(0, j - 1)], [max(0, i - 1), min(sizeX - 1, j + 1)],
                                  [min(sizeY - 1, i + 1), max(0, j - 1)],
                                  [min(sizeY - 1, i + 1), min(sizeX - 1, j + 1)]]


                # POSSIBLY, IT'S WORTH RELYING ON THE PREVIOUS LAYER!!!

                neigh_copy = copy.deepcopy(neighbors)
                diag_copy = copy.deepcopy(diag_neighbors)

                for elem in neighbors:
                    if elem in Layers[k - 1] == False:
                        neigh_copy.remove(elem)
                        Status[-1].append([i, j], k)
                for elem in diag_neighbors:
                    if elem in Layers[k - 1] == False:
                        diag_copy.remove(elem)
                        Status[-1].append([i, j], k)

                #=================

                profile_next[i][j] = min([profile[l][m] + 1.0 / sizefact for [l, m] in neigh_copy])

                # print("phi_before =", profile[i][j], "phi_after =", profile_next[i][j], "upper neighbor =", profile[max(i-1,0)][j])
                status_refresh(profile_next, i, j, k, Status)
            profile = copy.deepcopy(profile_next)

        # Simple updating layers minus:
        profile_next = copy.deepcopy(profile)
        for k in [-1, -2]:
            for [i, j] in Layers[k]:
                neighbors = [[min(i + 1, sizeY - 1), j], [max(i - 1, 0), j], [i, min(j + 1, sizeX - 1)],
                             [i, max(j - 1, 0)]]
                diag_neighbors = [[max(0, i - 1), max(0, j - 1)], [max(0, i - 1), min(sizeX - 1, j + 1)],
                                  [min(sizeY - 1, i + 1), max(0, j - 1)],
                                  [min(sizeY - 1, i + 1), min(sizeX - 1, j + 1)]]

                # POSSIBLY, IT'S WORTH RELYING ON THE PREVIOUS LAYER!!!

                neigh_copy = copy.deepcopy(neighbors)
                diag_copy = copy.deepcopy(diag_neighbors)

                for elem in neighbors:
                    if elem in Layers[k + 1] == False:
                        neigh_copy.remove(elem)
                        Status[1].append([i, j], k)
                for elem in diag_neighbors:
                    if elem in Layers[k + 1] == False:
                        diag_copy.remove(elem)
                        Status[1].append([i, j], k)

                profile_next[i][j] = max([profile[l][m] - 1.0 / sizefact for [l, m] in neigh_copy])

                status_refresh(profile_next, i, j, k, Status)
            profile = copy.deepcopy(profile_next)

        # Dealing with changing status:
        for l in [-3, -2, -1, 1, 2, 3]:
            for elem in Status[l]:

                if abs(elem[1] + l) > number_of_der:
                    Layers[elem[1]].remove(elem[0])
                else:
                    Layers[elem[1] + l].append(elem[0])
                    Layers[elem[1]].remove(elem[0])

                if elem[1] + l == -1:
                    i = elem[0][0]
                    j = elem[0][1]
                    neighbors = [[min(i + 1, sizeY - 1), j], [max(i - 1, 0), j], [i, min(j + 1, sizeX - 1)],
                                 [i, max(j - 1, 0)]]
                    for [p, q] in neighbors:
                        if profile[p][q] <= -2.5 / sizefact:
                            profile[p][q] = profile[i][j] - 1.0 / sizefact
                            Layers[-2].append([p, q])

                if elem[1] + l == 1:
                    i = elem[0][0]
                    j = elem[0][1]
                    neighbors = [[min(i + 1, sizeY - 1), j], [max(i - 1, 0), j], [i, min(j + 1, sizeX - 1)],
                                 [i, max(j - 1, 0)]]
                    for [p, q] in neighbors:
                        if profile[p][q] >= 2.5 / sizefact:
                            profile[p][q] = profile[i][j] + 1.0 / sizefact
                            Layers[2].append([p, q])
            Status[l].clear()

        current_time += dt
        print("Current time: ", current_time)
        ic += 1

        if (current_time >= fulltime):
            heatmap_epitaxy(str(round(fulltime * velocity_multiplier, 1)), profile, "epitaxy_final.png")

            sorted_layer = layersort(Layers[0])
            print("Length = ", Length(sorted_layer))

            print("Final layer is:\n", sorted_layer)

            dataframe = pd.DataFrame(sorted_layer)
            dataframe.to_csv("epitaxy_frames/final_layer.csv")

            frame = Image.open(f'epitaxy_frames/epitaxy_final.png')
            frames.append(frame)

        frames[0].save(
            './epitaxy_frames/epitaxy_evolution.gif',
            save_all=True,
            append_images=frames[1:],
            optimize=True,
            duration=200,
            loop=0
        )

    return profile

def fault_ep(layer):
    error = 0.0
    xp = []
    yp = []
    with open('20min.csv') as csvfile:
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
    return error / num_of_points


print("\n", '================ STARTING ===============', "\n")
# initialize_for_comp_ep(material_2)
# Layers = putting_layers(material_2)
# heatmap_epitaxy(str(0.0), material_2, "epitaxy_comp.png")
program_start = time.time()
final_silicon = epitaxy(material)

print("\n", '================= FINISH =================', "\n")
# heatmap_comparison_epitaxy(final_silicon, Layers[0], "comparison_ep.png")
print("Error:", fault_ep(final_silicon) * 100, '%')
print("Total work: %s seconds" % (time.time() - program_start))