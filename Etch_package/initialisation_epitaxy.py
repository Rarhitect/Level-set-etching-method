import copy
import csv
import json
from numerics import *

ERR = 1e-15
sizefact = 12
sizeX = sizefact * 10
sizeY = sizefact * 18

def gen_edges(fname='file.csv'):
    prfl = []
    xp = []
    yp = []
    with open(fname) as csvfile:
        final_profile_reader = csv.reader(csvfile)
        for row in final_profile_reader:
            xp.append(float(row[0]))
            yp.append(float(row[1]))
    for k in range(len(xp)):
        prfl.append([abs(xp[k] * sizefact), abs(yp[k] * sizefact - sizeY)])  # prfl points are in cell units

    # prfl is a set of points from the csv file. we want to connect this points with lines

    ret = []
    segments = []
    p_copy = copy.deepcopy(prfl)

    ik = 1 # index k

    while len(p_copy) > 0:
        new_segment = []

        if len(p_copy) <= 3:
            for elem in p_copy:
                new_segment.append(elem)
            segments.append(new_segment)
            break
        else:
            if tan(p_copy[0], p_copy[1]) >= tan(p_copy[0], p_copy[2]):
                new_segment.append(p_copy[0])
                while tan(p_copy[0], p_copy[ik]) >= tan(p_copy[0], p_copy[ik+1]):
                    new_segment.append(p_copy[ik])
                    ik += 1
                    if ik == len(p_copy)-1:
                        break
                segments.append(new_segment)
                del p_copy[0:ik]
                ik = 1
                continue

            if tan(p_copy[0], p_copy[1]) <= tan(p_copy[0], p_copy[2]):
                new_segment.append(p_copy[0])
                while tan(p_copy[0], p_copy[ik]) <= tan(p_copy[0], p_copy[ik+1]):
                    new_segment.append(p_copy[ik])
                    ik += 1
                    if ik == len(p_copy)-1:
                        break
                segments.append(new_segment)
                del p_copy[0:ik]
                ik = 1
                continue

    # for elem in segments:
    #     print(elem, "\n")

    for k in range(len(segments) - 1):
        for n in range(len(segments[k]) - 1):
            # segment start and segment end in cell units
            xstart = segments[k][n][0]
            ystart = segments[k][n][1]

            xend = segments[k][n + 1][0]
            yend = segments[k][n + 1][1]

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
        if k != len(segments) - 1:
            xstart = segments[k][len(segments[k]) - 1][0]
            ystart = segments[k][len(segments[k]) - 1][1]

            xend = segments[k + 1][0][0]
            yend = segments[k + 1][0][1]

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

def sdf(i, j, edge): # signed-distance function in nm scale
    global sizefact

    kmin=0
    minvec = [0.0, 0.0]
    mindist = np.sqrt((sizeX/sizefact)**2 + (sizeY/sizefact)**2)
    for k in range(len(edge)):
        vec = [edge[k][0] - i, edge[k][1] - j]
        dist = norm(vec)/sizefact
        if(dist < mindist):
            mindist = dist
            kmin = k
            minvec = vec
        else:
            continue
        if(norm(vec) < 1e-5):
            return 0.0


    previ = max(0, kmin-10)
    nexti = min(kmin+10, len(edge)-1)
    knormal = [-(edge[nexti][1]-edge[previ][1]), (edge[nexti][0]-edge[previ][0])]

    sign = np.sign(minvec[0]*knormal[0] + minvec[1]*knormal[1]) #/(norm(vec)*norm(knormal))
    #print("minvec: (%g, %g); normal: (%g, %g); mindist: %g; sign: %g"%(minvec[0],minvec[1],knormal[0],knormal[1],mindist,sign))

    if abs(mindist * sign) <= 3.0:
        return mindist * sign
    else:
        return 3.1 * sign

edge = gen_edges('epitaxy.csv')

def initialize(profile):
    try:
        with open("ini_epitaxy.json", "r") as openfile:
            profile_j = json.load(openfile)
            for i in range(0, sizeY):
                for j in range(0, sizeX):
                    profile[i][j] = profile_j[i][j]
            # profile = copy.deepcopy(profile_j)
    except:
        for i in range(0, sizeY):
            for j in range(0, sizeX):
                # reverse angle
                # if i <= 160 and j <= 50:
                #     profile[i][j] = max(i-160, j-50)/sizefact
                # elif j > 50 and i <= 160:
                #     profile[i][j] = abs(50-j)/sizefact
                # elif j <= 50 and i > 160:
                #     profile[i][j] = abs(160-i)/sizefact
                # else:
                #     profile[i][j] = max((i-160), (j-50))/sizefact

                # straight angle
                # if i>= 90 and j >= 50:
                #     profile[i][j] = min(i-90, j-50)/sizefact
                # elif j < 50 and i >= 90:
                #     profile[i][j] = -abs(50-j)/sizefact
                # elif j >= 50 and i < 90:
                #     profile[i][j] = -abs(90-i)/sizefact
                # else:
                #     profile[i][j] = min((i-90), (j-50))/sizefact

                # square with a slice on the angle
                # if i >= 90 and j >= 25:
                #     profile[i][j] = (min(i - 90, j - 25, i+j-150))/sizefact
                # elif i+j<150:
                #     profile[i][j] = -abs(i+j-150)/sizefact
                # if j<25 and i>125:
                #     profile[i][j] = -(abs(25-j))/sizefact
                # if i<90 and j> 60:
                #     profile[i][j] = - abs(90-i)/sizefact

                # one angle profile
                # if j >= 50:
                #     profile[i][j] = min(i-90, 2*i+j-230)/sizefact
                # else:
                #     profile[i][j] = min(abs(90-i), (2*i+j-230))/sizefact

                # desired profile
                profile[i][j] = sdf(i, j, edge)

        with open("ini_epitaxy.json", "w") as outfile:
            json.dump(profile, outfile)

edge_for_comp = gen_edges('20min.csv')

def initialize_for_comp_ep(profile):
    for i in range(0, sizeY):
        for j in range(0, sizeX):
            profile[i][j] = sdf(i, j, edge_for_comp)