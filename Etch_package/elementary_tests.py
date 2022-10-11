import numpy as np
from initialise3D import *

pts = [[20, j] for j in range(0, 50)]

def gen_edges_circle(rad=25.0):
    ret = []
    for j in range(int((50 - rad) * sizefact), 50 * sizefact + 1):
        x = j / sizefact
        xp = (j - 1) / sizefact
        ysq = max(0.0, rad * rad - (50.0 - x) * (50.0 - x))
        ysqp = max(0.0, rad * rad - (50.0 - xp) * (50.0 - xp))
        yp = sizefact * np.sqrt(ysqp)
        y = sizefact * np.sqrt(ysq)
        for i in range(math.floor(yp), math.floor(y) + 1):
            ret.append([i, j])

    return ret

pts_circle = gen_edges_circle()

cylinder = []

for i in range(size):
    for j in range(len(pts_circle)):
        cylinder.append([pts_circle[j][0], pts_circle[j][1], i])

print(cylinder)

heatmap_pts(cylinder, "cylinder_test.png")

distance = distance_to_surface(1, 23, 0, pts_circle)[0]

print(distance)

