import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
import matplotlib.colors as colors
import numpy as np

sizefact = 1
size = sizefact * 50

def heatmap_l(L0, profile, fname="plot.png"):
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

def heatmap_initial(profile, fname="plot.png"):
    x = []
    y = []
    z = []
    fig = plt.figure()
    ax = plt.axes(projection='3d')
    ax.set_title('3D profile')
    for element in profile:
        x.append(element[0])
        y.append(element[1])
        z.append(element[2])
    ax.scatter(y, x, z, s = 5, color = 'red')
    plt.savefig(fname)
    plt.show()

def heatmap(profile, fname="plot.png"):
    x = []
    y = []
    z = []
    fig = plt.figure()
    ax = plt.axes(projection='3d')
    ax.set_title('3D profile')
    for i in range(size):
        for j in range(size):
            for k in range(size):
                if (profile[i][j][k] <= 0.5 and profile[i][j][k] >= -0.5):
                    x.append(j)
                    y.append(i)
                    z.append(k)
    ax.scatter(x, y, z, s = 3, color = 'blue')
    ax.set_xlim(0, 50)
    ax.set_ylim(0, 50)
    ax.set_zlim(0, 50)
    ax.set_xlabel('X Label')
    ax.set_ylabel('Y Label')
    ax.set_zlabel('Z Label')
    plt.savefig(fname)
    plt.show()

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