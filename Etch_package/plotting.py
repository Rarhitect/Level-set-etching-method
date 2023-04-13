import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as colors
import os

sizefact = 10
sizeX = sizefact * 10
sizeY = sizefact * 18

# def plotting_set_sizefact(sfact,s):
#     global sizefact,size
#     sizefact=sfact
#     size=s

def print_profile(profile):  # , resistance):
    for i in range(0, sizeY):
        for j in range(0, sizeX):
            if (profile[i][j] > 0):
                #  if (resistance[i][j] > 1):
                #      print('X', end="")
                #  else:
                print('*', end="")
            else:
                print('0', end="")
        print("\n", end="")


# def phivsx(profile, fname="phivsy.png", k0=2):
#     yarr = [profile[k % size][k // size] for k in range(k0, size * size, size)]
#     fig, ax = plt.subplots()
#     im = ax.plot(yarr)
#     ax.set_title("phi vs x (or vs j) at y=%.2f (i=%d)" % (float(k0 / sizefact), k0))
#     ax.set_xlabel("x, nm")
#     ax.set_ylabel("phi value (phi=0 is at the profile)")
#     ax.grid()
#     plt.savefig(fname)
#     plt.close(fig)



# def phivsy(profile, fname="phivsy.png", k0=50):
#     yarr = [profile[k // size][k % size] for k in range(k0, size * size, size)]
#     fig, ax = plt.subplots()
#     im = ax.plot(yarr)
#     ax.set_title("phi vs y (or vs i) at x=%.2f (j=%d)" % (float(k0 / sizefact), k0))
#     ax.set_xlabel("y, nm")
#     ax.set_ylabel("phi value (phi=0 is at the profile)")
#     ax.grid()
#     plt.savefig(fname)
#     plt.close(fig)


#    plt.show()

# def gyvsy(g, fname="phivsy.png", k0=50):
#     yarr = [g[k // size][k % size][1] for k in range(k0, size * size, size)]
#     fig, ax = plt.subplots()
#     im = ax.plot(yarr)
#     ax.set_title("grad_y vs y (or vs i) at x=%.2f (j=%d)" % (float(k0 / sizefact), k0))
#     ax.set_xlabel("y, nm")
#     ax.set_ylabel("grad_y value")
#     ax.grid()
#     plt.savefig(fname)
#     plt.close(fig)

# def gxvsx(g, fname="phivsx.png", k0=2):
#     yarr = [g[k % size][k // size][0] for k in range(k0, size * size, size)]
#     fig, ax = plt.subplots()
#     im = ax.plot(yarr)
#     ax.set_title("grad_x vs x (or vs j) at y=%.2f (i=%d)" % (float(k0 / sizefact), k0))
#     ax.set_xlabel("x, nm")
#     ax.set_ylabel("grad_x value")
#     ax.grid()
#     plt.savefig(fname)
#     plt.close(fig)


#    plt.show()


def heatmap(L_1, L0, L1, profile, fname="plot.png"):
    L0_x = []
    L0_y = []
    for element in L0:
        L0_x.append(element[1])
        L0_y.append(element[0])

    L1_x = []
    L1_y = []
    for element in L1:
        L1_x.append(element[1])
        L1_y.append(element[0])

    L_1_x = []
    L_1_y = []
    for element in L_1:
        L_1_x.append(element[1])
        L_1_y.append(element[0])

    fig, ax = plt.subplots()

    bounds = np.array([-10, -5, -2.5, -1.25, -0.5, -0.125, 0.125, 0.5, 1.25, 2.5, 5, 10])
    nrm = colors.BoundaryNorm(boundaries=bounds, ncolors=256)
    im = ax.imshow(profile, interpolation='none', norm=nrm, cmap='RdBu_r')  # interpolation='nearest' , cmap=cm.inferno

    ax.plot(L1_x, L1_y, 'r.', markersize=1)

    ax.plot(L0_x, L0_y, 'g.', markersize=1)

    ax.plot(L_1_x, L_1_y, 'b.', markersize=1)

    # ax.plot(36, 90, 'y.', markersize=1)

    # Add a scale bar

    fig.colorbar(im, ax=ax)

    my_directory = os.path.abspath("epitaxy_frames")

    plt.savefig(os.path.join(my_directory, fname))
    plt.close(fig)

def heatmap_0(ret, profile, fname="plot.png"):
    L0 = ret
    L0_x = []
    L0_y = []
    for element in L0:
        L0_x.append(element[1])
        L0_y.append(element[0])

    fig, ax = plt.subplots()

    bounds = np.array([-10, -5, -2.5, -1.25, -0.5, -0.125, 0.125, 0.5, 1.25, 2.5, 5, 10])
    nrm = colors.BoundaryNorm(boundaries=bounds, ncolors=256)
    im = ax.imshow(profile, interpolation='none', norm=nrm, cmap='RdBu_r')  # interpolation='nearest' , cmap=cm.inferno

    ax.plot(L0_x, L0_y, 'g.')

    # Add a scale bar

    fig.colorbar(im, ax=ax)

    my_directory = os.path.abspath("epitaxy_frames")

    plt.savefig(os.path.join(my_directory, fname))
    plt.close(fig)

def heatmap_etch(time, profile, fname="plot.png"):

    fig, ax = plt.subplots()

    bounds = np.array([-10, -5, -2.5, -1.25, -0.5, -0.125, 0.125, 0.5, 1.25, 2.5, 5, 10])
    nrm = colors.BoundaryNorm(boundaries=bounds, ncolors=256)
    im = ax.imshow(profile, interpolation='none', norm=nrm, cmap='RdBu_r')  # interpolation='nearest' , cmap=cm.inferno

    # Add a scale bar

    cbar = plt.colorbar(im, ax=ax)
    cbar.set_label("Значение функции уровней $\phi$")

    sizefactor_title = str(sizefact)

    ax.set(xlabel=('Ось X, нм/'+sizefactor_title), ylabel=('Ось Y, нм/'+sizefactor_title),
           title=('Пространственный профиль через '+time+' с. 1 ячейка = нм/'+sizefactor_title))

    my_directory = os.path.abspath("etch_frames")

    plt.savefig(os.path.join(my_directory, fname))
    plt.close(fig)

def heatmap_epitaxy(time, profile, fname="plot.png"):

    fig, ax = plt.subplots()

    bounds = np.array([-10, -5, -2.5, -1.25, -0.5, -0.125, 0.125, 0.5, 1.25, 2.5, 5, 10])
    nrm = colors.BoundaryNorm(boundaries=bounds, ncolors=256)
    im = ax.imshow(profile, interpolation='none', norm=nrm, cmap='RdBu_r')  # interpolation='nearest' , cmap=cm.inferno

    # Add a scale bar

    cbar = plt.colorbar(im, ax=ax)
    cbar.set_label("Значение функции уровней $\phi$")

    sizefactor_title = str(sizefact)

    ax.set(xlabel=('Ось X, мкм/'+sizefactor_title), ylabel=('Ось Y, мкм/'+sizefactor_title),
           title=('Пространственный профиль через '+time+' с'))

    my_directory = os.path.abspath("epitaxy_frames")

    plt.savefig(os.path.join(my_directory, fname))
    plt.close(fig)

#    plt.show()

# def heatmap_grad(vec, fname="plotxy.png"):
#     aa = np.arange(0.0, size * size)
#     bb = np.arange(0.0, size * size)
#     for i in range(size):
#         for j in range(size):
#             aa[i * size + j] = vec[i][j][0]
#             bb[i * size + j] = vec[i][j][1]
#
#     aa = aa.reshape(size, size)
#     bb = bb.reshape(size, size)
#
#     # Plot the heatmap using 'inferno' from the cm colour schemes
#
#     fig, (ax1, ax2) = plt.subplots(1, 2)
#     bounds = np.linspace(-2.0, 1.0, 10)
#     nrm = colors.BoundaryNorm(boundaries=bounds, ncolors=256)
#     im1 = ax1.imshow(aa, interpolation='none', norm=nrm, cmap='RdBu_r')  # interpolation='nearest' , cmap=cm.inferno
#
#     # Add a scale bar
#
#     im2 = ax2.imshow(bb, interpolation='none', norm=nrm, cmap='RdBu_r')  # interpolation='nearest' , cmap=cm.inferno
#     fig.colorbar(im1, ax=ax1)
#     fig.colorbar(im2, ax=ax2)
#
#     plt.savefig(fname)
#     plt.close(fig)


# ==========================================================================================
