import numpy as np
import matplotlib.pyplot as plt
import matplotlib.colors as colors
import os

sizefact = 12
sizeX = sizefact * 10
sizeY = sizefact * 18

# def plotting_set_sizefact(sfact,s):
#     global sizefact,size
#     sizefact=sfact
#     size=s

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

    fig.colorbar(im, ax=ax)

    my_directory = os.path.abspath("epitaxy_frames")

    plt.savefig(os.path.join(my_directory, fname))
    plt.close(fig)

def heatmap_etch(time, profile, fname="plot.png"):

    fig, ax = plt.subplots()

    bounds = np.array([-10, -5, -2.5, -1.25, -0.5, -0.125, 0.125, 0.5, 1.25, 2.5, 5, 10])
    nrm = colors.BoundaryNorm(boundaries=bounds, ncolors=256)
    im = ax.imshow(profile, interpolation='none', norm=nrm, cmap='RdBu_r')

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
    im = ax.imshow(profile, interpolation='none', norm=nrm, cmap='RdBu_r')

    cbar = plt.colorbar(im, ax=ax)
    cbar.set_label("Значение функции уровней $\phi$")

    sizefactor_title = str(sizefact)

    ax.set(xlabel=('Ось X, мкм/'+sizefactor_title), ylabel=('Ось Y, мкм/'+sizefactor_title),
           title=('Пространственный профиль через '+time+' с'))

    my_directory = os.path.abspath("epitaxy_frames")

    plt.savefig(os.path.join(my_directory, fname))
    plt.close(fig)

def heatmap_comparison(final_profile, qin_profile, fname="plot.png"):
    qin_x = []
    qin_y = []
    for element in qin_profile:
        qin_x.append(element[1])
        qin_y.append(element[0])

    fig, ax = plt.subplots()

    bounds = np.array([-10, -5, -2.5, -1.25, -0.5, -0.125, 0.125, 0.5, 1.25, 2.5, 5, 10])
    nrm = colors.BoundaryNorm(boundaries=bounds, ncolors=256)
    im = ax.imshow(final_profile, interpolation='none', norm=nrm, cmap='RdBu_r')

    ax.plot(qin_x, qin_y, 'oc', markersize=4, label='Qin et al. 2017')

    cbar = plt.colorbar(im, ax=ax)
    cbar.set_label("Значение функции уровней $\phi$")

    sizefactor_title = str(sizefact)

    ax.set(xlabel=('Ось X, нм/' + sizefactor_title), ylabel=('Ось Y, нм/' + sizefactor_title),
           title='Сравнение с экспериментальными данными')

    ax.legend()

    my_directory = os.path.abspath("etch_frames")

    plt.savefig(os.path.join(my_directory, fname))
    plt.close(fig)

def heatmap_comparison_epitaxy(final_profile, toifl_profile, fname="plot.png"):
    qin_x = []
    qin_y = []
    for element in toifl_profile:
        qin_x.append(element[1])
        qin_y.append(element[0])

    fig, ax = plt.subplots()

    bounds = np.array([-10, -5, -2.5, -1.25, -0.5, -0.125, 0.125, 0.5, 1.25, 2.5, 5, 10])
    nrm = colors.BoundaryNorm(boundaries=bounds, ncolors=256)
    im = ax.imshow(final_profile, interpolation='none', norm=nrm, cmap='RdBu_r')

    ax.plot(qin_x, qin_y, 'oc', markersize=4, label='Toifl 2021')

    cbar = plt.colorbar(im, ax=ax)
    cbar.set_label("Значение функции уровней $\phi$")

    sizefactor_title = str(sizefact)

    ax.set(xlabel=('Ось X, мкм/' + sizefactor_title), ylabel=('Ось Y, мкм/' + sizefactor_title),
           title='Сравнение с моделированием Toifl 2021')

    ax.legend()

    my_directory = os.path.abspath("epitaxy_frames")

    plt.savefig(os.path.join(my_directory, fname))
    plt.close(fig)