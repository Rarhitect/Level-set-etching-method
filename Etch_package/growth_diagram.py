from initialisation_epitaxy import *
import matplotlib.pyplot as plt
import numpy as np


fig = plt.figure()
ax = fig.add_subplot(projection='3d')

# Make data

def Rfunc(u, v):
       return min(abs(growth_rate(symmetry(rotation(vector_mpn([0, 1, 0], [1, 1, 1]), -np.arccos(1.0 / np.sqrt(3)),
                                     [np.cos(u) * np.sin(v), np.sin(u) * np.sin(v), np.cos(v)])))), 0.0028)

u = np.linspace(0, 2 * np.pi, 100)
v = np.linspace(0, np.pi, 100)
x = np.array([ np.array([ Rfunc(ui,vj)*np.cos(ui)*np.sin(vj) for vj in v]) for ui in u])
y = np.array([ np.array([ Rfunc(ui,vj)*np.sin(ui)*np.sin(vj) for vj in v]) for ui in u])
z = np.array([ np.array([ Rfunc(ui,vj)*1.0*np.cos(vj) for vj in v]) for ui in u])

# Plot the surface
ax.plot_surface(x, y, z)

plt.rc('font', size=8)
plt.rc('axes', titlesize=12)
plt.rc('axes', labelsize=5)

ax.set(xlabel='Скорость осаждения, мкм/с', ylabel='Скорость осаждения, мкм/с', zlabel='Скорость осаждения, мкм/с',
       title='Диаграмма направленности скорости осаждения')
# Set an equal aspect ratio
ax.set_aspect('auto')

plt.savefig('EpitaxyDiagram')
plt.show()