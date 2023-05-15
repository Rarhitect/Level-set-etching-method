import multiprocessing as mp
from multiprocessing import shared_memory as sm
from numerics import *
from narrow_band import *
import copy

def Flux(i, j):
    jret = j
    jret /= sizeX
    # F_D = 65.824 * (jret ** 6) - 197.38 * (jret ** 5) + 243.6 * (jret ** 4) - 158.28 * (jret ** 3) + 39.54 * (
    #             jret ** 2) + 6.7068 * jret - 0.0202
    F_D = 0.
    F_hT = np.exp(h_T * Z_0) * np.exp(-h_T * max(i / sizefact, Z_0))
    return B * F_D + (1-B) * F_hT

ERR = 1e-15
sizefact = 5
sizeX = sizefact * 10
sizeY = sizefact * 18
material = [[1] * sizeX for i in range(sizeY)]

Gamma = 3.
vel = 1.0 / 3600

R100 = 5.1 * vel  # micrometers/sec
R110 = 9.78 * vel  # micrometers/sec
R111 = 6.0 * vel  # micrometers/sec

v100 = [1 / LA.norm([1, 0, 0]), 0 / LA.norm([1, 0, 0]), 0 / LA.norm([1, 0, 0])]
v110 = [1 / LA.norm([1, 1, 0]), 1 / LA.norm([1, 1, 0]), 0 / LA.norm([1, 1, 0])]
v111 = [1 / LA.norm([1, 1, 1]), 1 / LA.norm([1, 1, 1]), 1 / LA.norm([1, 1, 1])]

B = 0.7
h_T = 0.5
Z_0 = 9 # 9 micrometers is the level of the highest point of the pillar

number_of_der = 2

velocity_multiplier = 40.0

fulltime = 30.0 # sec

def Active_process(profile, g, Layers_0_part, Status, dt):
    shm = sm.SharedMemory(create=True, size=profile.nbytes)
    profile_next = copy.deepcopy(profile)
    for [i, j] in Layers_0_part:
        n_corrected = rotation(np.cross([0, 1, 0], [1, 1, 1]), -np.arccos(1.0 / np.sqrt(3)),
                                            [g[i][j][0], g[i][j][1], 0])
        n_F = symmetry(n_corrected)
        V_F = growth_rate(n_F) * Flux(i, j) * velocity_multiplier
        V = np.array(V_F * g[i][j])
        alphavec = alpha_epitaxy(g, V, i, j)
        H0 = V_F  # H0 = scalar product (V * g)
        visc = - Gamma * (
               alphavec[0] * ((dright(profile, i, j, 1.0) - dleft(profile, i, j, 1.0)) / 2.0) + alphavec[
           1] * (dbottom(profile, i, j, 1.0) - dtop(profile, i, j, 1.0)) / 2.0)

        d_phi = + max(0, H0 + visc) * dt

        profile_next[i][j].value = profile[i][j] + d_phi

        status_refresh(profile_next, i, j, 0, Status)

        return profile_next, Status

def f(name):
    print('hello', name)

if __name__ == '__main__':
    p = mp.Process(target=f, args=('bob',))
    p.start()
    p.join()