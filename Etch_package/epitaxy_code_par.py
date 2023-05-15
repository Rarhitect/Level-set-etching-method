from plotting import *
from narrow_band import *
from initialisation_epitaxy import *
import numpy as np
import copy
import time
from PIL import Image
import multiprocessing as mp
from os import getpid

nproc = 4
ERR = 1e-15
sizefact = 6
sizeX = sizefact * 10
sizeY = sizefact * 18
material = [[1] * sizeX for i in range(sizeY)]

#H0map = [[0.0] * sizeX for i in range(sizeY)]
#viscmap = [[0.0] * sizeX for i in range(sizeY)]
#H0scl=0.0
#viscscl=0.0

Gamma = 3.0
vel = 1.0 / 3600.0

R100 = 5.1 * vel  # micrometers/sec
R110 = 9.78 * vel  # micrometers/sec
R111 = 6.0 * vel  # micrometers/sec

v100 = [1 / LA.norm([1, 0, 0]), 0 / LA.norm([1, 0, 0]), 0 / LA.norm([1, 0, 0])]
v110 = [1 / LA.norm([1, 1, 0]), 1 / LA.norm([1, 1, 0]), 0 / LA.norm([1, 1, 0])]
v111 = [1 / LA.norm([1, 1, 1]), 1 / LA.norm([1, 1, 1]), 1 / LA.norm([1, 1, 1])]

B = 0.7
h_T = 0.5
Z_0 = 21.0/sizefact

number_of_der = 2

velocity_multiplier = 40.0

fulltime = 30.0 # sec

def Flux(i, j):
    jret = j
    jret /= sizeX
    F_D = 65.824 * (jret ** 6) - 197.38 * (jret ** 5) + 243.6 * (jret ** 4) - 158.28 * (jret ** 3) + 39.54 * (
                jret ** 2) + 6.7068 * jret - 0.0202
    F_hT = np.exp(h_T * Z_0) * np.exp(-h_T * max(i / sizefact, Z_0))
    return B * F_D + (1-B) * F_hT

def jobfunc(jid,nproc,queue,Layer,g,profile,dt,Status):
    start = int(len(Layer)/nproc) * jid
    end = min( int(len(Layer)/nproc) * (jid+1), len(Layer) )
    profile_upd=[]
    status_upd={}
    for [i, j] in Layer[start:end]:
        #print("%d is now at point [%d,%d]" % (getpid(),i,j))
        n_corrected = rotation(np.cross([0, 1, 0], [1, 1, 1]), -np.arccos(1.0 / np.sqrt(3)),
                                            [g[i][j][0], g[i][j][1], 0])
        n_F = symmetry(n_corrected)
        V_F = growth_rate(n_F) * Flux(i, j) * velocity_multiplier
        V = np.array(V_F * g[i][j])
        alphavec = alpha_epitaxy(g, V, i, j)
        H0 = V_F  # H0 = scalar product (V * g)
        visc = - Gamma * (
               alphavec[0] * ((dright(profile, i, j, 1.0) - dleft(profile, i, j, 1.0)) / 2.0)
             + alphavec[1] * ((dbottom(profile, i, j, 1.0) - dtop(profile, i, j, 1.0)) / 2.0)
             )

#        if (ic % 100 == 0):
#            H0map[i][j] = H0
#            viscmap[i][j] = visc
#            H0scl = max(abs(H0),H0scl)
#            viscscl = max(abs(visc),viscscl)

        d_phi = + max(0, H0 + visc) * dt

        profile_upd.append( ([i,j],profile[i][j] + d_phi ))

        (lup,lkey)=status_refresh_stateless(profile[i][j] + d_phi, Status)

        if ( lup != 0):
            status_upd[lup].append(([i,j],lkey))

    #print("enging %d" % getpid() )
    queue.put( (profile_upd,status_upd) )



def epitaxy(profile):
    global H0map
    global viscmap
    global H0scl
    global viscscl

    initialize(profile)

    Status = dict()
    Layers = putting_layers(profile)
    for lvl in [-3, -2, -1, 1, 2, 3]:
        Status[lvl] = []

    current_time = 0

    frames = []

    ic = 0  # iteration counter

    while (current_time < fulltime):

        print("\nIteration %d" % (ic))

        g = gradient(profile)

        if (ic % 100 == 0):
            heatmap_epitaxy(str(round(current_time * velocity_multiplier, 1)), profile, "epitaxy%04d.png" % (ic))
            frame = Image.open(f'./epitaxy_frames/epitaxy%04d.png' % (ic))
            frames.append(frame)

        # Calculating time step:
        dtime = []
        for [i, j] in Layers[0]:
            n_corrected = rotation(np.cross([0, 1, 0], [1, 1, 1]), -np.arccos(1.0 / np.sqrt(3)),
                                   [g[i][j][0], g[i][j][1], 0])
            n_F = symmetry(n_corrected)
            V_F = growth_rate(n_F) * Flux(i, j) * velocity_multiplier
            V = np.array(V_F * g[i][j])
            alphavec = alpha_epitaxy(g, V, i, j)
            dtime.append(1.0 / ((alphavec[0] + alphavec[1]) * sizefact + ERR))
#            print(alphavec,(alphavec[0] + alphavec[1]),(alphavec[0] + alphavec[1]) * sizefact)
        dt = min(min(dtime),0.02)
        # dt = 0.02

        if (current_time + dt > fulltime):
            dt = fulltime - current_time
        print("dt =", dt, "sec")

        # Active set processing:
        #profile_next = copy.deepcopy(profile)


        prclst=[]

        queue = mp.Queue() # task queue

        for k in range(0,nproc):
            p = mp.Process(  target = jobfunc, args=(k,nproc,queue,Layers[0],g,profile, dt,Status) )
            p.start()
            prclst.append(p)

        for k in range(0,nproc):
            #print("waiting for %s"%(prclst[k]))
            prclst[k].join()
            (profile_upd,status_upd) = queue.get()
            start = int(len(Layers[0])/nproc) * k
            end = min( int(len(Layers[0])/nproc) * (k+1), len(Layers[0]) )
            for rec in profile_upd:
                ([i,j],val) = rec
                profile[i][j] = val
            for (k,v) in status_upd.items():
                Status[k].append(status_upd[k])

        #profile = copy.deepcopy(profile_next)

#        if (ic % 100 == 0):
#            heatmap_epitaxy_scl(str(round(current_time * velocity_multiplier, 1)),H0scl, H0map, "H0map%04d.png" % (ic))
#            heatmap_epitaxy_scl(str(round(current_time * velocity_multiplier, 1)),viscscl, viscmap, "viscmap%04d.png" % (ic))
#            for [i, j] in Layers[0]:
#                H0map[i][j] = 0.0
#                viscmap[i][j] = 0.0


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

if __name__ == '__main__':
    mp.set_start_method('spawn')

    print("\n", '================ STARTING ===============', "\n")
    program_start = time.time()
    final_silicon = epitaxy(material)

    print("\n", '================= FINISH =================', "\n")
    print("Total work: %s seconds" % (time.time() - program_start))
